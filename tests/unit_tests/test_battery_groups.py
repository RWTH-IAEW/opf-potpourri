# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Several battery groups on one model, and batteries attached after add_OPF().

Audit findings MAT-F01 and MAT-F02.

* MAT-F01: a second `Battery_multi_period` object used to replace the Pyomo
  components `BAT_*` of the first while the first object's balance term stayed
  registered. One variable then fed two buses and the grid received about twice
  the energy the state of charge could supply. Now the units of all groups are
  merged into one set of components and each unit enters the balance once.
* MAT-F02: a battery attached after `add_OPF()` never reached the nodal balance
  although its docstring promised that the order does not matter.
"""

import copy

import pyomo.environ as pyo
import pytest
import simbench as sb
from pyomo.core.expr.visitor import identify_variables

from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period
from potpourri.technologies.battery import Battery_multi_period
from potpourri.technologies.pv import PV_multi_period

FIRST_STEP = 40
LAST_STEP_EXCLUSIVE = 44
NUMBER_OF_STEPS = LAST_STEP_EXCLUSIVE - FIRST_STEP
SOLVER_NAME = "ipopt"
ENERGY_TOLERANCE_PU_H = 1e-7


@pytest.fixture(scope="module")
def limited_net():
    """SimBench LV-rural1 with the limits a multi-period OPF needs."""
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    net.bus["max_vm_pu"] = 1.05
    net.bus["min_vm_pu"] = 0.95
    net.line["max_loading_percent"] = 100.0
    net.sgen["controllable"] = True
    net.sgen["max_p_mw"] = net.sgen["p_mw"]
    net.sgen["min_p_mw"] = 0.0
    net.ext_grid["max_p_mw"] = 1000.0
    net.ext_grid["min_p_mw"] = -1000.0
    net.ext_grid["max_q_mvar"] = 1000.0
    net.ext_grid["min_q_mvar"] = -1000.0
    return net


def _new_model(limited_net):
    return ACOPF_multi_period(
        copy.deepcopy(limited_net), toT=LAST_STEP_EXCLUSIVE, fromT=FIRST_STEP
    )


def _count_balance_occurrences(model, variable_name):
    """Count how often each `variable_name[...]` appears in KCL_real.

    Returns:
        dict mapping the variable name string to its number of occurrences.
    """
    occurrences = {}
    for balance_index in model.KCL_real:
        balance_body = model.KCL_real[balance_index].body
        for variable in identify_variables(balance_body, include_fixed=True):
            if variable.parent_component().name != variable_name:
                continue
            key = str(variable)
            occurrences[key] = occurrences.get(key, 0) + 1
    return occurrences


def _two_groups_with_free_terminal_soc(limited_net, attach_after_opf=False):
    opf = _new_model(limited_net)
    first_group = Battery_multi_period(
        opf.net,
        T=NUMBER_OF_STEPS,
        scenario=1,
        terminal_soc=None,
        initial_soc_fraction=1.0,
        capacity_pu_h=0.015,
    )
    second_group = Battery_multi_period(
        opf.net,
        T=NUMBER_OF_STEPS,
        scenario=1,
        seed=7,
        terminal_soc=None,
        initial_soc_fraction=1.0,
        capacity_pu_h=0.03,
        efficiency=0.95,
    )
    first_group.get_all(opf.model)
    if attach_after_opf:
        opf.add_OPF()
        second_group.get_all(opf.model)
    else:
        second_group.get_all(opf.model)
        opf.add_OPF()
    return opf, first_group, second_group


def test_two_groups_contribute_each_unit_exactly_once(limited_net):
    opf, first_group, second_group = _two_groups_with_free_terminal_soc(
        limited_net
    )
    model = opf.model
    expected_units = len(first_group.random_indexes) + len(
        second_group.random_indexes
    )
    assert len(list(model.BAT)) == expected_units
    assert len(list(model.BAT_bus)) == expected_units

    charge_occurrences = _count_balance_occurrences(model, "BAT_Pchg")
    discharge_occurrences = _count_balance_occurrences(model, "BAT_Pdis")
    expected_variables = expected_units * NUMBER_OF_STEPS
    assert len(charge_occurrences) == expected_variables
    assert len(discharge_occurrences) == expected_variables
    for key, count in charge_occurrences.items():
        assert count == 1, key
    for key, count in discharge_occurrences.items():
        assert count == 1, key


def test_two_groups_keep_their_own_parameters(limited_net):
    opf, first_group, second_group = _two_groups_with_free_terminal_soc(
        limited_net
    )
    model = opf.model
    first_count = len(first_group.random_indexes)
    for unit in model.BAT:
        if unit < first_count:
            assert pyo.value(model.BAT_Cap[unit]) == pytest.approx(0.015)
            assert pyo.value(model.BAT_Eff[unit]) == pytest.approx(0.9)
        else:
            assert pyo.value(model.BAT_Cap[unit]) == pytest.approx(0.03)
            assert pyo.value(model.BAT_Eff[unit]) == pytest.approx(0.95)


@pytest.mark.parametrize("attach_after_opf", [False, True])
def test_two_groups_energy_balance_matches_state_of_charge(
    limited_net, attach_after_opf
):
    """Independent check: grid-side energy equals the SOC change, per unit."""
    solver = pyo.SolverFactory(SOLVER_NAME)
    if not solver.available(exception_flag=False):
        pytest.skip(f"{SOLVER_NAME} is not installed")
    opf, _, _ = _two_groups_with_free_terminal_soc(
        limited_net, attach_after_opf=attach_after_opf
    )
    opf.add_generation_objective()
    results = opf.solve(solver=SOLVER_NAME, to_net=False)
    assert pyo.check_optimal_termination(results)

    model = opf.model
    step_duration_h = pyo.value(model.deltaT)
    last_step = model.T.last()
    # What the nodal balance really receives: every occurrence of a battery
    # variable in KCL_real counts once, as the solver sees it.
    charge_occurrences = _count_balance_occurrences(model, "BAT_Pchg")
    discharge_occurrences = _count_balance_occurrences(model, "BAT_Pdis")
    total_discharge_to_grid_pu_h = 0.0
    total_stored_drop_pu_h = 0.0
    for unit in model.BAT:
        efficiency = pyo.value(model.BAT_Eff[unit])
        capacity_pu_h = pyo.value(model.BAT_Cap[unit])
        initial_soc = pyo.value(model.BAT_SOC_init[unit])
        final_soc = pyo.value(model.BAT_SOC[unit, last_step])
        charged_pu_h = 0.0
        discharged_pu_h = 0.0
        for step in model.T:
            charged_pu_h += (
                pyo.value(model.BAT_Pchg[unit, step]) * step_duration_h
            )
            discharged_pu_h += (
                pyo.value(model.BAT_Pdis[unit, step]) * step_duration_h
            )
        energy_change_from_power_pu_h = (
            efficiency * charged_pu_h - discharged_pu_h / efficiency
        )
        energy_change_from_soc_pu_h = (final_soc - initial_soc) * capacity_pu_h
        assert energy_change_from_power_pu_h == pytest.approx(
            energy_change_from_soc_pu_h, abs=ENERGY_TOLERANCE_PU_H
        )
        for step in model.T:
            charge_key = str(model.BAT_Pchg[unit, step])
            discharge_key = str(model.BAT_Pdis[unit, step])
            charge_weight = charge_occurrences.get(charge_key, 0)
            discharge_weight = discharge_occurrences.get(discharge_key, 0)
            total_discharge_to_grid_pu_h += step_duration_h * (
                discharge_weight * pyo.value(model.BAT_Pdis[unit, step])
                - charge_weight * pyo.value(model.BAT_Pchg[unit, step])
            )
        total_stored_drop_pu_h += -energy_change_from_soc_pu_h * efficiency

    # Each unit enters the balance once, so what the grid gets cannot exceed
    # what the stores lost (the factor 2 of the defect is far outside this).
    assert total_discharge_to_grid_pu_h <= total_stored_drop_pu_h + 1e-6


def test_battery_attached_after_add_opf_is_in_the_nodal_balance(limited_net):
    opf = _new_model(limited_net)
    opf.add_OPF()
    battery = Battery_multi_period(opf.net, T=NUMBER_OF_STEPS, scenario=1)
    battery.get_all(opf.model)
    occurrences = _count_balance_occurrences(opf.model, "BAT_Pchg")
    units = len(list(opf.model.BAT))
    assert units > 0
    assert len(occurrences) == units * NUMBER_OF_STEPS


def test_attaching_the_same_battery_object_twice_is_refused(limited_net):
    opf = _new_model(limited_net)
    battery = Battery_multi_period(opf.net, T=NUMBER_OF_STEPS, scenario=1)
    battery.get_all(opf.model)
    with pytest.raises(RuntimeError, match="once per device"):
        battery.get_all(opf.model)


def test_second_pv_object_is_refused_instead_of_double_counting(limited_net):
    """The same replacement mechanism affects PV; it is refused clearly."""
    opf = _new_model(limited_net)
    first = PV_multi_period(opf.net, T=NUMBER_OF_STEPS, scenario=1)
    first.get_all(opf.model)
    second = PV_multi_period(opf.net, T=NUMBER_OF_STEPS, scenario=1, seed=7)
    with pytest.raises(RuntimeError, match="second PV_multi_period"):
        second.get_all(opf.model)


def test_validate_solution_accepts_a_model_with_two_battery_groups(
    limited_net,
):
    solver = pyo.SolverFactory(SOLVER_NAME)
    if not solver.available(exception_flag=False):
        pytest.skip(f"{SOLVER_NAME} is not installed")
    opf, _, _ = _two_groups_with_free_terminal_soc(limited_net)
    opf.add_generation_objective()
    results = opf.solve(solver=SOLVER_NAME, to_net=False)
    assert pyo.check_optimal_termination(results)
    report = opf.validate_solution(level="physical")
    # The objective is not reconstructed independently (INCOMPLETE); the
    # device and physics checks must all pass.
    assert report.status != "FAIL", report.summary()
    families = {check.name: check for check in report.checks}
    assert families["device_battery_energy"].status == "PASS"
