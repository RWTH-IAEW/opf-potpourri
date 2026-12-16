# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""`validate_solution` on multi-period models with a battery.

The time coupling of the battery is the case with a known answer
(per 1 MW / 2 MWh, scaled by 0.01 to suit the 1 MVA base of the feeder):
start 1 MWh, two steps of 0.25 h, one-way efficiency 0.9 on the AC side,
charge 1 MW then discharge 0.81 MW:

    E0 = 1,  E1 = 1 + 0.25 * 0.9 * 1 = 1.225,
    E2 = 1.225 - 0.25 * 0.81 / 0.9 = 1.0,
    grid energy = 0.25 * 1 - 0.25 * 0.81 = 0.0475 MWh.

The pure re-integration is tested without a solver, including a pulse in the
first and in the last interval and a horizon of one step.
"""

import copy

import pandapower as pp
import pyomo.environ as pyo
import pytest
import simbench as sb

from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period
from potpourri.technologies.battery import Battery_multi_period
from potpourri.validation.device_checks import (
    rebuild_battery_energy_trajectory_mwh,
    rebuild_temperature_trajectory_k,
)

SOLVER_NAME = "ipopt"
SCALE = 0.01
STEP_HOURS = 0.25
BASE_MVA = 1.0

needs_ipopt = pytest.mark.skipif(
    not pyo.SolverFactory(SOLVER_NAME).available(exception_flag=False),
    reason="ipopt is not installed",
)


def _trajectory(charge_mw, discharge_mw):
    return rebuild_battery_energy_trajectory_mwh(
        charge_pu=charge_mw,
        discharge_pu=discharge_mw,
        efficiency=0.9,
        capacity_pu_h=2.0,
        soc_init=0.5,
        step_hours=STEP_HOURS,
        base_mva=1.0,
    )


def test_charge_then_discharge_returns_to_the_start_energy():
    energies = _trajectory([1.0, 0.0], [0.0, 0.81])
    assert energies == pytest.approx([1.0, 1.225, 1.0], abs=1e-12)
    grid_mwh = STEP_HOURS * (1.0 - 0.81)
    assert grid_mwh == pytest.approx(0.0475, abs=1e-12)


def test_a_pulse_in_the_first_interval_only():
    energies = _trajectory([1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    assert energies == pytest.approx([1.0, 1.225, 1.225, 1.225], abs=1e-12)


def test_a_pulse_in_the_last_interval_only():
    energies = _trajectory([0.0, 0.0, 1.0], [0.0, 0.0, 0.0])
    assert energies == pytest.approx([1.0, 1.0, 1.0, 1.225], abs=1e-12)


def test_a_horizon_of_one_step_has_two_energy_values():
    energies = _trajectory([0.0], [0.9])
    assert len(energies) == 2
    assert energies[1] == pytest.approx(1.0 - 0.25 * 0.9 / 0.9, abs=1e-12)


def test_heat_pump_temperature_is_reintegrated_from_power_and_loss():
    temperatures = rebuild_temperature_trajectory_k(
        power_pu=[0.01, 0.0],
        cop=3.0,
        loss_mw=[0.01, 0.02],
        thermal_capacity_mwh_per_k=0.05,
        temperature_init_k=293.15,
        step_hours=STEP_HOURS,
        base_mva=1.0,
    )
    first = 293.15 + STEP_HOURS * (0.01 * 3.0 - 0.01) / 0.05
    second = first + STEP_HOURS * (0.0 - 0.02) / 0.05
    assert temperatures == pytest.approx([293.15, first, second], abs=1e-12)


@pytest.fixture(scope="module")
def feeder():
    """SimBench LV-rural1 with the limits a multi-period OPF needs."""
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    apparent_power_mva = net.sgen["sn_mva"].fillna(net.sgen["p_mw"] * 1.1)
    net.sgen["sn_mva"] = apparent_power_mva
    net.sgen["controllable"] = True
    net.sgen["min_p_mw"] = 0.0
    net.sgen["max_p_mw"] = net.sgen["p_mw"]
    net.sgen["max_q_mvar"] = 0.4 * apparent_power_mva
    net.sgen["min_q_mvar"] = -0.4 * apparent_power_mva
    net.bus["max_vm_pu"] = 1.1
    net.bus["min_vm_pu"] = 0.9
    net.line["max_loading_percent"] = 100.0
    net.trafo["max_loading_percent"] = 100.0
    net.ext_grid["max_p_mw"] = 1.0e4
    net.ext_grid["min_p_mw"] = -1.0e4
    net.ext_grid["max_q_mvar"] = 1.0e4
    net.ext_grid["min_q_mvar"] = -1.0e4
    net.switch.drop(net.switch.index, inplace=True)
    return net


def _solved_with_battery(feeder, to_step=2, from_step=0, **solve_options):
    """ACOPF multi-period with a forced charge-then-discharge schedule."""
    opf = ACOPF_multi_period(
        copy.deepcopy(feeder), toT=to_step, fromT=from_step
    )
    battery = Battery_multi_period(
        opf.net,
        T=to_step,
        penetration=30.0,
        power_pu=0.02,
        capacity_pu_h=0.02,
        efficiency=0.9,
        initial_soc_fraction=0.5,
    )
    battery.get_all(opf.model)
    opf.add_OPF()
    opf.add_voltage_deviation_objective()
    model = opf.model
    steps = list(model.T)
    unit = list(model.BAT)[0]
    model.BAT_Pchg[unit, steps[0]].fix(1.0 * SCALE)
    model.BAT_Pdis[unit, steps[0]].fix(0.0)
    model.BAT_Pchg[unit, steps[-1]].fix(0.0)
    model.BAT_Pdis[unit, steps[-1]].fix(0.81 * SCALE)
    opf.solve(solver=SOLVER_NAME, **solve_options)
    return opf, unit, steps


@needs_ipopt
def test_the_model_energy_matches_the_hand_calculation_and_validates(feeder):
    opf, unit, steps = _solved_with_battery(feeder)
    model = opf.model
    capacity_mwh = pyo.value(model.BAT_Cap[unit]) * BASE_MVA
    energies = [
        pyo.value(model.BAT_SOC_init[unit]) * capacity_mwh,
        pyo.value(model.BAT_SOC[unit, steps[0]]) * capacity_mwh,
        pyo.value(model.BAT_SOC[unit, steps[1]]) * capacity_mwh,
    ]
    assert energies == pytest.approx(
        [1.0 * SCALE, 1.225 * SCALE, 1.0 * SCALE], abs=1e-7
    )
    report = opf.validate_solution(level="physical")
    assert report.status == "PASS", report.summary()
    families = {check.name: check for check in report.checks}
    assert families["device_battery_energy"].checked_count == (
        len(list(model.BAT)) * len(steps)
    )
    assert families["device_battery_end_condition"].status == "PASS"
    assert "Physik 2/2" in str(report.coverage)


@needs_ipopt
def test_a_wrong_last_energy_is_found_with_battery_and_step(feeder):
    opf, unit, steps = _solved_with_battery(feeder)
    opf.model.BAT_SOC[unit, steps[-1]].set_value(0.9)
    report = opf.validate_solution(level="physical")
    assert report.status != "PASS"
    found = [
        issue
        for issue in report.issues
        if issue.code == "BATTERY_ENERGY_BALANCE"
    ]
    assert len(found) == 1
    assert found[0].element_id == int(unit)
    assert found[0].time_step == steps[-1]
    assert found[0].unit == "MWh"


@needs_ipopt
def test_a_horizon_that_starts_later_keeps_the_original_time_labels(feeder):
    opf, unit, steps = _solved_with_battery(feeder, to_step=6, from_step=4)
    assert steps == [4, 5]
    report = opf.validate_solution(level="physical")
    assert report.status == "PASS", report.summary()
    assert report.coverage.horizon_steps == [4, 5]
    opf.map_to_net(4)
    opf.net.res_line.loc[0, "p_from_mw"] += 0.001
    broken = opf.validate_solution(level="physical")
    mismatch = [i for i in broken.issues if i.code == "EXPORT_MISMATCH"]
    assert [issue.time_step for issue in mismatch] == [4]
    assert broken.coverage.export_time_step == 4


@needs_ipopt
def test_mapping_steps_in_another_order_checks_the_last_mapped_step(feeder):
    opf, _, _ = _solved_with_battery(feeder, to_step=6, from_step=4)
    opf.map_to_net(4)
    opf.map_to_net(5)
    opf.map_to_net(4)
    report = opf.validate_solution(level="physical")
    assert report.status == "PASS"
    assert report.coverage.export_time_step == 4


@needs_ipopt
def test_reference_steps_select_labels_and_errors_outside_still_fail(feeder):
    opf, _, steps = _solved_with_battery(feeder, to_step=6, from_step=4)
    for bad in ([], [4, 4], [True], [0], ["4"], [4.0], 4):
        with pytest.raises((ValueError, TypeError)):
            opf.validate_solution(level="reference", reference_steps=bad)
    with pytest.raises(ValueError):
        opf.validate_solution(level="physical", reference_steps=[4])
    # a fault in step 5 is outside the sample [4] but inside the physics
    first_line = next(iter(opf.model.L))
    opf.model.pLfrom[first_line, 5].set_value(
        opf.model.pLfrom[first_line, 5].value + 0.001
    )
    report = opf.validate_solution(level="reference", reference_steps=[4])
    assert report.status == "FAIL"
    assert report.coverage.reference_steps_checked == [4]
    assert "Physik 2/2" in str(report.coverage)
    assert "Referenz 1/2" in str(report.coverage)
    codes = {issue.code for issue in report.issues}
    assert "LINE_FLOW_MISMATCH" in codes
    errors = [issue for issue in report.issues if issue.severity == "error"]
    assert {issue.time_step for issue in errors} == {5}


@needs_ipopt
def test_reference_runs_one_power_flow_per_requested_step(feeder, monkeypatch):
    opf, _, _ = _solved_with_battery(feeder, to_step=6, from_step=4)
    calls = []
    original = pp.runpp

    def counting_runpp(*arguments, **keywords):
        calls.append(1)
        return original(*arguments, **keywords)

    monkeypatch.setattr(pp, "runpp", counting_runpp)
    opf.validate_solution(level="physical")
    assert calls == []
    report = opf.validate_solution(level="reference", reference_steps=[5])
    assert len(calls) == 1
    assert report.coverage.reference_steps_checked == [5]
    opf.validate_solution(level="reference")
    assert len(calls) == 3


@needs_ipopt
def test_validation_leaves_a_multi_period_model_untouched(feeder):
    opf, _, _ = _solved_with_battery(feeder)
    before = {
        variable.name: variable.value
        for variable in opf.model.component_data_objects(pyo.Var)
    }
    fixed_before = {
        variable.name: variable.fixed
        for variable in opf.model.component_data_objects(pyo.Var)
    }
    net_before = {
        name: opf.net[name].copy() for name in ("res_bus", "res_line", "load")
    }
    for level in ("model", "physical", "reference"):
        opf.validate_solution(level=level, **_selection(level))
    after = {
        variable.name: variable.value
        for variable in opf.model.component_data_objects(pyo.Var)
    }
    fixed_after = {
        variable.name: variable.fixed
        for variable in opf.model.component_data_objects(pyo.Var)
    }
    assert after == before
    assert fixed_after == fixed_before
    for name, table in net_before.items():
        assert opf.net[name].equals(table), name


def _selection(level):
    if level == "reference":
        return {"reference_steps": [0]}
    return {}


@needs_ipopt
@pytest.mark.parametrize("to_net", [False, 0, 1])
def test_the_export_check_follows_to_net_false_zero_and_one(feeder, to_net):
    opf, _, steps = _solved_with_battery(feeder, to_net=to_net)
    report = opf.validate_solution(level="physical")
    assert report.status == "PASS", report.summary()
    export = {check.name: check for check in report.checks}["export_values"]
    if to_net is False:
        assert export.status == "N/A"
        assert report.coverage.export_time_step is None
        return
    assert report.coverage.export_time_step == to_net
    assert export.status == "PASS"
    opf.net.res_line.loc[0, "p_from_mw"] += 0.001
    broken = opf.validate_solution(level="physical")
    mismatch = [i for i in broken.issues if i.code == "EXPORT_MISMATCH"]
    assert [issue.time_step for issue in mismatch] == [to_net]
