# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""The power of a battery's first step must change its state of charge.

`BAT_SOC[b, t]` is the state of charge at the end of step `t`, and
`BAT_SOC_init[b]` is the state before the first step. Every step, the first
included, therefore moves energy in or out of the store, and a cyclic terminal
condition (`SOC[last] == SOC_init`) closes the books over the whole horizon.

Before this was fixed, `BAT_SOC[b, t0]` was pinned to `BAT_SOC_init[b]` and the
energy balance started at the second step. A battery could then discharge at
full power in step one without its state of charge dropping, and create or
destroy up to `power * step_duration` of energy per horizon. The heat pump has
always counted its first step: its temperature at step one is the initial
temperature plus that step's heat.
"""

import copy

import pyomo.environ as pyo
import pytest
import simbench as sb

from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period
from potpourri.models_multi_period.DCOPF_multi_period import DCOPF_multi_period
from potpourri.technologies.battery import Battery_multi_period

NUMBER_OF_STEPS = 8
CHARGE_POWER_AT_FIRST_STEP_PU = 0.005
SOLVER_NAME = "ipopt"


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


def _build_model_with_battery(feeder, model_class):
    opf = model_class(copy.deepcopy(feeder), toT=NUMBER_OF_STEPS, fromT=0)
    battery = Battery_multi_period(
        opf.net,
        T=NUMBER_OF_STEPS,
        penetration=30.0,
        power_pu=0.012,
        capacity_pu_h=0.030,
        efficiency=0.9,
        initial_soc_fraction=0.5,
    )
    battery.get_all(opf.model)
    opf.add_OPF()
    return opf


def _solve_with_forced_first_step_charge(feeder):
    """Solve an AC model in which battery 0 charges at the first step."""
    opf = _build_model_with_battery(feeder, ACOPF_multi_period)
    model = opf.model
    first_step = model.T.first()
    first_battery = list(model.BAT)[0]
    model.BAT_Pchg[first_battery, first_step].fix(
        CHARGE_POWER_AT_FIRST_STEP_PU
    )
    model.BAT_Pdis[first_battery, first_step].fix(0.0)
    opf.add_voltage_deviation_objective()
    solver = pyo.SolverFactory(SOLVER_NAME)
    if not solver.available(exception_flag=False):
        pytest.skip(f"{SOLVER_NAME} is not installed")
    results = solver.solve(model)
    assert pyo.check_optimal_termination(results)
    return opf, first_battery, first_step


def test_first_step_charge_raises_the_state_of_charge(feeder):
    opf, first_battery, first_step = _solve_with_forced_first_step_charge(
        feeder
    )
    model = opf.model
    step_duration_h = pyo.value(model.deltaT)
    efficiency = pyo.value(model.BAT_Eff[first_battery])
    capacity_pu_h = pyo.value(model.BAT_Cap[first_battery])
    initial_soc_fraction = pyo.value(model.BAT_SOC_init[first_battery])

    stored_fraction = (
        step_duration_h
        * efficiency
        * CHARGE_POWER_AT_FIRST_STEP_PU
        / capacity_pu_h
    )
    expected_soc_fraction = initial_soc_fraction + stored_fraction

    actual_soc_fraction = pyo.value(model.BAT_SOC[first_battery, first_step])
    assert actual_soc_fraction == pytest.approx(
        expected_soc_fraction, abs=1e-6
    )


def test_cyclic_schedule_returns_every_unit_of_energy_it_stored(feeder):
    """Over all steps, energy into the store equals the change in its SOC.

    The battery is cyclic by default, so the change is zero. Summing the
    energy balance over every step, including the first, must give zero.
    """
    opf, _, _ = _solve_with_forced_first_step_charge(feeder)
    model = opf.model
    step_duration_h = pyo.value(model.deltaT)

    for battery in model.BAT:
        efficiency = pyo.value(model.BAT_Eff[battery])
        capacity_pu_h = pyo.value(model.BAT_Cap[battery])
        stored_fraction_over_horizon = 0.0
        for step in model.T:
            charge_pu = pyo.value(model.BAT_Pchg[battery, step])
            discharge_pu = pyo.value(model.BAT_Pdis[battery, step])
            stored_fraction_over_horizon += (
                step_duration_h
                * (efficiency * charge_pu - discharge_pu / efficiency)
                / capacity_pu_h
            )
        soc_change_fraction = pyo.value(
            model.BAT_SOC[battery, model.T.last()]
        ) - pyo.value(model.BAT_SOC_init[battery])
        assert stored_fraction_over_horizon == pytest.approx(
            soc_change_fraction, abs=1e-6
        )


@pytest.mark.parametrize(
    "model_class",
    [ACOPF_multi_period, DCOPF_multi_period],
)
def test_first_step_has_an_energy_balance_in_every_formulation(
    feeder, model_class
):
    """Structural check, no solve: the update constraint covers step one.

    The device is shared by both formulations, so the gap is the same in
    each of them. The state of charge at the first step must be a result of the
    energy balance, not an equality with the initial value.
    """
    opf = _build_model_with_battery(feeder, model_class)
    model = opf.model
    first_step = model.T.first()
    for battery in model.BAT:
        assert (battery, first_step) in model.bat_soc_update_con
        assert not model.bat_soc_con[battery, first_step].equality
