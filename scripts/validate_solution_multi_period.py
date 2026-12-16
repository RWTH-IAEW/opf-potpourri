# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Validate a multi-period OPF with a battery, on a sample of time steps.

Network: SimBench `1-LV-rural1--0-sw` with one battery group, 8 steps of
15 minutes. The physics, the limits, the battery energy trajectory and the
objective are checked for **all** steps; the numerical reference (a
`pandapower.runpp` per step) only for the selected ones, and the report says
so ("Physik 8/8, Referenz 3/8").

The script then falsifies one cell of the exported step (`solve` writes the
last step to `net.res_*`) and shows that the report names the time step.

Edit the constants below to change the case; there is no command line.
"""

import copy
import warnings

import simbench as sb

from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period
from potpourri.technologies.battery import Battery_multi_period

warnings.filterwarnings("ignore")

# ── Configuration ─────────────────────────────────────────────────────────────
SOLVER = "ipopt"
NET_NAME = "1-LV-rural1--0-sw"
NUMBER_OF_STEPS = 8
BATTERY_POWER_PU = 0.012
BATTERY_CAPACITY_PU_H = 0.030
BATTERY_EFFICIENCY = 0.9
FALSIFICATION_MW = 0.001
# ──────────────────────────────────────────────────────────────────────────────


def build_feeder():
    """Return SimBench LV-rural1 with the limits a multi-period OPF needs."""
    net = sb.get_simbench_net(NET_NAME)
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


def run_example(solver=SOLVER, number_of_steps=NUMBER_OF_STEPS):
    """Solve, validate a sample of steps, falsify the export, validate again.

    Args:
        solver: Name of the Pyomo solver.
        number_of_steps: Horizon length (15-minute steps).

    Returns:
        `(report_sample, report_falsified)`, both `ValidationReport`.
    """
    mpopf = ACOPF_multi_period(
        copy.deepcopy(build_feeder()), toT=number_of_steps
    )
    battery = Battery_multi_period(
        mpopf.net,
        T=number_of_steps,
        penetration=30.0,
        power_pu=BATTERY_POWER_PU,
        capacity_pu_h=BATTERY_CAPACITY_PU_H,
        efficiency=BATTERY_EFFICIENCY,
        initial_soc_fraction=0.5,
    )
    battery.get_all(mpopf.model)
    mpopf.add_OPF()
    mpopf.add_voltage_deviation_objective()
    mpopf.solve(solver=solver, print_solver_output=False)

    steps = list(mpopf.model.T)
    selected = list(
        dict.fromkeys([steps[0], steps[len(steps) // 2], steps[-1]])
    )
    report_sample = mpopf.validate_solution(
        level="reference", reference_steps=selected
    )
    print("--- sample of steps for the reference ---")
    print(report_sample.summary())
    print(report_sample.coverage)

    mpopf.net.res_line.loc[0, "p_from_mw"] += FALSIFICATION_MW
    report_falsified = mpopf.validate_solution(level="physical")
    print("--- one res_line cell of the exported step changed by hand ---")
    print(report_falsified.summary())
    columns = [
        "code",
        "element_type",
        "element_id",
        "time_step",
        "component",
        "violation",
        "tolerance",
        "unit",
    ]
    errors = report_falsified.to_dataframe()
    errors = (
        errors[errors["severity"] == "error"]
        if "severity" in errors
        else errors
    )
    print(errors[columns].to_string())
    return report_sample, report_falsified


if __name__ == "__main__":
    run_example()
