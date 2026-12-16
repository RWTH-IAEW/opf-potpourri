# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Validate one solved single-period OPF, then falsify its output.

Network: two buses at 20 kV, 10 MVA base, series impedance 0.02 + j0.04 p.u.,
fixed slack voltage 1 p.u., load 5.92 MW and 1.84 MVAr. By hand: the load
bus sits at V1 = 0.98 - j0.02 p.u., the slack feeds 6 MW and 2 MVAr and the
line loses 0.08 MW and 0.16 MVAr.

What the script shows
---------------------
1. `validate_solution(level="reference")` after a solve: model, independent
   physics, limits, objective, export and a `pandapower.runpp` of the
   optimised point all agree.
2. One cell of `net.res_line` is changed by hand. The model check stays
   green, the physical level names the element, column and size.
3. The same call again: the falsified cell is still there (the check never
   repairs a table).

Edit the constants below to change the case; there is no command line.
"""

import warnings

import pandapower as pp

from potpourri.models.ACOPF_base import ACOPF

warnings.filterwarnings("ignore")

# ── Configuration ─────────────────────────────────────────────────────────────
SOLVER = "ipopt"
BASE_MVA = 10.0
NOMINAL_KV = 20.0
LOAD_MW = 5.92
LOAD_MVAR = 1.84
LINE_MAX_I_KA = 1.0
FALSIFIED_COLUMN = "p_from_mw"
FALSIFICATION_MW = 0.001
# ──────────────────────────────────────────────────────────────────────────────


def build_two_bus_network():
    """Return the two-bus network described in the module docstring."""
    net = pp.create_empty_network(sn_mva=BASE_MVA)
    base_ohm = NOMINAL_KV**2 / BASE_MVA
    first = pp.create_bus(net, NOMINAL_KV, min_vm_pu=0.9, max_vm_pu=1.1)
    second = pp.create_bus(net, NOMINAL_KV, min_vm_pu=0.9, max_vm_pu=1.1)
    pp.create_ext_grid(
        net,
        first,
        vm_pu=1.0,
        va_degree=0.0,
        max_p_mw=100.0,
        min_p_mw=-100.0,
        max_q_mvar=100.0,
        min_q_mvar=-100.0,
    )
    pp.create_line_from_parameters(
        net,
        first,
        second,
        length_km=1.0,
        r_ohm_per_km=0.02 * base_ohm,
        x_ohm_per_km=0.04 * base_ohm,
        c_nf_per_km=0.0,
        max_i_ka=LINE_MAX_I_KA,
        max_loading_percent=100.0,
    )
    pp.create_load(net, second, p_mw=LOAD_MW, q_mvar=LOAD_MVAR)
    return net


def run_example(solver=SOLVER):
    """Solve, validate, falsify one export cell, validate again.

    Args:
        solver: Name of the Pyomo solver.

    Returns:
        `(report_clean, report_falsified)`, both `ValidationReport`.
    """
    opf = ACOPF(build_two_bus_network())
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=solver, print_solver_output=False)

    report_clean = opf.validate_solution(level="reference")
    print("--- unchanged result tables ---")
    print(report_clean.summary())
    print(report_clean.coverage)

    opf.net.res_line.loc[0, FALSIFIED_COLUMN] += FALSIFICATION_MW
    shown = float(opf.net.res_line.at[0, FALSIFIED_COLUMN])
    report_falsified = opf.validate_solution(level="physical")
    print("--- one res_line cell changed by hand ---")
    print(report_falsified.summary())
    columns = [
        "code",
        "element_type",
        "element_id",
        "component",
        "actual",
        "expected",
        "violation",
        "tolerance",
        "unit",
    ]
    print(report_falsified.to_dataframe()[columns].to_string())
    still_shown = float(opf.net.res_line.at[0, FALSIFIED_COLUMN])
    print(f"cell after the check: {still_shown} (before: {shown})")
    return report_clean, report_falsified


if __name__ == "__main__":
    run_example()
