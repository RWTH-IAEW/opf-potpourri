# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Regression tests for the solver-status audit findings.

* F-STALE-01 / MAP-F10 / MAT-F05: after a non-optimal solve the `net.res_*`
  tables must not show the base-case flow or an earlier dispatch.
* MAP-F06: a single-period network with an energised island without a
  reference bus must not be reported as optimal.
* CTL-F02: round-and-fix with a non-optimal re-solve must warn.
* CTL-F03: a second `add_*_objective` replaces the first one.

Hand-derived expectations (AC two-bus case, 10 MVA base, series impedance
0.02 + j0.04 p.u., slack fixed at 1 p.u.): load 5.92 MW and 1.84 MVAr is
served with 6.0 MW leaving the slack; a line limit of 0.1 kA cannot carry it.
"""

import copy
import warnings

import numpy as np
import pandapower as pp
import pyomo.environ as pyo
import pytest
import simbench as sb

from potpourri.models.ACOPF_base import ACOPF
from potpourri.models.solver_guard import (
    find_energised_islands_without_reference,
)
from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period

SOLVER_NAME = "ipopt"
BASE_MVA = 10.0
NOMINAL_KV = 20.0
HEALTHY_LINE_LIMIT_KA = 1.0
TOO_SMALL_LINE_LIMIT_KA = 0.01

pytestmark = pytest.mark.skipif(
    not pyo.SolverFactory(SOLVER_NAME).available(exception_flag=False),
    reason="ipopt is not installed",
)


def _two_bus_net(max_i_ka):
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
        max_i_ka=max_i_ka,
        max_loading_percent=100.0,
    )
    pp.create_load(net, second, p_mw=5.92, q_mvar=1.84)
    return net


def _two_bus_opf(max_i_ka):
    opf = ACOPF(_two_bus_net(max_i_ka))
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    return opf


def _slack_power_mw(opf):
    return float(opf.net.res_line.at[0, "p_from_mw"])


def test_infeasible_solve_wipes_stale_results_and_warns():
    opf = _two_bus_opf(HEALTHY_LINE_LIMIT_KA)
    first_results = opf.solve(solver=SOLVER_NAME, print_solver_output=False)
    assert pyo.check_optimal_termination(first_results)
    assert _slack_power_mw(opf) == pytest.approx(6.0, abs=1e-3)

    # Same object, limit tightened: the 5.92 MW load cannot be served any more.
    opf.model.line_lim_from.deactivate()
    opf.model.line_lim_to.deactivate()
    opf.model.pD[0].fix(12.0 / BASE_MVA)
    opf.model.qD[0].fix(3.72 / BASE_MVA)
    opf.model.pLfrom[0].setub(0.5 / BASE_MVA)
    opf.model.pLfrom[0].setlb(-0.5 / BASE_MVA)
    with pytest.warns(UserWarning, match="did not reach optimal termination"):
        second_results = opf.solve(
            solver=SOLVER_NAME, print_solver_output=False
        )
    assert not pyo.check_optimal_termination(second_results)
    # The old 6.0 MW must be gone; NaN means "no result".
    assert np.isnan(_slack_power_mw(opf))
    assert opf.net.res_bus.vm_pu.isna().all()
    report = opf.validate_solution()
    assert report.status in ("FAIL", "INCOMPLETE")
    assert report.status != "PASS"


def test_success_failure_success_sequence_recovers_results():
    opf = _two_bus_opf(HEALTHY_LINE_LIMIT_KA)
    opf.solve(solver=SOLVER_NAME, print_solver_output=False)
    opf.model.pLfrom[0].setub(0.5 / BASE_MVA)
    opf.model.pLfrom[0].setlb(-0.5 / BASE_MVA)
    with pytest.warns(UserWarning):
        opf.solve(solver=SOLVER_NAME, print_solver_output=False)
    assert np.isnan(_slack_power_mw(opf))
    opf.model.pLfrom[0].setub(None)
    opf.model.pLfrom[0].setlb(None)
    results = opf.solve(solver=SOLVER_NAME, print_solver_output=False)
    assert pyo.check_optimal_termination(results)
    assert _slack_power_mw(opf) == pytest.approx(6.0, abs=1e-3)


def test_non_optimal_solve_with_to_net_false_leaves_tables_untouched():
    opf = _two_bus_opf(HEALTHY_LINE_LIMIT_KA)
    base_case_power_mw = _slack_power_mw(opf)
    opf.model.pLfrom[0].setub(0.5 / BASE_MVA)
    opf.model.pLfrom[0].setlb(-0.5 / BASE_MVA)
    with pytest.warns(UserWarning):
        opf.solve(solver=SOLVER_NAME, print_solver_output=False, to_net=False)
    assert _slack_power_mw(opf) == pytest.approx(base_case_power_mw)


def _simbench_lv_net(band_low=0.97, band_high=1.03):
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    net.trafo["tap_changer_type"] = "Ratio"
    net.trafo["tap_pos"] = 0.0
    net.bus["min_vm_pu"] = band_low
    net.bus["max_vm_pu"] = band_high
    return net


def test_multi_period_infeasible_solve_does_not_leave_static_base_case():
    net = _simbench_lv_net()
    net.line["max_loading_percent"] = (
        0.0001  # the fixed loads cannot be served
    )
    opf = ACOPF_multi_period(net, toT=2)
    opf.add_OPF()
    opf.add_voltage_deviation_objective()
    with pytest.warns(UserWarning, match="did not reach optimal termination"):
        results = opf.solve(solver=SOLVER_NAME, print_solver_output=False)
    assert not pyo.check_optimal_termination(results)
    assert opf.net.res_load.p_mw.isna().all()
    assert opf.net.res_bus.vm_pu.isna().all()
    assert opf.validate_solution().status != "PASS"


def test_island_without_reference_is_rejected_by_the_single_period_solve():
    net = _two_bus_net(HEALTHY_LINE_LIMIT_KA)
    pp.create_bus(net, NOMINAL_KV, index=60, min_vm_pu=0.95, max_vm_pu=1.07)
    pp.create_bus(net, NOMINAL_KV, index=70, min_vm_pu=0.95, max_vm_pu=1.07)
    pp.create_line(
        net, 60, 70, 1.0, "NAYY 4x150 SE", index=30, max_loading_percent=100.0
    )
    pp.create_load(net, 70, 0.3, 0.05)
    pp.create_sgen(
        net,
        60,
        0.5,
        0.0,
        sn_mva=1.0,
        controllable=True,
        min_p_mw=0.0,
        max_p_mw=0.5,
        min_q_mvar=-0.2,
        max_q_mvar=0.2,
    )
    opf = ACOPF(net)
    opf.add_OPF()
    opf.add_voltage_deviation_objective()
    with pytest.raises(ValueError, match="isolated from every reference"):
        opf.solve(solver=SOLVER_NAME, print_solver_output=False)


def test_island_without_elements_is_not_flagged():
    net = _two_bus_net(HEALTHY_LINE_LIMIT_KA)
    pp.create_bus(net, NOMINAL_KV, index=60, min_vm_pu=0.95, max_vm_pu=1.07)
    pp.create_bus(net, NOMINAL_KV, index=70, min_vm_pu=0.95, max_vm_pu=1.07)
    pp.create_line(
        net, 60, 70, 1.0, "NAYY 4x150 SE", index=30, max_loading_percent=100.0
    )
    opf = ACOPF(net)
    assert find_energised_islands_without_reference(opf) == []


def test_round_and_fix_warns_when_the_rounded_problem_is_infeasible():
    net = _simbench_lv_net(band_low=0.998, band_high=1.002)
    opf = ACOPF_multi_period(copy.deepcopy(net), toT=4)
    opf.add_OPF()
    opf.enable_oltc(mode="discrete")
    opf.add_voltage_deviation_objective()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        results = opf.solve_oltc_round_and_fix(
            solver=SOLVER_NAME, print_solver_output=False
        )
    assert not pyo.check_optimal_termination(results)
    messages = [str(entry.message) for entry in caught]
    assert any("round-and-fix" in message for message in messages), messages
    assert opf.rounding_info["rounded_solve_optimal"] is False


def _toy_net_with_sgen():
    net = _two_bus_net(HEALTHY_LINE_LIMIT_KA)
    pp.create_sgen(
        net,
        1,
        p_mw=1.0,
        q_mvar=0.0,
        controllable=True,
        min_p_mw=0.0,
        max_p_mw=1.0,
        min_q_mvar=-1.0,
        max_q_mvar=1.0,
        sn_mva=2.0,
    )
    return net


def _active_objective_names(model):
    names = []
    for objective in model.component_data_objects(pyo.Objective, active=True):
        names.append(objective.name)
    return names


def test_second_objective_replaces_the_first_single_period():
    opf = ACOPF(_toy_net_with_sgen())
    opf.add_OPF()
    opf.add_voltage_deviation_objective()
    with pytest.warns(UserWarning, match="replaces the earlier objective"):
        opf.add_reactive_power_flow_objective()
    assert _active_objective_names(opf.model) == ["obj_reactive"]
    results = opf.solve(solver=SOLVER_NAME, print_solver_output=False)
    assert pyo.check_optimal_termination(results)
    # Switching back works as well (the component name was free again).
    with pytest.warns(UserWarning, match="obj_reactive"):
        opf.add_voltage_deviation_objective()
    assert _active_objective_names(opf.model) == ["obj_v_deviation"]


def test_the_first_objective_is_added_without_a_warning():
    opf = ACOPF(_toy_net_with_sgen())
    opf.add_OPF()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        opf.add_voltage_deviation_objective()


def test_second_objective_replaces_the_first_multi_period():
    net = _simbench_lv_net()
    opf = ACOPF_multi_period(net, toT=2)
    opf.add_OPF()
    opf.add_voltage_deviation_objective()
    with pytest.warns(UserWarning, match="replaces the earlier objective"):
        opf.add_generation_objective()
    names = _active_objective_names(opf.model)
    assert names == ["obj"]
    results = opf.solve(solver=SOLVER_NAME, print_solver_output=False)
    assert pyo.check_optimal_termination(results)
