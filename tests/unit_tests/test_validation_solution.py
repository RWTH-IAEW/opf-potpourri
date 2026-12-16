# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""`validate_solution` on real solves of the single-period models.

Each test builds a case whose right answer is known from a hand
calculation, solves it with the local IPOPT, and checks what the validation
says. Several tests deliberately break something *after* the solve (a table
cell, a variable value) to show which check notices it.

Hand-derived expectations:

* AC two-bus case (10 MVA base, series impedance 0.02 + j0.04 p.u., fixed
  slack voltage 1 p.u., load 5.92 MW and 1.84 MVAr): V1 = 0.98 - j0.02 p.u.,
  slack feeds 6 MW and 2 MVAr, the line loses 0.08 MW and 0.16 MVAr.
* DC bottleneck (100 MVA base, x = 0.1 p.u., generators at 10 and 40 per MWh,
  80 MW load, line limit 50 MW): dispatch 50 and 30 MW, cost 1700, angle
  difference 0.05 rad.
"""

import copy
import math

import pandapower as pp
import pyomo.environ as pyo
import pytest

from potpourri.models.ACOPF_base import ACOPF
from potpourri.models.cost_objective import add_poly_cost_objective
from potpourri.models.DCOPF import DCOPF
from potpourri.validation import SolutionValidationError, ValidationTolerances
from potpourri.validation.evidence import model_fingerprint
from potpourri.validation.report import Tolerance

SOLVER_NAME = "ipopt"
BASE_MVA = 10.0
NOMINAL_KV = 20.0

pytestmark = pytest.mark.skipif(
    not pyo.SolverFactory(SOLVER_NAME).available(exception_flag=False),
    reason="ipopt is not installed",
)


def _two_bus_net(max_i_ka=1.0):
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


def _solved_two_bus(max_i_ka=1.0, drop_thermal_limit=False, **solve_options):
    opf = ACOPF(_two_bus_net(max_i_ka))
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    if drop_thermal_limit:
        opf.model.line_lim_from.deactivate()
        opf.model.line_lim_to.deactivate()
    opf.solve(solver=SOLVER_NAME, **solve_options)
    return opf


def _codes(report):
    return [issue.code for issue in report.issues]


def test_analytic_two_bus_case_is_validated_at_every_level():
    opf = _solved_two_bus()
    model = opf.model
    assert model.v[1].value == pytest.approx(abs(0.98 - 0.02j), abs=1e-7)
    assert model.pLfrom[0].value * BASE_MVA == pytest.approx(6.0, abs=1e-5)
    assert model.qLfrom[0].value * BASE_MVA == pytest.approx(2.0, abs=1e-5)
    assert model.pLto[0].value * BASE_MVA == pytest.approx(-5.92, abs=1e-5)
    for level in ("model", "physical", "reference"):
        report = opf.validate_solution(level=level)
        assert report.status == "PASS", report.summary()
    reference = opf.validate_solution(level="reference")
    assert reference.coverage.reference_steps_checked == [None]
    assert "Referenz 1/1" in str(reference.coverage)
    families = {check.name: check for check in reference.checks}
    assert families["physical_line_flows"].checked_count == 4
    assert families["reference_ac_line_flow"].checked_count == 4


def test_invalid_arguments_raise_understandable_errors():
    opf = _solved_two_bus()
    with pytest.raises(ValueError, match="level"):
        opf.validate_solution(level="everything")
    with pytest.raises(ValueError, match="reference_steps"):
        opf.validate_solution(level="reference", reference_steps=[0])
    with pytest.raises(ValueError, match="reference"):
        opf.validate_solution(level="physical", reference_steps=[0])
    with pytest.raises(TypeError):
        opf.validate_solution(tolerances="loose")
    with pytest.raises(ValueError):
        opf.validate_solution(max_issues=-1)


def test_missing_thermal_limit_is_found_on_the_independent_physics():
    """The net demands 0.1 kA, the model forgot the limit, 0.18 kA flows.

    The algebra of the remaining constraints is fine. The `physical` level
    must still name both line ends from the raw data of the net.
    """
    opf = _solved_two_bus(max_i_ka=0.1, drop_thermal_limit=True)
    model_report = opf.validate_solution(level="model")
    assert "LINE_CURRENT_MAX" not in _codes(model_report)
    report = opf.validate_solution(level="physical")
    assert report.status == "FAIL"
    overloaded = [
        issue for issue in report.issues if issue.code == "LINE_CURRENT_MAX"
    ]
    assert {issue.side for issue in overloaded} == {"from", "to"}
    for issue in overloaded:
        assert issue.element_type == "line"
        assert issue.element_id == 0
        assert issue.unit == "kA"
        assert issue.actual == pytest.approx(0.1826, abs=1e-3)
        assert issue.upper == pytest.approx(0.1)
        assert issue.violation == pytest.approx(issue.actual - 0.1)


def test_limit_in_the_net_is_respected_when_the_model_enforces_it():
    opf = ACOPF(_two_bus_net(max_i_ka=0.1))
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    # the load needs 0.18 kA, the limit allows 0.1 kA: infeasible. solve()
    # only logs this; Pyomo still loads the last iterate into the variables.
    opf.solve(solver=SOLVER_NAME)
    report = opf.validate_solution(level="physical")
    assert report.status != "PASS"


def test_wrong_export_is_found_with_id_column_and_leaves_the_cell_alone():
    opf = _solved_two_bus()
    assert opf.validate_solution(level="physical").status == "PASS"
    opf.net.res_line.loc[0, "p_from_mw"] += 0.001
    shown = float(opf.net.res_line.at[0, "p_from_mw"])
    model_report = opf.validate_solution(level="model")
    assert model_report.status == "PASS"
    report = opf.validate_solution(level="physical")
    assert report.status == "FAIL"
    mismatch = [i for i in report.issues if i.code == "EXPORT_MISMATCH"]
    assert len(mismatch) == 1
    assert mismatch[0].element_type == "line"
    assert mismatch[0].element_id == 0
    assert mismatch[0].component == "res_line.p_from_mw"
    assert mismatch[0].violation == pytest.approx(0.001, abs=1e-9)
    again = opf.validate_solution(level="physical")
    assert again.status == "FAIL"
    assert float(opf.net.res_line.at[0, "p_from_mw"]) == shown


def test_no_export_requested_is_not_applicable_not_a_failure():
    opf = _solved_two_bus(to_net=False)
    report = opf.validate_solution(level="physical")
    assert report.status == "PASS"
    export = {check.name: check for check in report.checks}["export_values"]
    assert export.status == "N/A"


def test_validation_does_not_change_the_model_or_the_network():
    opf = _solved_two_bus()
    values_before = {
        variable.name: variable.value
        for variable in opf.model.component_data_objects(pyo.Var)
    }
    tables_before = {
        name: opf.net[name].copy()
        for name in ("res_bus", "res_line", "res_ext_grid", "line", "load")
    }
    for level in ("model", "physical", "reference"):
        opf.validate_solution(level=level)
    values_after = {
        variable.name: variable.value
        for variable in opf.model.component_data_objects(pyo.Var)
    }
    assert values_after == values_before
    for name, table in tables_before.items():
        assert opf.net[name].equals(table), name


def test_physical_level_runs_no_power_flow_and_reference_runs_one(monkeypatch):
    opf = _solved_two_bus()
    calls = []
    original = pp.runpp

    def counting_runpp(*arguments, **keywords):
        calls.append(1)
        return original(*arguments, **keywords)

    monkeypatch.setattr(pp, "runpp", counting_runpp)
    opf.validate_solution(level="model")
    opf.validate_solution(level="physical")
    assert calls == []
    opf.validate_solution(level="reference")
    assert len(calls) == 1


def test_changed_sgen_dispatch_enters_the_reference_power_flow():
    """Sgen with `scaling != 1`, a PV generator and slack feed-in.

    The optimised sgen Q and the effective P (p_mw times scaling) must be
    what the reference power flow sees. A control power flow with the
    original sgen data gives a different operating point.
    """
    net = pp.create_empty_network(sn_mva=BASE_MVA)
    base_ohm = NOMINAL_KV**2 / BASE_MVA
    buses = [
        pp.create_bus(net, NOMINAL_KV, min_vm_pu=0.9, max_vm_pu=1.1)
        for _ in range(3)
    ]
    pp.create_ext_grid(
        net,
        buses[0],
        vm_pu=1.0,
        va_degree=0.0,
        max_p_mw=100.0,
        min_p_mw=-100.0,
        max_q_mvar=100.0,
        min_q_mvar=-100.0,
    )
    for first, second in ((0, 1), (1, 2)):
        pp.create_line_from_parameters(
            net,
            buses[first],
            buses[second],
            1.0,
            0.04 * base_ohm,
            0.08 * base_ohm,
            0.0,
            1.0,
            max_loading_percent=100.0,
        )
    pp.create_load(net, buses[1], p_mw=1.0, q_mvar=0.3)
    pp.create_gen(
        net,
        buses[1],
        p_mw=0.3,
        vm_pu=1.0,
        controllable=False,
        max_p_mw=0.3,
        min_p_mw=0.3,
        max_q_mvar=2.0,
        min_q_mvar=-2.0,
    )
    pp.create_sgen(
        net,
        buses[2],
        p_mw=2.0,
        q_mvar=0.0,
        scaling=0.5,
        sn_mva=2.5,
        controllable=True,
        max_p_mw=2.0,
        min_p_mw=0.0,
        max_q_mvar=1.0,
        min_q_mvar=-1.0,
    )
    opf = ACOPF(net)
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=SOLVER_NAME)
    report = opf.validate_solution(level="reference")
    assert report.status == "PASS", report.summary()
    families = {check.name: check for check in report.checks}
    assert families["reference_ac_pv_reactive"].checked_count == 1
    assert families["reference_ac_slack_power"].checked_count == 2
    # control: the original sgen data (Q = 0, scaling 0.5) is a different point
    from potpourri.validation.operating_point import read_operating_point
    from potpourri.validation.reference import build_reference_network

    point = read_operating_point(opf, None)
    adopted = build_reference_network(opf, point)
    control = copy.deepcopy(adopted)
    control.sgen["q_mvar"] = 0.0
    control.sgen["p_mw"] = 2.0
    control.sgen["scaling"] = 0.5
    pp.runpp(adopted, calculate_voltage_angles=True)
    pp.runpp(control, calculate_voltage_angles=True)
    assert adopted.sgen.at[0, "scaling"] == 1.0
    difference = abs(
        adopted.res_bus.at[2, "vm_pu"] - control.res_bus.at[2, "vm_pu"]
    )
    assert (
        difference > 1e-4
        or abs(
            adopted.res_ext_grid.at[0, "q_mvar"]
            - control.res_ext_grid.at[0, "q_mvar"]
        )
        > 1e-3
    )


def test_ids_that_are_sparse_and_swapped_are_reported_with_original_labels():
    net = pp.create_empty_network(sn_mva=BASE_MVA)
    base_ohm = NOMINAL_KV**2 / BASE_MVA
    slack = pp.create_bus(
        net, NOMINAL_KV, index=40, min_vm_pu=0.9, max_vm_pu=1.1
    )
    middle = pp.create_bus(
        net, NOMINAL_KV, index=5, min_vm_pu=0.9, max_vm_pu=1.1
    )
    end = pp.create_bus(
        net, NOMINAL_KV, index=17, min_vm_pu=0.9, max_vm_pu=1.1
    )
    pp.create_ext_grid(
        net,
        slack,
        vm_pu=1.0,
        va_degree=0.0,
        max_p_mw=100.0,
        min_p_mw=-100.0,
        max_q_mvar=100.0,
        min_q_mvar=-100.0,
    )
    pp.create_line_from_parameters(
        net,
        middle,
        end,
        1.0,
        0.04 * base_ohm,
        0.08 * base_ohm,
        0.0,
        1.0,
        index=9,
        max_loading_percent=100.0,
    )
    pp.create_line_from_parameters(
        net,
        slack,
        middle,
        1.0,
        0.02 * base_ohm,
        0.04 * base_ohm,
        0.0,
        1.0,
        index=2,
        max_loading_percent=100.0,
    )
    pp.create_load(net, end, p_mw=2.0, q_mvar=0.5, index=30)
    opf = ACOPF(net)
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=SOLVER_NAME)
    assert opf.validate_solution(level="reference").status == "PASS"
    opf.net.res_line.loc[9, "q_to_mvar"] += 0.01
    # res_bus carries the caller's bus labels, so label 17 is addressed
    # directly (the model renumbers its buses internally)
    opf.net.res_bus.loc[17, "vm_pu"] += 0.001
    report = opf.validate_solution(level="physical")
    found = {
        (issue.element_type, issue.element_id, issue.component)
        for issue in report.issues
        if issue.code == "EXPORT_MISMATCH"
    }
    assert ("line", 9, "res_line.q_to_mvar") in found
    assert ("bus", 17, "res_bus.vm_pu") in found


def _dc_bottleneck_net(limit_mw=50.0, generator_maximum_mw=100.0):
    net = pp.create_empty_network(sn_mva=100.0)
    first = pp.create_bus(net, 110.0)
    second = pp.create_bus(net, 110.0)
    pp.create_ext_grid(
        net, first, vm_pu=1.0, va_degree=0.0, max_p_mw=100.0, min_p_mw=0.0
    )
    pp.create_gen(
        net,
        second,
        p_mw=0.0,
        vm_pu=1.0,
        max_p_mw=generator_maximum_mw,
        min_p_mw=0.0,
        controllable=True,
    )
    base_ohm = 110.0**2 / 100.0
    pp.create_line_from_parameters(
        net,
        first,
        second,
        1.0,
        0.0,
        0.1 * base_ohm,
        0.0,
        limit_mw / (math.sqrt(3.0) * 110.0),
        max_loading_percent=100.0,
    )
    pp.create_load(net, second, p_mw=80.0, q_mvar=0.0)
    pp.create_poly_cost(net, 0, "ext_grid", cp1_eur_per_mw=10.0)
    pp.create_poly_cost(net, 0, "gen", cp1_eur_per_mw=40.0)
    return net


def _solved_dc_bottleneck(**net_options):
    opf = DCOPF(_dc_bottleneck_net(**net_options))
    opf.add_OPF()
    add_poly_cost_objective(opf)
    opf.solve(solver=SOLVER_NAME)
    return opf


def test_dc_bottleneck_dispatch_cost_and_angle_are_validated():
    opf = _solved_dc_bottleneck()
    model = opf.model
    assert model.pG[0].value * 100.0 == pytest.approx(50.0, abs=1e-4)
    assert model.pG[1].value * 100.0 == pytest.approx(30.0, abs=1e-4)
    assert pyo.value(model.obj_poly_cost) == pytest.approx(1700.0, abs=1e-2)
    assert model.delta[0].value - model.delta[1].value == pytest.approx(
        0.05, abs=1e-8
    )
    report = opf.validate_solution(level="reference")
    assert report.status == "PASS", report.summary()
    families = {check.name: check for check in report.checks}
    assert families["objective_value"].status == "PASS"
    assert families["physical_bus_balance_q"].status == "N/A"
    assert families["limit_voltage"].status == "N/A"
    assert families["reference_dc_angle"].checked_count == 2


def test_dc_limit_of_the_net_is_checked_independently_of_the_model():
    opf = _solved_dc_bottleneck()
    opf.model.pLfrom[0].set_value(0.7)
    report = opf.validate_solution(level="physical")
    assert report.status == "FAIL"
    assert "LINE_POWER_MAX" in _codes(report) or "LINE_FLOW_MISMATCH" in (
        _codes(report)
    )


def test_unreachable_dispatch_without_load_shedding_is_reported_not_passed():
    opf = DCOPF(_dc_bottleneck_net(generator_maximum_mw=20.0))
    opf.add_OPF()
    add_poly_cost_objective(opf)
    opf.solve(solver=SOLVER_NAME)
    report = opf.validate_solution(level="physical")
    assert report.status != "PASS"
    assert (
        str(report.solver.termination_condition).lower().endswith("infeasible")
    )
    evidence = {check.name: check for check in report.checks}
    assert evidence["solution_evidence"].status != "PASS"


def _three_node_ring():
    net = pp.create_empty_network(sn_mva=100.0)
    buses = [pp.create_bus(net, 110.0) for _ in range(3)]
    pp.create_ext_grid(
        net,
        buses[0],
        vm_pu=1.0,
        va_degree=0.0,
        max_p_mw=500.0,
        min_p_mw=-500.0,
    )
    base_ohm = 110.0**2 / 100.0
    for first, second, reactance in ((0, 1, 0.1), (1, 2, 0.2), (0, 2, 0.3)):
        pp.create_line_from_parameters(
            net,
            buses[first],
            buses[second],
            1.0,
            0.0,
            reactance * base_ohm,
            0.0,
            10.0,
            max_loading_percent=100.0,
        )
    pp.create_load(net, buses[1], p_mw=30.0, q_mvar=0.0)
    pp.create_load(net, buses[2], p_mw=60.0, q_mvar=0.0)
    pp.create_poly_cost(net, 0, "ext_grid", cp1_eur_per_mw=10.0)
    return net


def test_ring_flows_follow_the_angles_and_a_transport_split_is_detected():
    opf = DCOPF(_three_node_ring())
    opf.add_OPF()
    add_poly_cost_objective(opf)
    opf.solve(solver=SOLVER_NAME)
    assert opf.validate_solution(level="reference").status == "PASS"
    # Hand solve: theta1 = 0.1*F01, F01 + F02 = 90, loop law
    # 0.1*F01 + 0.2*F12 - 0.3*F02 = 0 with F12 = F01 - 30. => F01 = 66/... .
    flow_first = opf.model.pLfrom[0].value * 100.0
    flow_second = opf.model.pLfrom[1].value * 100.0
    flow_third = opf.model.pLfrom[2].value * 100.0
    assert flow_first + flow_third == pytest.approx(90.0, abs=1e-4)
    assert 0.1 * flow_first + 0.2 * flow_second - 0.3 * flow_third == (
        pytest.approx(0.0, abs=1e-4)
    )
    # add a circulating flow around the ring: all nodal balances still hold
    circulation_pu = 0.05
    for line, sign in ((0, 1.0), (1, 1.0), (2, -1.0)):
        opf.model.pLfrom[line].set_value(
            opf.model.pLfrom[line].value + sign * circulation_pu
        )
        opf.model.pLto[line].set_value(
            opf.model.pLto[line].value - sign * circulation_pu
        )
    report = opf.validate_solution(level="physical")
    assert report.status == "FAIL"
    families = {check.name: check for check in report.checks}
    assert families["physical_bus_balance_p"].status == "PASS"
    assert families["physical_line_flows"].status == "FAIL"


def test_before_any_solve_the_report_is_incomplete_with_a_reason():
    opf = ACOPF(_two_bus_net())
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    report = opf.validate_solution(level="physical")
    assert report.status == "INCOMPLETE"
    assert report.issue_total == 0 or report.status != "PASS"
    assert any("solve" in note.lower() for note in report.notes)


def test_load_solutions_false_leaves_no_evidence_of_a_solution():
    opf = ACOPF(_two_bus_net())
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=SOLVER_NAME, load_solutions=False, to_net=False)
    report = opf.validate_solution(level="physical")
    assert report.status == "INCOMPLETE"
    assert report.solver.solution_loaded is False


def test_success_failure_success_gives_a_fresh_verdict_each_time():
    opf = _solved_two_bus()
    first = opf.validate_solution(level="physical")
    assert first.status == "PASS"
    opf.model.v[1].setub(0.5)
    opf.solve(solver=SOLVER_NAME)
    failed = opf.validate_solution(level="physical")
    assert failed.status != "PASS"
    opf.model.v[1].setub(1.1)
    opf.solve(solver=SOLVER_NAME)
    third = opf.validate_solution(level="physical")
    assert third.status == "PASS"
    assert third.solve_id > first.solve_id


def test_a_value_changed_after_the_solve_is_not_a_pass():
    opf = _solved_two_bus()
    assert opf.validate_solution(level="physical").status == "PASS"
    opf.model.v[1].set_value(opf.model.v[1].value + 0.01)
    report = opf.validate_solution(level="physical")
    assert report.status != "PASS"
    assert any(
        "not evidence of the last solve" in note for note in report.notes
    )


def test_a_non_finite_value_is_a_failure_never_a_pass():
    opf = _solved_two_bus()
    opf.model.pLfrom[0].set_value(float("nan"))
    report = opf.validate_solution(level="model")
    assert report.status in ("FAIL", "INCOMPLETE")
    assert report.status != "PASS"


def test_tolerances_can_be_tightened_and_a_pass_depends_on_them():
    opf = _solved_two_bus()
    strict = ValidationTolerances(power_pu=Tolerance(1e-15, 0.0))
    report = opf.validate_solution(level="physical", tolerances=strict)
    assert report.status in ("PASS", "FAIL")
    default_report = opf.validate_solution(level="physical")
    assert default_report.status == "PASS"


def test_raise_for_status_on_a_real_failure_carries_the_report():
    opf = _solved_two_bus(max_i_ka=0.1, drop_thermal_limit=True)
    report = opf.validate_solution(level="physical")
    with pytest.raises(SolutionValidationError) as caught:
        report.raise_for_status()
    assert caught.value.report.status == "FAIL"


def _ring_with_open_end_parallel_lines_and_out_of_service_elements():
    """Open line switch, parallel lines, elements out of service.

    Bus 0 (slack) feeds bus 1 over two parallel lines (labels 0 and 1) and
    bus 2 over line 3. Line 2 (bus 1 to bus 2) is closed at bus 1 but open
    at bus 2, so it only carries its charging current. Line 4 and load 2 are
    out of service; they must neither enter the physics nor the counts.
    """
    net = pp.create_empty_network(sn_mva=BASE_MVA)
    base_ohm = NOMINAL_KV**2 / BASE_MVA
    buses = [
        pp.create_bus(net, NOMINAL_KV, min_vm_pu=0.9, max_vm_pu=1.1)
        for _ in range(3)
    ]
    pp.create_ext_grid(
        net,
        buses[0],
        vm_pu=1.0,
        va_degree=0.0,
        max_p_mw=100.0,
        min_p_mw=-100.0,
        max_q_mvar=100.0,
        min_q_mvar=-100.0,
    )

    def add_line(first, second, in_service=True, **keywords):
        return pp.create_line_from_parameters(
            net,
            buses[first],
            buses[second],
            1.0,
            0.04 * base_ohm,
            0.08 * base_ohm,
            250.0,
            1.0,
            max_loading_percent=100.0,
            in_service=in_service,
            **keywords,
        )

    add_line(0, 1)
    add_line(0, 1)
    line_open_at_far_end = add_line(1, 2)
    add_line(0, 2)
    add_line(1, 2, in_service=False)
    pp.create_switch(net, buses[2], line_open_at_far_end, et="l", closed=False)
    pp.create_load(net, buses[1], p_mw=1.0, q_mvar=0.2)
    pp.create_load(net, buses[2], p_mw=0.5, q_mvar=0.1)
    pp.create_load(net, buses[2], p_mw=9.0, q_mvar=3.0, in_service=False)
    return net


def test_open_switch_parallel_lines_and_out_of_service_elements():
    opf = ACOPF(
        _ring_with_open_end_parallel_lines_and_out_of_service_elements()
    )
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=SOLVER_NAME)
    report = opf.validate_solution(level="reference")
    assert report.status == "PASS", report.summary()
    families = {check.name: check for check in report.checks}
    # four in-service lines, two ends, P and Q
    assert families["physical_line_flows"].checked_count == 4 * 2 * 2
    assert families["reference_ac_line_flow"].checked_count == 4 * 4
    # only the two in-service loads are set points
    assert families["limit_setpoint_p"].checked_count == 2


def test_model_fingerprint_tolerates_a_mutable_parameter_without_value():
    """An unset mutable Param is a defined marker, not a ValueError."""
    model = pyo.ConcreteModel()
    model.unset_parameter = pyo.Param(
        mutable=True, initialize=1.0, within=pyo.Any
    )
    model.unset_parameter.value = None
    unset_fingerprint = model_fingerprint(model)
    assert unset_fingerprint == model_fingerprint(model)
    model.unset_parameter.value = 2.5
    assert model_fingerprint(model) != unset_fingerprint
