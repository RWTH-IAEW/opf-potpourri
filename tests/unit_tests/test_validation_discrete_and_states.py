# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""`validate_solution` with discrete tap positions and solver outcomes.

A heavy load at the end of a 110/20 kV transformer feeder pulls the load bus
below its voltage band; the tap changer is the cure. That gives three kinds
of solution to judge: a relaxation (fractional tap), the rounded and fixed
point of `solve_oltc_round_and_fix`, and a solve that stopped on an iteration
limit.

A relaxed solve is a different formulation. Its PASS can only mean "the
relaxation is satisfied", and the report must say that it is not a physical,
discrete operating point.
"""

import pandapower as pp
import pyomo.environ as pyo
import pytest

from potpourri.models.ACOPF_base import ACOPF

SOLVER_NAME = "ipopt"

pytestmark = pytest.mark.skipif(
    not pyo.SolverFactory(SOLVER_NAME).available(exception_flag=False),
    reason="ipopt is not installed",
)


def _undervoltage_net(tap_side="hv"):
    """40 MVA 110/20 kV unit, 30 MW load, slack at 1 p.u., band 0.98-1.06."""
    net = pp.create_empty_network(sn_mva=100.0)
    high = pp.create_bus(net, 110.0)
    low = pp.create_bus(net, 20.0)
    pp.create_ext_grid(
        net,
        high,
        vm_pu=1.0,
        max_p_mw=1e3,
        min_p_mw=-1e3,
        max_q_mvar=1e3,
        min_q_mvar=-1e3,
    )
    pp.create_transformer_from_parameters(
        net,
        high,
        low,
        sn_mva=40.0,
        vn_hv_kv=110.0,
        vn_lv_kv=20.0,
        vk_percent=12.0,
        vkr_percent=0.5,
        pfe_kw=30.0,
        i0_percent=0.1,
        shift_degree=0.0,
        tap_side=tap_side,
        tap_neutral=0,
        tap_pos=0,
        tap_step_percent=2.0,
        tap_min=-9,
        tap_max=9,
        tap_changer_type="Ratio",
        max_loading_percent=200.0,
    )
    pp.create_load(net, low, 30.0, 5.0)
    net.bus["min_vm_pu"] = 0.98
    net.bus["max_vm_pu"] = 1.06
    return net


def _controlled_model():
    opf = ACOPF(_undervoltage_net())
    opf.add_OPF(free_slack_vm=False)
    opf.enable_oltc(transformers=[0], mode="discrete")
    opf.add_voltage_deviation_objective()
    return opf


def test_round_and_fix_point_is_validated_as_a_discrete_operating_point():
    opf = _controlled_model()
    opf.solve_oltc_round_and_fix(solver=SOLVER_NAME)
    position = pyo.value(opf.model.trafo_tap_position[0])
    assert position == round(position)
    report = opf.validate_solution(level="reference")
    assert report.status == "PASS", report.summary()
    assert report.solver.heuristic == "round_and_fix"
    assert report.solver.relaxation is False
    # the power flow of the reference ran with the optimised tap position
    families = {check.name: check for check in report.checks}
    assert families["reference_ac_voltage"].status == "PASS"
    assert "heuristic" in " ".join(report.notes).lower()


def test_a_fractional_tap_is_never_a_discrete_physical_pass():
    opf = _controlled_model()
    opf.solve(solver=SOLVER_NAME, relax_integrality=True)
    position = pyo.value(opf.model.trafo_tap_position[0])
    assert abs(position - round(position)) > 1e-3
    report = opf.validate_solution(level="physical")
    assert report.solver.relaxation is True
    assert report.status != "PASS"
    assert any("relax" in note.lower() for note in report.notes)


def test_a_tap_moved_off_its_integer_step_after_the_solve_is_found():
    opf = _controlled_model()
    opf.solve_oltc_round_and_fix(solver=SOLVER_NAME)
    assert opf.validate_solution(level="physical").status == "PASS"
    opf.model.trafo_tap_position[0].unfix()
    opf.model.trafo_tap_position[0].set_value(-0.4)
    report = opf.validate_solution(level="physical")
    assert report.status != "PASS"


def test_a_solve_that_stopped_on_the_iteration_limit_is_not_a_pass():
    opf = ACOPF(_undervoltage_net())
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=SOLVER_NAME, max_iter=1)
    report = opf.validate_solution(level="physical")
    assert "maxiter" in str(report.solver.termination_condition).lower()
    assert report.status != "PASS"


def test_a_constraint_added_after_the_solve_withdraws_the_evidence():
    opf = ACOPF(_undervoltage_net())
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=SOLVER_NAME)
    first = opf.validate_solution(level="model")
    assert first.status in ("PASS", "FAIL")
    opf.model.extra_limit = pyo.Constraint(expr=opf.model.v[0] <= 0.5)
    after = opf.validate_solution(level="model")
    assert after.status != "PASS"
    assert any("not evidence of the last solve" in n for n in after.notes)


def test_solving_again_after_a_change_gives_a_fresh_pass():
    opf = ACOPF(_undervoltage_net())
    opf.add_OPF(free_slack_vm=False)
    opf.add_voltage_deviation_objective()
    opf.solve(solver=SOLVER_NAME)
    opf.model.v[1].setub(1.05)
    stale = opf.validate_solution(level="physical")
    assert stale.status != "PASS"
    opf.solve(solver=SOLVER_NAME)
    fresh = opf.validate_solution(level="physical")
    assert fresh.solve_id > stale.solve_id
    assert fresh.status in ("PASS", "FAIL")
