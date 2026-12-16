# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Model defects found while building `validate_solution`.

None of them is fixed here: this task only adds the validation. Each
defect has a minimal reproduction written as the *correct* behaviour and
marked `xfail(strict=True)`, so it fails today and turns into an error the
moment somebody fixes it (then the marker has to go).

1. `poly_cost` rows of `gen` elements are matched to the optimisation
   variable by `first_ppc_row + label`, not by the element's position among
   the in-service generators. With labels that are not `0..n-1` the cost
   row is silently dropped.
2. `solve(load_solutions=False)` with the default `to_net=True` writes the
   network results from variables that hold no value and fails with a
   `TypeError` that does not mention `load_solutions`.

The first one is also a test that the validation notices it.
"""

import pandapower as pp
import pyomo.environ as pyo
import pytest

from potpourri.models.cost_objective import add_poly_cost_objective
from potpourri.models.DCOPF import DCOPF

SOLVER_NAME = "ipopt"

needs_ipopt = pytest.mark.skipif(
    not pyo.SolverFactory(SOLVER_NAME).available(exception_flag=False),
    reason="ipopt is not installed",
)


def _two_generators_at_one_bus(expensive_label, cheap_label):
    """100 MVA, 50 MW load, two generators at 40 and 10 per MWh."""
    net = pp.create_empty_network(sn_mva=100.0)
    first = pp.create_bus(net, 110.0)
    second = pp.create_bus(net, 110.0)
    pp.create_ext_grid(
        net, first, vm_pu=1.0, va_degree=0.0, max_p_mw=0.0, min_p_mw=0.0
    )
    for label in (expensive_label, cheap_label):
        pp.create_gen(
            net,
            second,
            p_mw=0.0,
            vm_pu=1.0,
            max_p_mw=100.0,
            min_p_mw=0.0,
            controllable=True,
            index=label,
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
        10.0,
        max_loading_percent=100.0,
    )
    pp.create_load(net, second, p_mw=50.0)
    pp.create_poly_cost(net, expensive_label, "gen", cp1_eur_per_mw=40.0)
    pp.create_poly_cost(net, cheap_label, "gen", cp1_eur_per_mw=10.0)
    return net


def _solve_dispatch(expensive_label, cheap_label):
    opf = DCOPF(_two_generators_at_one_bus(expensive_label, cheap_label))
    opf.add_OPF()
    add_poly_cost_objective(opf)
    opf.solve(solver=SOLVER_NAME)
    return opf


@needs_ipopt
def test_contiguous_generator_labels_dispatch_the_cheap_unit():
    opf = _solve_dispatch(expensive_label=0, cheap_label=1)
    total_cost = pyo.value(opf.model.obj_poly_cost)
    assert total_cost == pytest.approx(500.0, abs=1e-2)
    assert opf.validate_solution(level="physical").status == "PASS"


@needs_ipopt
@pytest.mark.xfail(
    strict=True,
    reason="poly_cost of a gen is matched by first_ppc_row + label",
)
def test_noncontiguous_generator_labels_keep_their_cost():
    opf = _solve_dispatch(expensive_label=3, cheap_label=7)
    total_cost = pyo.value(opf.model.obj_poly_cost)
    assert total_cost == pytest.approx(500.0, abs=1e-2)


@needs_ipopt
def test_validation_notices_the_dropped_generator_cost():
    opf = _solve_dispatch(expensive_label=3, cheap_label=7)
    report = opf.validate_solution(level="physical")
    assert report.status == "FAIL"
    mismatch = [
        issue for issue in report.issues if issue.code == "OBJECTIVE_MISMATCH"
    ]
    assert len(mismatch) == 1
    assert mismatch[0].element_id == "obj_poly_cost"
    # the model sees no cost at all; the dispatch it chose costs 25*40+25*10
    assert mismatch[0].actual == pytest.approx(0.0, abs=1e-3)
    assert mismatch[0].expected == pytest.approx(1250.0, abs=1.0)


@needs_ipopt
@pytest.mark.xfail(
    strict=True,
    raises=TypeError,
    reason="to_net=True reads variables that load_solutions=False left empty",
)
def test_solve_without_loading_the_solution_can_skip_the_export_too():
    opf = DCOPF(_two_generators_at_one_bus(0, 1))
    opf.add_OPF()
    add_poly_cost_objective(opf)
    opf.solve(solver=SOLVER_NAME, load_solutions=False)
