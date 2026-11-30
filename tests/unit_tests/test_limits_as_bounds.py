# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Single-variable limits reach IPOPT as bounds, and nothing stays changed.

`limits_as_bounds_for_solve` turns `lo <= x <= hi` constraints into bounds of
`x` while a solve runs. The model must come out of it exactly as it went in:
the constraints active, the bounds restored, deactivated constraints
untouched, also when the solve fails.
"""

import numpy as np
import pandapower as pp
import pyomo.environ as pyo
import pytest

from potpourri.models import basemodel as basemodel_module
from potpourri.models.ACOPF_base import ACOPF
from potpourri.models.bound_presolve import limits_as_bounds_for_solve

LIMIT_CONSTRAINTS = ("v_pyo", "PG_Constraint", "QG_pyo")


@pytest.fixture()
def acopf():
    model = ACOPF(pp.networks.simple_four_bus_system())
    model.add_OPF()
    model.add_voltage_deviation_objective()
    return model


def _bounds(model):
    """Bounds of every variable the limit constraints refer to."""
    out = {}
    for name in LIMIT_CONSTRAINTS:
        con = getattr(model, name, None)
        if con is None:
            continue
        for idx in con:
            var = con[idx].body
            out[(name, idx)] = (var.lb, var.ub)
    return out


def test_limits_become_bounds_inside_and_are_restored_after(acopf):
    before = _bounds(acopf.model)
    assert before, "the model has no limit constraints to convert"
    with limits_as_bounds_for_solve(acopf.model) as turned:
        assert turned > 0
        for name in LIMIT_CONSTRAINTS:
            con = getattr(acopf.model, name, None)
            if con is None:
                continue
            for idx in con:
                assert not con[idx].active
                var = con[idx].body
                if con[idx].lower is not None:
                    assert var.lb >= pyo.value(con[idx].lower) - 1e-12
                if con[idx].upper is not None:
                    assert var.ub <= pyo.value(con[idx].upper) + 1e-12
    for name in LIMIT_CONSTRAINTS:
        con = getattr(acopf.model, name, None)
        if con is not None:
            assert con.active
    assert _bounds(acopf.model) == before


def test_everything_is_restored_when_the_solve_raises(acopf):
    before = _bounds(acopf.model)
    with pytest.raises(RuntimeError):
        with limits_as_bounds_for_solve(acopf.model):
            raise RuntimeError("solver crashed")
    assert acopf.model.v_pyo.active
    assert _bounds(acopf.model) == before


def test_a_deactivated_constraint_is_left_alone(acopf):
    """`model.v_pyo.deactivate()` still switches the voltage limits off."""
    acopf.model.v_pyo.deactivate()
    before = _bounds(acopf.model)
    with limits_as_bounds_for_solve(acopf.model):
        assert not acopf.model.v_pyo.active
        assert _bounds(acopf.model)[("v_pyo", 0)] == before[("v_pyo", 0)]
    assert not acopf.model.v_pyo.active
    assert _bounds(acopf.model) == before


def test_contradictory_limits_stay_constraints(acopf):
    """A bound that cannot hold is left for the solver to report."""
    var = acopf.model.v_pyo[0].body
    var.setlb(5.0)  # above the constraint's upper limit
    with limits_as_bounds_for_solve(acopf.model):
        assert acopf.model.v_pyo[0].active
        assert var.lb == 5.0


def test_solve_converts_for_ipopt_by_default_and_not_on_request(
    acopf, monkeypatch
):
    calls = []
    real = basemodel_module.limits_as_bounds_for_solve

    def spy(model):
        calls.append(model)
        return real(model)

    monkeypatch.setattr(basemodel_module, "limits_as_bounds_for_solve", spy)
    acopf.solve(solver="ipopt", print_solver_output=False)
    assert len(calls) == 1
    acopf.solve(
        solver="ipopt", print_solver_output=False, limits_as_bounds=False
    )
    assert len(calls) == 1
    assert acopf.model.v_pyo.active


@pytest.mark.integration
def test_the_solution_does_not_depend_on_the_conversion():
    """Same optimum with and without it (voltages to solver tolerance)."""
    results = {}
    for flag in (True, False):
        model = ACOPF(pp.networks.simple_four_bus_system())
        model.add_OPF()
        model.add_voltage_deviation_objective()
        model.solve(
            solver="ipopt", print_solver_output=False, limits_as_bounds=flag
        )
        assert pyo.check_optimal_termination(model.results)
        results[flag] = (
            pyo.value(
                model.model.component_data_objects(pyo.Objective).__next__()
            ),
            model.net.res_bus.vm_pu.to_numpy(),
        )
    assert results[True][0] == pytest.approx(results[False][0], rel=1e-6)
    assert np.allclose(results[True][1], results[False][1], atol=1e-6)
