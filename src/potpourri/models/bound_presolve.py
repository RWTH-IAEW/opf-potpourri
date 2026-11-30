# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Hand single-variable limits to the solver as variable bounds.

An AC-OPF model states its voltage and generator limits as constraints of
the form `lo <= x <= hi` (`v_pyo`, `PG_Constraint`, `QG_pyo`). The NL file
Pyomo writes for IPOPT then carries them as general inequality constraints,
each with a slack variable and a row in the KKT system. IPOPT handles
variable bounds with a diagonal term instead, so the same limits cost far
less as bounds: on PGLib case9241_pegase they are 12 131 of 60 278
inequalities, and moving them takes the solve from about 50 s to about 40 s
with the same solution.

[`limits_as_bounds_for_solve`][potpourri.models.bound_presolve.limits_as_bounds_for_solve]
does that for the duration of one solve and puts everything back afterwards,
so the model keeps its constraints, their names and their `active` flags:
`model.v_pyo.deactivate()` still switches the voltage limits off.
"""

from contextlib import contextmanager

import pyomo.environ as pyo
from loguru import logger


def _is_bare_variable(expr) -> bool:
    """Whether `expr` is a single, unfixed Pyomo variable (no coefficient).

    Args:
        expr: The body of a constraint.

    Returns:
        `True` for a variable data object that is not fixed.
    """
    is_var = getattr(expr, "is_variable_type", None)
    return bool(is_var is not None and is_var() and not expr.fixed)


@contextmanager
def limits_as_bounds_for_solve(model):
    """Turn `lo <= x <= hi` constraints into bounds for one solve.

    Every active, non-equality constraint whose body is one unfixed variable
    is deactivated and its limits are intersected with the variable's own
    bounds. On exit the constraints are active again and every bound is back
    at its original value, also if the solve raised.

    Constraints that are deactivated, equalities, or have a body other than
    one bare variable are left alone. A constraint whose limits contradict
    the variable's bounds is left as a constraint, so the solver reports the
    infeasibility as it did before.

    Args:
        model: A Pyomo model (or block) that is about to be solved.

    Yields:
        The number of constraints that were turned into bounds.
    """
    original_bounds = {}  # id(var) -> (var, lb, ub), the values to restore
    turned = []  # constraints that were deactivated
    try:
        for con in model.component_data_objects(
            pyo.Constraint, active=True, descend_into=True
        ):
            if con.equality or not _is_bare_variable(con.body):
                continue
            var = con.body
            lower = None if con.lower is None else pyo.value(con.lower)
            upper = None if con.upper is None else pyo.value(con.upper)
            lb, ub = var.lb, var.ub
            new_lb = (
                lb
                if lower is None
                else (lower if lb is None else max(lb, lower))
            )
            new_ub = (
                ub
                if upper is None
                else (upper if ub is None else min(ub, upper))
            )
            if new_lb is not None and new_ub is not None and new_lb > new_ub:
                continue  # contradictory: let the solver see the constraint
            original_bounds.setdefault(id(var), (var, lb, ub))
            var.setlb(new_lb)
            var.setub(new_ub)
            con.deactivate()
            turned.append(con)
        logger.debug(
            "{} limits handed to the solver as variable bounds", len(turned)
        )
        yield len(turned)
    finally:
        for con in turned:
            con.activate()
        for var, lb, ub in original_bounds.values():
            var.setlb(lb)
            var.setub(ub)
