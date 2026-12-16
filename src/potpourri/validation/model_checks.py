# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Level `model`: does the loaded vector satisfy the Pyomo model?

Every active constraint, every variable bound and every integer domain of
the instantiated model is evaluated at the loaded values, without rounding.
A PASS here says something about the *generated model* only: a missing
equation produces no residual, so completeness is checked separately
against the structure each formulation is expected to have
(`EXPECTED_CONSTRAINT_FAMILIES`), and the physical level recomputes the
physics without these constraints.

Violation convention (see `potpourri.validation.report`): for a constraint
`lo <= body <= up` the violation is `max(0, lo - body, body - up)`, taken
side by side; for a variable bound the same with `lb`/`ub`.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Run all model checks | `run_model_checks` |
| Are values present, finite, within bounds, integral | `check_variables` |
| Are all active constraints satisfied | `check_constraints` |
| Do fixed set points equal their parameters | `check_fixed_set_points` |
| Do the expected equation families exist | `check_expected_structure` |
| How many objectives are active | `check_objective_count` |
"""

import math

import pyomo.environ as pyo
from pyomo.core.expr.visitor import identify_variables

from potpourri.validation.report import (
    LEVEL_MODEL,
    SEVERITY_WARNING,
)

#: Equation families every formulation must contain, with the set that
#: indexes each one. Keys are formulation traits: `"ac"` (polar AC),
#: `"dc"` and `"lpac"`. Sizes are `len(set)` (times `len(T)` in a
#: multi-period model). A family that is absent, deactivated or has fewer
#: rows than its index set is reported.
EXPECTED_CONSTRAINT_FAMILIES = {
    "ac": [
        ("KCL_real", "B"),
        ("KCL_reactive", "B"),
        ("KVL_real_from", "L"),
        ("KVL_real_to", "L"),
        ("KVL_reactive_from", "L"),
        ("KVL_reactive_to", "L"),
        ("KVL_real_fromTransf", "TRANSF"),
        ("KVL_real_toTransf", "TRANSF"),
        ("KVL_reactive_fromTransf", "TRANSF"),
        ("KVL_reactive_toTransf", "TRANSF"),
    ],
    "dc": [
        ("KCL_const", "B"),
        ("KVL_real_from", "L"),
        ("KVL_real_to", "L"),
        ("KVL_trans_from", "TRANSF"),
        ("KVL_trans_to", "TRANSF"),
    ],
    "lpac": [
        ("KCL_real", "B"),
        ("KCL_reactive", "B"),
    ],
}

#: Pairs `(variable, parameter)` whose fixed variable must equal its
#: parameter: the base-case fixings of the power-flow layer.
FIXED_SET_POINT_PAIRS = [("psG", "PsG"), ("pG", "PG"), ("pD", "PD")]


def formulation_trait(opf):
    """Return `"lpac"`, `"ac"` or `"dc"` for a model object.

    Args:
        opf: The model object.

    Returns:
        The trait used to look up `EXPECTED_CONSTRAINT_FAMILIES`, decided by
        the class name (`LPAC` before `AC`, because `"LPAC"` contains `"AC"`).
    """
    names = [cls.__name__ for cls in type(opf).__mro__]
    for name in names:
        if name.startswith("LPAC"):
            return "lpac"
    for name in names:
        if name.startswith("AC") or name.startswith("HC_AC"):
            return "ac"
    return "dc"


def time_position_of(model, component):
    """Find which index position of `component` is the time set.

    Names say nothing about the position of the time index, so the index
    set itself is inspected: the position whose set *is* `model.T`.

    Args:
        model: The Pyomo model.
        component: An indexed component (constraint or variable).

    Returns:
        The position in the index tuple, or None (single-period model, not
        indexed by time, or the structure cannot be resolved).
    """
    time_set = getattr(model, "T", None)
    if time_set is None:
        return None
    index_set = component.index_set()
    if hasattr(index_set, "subsets"):
        subsets = list(index_set.subsets())
    else:
        subsets = [index_set]
    position = 0
    for subset in subsets:
        if subset is time_set:
            return position
        position += max(int(subset.dimen or 1), 1)
    return None


def split_index(model, component, index):
    """Split a component index into `(element id text, time label)`.

    Args:
        model: The Pyomo model.
        component: The indexed component.
        index: The key (scalar, tuple or None).

    Returns:
        `(element_text, time_step)`: the remaining index as text and the
        original time label, or None for each if absent.
    """
    if index is None:
        return "", None
    key = index
    if not isinstance(key, tuple):
        key = (key,)
    position = time_position_of(model, component)
    if position is None or position >= len(key):
        return ",".join(str(part) for part in key), None
    time_step = key[position]
    rest = key[:position] + key[position + 1 :]
    return ",".join(str(part) for part in rest), time_step


def _is_finite(value):
    """Return True for a real finite number."""
    if value is None:
        return False
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def _used_variable_ids(model):
    """Return the ids of all variables used by an active constraint/objective.

    Used to tell a *missing required value* from a deliberately unused
    variable. Computed on demand only (it walks every expression).
    """
    used = set()
    for constraint in model.component_data_objects(
        pyo.Constraint, active=True, descend_into=True
    ):
        for variable in identify_variables(
            constraint.body, include_fixed=True
        ):
            used.add(id(variable))
    for objective in model.component_data_objects(
        pyo.Objective, active=True, descend_into=True
    ):
        for variable in identify_variables(objective.expr, include_fixed=True):
            used.add(id(variable))
    return used


def check_variables(opf, builder, relaxed):
    """Check presence, finiteness, bounds and integrality of every variable.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        relaxed: True if integrality was relaxed for the solve. Fractional
            integer variables are then warnings plus an INCOMPLETE mark, not
            failures: the solved formulation was the relaxation.
    """
    model = opf.model
    tolerances = builder.tolerances
    builder.declare_check(
        "model_variable_values",
        "every variable used by the model carries a finite value",
        unit="",
        level=LEVEL_MODEL,
    )
    builder.declare_check(
        "model_variable_bounds",
        "every variable value lies within its lower and upper bound",
        unit="variable unit",
        level=LEVEL_MODEL,
    )
    builder.declare_check(
        "model_integrality",
        "integer and binary variables sit on integers",
        unit="",
        level=LEVEL_MODEL,
    )
    used_ids = None
    number_of_unused = 0
    number_of_integer = 0
    number_of_fractional = 0
    for variable in model.component_data_objects(pyo.Var, descend_into=True):
        parent = variable.parent_component()
        element_text, time_step = split_index(model, parent, variable.index())
        builder.expect("model_variable_values", 1)
        value = variable.value
        if value is None:
            if used_ids is None:
                used_ids = _used_variable_ids(model)
            if id(variable) not in used_ids:
                number_of_unused += 1
                builder.count_checked("model_variable_values")
                continue
            builder.add_finding(
                "model_variable_values",
                "VARIABLE_MISSING_VALUE",
                f"{variable.name} has no value but is used by the model",
                element_type=parent.name,
                element_id=element_text,
                time_step=time_step,
                component="value",
            )
            continue
        if not _is_finite(value):
            builder.add_finding(
                "model_variable_values",
                "NON_FINITE_VALUE",
                f"{variable.name} is not finite ({value})",
                element_type=parent.name,
                element_id=element_text,
                time_step=time_step,
                component="value",
            )
            continue
        builder.count_checked("model_variable_values")
        builder.expect("model_variable_bounds", 1)
        builder.compare_bounds(
            "model_variable_bounds",
            "VARIABLE_BOUND",
            value,
            variable.lb,
            variable.ub,
            tolerances.model_variable_bound,
            "variable unit",
            element_type=parent.name,
            element_id=element_text,
            time_step=time_step,
            component="value",
        )
        if variable.is_integer() or variable.is_binary():
            number_of_integer += 1
            builder.expect("model_integrality", 1)
            distance = abs(float(value) - round(float(value)))
            if relaxed and distance > tolerances.integrality.absolute:
                number_of_fractional += 1
                builder.add_finding(
                    "model_integrality",
                    "VARIABLE_INTEGRALITY_RELAXED",
                    f"{variable.name} = {float(value):.6g} is fractional "
                    "because the solve was a continuous relaxation",
                    element_type=parent.name,
                    element_id=element_text,
                    time_step=time_step,
                    component="value",
                    severity=SEVERITY_WARNING,
                )
                continue
            builder.compare_equal(
                "model_integrality",
                "VARIABLE_INTEGRALITY",
                distance,
                0.0,
                tolerances.integrality,
                "",
                element_type=parent.name,
                element_id=element_text,
                time_step=time_step,
                component="distance to integer",
            )
    if number_of_integer == 0:
        builder.mark_not_applicable(
            "model_integrality", "the model has no integer variables"
        )
    if number_of_fractional > 0:
        builder.mark_incomplete(
            "model_integrality",
            f"{number_of_fractional} of {number_of_integer} integer "
            "variables are fractional: the solve was a continuous "
            "relaxation, so this is not a discrete operating point",
        )
    return {"unused_variables": number_of_unused}


def check_constraints(opf, builder):
    """Evaluate every active constraint at the loaded values.

    One check family per constraint family
    (`model_constraint:<name>`), so a missing or failing family is named.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
    """
    model = opf.model
    tolerance = builder.tolerances.model_constraint
    for component in model.component_objects(
        pyo.Constraint, active=True, descend_into=True
    ):
        family = "model_constraint:" + component.name
        builder.declare_check(
            family,
            "active constraint family evaluated at the loaded values",
            unit="constraint unit (p.u.)",
            level=LEVEL_MODEL,
        )
        for index in component:
            data = component[index]
            if not data.active:
                continue
            builder.expect(family, 1)
            element_text, time_step = split_index(model, component, index)
            try:
                body_value = pyo.value(data.body, exception=False)
            except (ValueError, ZeroDivisionError, OverflowError):
                body_value = None
            if body_value is None or not _is_finite(body_value):
                builder.add_finding(
                    family,
                    "NON_FINITE_VALUE",
                    f"{data.name}: body cannot be evaluated ({body_value})",
                    element_type=component.name,
                    element_id=element_text,
                    time_step=time_step,
                    component="body",
                )
                continue
            lower = data.lb
            upper = data.ub
            builder.compare_bounds(
                family,
                "MODEL_CONSTRAINT_VIOLATION",
                float(body_value),
                lower,
                upper,
                tolerance,
                "constraint unit (p.u.)",
                element_type=component.name,
                element_id=element_text,
                time_step=time_step,
                component="body",
            )


def check_fixed_set_points(opf, builder):
    """Check that fixed base-case variables equal their parameters.

    Only variables that are *fixed* are compared; a freed variable is a
    decision and may differ from its parameter.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
    """
    model = opf.model
    tolerance = builder.tolerances.model_variable_bound
    name = "model_fixed_set_points"
    builder.declare_check(
        name,
        "a fixed variable equals the parameter it was fixed to",
        unit="variable unit (p.u.)",
        level=LEVEL_MODEL,
    )
    compared = 0
    for variable_name, parameter_name in FIXED_SET_POINT_PAIRS:
        variable = getattr(model, variable_name, None)
        parameter = getattr(model, parameter_name, None)
        if variable is None or parameter is None:
            continue
        for index in variable:
            data = variable[index]
            if not data.fixed or data.value is None:
                continue
            if index not in parameter:
                continue
            compared += 1
            builder.expect(name, 1)
            element_text, time_step = split_index(model, variable, index)
            builder.compare_equal(
                name,
                "FIXED_SET_POINT_MISMATCH",
                float(data.value),
                float(pyo.value(parameter[index])),
                tolerance,
                "variable unit (p.u.)",
                element_type=variable_name,
                element_id=element_text,
                time_step=time_step,
                component="value",
            )
    if compared == 0:
        builder.mark_not_applicable(
            name, "no fixed base-case set points in this model state"
        )


def check_expected_structure(opf, builder):
    """Check that the expected equation families exist, are active, are full.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
    """
    model = opf.model
    name = "model_expected_structure"
    builder.declare_check(
        name,
        "the equation families of this formulation exist, are active and "
        "have one row per index of their set",
        unit="rows",
        level=LEVEL_MODEL,
    )
    trait = formulation_trait(opf)
    families = EXPECTED_CONSTRAINT_FAMILIES[trait]
    time_set = getattr(model, "T", None)
    steps = 1
    if time_set is not None:
        steps = len(time_set)
    for family_name, set_name in families:
        builder.expect(name, 1)
        component = getattr(model, family_name, None)
        index_set = getattr(model, set_name, None)
        if index_set is None:
            builder.count_checked(name)
            continue
        expected_rows = len(index_set) * steps
        if component is None:
            if expected_rows == 0:
                builder.count_checked(name)
                continue
            builder.add_finding(
                name,
                "EXPECTED_CONSTRAINT_MISSING",
                f"constraint family '{family_name}' does not exist "
                f"(expected {expected_rows} rows over {set_name})",
                element_type=family_name,
            )
            continue
        active_rows = 0
        for index in component:
            if component[index].active:
                active_rows += 1
        if active_rows != expected_rows:
            builder.add_finding(
                name,
                "EXPECTED_CONSTRAINT_INCOMPLETE",
                f"constraint family '{family_name}' has {active_rows} "
                f"active rows, expected {expected_rows} (one per element "
                f"of {set_name}"
                + (" and time step)" if time_set is not None else ")"),
                element_type=family_name,
            )
            continue
        builder.count_checked(name)


def check_objective_count(opf, builder, is_optimisation):
    """Check the number of active objectives.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        is_optimisation: True if the optimisation layer was added
            (`add_OPF`), which needs exactly one active objective.
    """
    name = "model_objective_count"
    builder.declare_check(
        name,
        "an optimisation has exactly one active objective, a power flow "
        "at most one",
        unit="objectives",
        level=LEVEL_MODEL,
    )
    builder.expect(name, 1)
    active = 0
    for _ in opf.model.component_data_objects(
        pyo.Objective, active=True, descend_into=True
    ):
        active += 1
    if is_optimisation and active != 1:
        builder.add_finding(
            name,
            "OBJECTIVE_COUNT",
            f"{active} active objectives in an optimisation model "
            "(exactly one expected)",
            element_type="Objective",
        )
        return
    if active > 1:
        builder.add_finding(
            name,
            "OBJECTIVE_COUNT",
            f"{active} active objectives (at most one expected)",
            element_type="Objective",
        )
        return
    builder.count_checked(name)


def run_model_checks(opf, builder, relaxed, is_optimisation):
    """Run all checks of the level `model`.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        relaxed: True if integrality was relaxed for the solve.
        is_optimisation: True if `add_OPF` was called.

    Returns:
        A dict with facts for the report notes (`unused_variables`).
    """
    facts = check_variables(opf, builder, relaxed)
    check_constraints(opf, builder)
    check_fixed_set_points(opf, builder)
    check_expected_structure(opf, builder)
    check_objective_count(opf, builder, is_optimisation)
    return facts
