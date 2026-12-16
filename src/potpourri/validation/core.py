# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Entry point of the validation: `validate_solution`.

Data flow
---------
```
opf.solve()  ->  evidence.begin/finish_solve_attempt   (solve record)
                 evidence.record_export                  (last exported step)

validate_solution(opf, level, reference_steps, tolerances, max_issues)
  1. _check_arguments            ValueError for bad arguments
  2. _assess_solution_evidence   is there a current, loaded solution?
  3. model_checks.run_model_checks          level "model"
  4. physics.run_physical_checks            level "physical" and above
       (operating point -> independent physics -> limits -> devices
        -> objective -> export)
  5. reference.run_reference_checks         level "reference" only
  6. _finish_report              status, coverage, notes
```
Nothing here changes the model, the network or the solver results, calls
`map_to_net`, runs a solver or (below level `reference`) a power flow.

Status rules: FAIL if any comparison of a requested check is violated;
otherwise INCOMPLETE if the solution evidence is missing or stale, a
required check could not run or covered less than expected, or no
comparison was made at all; otherwise PASS. FAIL wins over INCOMPLETE.

Reading guide
-------------
| Question | Function |
| --- | --- |
| The public function | `validate_solution` |
| Are the arguments valid | `_check_arguments` |
| Is this a current, loaded solution | `_assess_solution_evidence` |
| How is the final status derived | `_derive_status` |
"""

import numbers

import pyomo.environ as pyo

from potpourri.validation import evidence as evidence_module
from potpourri.validation.model_checks import run_model_checks
from potpourri.validation.core_support import (
    horizon_labels,
    is_multi_period,
)
from potpourri.validation.report import (
    LEVEL_MODEL,
    LEVEL_PHYSICAL,
    LEVEL_REFERENCE,
    STATUS_FAIL,
    STATUS_INCOMPLETE,
    STATUS_NOT_APPLICABLE,
    STATUS_PASS,
    VALID_LEVELS,
    CoverageSummary,
    ReportBuilder,
    SolverEvidence,
    ValidationReport,
    ValidationTolerances,
)

#: Constraint families whose presence shows that the optimisation layer
#: (`add_OPF`) was added to the model.
OPTIMISATION_MARKER_FAMILIES = (
    "PG_Constraint",
    "PsG_Constraint",
    "line_lim_from",
)

SOLUTION_EVIDENCE_CHECK = "solution_evidence"


def is_optimisation_model(opf):
    """Return True if the optimisation layer was added (`add_OPF`).

    Args:
        opf: The model object.

    Returns:
        True if one of `OPTIMISATION_MARKER_FAMILIES` exists on the model
        or the model has an active objective.
    """
    for family_name in OPTIMISATION_MARKER_FAMILIES:
        if hasattr(opf.model, family_name):
            return True
    for _ in opf.model.component_data_objects(
        pyo.Objective, active=True, descend_into=True
    ):
        return True
    return False


def _check_arguments(opf, level, reference_steps, tolerances, max_issues):
    """Validate the arguments of `validate_solution`.

    Args:
        opf: The model object.
        level: Requested level.
        reference_steps: Requested reference steps or None.
        tolerances: `ValidationTolerances` or None.
        max_issues: Number of findings to keep.

    Returns:
        `(tolerances, reference_labels)`: the tolerances to use and the
        validated list of reference steps (None meaning all).

    Raises:
        ValueError: For an unknown level, a bad `max_issues`, a
            `reference_steps` choice that is empty, duplicated, boolean, not
            part of `model.T`, given for a single-period model or given for
            a level other than `"reference"`.
        TypeError: If `tolerances` is not a `ValidationTolerances`.
    """
    if level not in VALID_LEVELS:
        raise ValueError(f"level must be one of {VALID_LEVELS}, got {level!r}")
    if isinstance(max_issues, bool) or not isinstance(
        max_issues, numbers.Integral
    ):
        raise ValueError(f"max_issues must be an integer, got {max_issues!r}")
    if max_issues < 0:
        raise ValueError(f"max_issues must be >= 0, got {max_issues}")
    if tolerances is None:
        tolerances = ValidationTolerances()
    if not isinstance(tolerances, ValidationTolerances):
        raise TypeError("tolerances must be a ValidationTolerances")
    if reference_steps is None:
        return tolerances, None
    if not is_multi_period(opf):
        raise ValueError(
            "reference_steps is only available for multi-period models; "
            "this model has a single period"
        )
    if level != LEVEL_REFERENCE:
        raise ValueError(
            "reference_steps only applies to level='reference' "
            f"(got level={level!r}); the model and physical checks always "
            "cover the whole horizon"
        )
    if isinstance(reference_steps, (str, bytes)):
        raise ValueError("reference_steps must be a sequence of time labels")
    labels = list(reference_steps)
    if len(labels) == 0:
        raise ValueError("reference_steps must not be empty; use None for all")
    valid = list(opf.model.T)
    seen = []
    for label in labels:
        if isinstance(label, bool) or not isinstance(label, numbers.Integral):
            raise ValueError(
                f"reference step {label!r} is not an integer time label"
            )
        if label not in valid:
            raise ValueError(
                f"reference step {label!r} is not a time label of this "
                f"model; model.T covers {valid[0]}..{valid[-1]}"
            )
        if label in seen:
            raise ValueError(f"reference step {label!r} is listed twice")
        seen.append(label)
    return tolerances, [int(label) for label in labels]


def _model_has_values(opf):
    """Return True if at least one variable carries a value."""
    for variable in opf.model.component_data_objects(
        pyo.Var, descend_into=True
    ):
        if variable.value is not None:
            return True
    return False


def _assess_solution_evidence(opf, builder, notes):
    """Decide whether the values in the model are a current solved vector.

    Records the verdict as the check family `solution_evidence`, so a
    missing or stale solution makes the report INCOMPLETE. The checks still
    run on whatever values exist ("diagnostic") unless there are none.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        notes: List that receives caveats for the report.

    Returns:
        `(solver_evidence, record, values_are_solver_result)`: the
        `SolverEvidence` for the report, the stored `SolveRecord` or None,
        and whether the values in the model come from the finished solve
        (False for a never-solved, rebuilt or not-loaded model: checking
        initial values would only produce meaningless violations).
    """
    name = SOLUTION_EVIDENCE_CHECK
    builder.declare_check(
        name,
        "the values checked are the vector loaded by the last finished "
        "solve and nothing was changed since",
        level=LEVEL_MODEL,
    )
    builder.expect(name, 1)
    record = getattr(opf, evidence_module.RECORD_ATTRIBUTE, None)
    solver_evidence = SolverEvidence()
    if record is None:
        builder.mark_incomplete(
            name,
            "no solve() has been recorded on this object; the values in "
            "the model are not evidence of a solution",
        )
        return solver_evidence, None, False
    solver_evidence.solve_id = record.solve_id
    solver_evidence.solver_name = record.solver_name
    solver_evidence.solve_status = record.solve_status
    solver_evidence.termination_condition = record.termination_condition
    solver_evidence.solution_loaded = record.solution_loaded
    solver_evidence.loaded_evidence = record.loaded_evidence
    solver_evidence.load_solutions_requested = record.load_solutions_requested
    solver_evidence.relaxation = record.relaxation
    solver_evidence.relaxed_variables = list(record.relaxed_variables)
    solver_evidence.heuristic = record.heuristic
    solver_evidence.gap = record.gap
    solver_evidence.optimality_claim = record.optimality_claim
    solver_evidence.note = record.note
    if not record.finished:
        builder.mark_incomplete(
            name,
            f"solve attempt #{record.solve_id} did not finish (the solver "
            "call raised or was interrupted); there is no solution evidence",
        )
        return solver_evidence, record, False
    reasons = []
    if record.model is not opf.model:
        reasons.append(
            "the model was rebuilt after the last solve (create_model)"
        )
    if record.solution_loaded is False:
        reasons.append(
            f"no solution vector was loaded by solve #{record.solve_id} "
            f"({record.loaded_evidence})"
        )
    elif record.solution_loaded is None:
        reasons.append(
            f"it is unknown whether solve #{record.solve_id} loaded a "
            f"vector ({record.loaded_evidence})"
        )
    termination = record.termination_condition
    if termination is not None:
        short = termination.split(".")[-1]
        if short not in evidence_module.USABLE_TERMINATIONS:
            reasons.append(
                f"the solver terminated with '{short}'; the loaded point "
                "is diagnostic only"
            )
    elif record.results_are_new:
        reasons.append("the solver reported no termination condition")
    stale = evidence_module.describe_staleness(opf)
    changed = []
    if stale.get("values_changed"):
        changed.append("variable values")
    if stale.get("model_changed"):
        changed.append("bounds, fixings, parameters or constraint activity")
    if stale.get("net_changed"):
        changed.append("network input tables")
    if stale.get("objective_changed"):
        changed.append("the objective")
    if changed:
        reasons.append("since the solve these changed: " + ", ".join(changed))
    if reasons:
        builder.mark_incomplete(name, "; ".join(reasons))
        notes.append(
            "The checks below ran on the values currently in the model "
            "(diagnostic); they are not evidence of the last solve."
        )
    else:
        builder.count_checked(name)
    if record.relaxation:
        notes.append(
            "The solve was a continuous relaxation of "
            f"{len(record.relaxed_variables)} integer variable(s); this "
            "is not a discrete operating point."
        )
    if record.heuristic != "none":
        notes.append(
            f"The result comes from the heuristic '{record.heuristic}'; "
            "it is a feasible point of the discrete model, not an optimum."
        )
    if record.note:
        notes.append(record.note[0].upper() + record.note[1:])
    if record.optimality_claim in ("local", "none", "unknown"):
        notes.append(
            f"Optimality: {record.optimality_claim} (as far as the solver "
            "states it). A validation PASS is not an optimality "
            "certificate."
        )
    values_are_solver_result = (
        record.model is opf.model and record.solution_loaded is not False
    )
    return solver_evidence, record, values_are_solver_result


def _derive_status(results):
    """Derive the overall status from the check results.

    Args:
        results: List of `CheckResult`.

    Returns:
        `"FAIL"` if any check failed; `"INCOMPLETE"` if any applicable
        check is incomplete, covered fewer comparisons than expected or if
        no comparison was made at all; else `"PASS"`.
    """
    any_failed = False
    any_incomplete = False
    total_checked = 0
    for result in results:
        if result.status == STATUS_NOT_APPLICABLE:
            continue
        total_checked += result.checked_count
        if result.status == STATUS_FAIL:
            any_failed = True
        elif result.status == STATUS_INCOMPLETE:
            any_incomplete = True
        elif result.checked_count < result.expected_count:
            result.status = STATUS_INCOMPLETE
            result.reason = (
                f"only {result.checked_count} of {result.expected_count} "
                "expected comparisons were made"
            )
            any_incomplete = True
    if any_failed:
        return STATUS_FAIL
    if any_incomplete or total_checked == 0:
        return STATUS_INCOMPLETE
    return STATUS_PASS


def validate_solution(
    opf,
    level="physical",
    reference_steps=None,
    tolerances=None,
    max_issues=100,
):
    """Validate the current solution of a model object.

    Explicit and free of side effects: it neither solves, nor runs a power
    flow below level `"reference"`, nor writes `net.res_*`, nor changes any
    model value. See the module docstring for the flow and the status rules.

    Args:
        opf: A model object (`Basemodel` or `Basemodel_multi_period`
            subclass) after `solve()`.
        level: `"model"` (loaded vector against the Pyomo model),
            `"physical"` (adds independent physics, operating limits, time
            coupling, objective and export; the default) or `"reference"`
            (adds an independent numerical re-computation).
        reference_steps: Multi-period only, level `"reference"` only:
            original time labels from `model.T` whose reference
            computation to run. None means all. Model and physical checks
            always cover the whole horizon.
        tolerances: A `ValidationTolerances`; None uses the defaults.
        max_issues: Number of detailed findings to store (the worst ones).
            Totals and the worst case per check family are kept regardless.

    Returns:
        A `ValidationReport`.

    Raises:
        ValueError: For invalid arguments (see `_check_arguments`).
        TypeError: If `tolerances` is not a `ValidationTolerances`.
    """
    tolerances, reference_labels = _check_arguments(
        opf, level, reference_steps, tolerances, max_issues
    )
    builder = ReportBuilder(tolerances, max_issues)
    notes = []
    solver_evidence, record, values_are_solver_result = (
        _assess_solution_evidence(opf, builder, notes)
    )
    labels = horizon_labels(opf)
    coverage = CoverageSummary(
        horizon_steps=labels,
        reference_level_requested=(level == LEVEL_REFERENCE),
    )
    report = ValidationReport(
        level=level,
        solve_id=solver_evidence.solve_id,
        formulation=type(opf).__name__,
        solver=solver_evidence,
        coverage=coverage,
    )
    if not values_are_solver_result or not _model_has_values(opf):
        notes.append(
            "No checks were run: the values in the model are not the "
            "result of a finished solve, so checking them would only "
            "report meaningless violations."
        )
        return _finish_report(report, builder, notes, record)

    relaxed = bool(record is not None and record.relaxation)
    is_optimisation = is_optimisation_model(opf)
    facts = run_model_checks(opf, builder, relaxed, is_optimisation)
    coverage.physics_steps_checked = list(labels)
    if facts.get("unused_variables"):
        notes.append(
            f"{facts['unused_variables']} variable(s) without a value are "
            "not used by any active constraint or objective (deliberately "
            "unused, not an error)."
        )
    if level in (LEVEL_PHYSICAL, LEVEL_REFERENCE):
        from potpourri.validation.physics import run_physical_checks

        run_physical_checks(opf, builder, record, coverage, notes)
    if level == LEVEL_REFERENCE:
        from potpourri.validation.reference import run_reference_checks

        run_reference_checks(
            opf, builder, record, coverage, notes, reference_labels
        )
    if level == LEVEL_MODEL:
        notes.append(
            "Level 'model' only shows that the loaded values satisfy the "
            "generated Pyomo model; it says nothing about physics."
        )
    return _finish_report(report, builder, notes, record)


def _finish_report(report, builder, notes, record):
    """Fill status, checks, issues and notes into the report.

    Args:
        report: The partly filled `ValidationReport`.
        builder: The `ReportBuilder` with all comparisons.
        notes: Caveat texts.
        record: The `SolveRecord` or None.

    Returns:
        The finished report.
    """
    report.checks = builder.results()
    report.issues = builder.sorted_issues()
    report.issue_total = builder.issue_total
    report.issues_dropped = max(builder.issue_total - len(report.issues), 0)
    report.notes = list(notes)
    report.status = _derive_status(report.checks)
    return report
