# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Result types of `validate_solution`: tolerances, issues, coverage, report.

Everything here is plain data. The checks that fill it live in the other
modules of this package; they feed values into a
[`ReportBuilder`][potpourri.validation.report.ReportBuilder], which
aggregates every comparison on the fly (counts, worst case per check family)
and keeps only the worst `max_issues` details.

Sign and unit conventions
-------------------------
Every issue names its own unit. A *violation* is always non-negative: for an
upper bound `x <= u` it is `max(0, x - u)`, for a lower bound `l <= x` it is
`max(0, l - x)`, and for an equality `x = r` it is `|x - r|`. A comparison
fails when the violation exceeds `absolute + relative * |reference|`
(see [`Tolerance`][potpourri.validation.report.Tolerance]).

Reading guide
-------------
| Question | Where |
| --- | --- |
| How strict is a comparison | `Tolerance`, `ValidationTolerances` |
| What exactly was wrong | `ValidationIssue` |
| What was checked, how often, how badly | `CheckResult`, `CoverageSummary` |
| Which solver run is this about | `SolverEvidence` |
| Feed comparisons into the report | `ReportBuilder` |
| The result handed to the user | `ValidationReport` |
"""

import heapq
import math
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

STATUS_PASS = "PASS"
STATUS_FAIL = "FAIL"
STATUS_INCOMPLETE = "INCOMPLETE"
STATUS_NOT_APPLICABLE = "N/A"

LEVEL_MODEL = "model"
LEVEL_PHYSICAL = "physical"
LEVEL_REFERENCE = "reference"
VALID_LEVELS = (LEVEL_MODEL, LEVEL_PHYSICAL, LEVEL_REFERENCE)

SEVERITY_ERROR = "error"
SEVERITY_WARNING = "warning"

#: Columns of `ValidationReport.to_dataframe()`, in order.
ISSUE_COLUMNS = [
    "code",
    "check",
    "severity",
    "element_type",
    "element_id",
    "side",
    "time_step",
    "component",
    "actual",
    "expected",
    "lower",
    "upper",
    "violation",
    "tolerance",
    "normalised_violation",
    "unit",
    "message",
]

_TINY_TOLERANCE = 1e-300


@dataclass
class Tolerance:
    """Absolute and relative tolerance of one quantity.

    A value `x` agrees with the reference `r` when
    `|x - r| <= absolute + relative * |r|`.

    Attributes:
        absolute: Absolute part, in the unit of the quantity. Must be finite
            and non-negative.
        relative: Relative part, dimensionless. Must be finite and
            non-negative.
    """

    absolute: float
    relative: float = 0.0

    def __post_init__(self):
        """Reject negative or non-finite values."""
        for name in ("absolute", "relative"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(
                value, (int, float, np.integer, np.floating)
            ):
                raise ValueError(f"tolerance {name} must be a number")
            if not math.isfinite(float(value)) or float(value) < 0.0:
                raise ValueError(
                    f"tolerance {name} must be finite and >= 0, got {value}"
                )

    def allowed(self, reference):
        """Return the largest violation that still counts as agreement.

        Args:
            reference: Reference value, in the unit of the quantity. A
                non-finite reference contributes no relative part.

        Returns:
            `absolute + relative * |reference|`.
        """
        reference_value = abs(float(reference))
        if not math.isfinite(reference_value):
            reference_value = 0.0
        return float(self.absolute) + float(self.relative) * reference_value


@dataclass
class ValidationTolerances:
    """All tolerances of `validate_solution`, one per quantity.

    The defaults are strict for well-conditioned cases: power balances and
    voltages to `1e-6` p.u. on the system base, which is what IPOPT delivers
    with its default `tol=1e-8`. Nothing is loosened behind the user's back;
    pass an instance with larger values to accept less.

    Attributes:
        model_constraint: Unscaled Pyomo constraint residual, in the
            constraint's own (p.u.) scale.
        model_variable_bound: Variable bounds and fixed values, in the
            variable's own unit.
        integrality: Distance of an integer or binary variable to an integer.
        voltage_pu: Voltage magnitude limits, p.u.
        angle_rad: Voltage angle quantities, rad.
        power_pu: Power balances, branch flows and power limits, p.u. on the
            system base. The check converts to MW/MVAr for the report.
        current_ka: Current limits, kA.
        energy_mwh: Storage energy, MWh.
        temperature_k: Temperatures, K.
        tap_position: Distance of a transformer or shunt step to an integer.
        objective: Objective value, in the objective's own unit.
        export: A value in a `net.res_*` table against the raw variable it
            should show, in the table's unit (MW, MVAr, kA, p.u., degree).
        reference_voltage_pu: Voltage magnitude against the reference power
            flow, p.u.
        reference_angle_degree: Voltage angle against the reference power
            flow, degree (compared modulo 360).
        reference_power_mw: Power quantities against the reference power
            flow, MW and MVAr.
        reference_current_ka: Currents against the reference power flow, kA.
    """

    model_constraint: Tolerance = field(
        default_factory=lambda: Tolerance(1e-6, 1e-6)
    )
    model_variable_bound: Tolerance = field(
        default_factory=lambda: Tolerance(1e-6, 1e-6)
    )
    integrality: Tolerance = field(default_factory=lambda: Tolerance(1e-6))
    voltage_pu: Tolerance = field(default_factory=lambda: Tolerance(1e-6))
    angle_rad: Tolerance = field(default_factory=lambda: Tolerance(1e-6))
    power_pu: Tolerance = field(default_factory=lambda: Tolerance(1e-6, 1e-6))
    current_ka: Tolerance = field(
        default_factory=lambda: Tolerance(1e-5, 1e-6)
    )
    energy_mwh: Tolerance = field(
        default_factory=lambda: Tolerance(1e-6, 1e-6)
    )
    temperature_k: Tolerance = field(
        default_factory=lambda: Tolerance(1e-6, 1e-6)
    )
    tap_position: Tolerance = field(default_factory=lambda: Tolerance(1e-6))
    objective: Tolerance = field(default_factory=lambda: Tolerance(1e-6, 1e-6))
    export: Tolerance = field(default_factory=lambda: Tolerance(1e-9, 1e-9))
    reference_voltage_pu: Tolerance = field(
        default_factory=lambda: Tolerance(1e-5)
    )
    reference_angle_degree: Tolerance = field(
        default_factory=lambda: Tolerance(1e-3)
    )
    reference_power_mw: Tolerance = field(
        default_factory=lambda: Tolerance(1e-4, 1e-5)
    )
    reference_current_ka: Tolerance = field(
        default_factory=lambda: Tolerance(1e-5, 1e-5)
    )

    def __post_init__(self):
        """Check that every field is a `Tolerance`."""
        for name in self.__dataclass_fields__:
            if not isinstance(getattr(self, name), Tolerance):
                raise ValueError(f"tolerance '{name}' must be a Tolerance")


@dataclass
class ValidationIssue:
    """One concrete finding.

    Attributes:
        code: Stable machine-readable code, e.g. `"LINE_CURRENT_MAX"`.
        check: Name of the check family it belongs to.
        severity: `"error"` (counts towards FAIL) or `"warning"`.
        element_type: pandapower table or model component, e.g. `"line"`.
        element_id: Original pandapower label, or None for system-wide
            quantities.
        side: Branch end (`"from"`/`"to"`, `"hv"`/`"lv"`) or None.
        time_step: Original label from `model.T`, or None (single period).
        component: Quantity name, e.g. `"i_ka"` or `"p_mw"`.
        actual: Observed value.
        expected: Reference value for an equality, else None.
        lower: Lower limit, else None.
        upper: Upper limit, else None.
        violation: Non-negative violation in `unit`.
        tolerance: Allowed violation in `unit`.
        unit: Unit of actual/expected/lower/upper/violation/tolerance.
        message: Human-readable sentence.
    """

    code: str
    check: str
    severity: str = SEVERITY_ERROR
    element_type: str = ""
    element_id: object = None
    side: object = None
    time_step: object = None
    component: str = ""
    actual: float | None = None
    expected: float | None = None
    lower: float | None = None
    upper: float | None = None
    violation: float | None = None
    tolerance: float | None = None
    unit: str = ""
    message: str = ""

    def normalised_violation(self):
        """Return the violation as a multiple of its tolerance.

        Returns:
            `violation / tolerance`; infinity for a non-finite violation and
            0.0 when no violation is recorded.
        """
        if self.violation is None:
            return 0.0
        violation = float(self.violation)
        if not math.isfinite(violation):
            return math.inf
        tolerance = max(float(self.tolerance or 0.0), _TINY_TOLERANCE)
        return violation / tolerance

    def to_row(self):
        """Return the issue as a flat dict in `ISSUE_COLUMNS` order."""
        row = {}
        for column in ISSUE_COLUMNS:
            if column == "normalised_violation":
                row[column] = self.normalised_violation()
            else:
                row[column] = getattr(self, column)
        return row


@dataclass
class SolverEvidence:
    """What is known about the solver run the solution comes from.

    Attributes:
        solve_id: Counter of the solve attempt on this model object.
        solver_name: Name given to `solve()`, or None if unknown.
        solve_status: Solver status as reported (`"ok"`, `"warning"`, ...).
        termination_condition: Termination condition as reported.
        solution_loaded: True if a new solution vector was loaded into the
            model by this attempt, False if not, None if unknown.
        loaded_evidence: How `solution_loaded` was established.
        load_solutions_requested: The `load_solutions` argument of the run.
        relaxation: True if integrality was relaxed for the solve.
        relaxed_variables: Names of the components that were relaxed.
        heuristic: `"none"`, or the name of a rounding heuristic.
        gap: Relative MIP gap reported by the solver, or None.
        optimality_claim: `"global"`, `"local"`, `"none"` or `"unknown"`,
            as far as the solver's own statement allows. A PASS of
            `validate_solution` is never an optimality certificate.
        note: Free text with caveats (time limit, failed attempt, ...).
    """

    solve_id: int = 0
    solver_name: object = None
    solve_status: object = None
    termination_condition: object = None
    solution_loaded: object = None
    loaded_evidence: str = ""
    load_solutions_requested: object = None
    relaxation: bool = False
    relaxed_variables: list = field(default_factory=list)
    heuristic: str = "none"
    gap: object = None
    optimality_claim: str = "unknown"
    note: str = ""


@dataclass
class CheckResult:
    """Outcome of one check family.

    Attributes:
        name: Family name, e.g. `"line_thermal_limit"`.
        level: Lowest level that includes the check.
        status: `PASS`, `FAIL`, `INCOMPLETE` or `N/A`.
        expected_count: Number of comparisons the model structure calls for.
        checked_count: Number of comparisons actually made.
        violation_count: Number of comparisons that failed.
        worst_violation: Largest violation, in `unit`.
        worst_normalised: Largest violation as a multiple of its tolerance.
        worst_location: Where that was, as text.
        unit: Unit of `worst_violation`.
        reason: Why the check is N/A or INCOMPLETE, else empty.
        description: One sentence on what is compared with what.
    """

    name: str
    level: str = LEVEL_PHYSICAL
    status: str = STATUS_PASS
    expected_count: int = 0
    checked_count: int = 0
    violation_count: int = 0
    worst_violation: float = 0.0
    worst_normalised: float = 0.0
    worst_location: str = ""
    unit: str = ""
    reason: str = ""
    description: str = ""

    def to_dict(self):
        """Return the result as a JSON-compatible dict."""
        return {
            "name": self.name,
            "level": self.level,
            "status": self.status,
            "expected_count": int(self.expected_count),
            "checked_count": int(self.checked_count),
            "violation_count": int(self.violation_count),
            "worst_violation": _json_number(self.worst_violation),
            "worst_normalised": _json_number(self.worst_normalised),
            "worst_location": self.worst_location,
            "unit": self.unit,
            "reason": self.reason,
            "description": self.description,
        }


@dataclass
class CoverageSummary:
    """How much of the horizon each kind of check covered.

    Attributes:
        horizon_steps: All time labels of the model (`model.T`), or `[None]`
            for a single-period model.
        physics_steps_checked: Time labels the model/physical checks reached.
        reference_requested: Labels asked for with `reference_steps`
            (all of them when None was passed and the level is reference).
        reference_steps_checked: Labels the reference power flow completed.
        export_time_step: Label that was last written to `net.res_*`, or
            None if nothing was exported.
        export_checked: True if the exported tables were compared.
        reference_level_requested: Whether the reference level was asked for.
    """

    horizon_steps: list = field(default_factory=list)
    physics_steps_checked: list = field(default_factory=list)
    reference_requested: list = field(default_factory=list)
    reference_steps_checked: list = field(default_factory=list)
    export_time_step: object = None
    export_checked: bool = False
    reference_level_requested: bool = False

    def __str__(self):
        """Return e.g. `Physik 96/96, Referenz 3/96, angefordert 3`."""
        total = len(self.horizon_steps)
        text = f"Physik {len(self.physics_steps_checked)}/{total}"
        if self.reference_level_requested:
            text += (
                f", Referenz {len(self.reference_steps_checked)}/{total}"
                f", angefordert {len(self.reference_requested)}"
            )
        return text

    def to_dict(self):
        """Return the summary as a JSON-compatible dict."""
        return {
            "horizon_steps": [_json_label(x) for x in self.horizon_steps],
            "physics_steps_checked": [
                _json_label(x) for x in self.physics_steps_checked
            ],
            "reference_requested": [
                _json_label(x) for x in self.reference_requested
            ],
            "reference_steps_checked": [
                _json_label(x) for x in self.reference_steps_checked
            ],
            "export_time_step": _json_label(self.export_time_step),
            "export_checked": bool(self.export_checked),
            "reference_level_requested": bool(self.reference_level_requested),
            "text": str(self),
        }


class SolutionValidationError(Exception):
    """Raised by `ValidationReport.raise_for_status` on FAIL or INCOMPLETE.

    Attributes:
        report: The `ValidationReport` that caused the exception.
    """

    def __init__(self, report):
        """Remember the report and build the message from its summary."""
        self.report = report
        super().__init__(report.summary())


def _json_number(value):
    """Return a JSON-safe float: None for NaN and infinities."""
    if value is None:
        return None
    number = float(value)
    if not math.isfinite(number):
        return None
    return number


def _json_label(value):
    """Return a JSON-safe version of an id or time label."""
    if value is None:
        return None
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return _json_number(value)
    if isinstance(value, float):
        return _json_number(value)
    if isinstance(value, (int, str, bool)):
        return value
    return str(value)


def issue_to_dict(issue):
    """Return an issue as a JSON-compatible dict (no NaN or Infinity).

    Args:
        issue: The issue to convert.

    Returns:
        A dict with the keys of `ISSUE_COLUMNS`. Non-finite numbers become
        None, NumPy scalars become Python numbers.
    """
    row = issue.to_row()
    result = {}
    for key, value in row.items():
        if key in ("element_id", "side", "time_step"):
            result[key] = _json_label(value)
        elif isinstance(value, (int, float, np.integer, np.floating)) and (
            not isinstance(value, bool)
        ):
            result[key] = _json_number(value)
        else:
            result[key] = value
    return result


@dataclass
class ValidationReport:
    """The result of `validate_solution`.

    A PASS means: no violated comparison among the checks that ran, and
    every check the active model features call for ran. It is no
    optimality certificate and only holds for the stated level and
    coverage. `bool(report)` is deliberately an error; read `status`.

    Attributes:
        status: `"PASS"`, `"FAIL"` or `"INCOMPLETE"`. FAIL wins over
            INCOMPLETE when both apply.
        level: Requested level.
        solve_id: Solve attempt the report is about (see `SolverEvidence`).
        formulation: Name of the model, e.g. `"ACOPF"`.
        solver: What is known about the solver run.
        checks: One `CheckResult` per check family.
        coverage: Horizon coverage.
        issues: The worst findings, at most `max_issues`, worst first.
        issue_total: Number of failed comparisons in all families.
        issues_dropped: Findings not stored because of `max_issues`.
        notes: Caveats that belong in front of a reader (relaxation, stale
            input, shared data sources).
    """

    status: str = STATUS_INCOMPLETE
    level: str = LEVEL_PHYSICAL
    solve_id: int = 0
    formulation: str = ""
    solver: SolverEvidence = field(default_factory=SolverEvidence)
    checks: list = field(default_factory=list)
    coverage: CoverageSummary = field(default_factory=CoverageSummary)
    issues: list = field(default_factory=list)
    issue_total: int = 0
    issues_dropped: int = 0
    notes: list = field(default_factory=list)

    def __bool__(self):
        """Refuse implicit truth tests: the status has three values."""
        raise TypeError(
            "bool(ValidationReport) is ambiguous; use report.status == "
            "'PASS' or report.raise_for_status()"
        )

    def summary(self):
        """Return a short readable text: scope, worst findings, solver note.

        Returns:
            A multi-line string. It names the level and the coverage and
            never claims more than was checked.
        """
        lines = []
        lines.append(
            f"{self.status} (level={self.level}, model={self.formulation}, "
            f"solve #{self.solve_id}; {self.coverage})"
        )
        solver = self.solver
        lines.append(
            f"Solver: {solver.solver_name}, status={solver.solve_status}, "
            f"termination={solver.termination_condition}, "
            f"solution loaded={solver.solution_loaded}, "
            f"optimality={solver.optimality_claim}"
        )
        for note in self.notes:
            lines.append(f"Note: {note}")
        for check in self.checks:
            if check.status in (STATUS_FAIL, STATUS_INCOMPLETE):
                detail = check.reason
                if check.status == STATUS_FAIL:
                    detail = (
                        f"{check.violation_count} of {check.checked_count} "
                        f"failed, worst {check.worst_violation:.3g} "
                        f"{check.unit} at {check.worst_location}"
                    )
                lines.append(f"  {check.status}: {check.name}: {detail}")
        shown = 0
        for issue in self.issues:
            if shown >= 5:
                break
            lines.append(f"  - {issue.code}: {issue.message}")
            shown += 1
        if self.issue_total > shown:
            lines.append(f"  ... {self.issue_total - shown} more findings")
        if self.status == STATUS_PASS:
            lines.append(
                "A PASS is not an optimality certificate and covers only "
                "the stated level and coverage."
            )
        return "\n".join(lines)

    def to_dataframe(self):
        """Return one row per stored finding with a stable column set.

        Returns:
            A DataFrame with the columns of `ISSUE_COLUMNS`; empty (but
            with these columns) when there are no findings.
        """
        rows = []
        for issue in self.issues:
            rows.append(issue.to_row())
        return pd.DataFrame(rows, columns=ISSUE_COLUMNS)

    def to_dict(self):
        """Return the report as a JSON-compatible dict.

        NaN and infinities become None and NumPy scalars become Python
        numbers, so `json.dumps(report.to_dict(), allow_nan=False)` works.
        """
        solver = self.solver
        return {
            "status": self.status,
            "level": self.level,
            "solve_id": int(self.solve_id),
            "formulation": self.formulation,
            "solver": {
                "solve_id": int(solver.solve_id),
                "solver_name": solver.solver_name,
                "solve_status": _json_label(solver.solve_status),
                "termination_condition": _json_label(
                    solver.termination_condition
                ),
                "solution_loaded": solver.solution_loaded,
                "loaded_evidence": solver.loaded_evidence,
                "load_solutions_requested": solver.load_solutions_requested,
                "relaxation": bool(solver.relaxation),
                "relaxed_variables": [
                    str(x) for x in solver.relaxed_variables
                ],
                "heuristic": solver.heuristic,
                "gap": _json_number(solver.gap),
                "optimality_claim": solver.optimality_claim,
                "note": solver.note,
            },
            "checks": [check.to_dict() for check in self.checks],
            "coverage": self.coverage.to_dict(),
            "issues": [issue_to_dict(issue) for issue in self.issues],
            "issue_total": int(self.issue_total),
            "issues_dropped": int(self.issues_dropped),
            "notes": list(self.notes),
        }

    def raise_for_status(self):
        """Raise `SolutionValidationError` unless the status is PASS.

        Raises:
            SolutionValidationError: On FAIL and on INCOMPLETE; the report is
                available as `error.report`.
        """
        if self.status != STATUS_PASS:
            raise SolutionValidationError(self)


class ReportBuilder:
    """Collects comparisons from all checks and builds the report.

    Every comparison updates running totals of its check family. Only the
    `max_issues` findings with the largest normalised violation are kept,
    so a 96-step horizon neither builds big tables nor stores passed
    comparisons.

    Attributes:
        tolerances: The `ValidationTolerances` in force.
        max_issues: Number of detailed findings to keep (>= 0).
    """

    def __init__(self, tolerances, max_issues):
        """Create an empty builder.

        Args:
            tolerances: Tolerances used by the check modules.
            max_issues: How many findings to store in detail.
        """
        self.tolerances = tolerances
        self.max_issues = int(max_issues)
        self._results = {}
        self._order = []
        self._heap = []
        self._counter = 0
        self.issue_total = 0

    def declare_check(self, name, description, unit="", level=LEVEL_PHYSICAL):
        """Register a check family (idempotent).

        Args:
            name: Family name.
            description: One sentence on what is compared with what.
            unit: Unit of the worst violation.
            level: Lowest level that includes the check.

        Returns:
            The `CheckResult` of the family.
        """
        existing = self._results.get(name)
        if existing is not None:
            return existing
        result = CheckResult(
            name=name, level=level, description=description, unit=unit
        )
        result.status = STATUS_PASS
        self._results[name] = result
        self._order.append(name)
        return result

    def expect(self, name, count):
        """Add to the number of comparisons the model structure calls for.

        Args:
            name: Family name, declared before.
            count: Number of comparisons to add (>= 0).
        """
        self._results[name].expected_count += int(count)

    def mark_not_applicable(self, name, reason):
        """Declare that a family does not apply, with the reason.

        Args:
            name: Family name, declared before.
            reason: Why it does not apply (shown in the report).
        """
        result = self._results[name]
        result.status = STATUS_NOT_APPLICABLE
        result.reason = reason

    def mark_incomplete(self, name, reason):
        """Declare that a required check could not be carried out.

        Args:
            name: Family name, declared before.
            reason: What is missing (shown in the report).
        """
        result = self._results[name]
        if result.status != STATUS_FAIL:
            result.status = STATUS_INCOMPLETE
        if result.reason:
            result.reason += "; "
        result.reason += reason

    def _record(self, name, location, violation, tolerance, issue):
        """Update totals for one comparison; keep the issue if it failed."""
        result = self._results[name]
        result.checked_count += 1
        if violation is not None and not (violation > tolerance):
            return
        result.violation_count += 1
        self.issue_total += 1
        result.status = STATUS_FAIL
        normalised = issue.normalised_violation()
        if normalised > result.worst_normalised or not math.isfinite(
            normalised
        ):
            result.worst_normalised = normalised
            result.worst_location = location
        violation_value = issue.violation
        if violation_value is not None:
            violation_value = float(violation_value)
            if not math.isfinite(violation_value):
                result.worst_violation = math.inf
            elif violation_value > result.worst_violation:
                result.worst_violation = violation_value
        if self.max_issues <= 0:
            return
        self._counter += 1
        entry = (normalised, self._counter, issue)
        if len(self._heap) < self.max_issues:
            heapq.heappush(self._heap, entry)
        elif entry[0] > self._heap[0][0]:
            heapq.heapreplace(self._heap, entry)

    def compare_equal(
        self,
        name,
        code,
        actual,
        expected,
        tolerance,
        unit,
        element_type="",
        element_id=None,
        side=None,
        time_step=None,
        component="",
        message="",
    ):
        """Compare a value with a reference (`|actual - expected|`).

        Args:
            name: Family name, declared before.
            code: Stable code of a finding.
            actual: Observed value.
            expected: Reference value.
            tolerance: A `Tolerance` in `unit`.
            unit: Unit of both values.
            element_type: pandapower table or component.
            element_id: Original id.
            side: Branch end or None.
            time_step: Original time label or None.
            component: Quantity name.
            message: Optional text; a default is generated.
        """
        actual_value = float(actual)
        expected_value = float(expected)
        location = _location(element_type, element_id, side, time_step)
        if not (math.isfinite(actual_value) and math.isfinite(expected_value)):
            issue = ValidationIssue(
                code="NON_FINITE_VALUE",
                check=name,
                element_type=element_type,
                element_id=element_id,
                side=side,
                time_step=time_step,
                component=component,
                actual=actual_value,
                expected=expected_value,
                violation=math.inf,
                tolerance=0.0,
                unit=unit,
                message=(
                    f"{component} of {location} is not finite "
                    f"(actual={actual_value}, expected={expected_value})"
                ),
            )
            self._record(name, location, None, 0.0, issue)
            return
        violation = abs(actual_value - expected_value)
        allowed = tolerance.allowed(expected_value)
        if violation <= allowed:
            self._results[name].checked_count += 1
            return
        text = message
        if not text:
            text = (
                f"{component} of {location}: actual={actual_value:.9g} "
                f"{unit}, expected={expected_value:.9g} {unit}, violation="
                f"{violation:.3g} {unit} > tolerance {allowed:.3g} {unit}"
            )
        issue = ValidationIssue(
            code=code,
            check=name,
            element_type=element_type,
            element_id=element_id,
            side=side,
            time_step=time_step,
            component=component,
            actual=actual_value,
            expected=expected_value,
            violation=violation,
            tolerance=allowed,
            unit=unit,
            message=text,
        )
        self._record(name, location, violation, allowed, issue)

    def compare_bounds(
        self,
        name,
        code,
        actual,
        lower,
        upper,
        tolerance,
        unit,
        element_type="",
        element_id=None,
        side=None,
        time_step=None,
        component="",
        message="",
    ):
        """Check `lower <= actual <= upper`; either side may be None.

        Each existing side is judged on its own: the violation is
        `max(0, lower - actual)` and `max(0, actual - upper)`.

        Args:
            name: Family name, declared before.
            code: Stable code of a finding.
            actual: Observed value.
            lower: Lower limit or None.
            upper: Upper limit or None.
            tolerance: A `Tolerance` in `unit`; its relative part is applied
                to the limit that is violated.
            unit: Unit of all values.
            element_type: pandapower table or component.
            element_id: Original id.
            side: Branch end or None.
            time_step: Original time label or None.
            component: Quantity name.
            message: Optional text; a default is generated.
        """
        actual_value = float(actual)
        location = _location(element_type, element_id, side, time_step)
        if not math.isfinite(actual_value):
            issue = ValidationIssue(
                code="NON_FINITE_VALUE",
                check=name,
                element_type=element_type,
                element_id=element_id,
                side=side,
                time_step=time_step,
                component=component,
                actual=actual_value,
                lower=lower,
                upper=upper,
                violation=math.inf,
                tolerance=0.0,
                unit=unit,
                message=f"{component} of {location} is not finite",
            )
            self._record(name, location, None, 0.0, issue)
            return
        worst_violation = 0.0
        worst_allowed = 0.0
        if lower is not None and math.isfinite(float(lower)):
            violation = float(lower) - actual_value
            allowed = tolerance.allowed(lower)
            if violation > allowed and violation > worst_violation:
                worst_violation = violation
                worst_allowed = allowed
        if upper is not None and math.isfinite(float(upper)):
            violation = actual_value - float(upper)
            allowed = tolerance.allowed(upper)
            if violation > allowed and violation > worst_violation:
                worst_violation = violation
                worst_allowed = allowed
        if worst_violation <= 0.0:
            self._results[name].checked_count += 1
            return
        text = message
        if not text:
            text = (
                f"{component} of {location}: actual={actual_value:.9g} "
                f"{unit}, lower={lower}, upper={upper}, violation="
                f"{worst_violation:.3g} {unit} > tolerance "
                f"{worst_allowed:.3g} {unit}"
            )
        issue = ValidationIssue(
            code=code,
            check=name,
            element_type=element_type,
            element_id=element_id,
            side=side,
            time_step=time_step,
            component=component,
            actual=actual_value,
            lower=lower,
            upper=upper,
            violation=worst_violation,
            tolerance=worst_allowed,
            unit=unit,
            message=text,
        )
        self._record(name, location, worst_violation, worst_allowed, issue)

    def add_finding(
        self,
        name,
        code,
        message,
        element_type="",
        element_id=None,
        side=None,
        time_step=None,
        component="",
        severity=SEVERITY_ERROR,
        actual=None,
        violation=None,
        tolerance=None,
        unit="",
    ):
        """Record a finding that is not a two-sided numeric comparison.

        Used for missing ids, mismatched index sets and similar problems,
        and for warnings that carry a measured size. An error counts as one
        failed comparison.

        Args:
            name: Family name, declared before.
            code: Stable code.
            message: Readable sentence.
            element_type: pandapower table or component.
            element_id: Original id or None.
            side: Branch end or None.
            time_step: Original time label or None.
            component: Quantity name.
            severity: `"error"` or `"warning"`. A warning is stored but does
                not fail the family.
            actual: Measured value, if there is one.
            violation: Size of the finding in `unit`; infinite if None (a
                structural finding has no size).
            tolerance: Threshold the value was judged against, or None.
            unit: Unit of `actual`, `violation` and `tolerance`.
        """
        location = _location(element_type, element_id, side, time_step)
        if violation is None:
            violation = math.inf
        if tolerance is None:
            tolerance = 0.0
        issue = ValidationIssue(
            code=code,
            check=name,
            severity=severity,
            element_type=element_type,
            element_id=element_id,
            side=side,
            time_step=time_step,
            component=component,
            actual=actual,
            violation=violation,
            tolerance=tolerance,
            unit=unit,
            message=message,
        )
        if severity != SEVERITY_ERROR:
            self._results[name].checked_count += 1
            self._store_warning(issue)
            return
        self._record(name, location, None, 0.0, issue)

    def _store_warning(self, issue):
        """Keep a warning without counting it as a failed comparison."""
        if self.max_issues <= 0:
            return
        self._counter += 1
        entry = (-1.0, self._counter, issue)
        if len(self._heap) < self.max_issues:
            heapq.heappush(self._heap, entry)
        elif entry[0] > self._heap[0][0]:
            heapq.heapreplace(self._heap, entry)

    def count_checked(self, name, count=1):
        """Count comparisons that passed without being compared one by one.

        Args:
            name: Family name, declared before.
            count: Number of comparisons to add.
        """
        self._results[name].checked_count += int(count)

    def results(self):
        """Return the check results in declaration order.

        A family that expected nothing and compared nothing (a transformer
        check on a network without transformers) is reported as not
        applicable, not as a pass over zero comparisons.
        """
        results = []
        for name in self._order:
            result = self._results[name]
            nothing_to_check = (
                result.status == STATUS_PASS
                and result.expected_count == 0
                and result.checked_count == 0
            )
            if nothing_to_check:
                result.status = STATUS_NOT_APPLICABLE
                result.reason = "the model has no element of this kind"
            results.append(result)
        return results

    def sorted_issues(self):
        """Return the stored findings, worst (largest normalised) first."""
        entries = sorted(self._heap, key=lambda item: (-item[0], item[1]))
        return [entry[2] for entry in entries]


def _location(element_type, element_id, side, time_step):
    """Return a short text like `line=17 side=to t=43`."""
    parts = []
    if element_type:
        parts.append(f"{element_type}={element_id}")
    elif element_id is not None:
        parts.append(f"id={element_id}")
    if side is not None:
        parts.append(f"side={side}")
    if time_step is not None:
        parts.append(f"t={time_step}")
    return " ".join(parts)
