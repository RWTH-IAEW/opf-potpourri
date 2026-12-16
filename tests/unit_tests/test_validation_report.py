# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""The report layer of `validate_solution`, without any solver.

Covered: tolerances (accepted, rejected, below / at / above the threshold),
aggregation when the detail list is truncated, the JSON contract, the stable
DataFrame schema, N/A versus INCOMPLETE, FAIL together with incomplete
coverage, and the exception.
"""

import json

import numpy as np
import pytest

from potpourri.validation import (
    SolutionValidationError,
    Tolerance,
    ValidationTolerances,
)
from potpourri.validation.core import _derive_status
from potpourri.validation.report import (
    ISSUE_COLUMNS,
    STATUS_FAIL,
    STATUS_INCOMPLETE,
    STATUS_PASS,
    CoverageSummary,
    ReportBuilder,
    SolverEvidence,
    ValidationReport,
)

FAMILY = "unit_test_family"


def _builder(max_issues=100):
    builder = ReportBuilder(ValidationTolerances(), max_issues)
    builder.declare_check(FAMILY, "a test family", unit="MW")
    return builder


def _finished_report(builder):
    report = ValidationReport(
        solver=SolverEvidence(), coverage=CoverageSummary()
    )
    report.checks = builder.results()
    report.issues = builder.sorted_issues()
    report.issue_total = builder.issue_total
    report.status = _derive_status(report.checks)
    return report


def test_tolerance_rejects_negative_and_non_finite_values():
    with pytest.raises(ValueError):
        Tolerance(-1.0)
    with pytest.raises(ValueError):
        Tolerance(float("nan"))
    with pytest.raises(ValueError):
        Tolerance(1e-6, float("inf"))
    with pytest.raises(ValueError):
        ValidationTolerances(voltage_pu=0.1)


def test_a_value_just_below_at_and_above_the_threshold():
    tolerance = Tolerance(1e-3, 0.0)
    builder = _builder()
    builder.expect(FAMILY, 3)
    unit = "MW"
    builder.compare_equal(
        FAMILY, "T", 1.0 + 0.9e-3, 1.0, tolerance, unit, element_id=1
    )
    builder.compare_equal(
        FAMILY, "T", 1.0 + 1.0e-3, 1.0, tolerance, unit, element_id=2
    )
    builder.compare_equal(
        FAMILY, "T", 1.0 + 1.1e-3, 1.0, tolerance, unit, element_id=3
    )
    # exactly at the threshold counts as within it; only one is a violation
    assert builder.issue_total == 1
    assert builder.sorted_issues()[0].element_id == 3


def test_each_bound_side_is_judged_on_its_own():
    builder = _builder()
    tolerance = Tolerance(1e-6, 0.0)
    builder.compare_bounds(
        FAMILY, "LOW", 0.5, 1.0, None, tolerance, "MW", element_id=1
    )
    builder.compare_bounds(
        FAMILY, "HIGH", 2.0, None, 1.0, tolerance, "MW", element_id=2
    )
    builder.compare_bounds(
        FAMILY, "OK", 1.0, 1.0, 1.0, tolerance, "MW", element_id=3
    )
    issues = builder.sorted_issues()
    assert [issue.element_id for issue in issues] == [2, 1]
    low = [issue for issue in issues if issue.element_id == 1][0]
    assert low.violation == pytest.approx(0.5)
    assert low.lower == 1.0
    assert low.upper is None


def test_nan_is_a_failed_comparison_never_a_pass():
    builder = _builder()
    builder.expect(FAMILY, 1)
    builder.compare_equal(
        FAMILY, "T", float("nan"), 1.0, Tolerance(1.0), "MW", element_id=7
    )
    assert builder.issue_total == 1
    assert builder.sorted_issues()[0].code == "NON_FINITE_VALUE"


def test_max_issues_limits_details_but_not_the_totals():
    builder = _builder(max_issues=0)
    builder.expect(FAMILY, 50)
    for index in range(50):
        builder.compare_equal(
            FAMILY,
            "T",
            10.0 + index,
            0.0,
            Tolerance(1e-6),
            "MW",
            element_id=index,
        )
    assert builder.sorted_issues() == []
    result = builder.results()[0]
    assert result.violation_count == 50
    assert result.worst_violation == pytest.approx(59.0)
    assert result.worst_location != ""


def test_truncated_list_keeps_the_worst_findings():
    builder = _builder(max_issues=3)
    for index in range(10):
        builder.compare_equal(
            FAMILY,
            "T",
            float(index),
            0.0,
            Tolerance(1e-6),
            "MW",
            element_id=index,
        )
    kept = [issue.element_id for issue in builder.sorted_issues()]
    assert kept == [9, 8, 7]
    assert builder.issue_total == 9


def test_fewer_comparisons_than_expected_is_incomplete_not_pass():
    builder = _builder()
    builder.expect(FAMILY, 5)
    builder.compare_equal(
        FAMILY, "T", 1.0, 1.0, Tolerance(1e-6), "MW", element_id=1
    )
    assert _derive_status(builder.results()) == STATUS_INCOMPLETE


def test_an_empty_programme_can_never_pass():
    builder = _builder()
    assert _derive_status(builder.results()) == STATUS_INCOMPLETE
    builder_n_a = _builder()
    builder_n_a.mark_not_applicable(FAMILY, "nothing to check")
    assert _derive_status(builder_n_a.results()) == STATUS_INCOMPLETE


def test_not_applicable_does_not_block_a_pass():
    builder = _builder()
    builder.declare_check("other_family", "another family")
    builder.expect(FAMILY, 1)
    builder.compare_equal(
        FAMILY, "T", 1.0, 1.0, Tolerance(1e-6), "MW", element_id=1
    )
    builder.mark_not_applicable("other_family", "no such element")
    assert _derive_status(builder.results()) == STATUS_PASS


def test_fail_wins_over_incomplete_and_both_are_reported():
    builder = _builder()
    builder.declare_check("incomplete_family", "cannot be checked")
    builder.expect(FAMILY, 1)
    builder.compare_equal(
        FAMILY, "T", 2.0, 1.0, Tolerance(1e-6), "MW", element_id=1
    )
    builder.expect("incomplete_family", 1)
    builder.mark_incomplete("incomplete_family", "no data")
    results = builder.results()
    assert _derive_status(results) == STATUS_FAIL
    statuses = {result.name: result.status for result in results}
    assert statuses[FAMILY] == STATUS_FAIL
    assert statuses["incomplete_family"] == STATUS_INCOMPLETE


def test_json_contract_without_nan_and_with_numpy_ids():
    builder = _builder()
    builder.expect(FAMILY, 2)
    builder.compare_equal(
        FAMILY,
        "T",
        float("inf"),
        1.0,
        Tolerance(1e-6),
        "MW",
        element_id=np.int64(4),
        time_step=np.int64(2),
    )
    builder.compare_equal(
        FAMILY,
        "T",
        3.0,
        1.0,
        Tolerance(1e-6),
        "MW",
        element_id=np.int64(5),
        time_step=np.int64(2),
    )
    report = _finished_report(builder)
    text = json.dumps(report.to_dict(), allow_nan=False)
    assert "NaN" not in text
    assert "Infinity" not in text
    assert json.loads(text)["status"] == STATUS_FAIL


def test_dataframe_has_a_stable_schema_even_when_empty():
    report = _finished_report(_builder())
    frame = report.to_dataframe()
    assert len(frame) == 0
    assert list(frame.columns) == list(ISSUE_COLUMNS)
    builder = _builder()
    builder.compare_equal(
        FAMILY, "T", 3.0, 1.0, Tolerance(1e-6), "MW", element_id=5
    )
    filled = _finished_report(builder).to_dataframe()
    assert list(filled.columns) == list(ISSUE_COLUMNS)
    assert len(filled) == 1


def test_report_refuses_an_implicit_truth_test():
    report = _finished_report(_builder())
    with pytest.raises(TypeError):
        bool(report)


def test_raise_for_status_carries_the_report():
    builder = _builder()
    builder.expect(FAMILY, 1)
    builder.compare_equal(
        FAMILY, "T", 3.0, 1.0, Tolerance(1e-6), "MW", element_id=5
    )
    report = _finished_report(builder)
    with pytest.raises(SolutionValidationError) as caught:
        report.raise_for_status()
    assert caught.value.report is report
    passing = _builder()
    passing.expect(FAMILY, 1)
    passing.compare_equal(
        FAMILY, "T", 1.0, 1.0, Tolerance(1e-6), "MW", element_id=1
    )
    _finished_report(passing).raise_for_status()
    incomplete = _finished_report(_builder())
    with pytest.raises(SolutionValidationError):
        incomplete.raise_for_status()
