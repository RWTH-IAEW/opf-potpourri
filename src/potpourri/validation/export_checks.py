# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Compare the tables the user reads (`net.res_*`) with the raw variables.

Only the time step that was actually exported is covered: a single-period
model exports its one step, a multi-period model the step written by
`solve(to_net=...)` or by the last `map_to_net(t)`. The other steps are
checked on the raw variables by the physical level.

The check **never calls `map_to_net`** and does not repair a table: it reads
`opf.net.res_*` as it is. Sign conventions of pandapower results (as measured
with `pandapower.runpp`): `ext_grid`, `gen` and `sgen` results are
generation-positive, `load` consumption-positive, line and trafo powers flow
into the element at the named end.

Outcome rules:

* no export of this solve and `to_net=False` was requested: not applicable;
* an export was expected but no export record belongs to this solve:
  INCOMPLETE (a stale table is never evidence);
* a cell differs from the raw variable beyond the export tolerance: FAIL
  with the original element id, column and time step.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Run the export check | `check_export` |
| Compare one table column with raw values | `compare_column` |
"""

import math

import pandas as pd

from potpourri.validation.operating_point import (
    caller_bus_label,
    caller_sgen_label,
    read_operating_point,
)
from potpourri.validation.report import LEVEL_PHYSICAL

EXPORT_VALUES = "export_values"


def compare_column(
    builder,
    table_name,
    column,
    element_type,
    expected_by_label,
    table,
    time_step,
    tolerance,
    unit,
    reported_label_of=None,
):
    """Compare one `res_*` column with the raw values.

    Args:
        builder: The `ReportBuilder`.
        table_name: Name of the result table, for the message.
        column: Column name.
        element_type: Element kind for the issue.
        expected_by_label: `{label: raw value}` from the raw variables.
        table: The `net.res_*` DataFrame (as the user reads it).
        time_step: Exported time label or None.
        tolerance: A `Tolerance` in the column's unit.
        unit: Unit text.
        reported_label_of: Optional `{table row label: label to report}`,
            used for buses: `res_bus` is indexed by the model's bus
            numbers, the report names the caller's bus label.
    """
    if reported_label_of is None:
        reported_label_of = {}
    if column not in table.columns:
        builder.add_finding(
            EXPORT_VALUES,
            "EXPORT_COLUMN_MISSING",
            f"{table_name} has no column '{column}'",
            element_type=element_type,
            time_step=time_step,
            component=f"{table_name}.{column}",
        )
        return
    for label, expected in expected_by_label.items():
        reported = reported_label_of.get(label, label)
        if label not in table.index:
            builder.add_finding(
                EXPORT_VALUES,
                "EXPORT_ROW_MISSING",
                f"{table_name} has no row {label} for "
                f"{element_type} {reported}",
                element_type=element_type,
                element_id=reported,
                time_step=time_step,
                component=f"{table_name}.{column}",
            )
            continue
        shown = table.at[label, column]
        if pd.isna(shown):
            builder.add_finding(
                EXPORT_VALUES,
                "EXPORT_VALUE_NAN",
                f"{table_name}.{column} of {element_type} {reported} is NaN",
                element_type=element_type,
                element_id=reported,
                time_step=time_step,
                component=f"{table_name}.{column}",
            )
            continue
        builder.compare_equal(
            EXPORT_VALUES,
            "EXPORT_MISMATCH",
            float(shown),
            expected,
            tolerance,
            unit,
            element_type=element_type,
            element_id=reported,
            time_step=time_step,
            component=f"{table_name}.{column}",
        )


def _expected_count(point, is_ac):
    """Number of cell comparisons the export check will make."""
    count = 0
    count += len(point.bus_angle_rad)
    if is_ac:
        count += len(point.bus_vm_pu)
    count += len(point.line_power) * (4 if is_ac else 2)
    count += len(point.trafo_power) * (4 if is_ac else 2)
    count += len(point.load_mw) * (2 if is_ac else 1)
    count += len(point.sgen_mw) * (2 if is_ac else 1)
    count += len(point.generator_mw)
    if is_ac:
        for element, _ in point.generator_mvar:
            if element == "ext_grid":
                count += 1
    return count


def check_export(opf, builder, record, coverage):
    """Compare the exported `net.res_*` tables with the raw point.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        record: The `SolveRecord` or None.
        coverage: The `CoverageSummary`, updated in place.
    """
    builder.declare_check(
        EXPORT_VALUES,
        "values in net.res_* equal the raw variables of the exported step",
        level=LEVEL_PHYSICAL,
    )
    export = getattr(opf, "_validation_export", None)
    solve_id = 0
    requested = None
    if record is not None:
        solve_id = record.solve_id
        requested = record.export_requested
    if export is None or export.solve_id != solve_id:
        if requested is False or requested is None:
            builder.mark_not_applicable(
                EXPORT_VALUES, "no export requested (to_net=False)"
            )
            return
        builder.expect(EXPORT_VALUES, 1)
        builder.mark_incomplete(
            EXPORT_VALUES,
            "an export was requested but no export of this solve was "
            "recorded; net.res_* may be stale",
        )
        return
    coverage.export_time_step = export.time_step
    coverage.export_checked = True
    point = read_operating_point(opf, export.time_step)
    is_ac = point.is_ac
    builder.expect(EXPORT_VALUES, _expected_count(point, is_ac))
    export_tolerance = builder.tolerances.export
    net = opf.net
    step = export.time_step
    _check_buses(opf, builder, net, point, is_ac, step, export_tolerance)
    _check_branches(builder, net, point, is_ac, step, export_tolerance)
    _check_injections(opf, builder, net, point, is_ac, step, export_tolerance)


def _check_buses(opf, builder, net, point, is_ac, step, tolerance):
    """Bus voltage magnitude and angle.

    `res_bus` is indexed by the caller's bus labels (the lowest label of a
    group of fused buses), so the expected values are keyed the same way.
    """
    angles_degree = {}
    for bus, angle in point.bus_angle_rad.items():
        caller_label = caller_bus_label(opf, bus)
        angles_degree[caller_label] = math.degrees(angle)
    compare_column(
        builder,
        "res_bus",
        "va_degree",
        "bus",
        angles_degree,
        net.res_bus,
        step,
        tolerance,
        "degree",
    )
    if is_ac:
        voltages_pu = {}
        for bus, voltage_pu in point.bus_vm_pu.items():
            caller_label = caller_bus_label(opf, bus)
            voltages_pu[caller_label] = voltage_pu
        compare_column(
            builder,
            "res_bus",
            "vm_pu",
            "bus",
            voltages_pu,
            net.res_bus,
            step,
            tolerance,
            "p.u.",
        )


def _check_branches(builder, net, point, is_ac, step, tolerance):
    """Line and transformer end powers."""
    columns = [
        ("p_from_mw", "from_mw"),
        ("p_to_mw", "to_mw"),
    ]
    if is_ac:
        columns += [("q_from_mvar", "from_mvar"), ("q_to_mvar", "to_mvar")]
    for column, attribute in columns:
        expected = {}
        for label, power in point.line_power.items():
            expected[label] = getattr(power, attribute)
        compare_column(
            builder,
            "res_line",
            column,
            "line",
            expected,
            net.res_line,
            step,
            tolerance,
            "MW/MVAr",
        )
    trafo_columns = [("p_hv_mw", "from_mw"), ("p_lv_mw", "to_mw")]
    if is_ac:
        trafo_columns += [
            ("q_hv_mvar", "from_mvar"),
            ("q_lv_mvar", "to_mvar"),
        ]
    for column, attribute in trafo_columns:
        expected = {}
        for label, power in point.trafo_power.items():
            expected[label] = getattr(power, attribute)
        compare_column(
            builder,
            "res_trafo",
            column,
            "trafo",
            expected,
            net.res_trafo,
            step,
            tolerance,
            "MW/MVAr",
        )


def _check_injections(opf, builder, net, point, is_ac, step, tolerance):
    """Loads, sgens and generators."""
    compare_column(
        builder,
        "res_load",
        "p_mw",
        "load",
        point.load_mw,
        net.res_load,
        step,
        tolerance,
        "MW",
    )
    sgen_p = {}
    sgen_q = {}
    for position, value in point.sgen_mw.items():
        label = caller_sgen_label(opf, position)
        sgen_p[label] = value
        if position in point.sgen_mvar:
            sgen_q[label] = point.sgen_mvar[position]
    compare_column(
        builder,
        "res_sgen",
        "p_mw",
        "sgen",
        sgen_p,
        net.res_sgen,
        step,
        tolerance,
        "MW",
    )
    if is_ac:
        compare_column(
            builder,
            "res_load",
            "q_mvar",
            "load",
            point.load_mvar,
            net.res_load,
            step,
            tolerance,
            "MVAr",
        )
        compare_column(
            builder,
            "res_sgen",
            "q_mvar",
            "sgen",
            sgen_q,
            net.res_sgen,
            step,
            tolerance,
            "MVAr",
        )
    for kind, table in (
        ("ext_grid", net.res_ext_grid),
        ("gen", net.res_gen),
    ):
        expected_p = {}
        expected_q = {}
        for (element, label), value in point.generator_mw.items():
            if element != kind:
                continue
            expected_p[label] = value
            if (element, label) in point.generator_mvar:
                expected_q[label] = point.generator_mvar[(element, label)]
        compare_column(
            builder,
            f"res_{kind}",
            "p_mw",
            kind,
            expected_p,
            table,
            step,
            tolerance,
            "MW",
        )
        if is_ac and kind == "ext_grid":
            compare_column(
                builder,
                f"res_{kind}",
                "q_mvar",
                kind,
                expected_q,
                table,
                step,
                tolerance,
                "MVAr",
            )
