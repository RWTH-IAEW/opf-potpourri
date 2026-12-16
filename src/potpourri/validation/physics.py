# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Level `physical`: independent physics of every time step.

For each time step of the horizon the raw operating point is read
(`operating_point`), the branch flows and nodal balances are recomputed from
raw element data (`physics_ac`, `physics_dc`; no model equation, no model
flow variable as a set point) and compared with the model's flow variables
and with each other. Then the operating limits (`limits`), the device time
coupling (`device_checks`), the objective (`objective_check`) and the
export to `net.res_*` (`export_checks`) are checked.

Which physics is recomputed follows the formulation:

* **AC** (polar AC, `ACOPF`, `HC_ACOPF`, their multi-period forms): exact
  complex branch flows from voltages and angles, nodal P and Q balance.
* **DC**: lossless flows from angle differences in the model's declared
  `dc_convention`, nodal P balance. Q and voltage magnitudes are not
  checked (not applicable).
* **LPAC** (linearised AC): the model's flows are a *linear approximation*
  of the AC flows, so they are not compared with an exact AC computation.
  The nodal balance (exact in LPAC) and the limits are checked; the flow
  comparison is reported as not applicable.

Elements the independent checker does not model (`impedance`, `trafo3w`,
`dcline`, `ward`, `xward`, tap changers other than ratio) make the affected
family INCOMPLETE rather than being skipped silently.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Run the whole physical level | `run_physical_checks` |
| Which elements the checker cannot represent | `find_unsupported_elements` |
| Independent flows of one AC step | `check_ac_step` |
| Independent flows of one DC step | `check_dc_step` |
| Net injection per bus from the raw operating point | `bus_injections` |
"""

from potpourri.validation.core_support import (
    horizon_labels,
    scaled_power_tolerance,
)
from potpourri.validation.model_checks import formulation_trait
from potpourri.validation.operating_point import (
    caller_bus_label,
    read_operating_point,
    variable_value,
)
from potpourri.validation.physics_ac import (
    compute_bus_residuals,
    compute_line_flows,
    compute_shunt_consumption,
    shunt_rating_factor,
    compute_trafo_flows,
)
from potpourri.validation.physics_dc import (
    compute_dc_bus_residuals,
    compute_dc_line_flows,
    compute_dc_trafo_flows,
)
from potpourri.validation.report import LEVEL_PHYSICAL

#: Tables the independent checker cannot represent; a non-empty one with
#: in-service rows makes the physics INCOMPLETE.
UNSUPPORTED_TABLES = ("impedance", "trafo3w", "dcline", "ward", "xward")

FLOW_LINE = "physical_line_flows"
FLOW_TRAFO = "physical_trafo_flows"
BALANCE_P = "physical_bus_balance_p"
BALANCE_Q = "physical_bus_balance_q"
MAPPING = "physical_id_mapping"
SUPPORTED = "physical_supported_elements"


def find_unsupported_elements(tables):
    """List the in-service elements the independent checker cannot model.

    Args:
        tables: The copied input tables.

    Returns:
        A list of texts such as `"impedance: 3 in-service row(s)"`.
    """
    found = []
    for name in UNSUPPORTED_TABLES:
        table = tables.get(name)
        if table is None or len(table) == 0:
            continue
        if "in_service" in table.columns:
            count = int(table["in_service"].astype(bool).sum())
        else:
            count = len(table)
        if count > 0:
            found.append(f"{name}: {count} in-service row(s)")
    return found


def bus_injections(opf, point):
    """Net generation-positive injection per pandapower bus, MW and MVAr.

    Args:
        opf: The model object.
        point: An `OperatingPoint`.

    Returns:
        `(injection_mw, injection_mvar)` dicts keyed by bus label of the
        model network. Generators, sgens and flexible devices inject, loads
        consume. Shunts are not included (they are a voltage-dependent
        branch of the balance).
    """
    tables = opf._validation_inputs["tables"]
    injection_mw = {}
    injection_mvar = {}

    def add(bus, p_value, q_value):
        """Add an injection (MW, MVAr) to a bus."""
        injection_mw[int(bus)] = injection_mw.get(int(bus), 0.0) + p_value
        injection_mvar[int(bus)] = injection_mvar.get(int(bus), 0.0) + q_value

    for (kind, label), p_value in point.generator_mw.items():
        bus = tables[kind].at[label, "bus"]
        add(bus, p_value, point.generator_mvar.get((kind, label), 0.0))
    sgen_table = tables["sgen"]
    for position, p_value in point.sgen_mw.items():
        bus = sgen_table.at[position, "bus"]
        add(bus, p_value, point.sgen_mvar.get(position, 0.0))
    load_table = tables["load"]
    for label, p_value in point.load_mw.items():
        bus = load_table.at[label, "bus"]
        add(bus, -p_value, -point.load_mvar.get(label, 0.0))
    for bus, p_value in point.device_mw.items():
        add(bus, p_value, point.device_mvar.get(bus, 0.0))
    return injection_mw, injection_mvar


def read_controllable_positions(opf, tables, time_step):
    """Read controllable tap positions and shunt steps chosen by the model.

    Args:
        opf: The model object.
        tables: Input tables.
        time_step: Time label or None.

    Returns:
        `(tap_position, shunt_step)` dicts, empty if nothing is controllable.
    """
    taps = {}
    steps = {}
    model = opf.model
    if hasattr(model, "trafo_tap_position"):
        for label in tables["trafo"].index:
            value = variable_value(
                model, "trafo_tap_position", int(label), time_step
            )
            if value is not None:
                taps[int(label)] = value
    if hasattr(model, "shunt_step"):
        for label in tables["shunt"].index:
            value = variable_value(model, "shunt_step", int(label), time_step)
            if value is not None:
                steps[int(label)] = value
    return taps, steps


def _compare_branch_end(
    builder, family, code, kind, label, side, step, pairs, tolerance, unit
):
    """Compare model and independent values of one branch end."""
    for component, model_value, reference in pairs:
        builder.compare_equal(
            family,
            code,
            model_value,
            reference,
            tolerance,
            unit,
            element_type=kind,
            element_id=label,
            side=side,
            time_step=step,
            component=component,
        )


def check_ac_step(opf, builder, point, tables, f_hz, notes_state):
    """Independent AC flows and nodal balance of one time step.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        point: The `OperatingPoint` of the step.
        tables: Input tables.
        f_hz: System frequency, Hz.
        notes_state: Dict that collects `unsupported` family reasons.

    Returns:
        A dict with the independent branch flows
        (`{"line": ..., "trafo": ...}`) for the limit checks, or None if the
        step could not be computed.
    """
    base_mva = float(opf._validation_inputs["sn_mva"])
    tolerance_mw = scaled_power_tolerance(builder.tolerances, base_mva)
    tap_position, shunt_step = read_controllable_positions(
        opf, tables, point.time_step
    )
    line_flows = compute_line_flows(
        tables, f_hz, point.bus_vm_pu, point.bus_angle_rad
    )
    try:
        trafo_flows = compute_trafo_flows(
            tables, point.bus_vm_pu, point.bus_angle_rad, tap_position
        )
    except NotImplementedError as error:
        notes_state["trafo"] = str(error)
        trafo_flows = {}
    step = point.time_step
    for label, flow in line_flows.items():
        model_power = point.line_power.get(label)
        if model_power is None:
            continue
        _compare_branch_end(
            builder,
            FLOW_LINE,
            "LINE_FLOW_MISMATCH",
            "line",
            label,
            "from",
            step,
            [
                ("p_mw", model_power.from_mw, flow.from_mw),
                ("q_mvar", model_power.from_mvar, flow.from_mvar),
            ],
            tolerance_mw,
            "MW/MVAr",
        )
        _compare_branch_end(
            builder,
            FLOW_LINE,
            "LINE_FLOW_MISMATCH",
            "line",
            label,
            "to",
            step,
            [
                ("p_mw", model_power.to_mw, flow.to_mw),
                ("q_mvar", model_power.to_mvar, flow.to_mvar),
            ],
            tolerance_mw,
            "MW/MVAr",
        )
    for label, flow in trafo_flows.items():
        model_power = point.trafo_power.get(label)
        if model_power is None:
            continue
        _compare_branch_end(
            builder,
            FLOW_TRAFO,
            "TRAFO_FLOW_MISMATCH",
            "trafo",
            label,
            "hv",
            step,
            [
                ("p_mw", model_power.from_mw, flow.from_mw),
                ("q_mvar", model_power.from_mvar, flow.from_mvar),
            ],
            tolerance_mw,
            "MW/MVAr",
        )
        _compare_branch_end(
            builder,
            FLOW_TRAFO,
            "TRAFO_FLOW_MISMATCH",
            "trafo",
            label,
            "lv",
            step,
            [
                ("p_mw", model_power.to_mw, flow.to_mw),
                ("q_mvar", model_power.to_mvar, flow.to_mvar),
            ],
            tolerance_mw,
            "MW/MVAr",
        )
    injection_mw, injection_mvar = bus_injections(opf, point)
    shunts = compute_shunt_consumption(tables, point.bus_vm_pu, shunt_step)
    residuals = compute_bus_residuals(
        point.bus_vm_pu.keys(),
        list(line_flows.values()) + list(trafo_flows.values()),
        injection_mw,
        injection_mvar,
        shunts,
    )
    for bus, (residual_mw, residual_mvar) in residuals.items():
        label = caller_bus_label(opf, bus)
        builder.compare_equal(
            BALANCE_P,
            "BUS_BALANCE_P",
            residual_mw,
            0.0,
            tolerance_mw,
            "MW",
            element_type="bus",
            element_id=label,
            time_step=step,
            component="p_mw residual",
        )
        builder.compare_equal(
            BALANCE_Q,
            "BUS_BALANCE_Q",
            residual_mvar,
            0.0,
            tolerance_mw,
            "MVAr",
            element_type="bus",
            element_id=label,
            time_step=step,
            component="q_mvar residual",
        )
    return {"line": line_flows, "trafo": trafo_flows}


def check_dc_step(opf, builder, point, tables, convention):
    """Independent DC flows and active power balance of one time step.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        point: The `OperatingPoint` of the step.
        tables: Input tables.
        convention: The model's `dc_convention`.

    Returns:
        A dict with the independent flows for the limit checks.
    """
    base_mva = float(opf._validation_inputs["sn_mva"])
    tolerance_mw = scaled_power_tolerance(builder.tolerances, base_mva)
    line_flows = compute_dc_line_flows(tables, point.bus_angle_rad, convention)
    trafo_flows = compute_dc_trafo_flows(
        tables, point.bus_angle_rad, convention
    )
    step = point.time_step
    for label, flow in line_flows.items():
        model_power = point.line_power.get(label)
        if model_power is None:
            continue
        _compare_branch_end(
            builder,
            FLOW_LINE,
            "LINE_FLOW_MISMATCH",
            "line",
            label,
            "from",
            step,
            [("p_mw", model_power.from_mw, flow.from_mw)],
            tolerance_mw,
            "MW",
        )
        _compare_branch_end(
            builder,
            FLOW_LINE,
            "LINE_FLOW_MISMATCH",
            "line",
            label,
            "to",
            step,
            [("p_mw", model_power.to_mw, flow.to_mw)],
            tolerance_mw,
            "MW",
        )
    for label, flow in trafo_flows.items():
        model_power = point.trafo_power.get(label)
        if model_power is None:
            continue
        _compare_branch_end(
            builder,
            FLOW_TRAFO,
            "TRAFO_FLOW_MISMATCH",
            "trafo",
            label,
            "hv",
            step,
            [("p_mw", model_power.from_mw, flow.from_mw)],
            tolerance_mw,
            "MW",
        )
        _compare_branch_end(
            builder,
            FLOW_TRAFO,
            "TRAFO_FLOW_MISMATCH",
            "trafo",
            label,
            "lv",
            step,
            [("p_mw", model_power.to_mw, flow.to_mw)],
            tolerance_mw,
            "MW",
        )
    injection_mw, _ = bus_injections(opf, point)
    shunt_mw = {}
    shunt_table = tables["shunt"]
    for label, shunt in shunt_table.iterrows():
        if bool(shunt["in_service"]):
            bus = int(shunt["bus"])
            rating_factor = shunt_rating_factor(tables, shunt, bus)
            shunt_mw[bus] = (
                shunt_mw.get(bus, 0.0)
                + float(shunt["p_mw"]) * float(shunt["step"]) * rating_factor
            )
    residuals = compute_dc_bus_residuals(
        point.bus_angle_rad.keys(),
        list(line_flows.values()) + list(trafo_flows.values()),
        injection_mw,
        shunt_mw,
    )
    for bus, residual_mw in residuals.items():
        builder.compare_equal(
            BALANCE_P,
            "BUS_BALANCE_P",
            residual_mw,
            0.0,
            tolerance_mw,
            "MW",
            element_type="bus",
            element_id=caller_bus_label(opf, bus),
            time_step=step,
            component="p_mw residual",
        )
    return {"line": line_flows, "trafo": trafo_flows}


def _declare_families(opf, builder, is_ac, trait):
    """Declare the physical check families and their expected counts."""
    tables = opf._validation_inputs["tables"]
    labels = horizon_labels(opf)
    steps = len(labels)
    unit_flow = "MW/MVAr" if is_ac else "MW"
    builder.declare_check(
        FLOW_LINE,
        "line end flows of the model equal an independent recomputation "
        "from raw line data and bus voltages/angles",
        unit=unit_flow,
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        FLOW_TRAFO,
        "transformer end flows of the model equal an independent "
        "recomputation from rating-plate data",
        unit=unit_flow,
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        BALANCE_P,
        "active power balance of every bus from the raw injections and the "
        "independently computed branch flows",
        unit="MW",
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        BALANCE_Q,
        "reactive power balance of every bus (AC only)",
        unit="MVAr",
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        MAPPING,
        "model indices map to network elements (generator rows, buses)",
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        SUPPORTED,
        "every in-service element type can be represented by the "
        "independent checker",
        level=LEVEL_PHYSICAL,
    )
    line_count = int(tables["line"]["in_service"].astype(bool).sum())
    trafo_count = int(tables["trafo"]["in_service"].astype(bool).sum())
    bus_count = len(tables["bus"])
    components = 2 if is_ac else 1
    builder.expect(FLOW_LINE, line_count * 2 * components * steps)
    builder.expect(FLOW_TRAFO, trafo_count * 2 * components * steps)
    builder.expect(BALANCE_P, bus_count * steps)
    builder.expect(MAPPING, steps)
    builder.expect(SUPPORTED, 1)
    if is_ac:
        builder.expect(BALANCE_Q, bus_count * steps)
    else:
        builder.mark_not_applicable(
            BALANCE_Q, "DC power flow has no reactive power"
        )
    if trait == "lpac":
        builder.mark_not_applicable(
            FLOW_LINE,
            "LPAC flows are a linear approximation of the AC flows; they "
            "are not compared with an exact AC computation",
        )
        builder.mark_not_applicable(
            FLOW_TRAFO,
            "LPAC flows are a linear approximation of the AC flows",
        )


def run_physical_checks(opf, builder, record, coverage, notes):
    """Run all checks of the level `physical` over the whole horizon.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        record: The `SolveRecord` or None.
        coverage: The `CoverageSummary`, updated in place.
        notes: List that receives caveats.
    """
    from potpourri.validation import device_checks, export_checks, limits
    from potpourri.validation import objective_check

    tables = opf._validation_inputs["tables"]
    f_hz = float(opf._validation_inputs["f_hz"])
    trait = formulation_trait(opf)
    is_ac = trait in ("ac", "lpac") and hasattr(opf.model, "qLfrom")
    _declare_families(opf, builder, is_ac and trait == "ac", trait)
    limits.declare_limit_checks(opf, builder, trait)
    is_exact_ac = trait == "ac"
    unsupported = find_unsupported_elements(tables)
    if unsupported:
        builder.mark_incomplete(
            SUPPORTED,
            "no independent physics for: " + "; ".join(unsupported),
        )
    else:
        builder.count_checked(SUPPORTED)
    convention = getattr(opf, "dc_convention", "matpower")
    state = {}
    labels = horizon_labels(opf)
    coverage.physics_steps_checked = list(labels)
    independent_flows = {}
    for step in labels:
        point = read_operating_point(opf, step)
        builder.count_checked(MAPPING)
        for problem in point.problems:
            builder.add_finding(
                MAPPING,
                "ID_MAPPING_PROBLEM",
                problem,
                time_step=step,
            )
        flows = None
        if is_exact_ac:
            flows = check_ac_step(opf, builder, point, tables, f_hz, state)
        elif trait == "dc":
            flows = check_dc_step(opf, builder, point, tables, convention)
        else:
            flows = _lpac_balance_only(opf, builder, point, tables)
        independent_flows[step] = flows
        limits.check_step_limits(opf, builder, point, tables, flows, trait)
    if "trafo" in state:
        builder.mark_incomplete(
            FLOW_TRAFO, "transformer type not supported: " + state["trafo"]
        )
    device_checks.check_devices(opf, builder)
    objective_check.check_objective(opf, builder)
    export_checks.check_export(opf, builder, record, coverage)


def _lpac_balance_only(opf, builder, point, tables):
    """Nodal balance for LPAC from the model's own flows.

    LPAC's nodal balance is exact; its flows are not an AC solution, so the
    balance uses the model flows as given.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        point: The `OperatingPoint`.
        tables: Input tables.

    Returns:
        None: no independent flows exist for the limit checks.
    """
    base_mva = float(opf._validation_inputs["sn_mva"])
    tolerance_mw = scaled_power_tolerance(builder.tolerances, base_mva)
    injection_mw, injection_mvar = bus_injections(opf, point)
    shunt = compute_shunt_consumption(tables, point.bus_vm_pu)
    residual = {}
    for bus in point.bus_angle_rad:
        residual[bus] = [
            injection_mw.get(bus, 0.0),
            injection_mvar.get(bus, 0.0),
        ]
    for label, power in point.line_power.items():
        line = tables["line"].loc[label]
        for bus, p_value, q_value in (
            (int(line["from_bus"]), power.from_mw, power.from_mvar),
            (int(line["to_bus"]), power.to_mw, power.to_mvar),
        ):
            residual[bus][0] -= p_value
            residual[bus][1] -= q_value
    for label, power in point.trafo_power.items():
        trafo = tables["trafo"].loc[label]
        for bus, p_value, q_value in (
            (int(trafo["hv_bus"]), power.from_mw, power.from_mvar),
            (int(trafo["lv_bus"]), power.to_mw, power.to_mvar),
        ):
            residual[bus][0] -= p_value
            residual[bus][1] -= q_value
    for bus, (p_value, q_value) in shunt.items():
        residual[bus][0] -= p_value
        residual[bus][1] -= q_value
    for bus, (residual_mw, residual_mvar) in residual.items():
        label = caller_bus_label(opf, bus)
        builder.compare_equal(
            BALANCE_P,
            "BUS_BALANCE_P",
            residual_mw,
            0.0,
            tolerance_mw,
            "MW",
            element_type="bus",
            element_id=label,
            time_step=point.time_step,
            component="p_mw residual",
        )
        builder.compare_equal(
            BALANCE_Q,
            "BUS_BALANCE_Q",
            residual_mvar,
            0.0,
            tolerance_mw,
            "MVAr",
            element_type="bus",
            element_id=label,
            time_step=point.time_step,
            component="q_mvar residual",
        )
    return None
