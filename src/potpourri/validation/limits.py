# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Operating limits of one time step, judged on the independent physics.

The limits come from the **input tables** (copied at construction) and the
declared model options, not from the model's own limit constraints, so a
limit that the model forgot to impose is still found:

* `limit_voltage`: `min_vm_pu <= |V| <= max_vm_pu` (defaults 0.9 and
  1.1; a stricter generator limit wins). Source: bus and gen tables.
* `limit_line_thermal`: at each end. Mode `current`:
  `I_kA <= loading/100 * max_i_ka * df * parallel`. Mode `mva`:
  `|S| <= sqrt(3) * vn_kV` times that. Source: line table and the model
  option `thermal_limit_mode`.
* `limit_trafo_thermal`: at each end. Mode `current`:
  `I_kA <= loading/100 * sn_mva * df * parallel / (sqrt(3) * vn_bus_kV)`.
  Mode `mva`: `|S| <= loading/100 * sn_mva * df * parallel`. Source: trafo
  table.
* `limit_generator_p` and `limit_generator_q`: `min_p_mw..max_p_mw` and
  `min_q_mvar..max_q_mvar` of ext_grid and gen; a non-controllable gen
  equals its `p_mw`. Source: ext_grid and gen tables.
* `limit_setpoint_p` and `limit_setpoint_q`: a non-controllable load or
  sgen equals its set point, a controllable one stays inside its bounds.
  Source: the model parameters `PD, QD, PsG, QsG, PDmin, ...`. Profile
  values are not in the tables, so this is shared data.
* `limit_inverter`: `P^2 + Q^2 <= S_inv^2` of sgens with a converter
  rating. Source: the model parameter `S_inv` (shared).

A DC model has no voltage, reactive or current limits: those families are
not applicable. For DC the thermal limit is the active power against the MVA
rating; for LPAC the model flows are used (no exact AC flows exist).

Reading guide
-------------
| Question | Function |
| --- | --- |
| Declare the limit families and expected counts | `declare_limit_checks` |
| Check all limits of one time step | `check_step_limits` |
| Voltage limits of a bus | `voltage_limits_of_bus` |
| Rated current / power of a line or trafo | `line_rating`, `trafo_rating` |
"""

import math

import pandas as pd
import pyomo.environ as pyo

from potpourri.validation.core_support import (
    horizon_labels,
    scaled_power_tolerance,
)
from potpourri.validation.operating_point import (
    caller_bus_label,
    caller_sgen_label,
)
from potpourri.validation.report import LEVEL_PHYSICAL

VOLTAGE = "limit_voltage"
LINE_THERMAL = "limit_line_thermal"
TRAFO_THERMAL = "limit_trafo_thermal"
GENERATOR_P = "limit_generator_p"
GENERATOR_Q = "limit_generator_q"
SETPOINT_P = "limit_setpoint_p"
SETPOINT_Q = "limit_setpoint_q"
INVERTER = "limit_inverter"

DEFAULT_MIN_VM_PU = 0.9
DEFAULT_MAX_VM_PU = 1.1


def _loading_fraction(table, label):
    """Return `max_loading_percent / 100`, 1.0 if absent or NaN."""
    if "max_loading_percent" not in table.columns:
        return 1.0
    value = table.at[label, "max_loading_percent"]
    if pd.isna(value):
        return 1.0
    return float(value) / 100.0


def line_rating(tables, label):
    """Return the thermal rating of a line as `(current_ka, power_mva)`.

    Args:
        tables: Input tables.
        label: Line label.

    Returns:
        `(I_max, S_max)` in kA and MVA, with
        `I_max = loading * max_i_ka * df * parallel` and
        `S_max = sqrt(3) * vn_from_kV * I_max`.
    """
    line = tables["line"].loc[label]
    current_ka = (
        _loading_fraction(tables["line"], label)
        * float(line["max_i_ka"])
        * float(line["df"])
        * float(line["parallel"])
    )
    nominal_kv = float(tables["bus"].at[int(line["from_bus"]), "vn_kv"])
    return current_ka, math.sqrt(3.0) * nominal_kv * current_ka


def trafo_rating(tables, label):
    """Return the thermal rating of a transformer as MVA.

    Args:
        tables: Input tables.
        label: Trafo label.

    Returns:
        `loading * sn_mva * df * parallel` in MVA.
    """
    trafo = tables["trafo"].loc[label]
    return (
        _loading_fraction(tables["trafo"], label)
        * float(trafo["sn_mva"])
        * float(trafo["df"])
        * float(trafo["parallel"])
    )


def voltage_limits_of_bus(tables, bus):
    """Return the effective voltage limits of a bus, p.u.

    Bus limits default to 0.9 / 1.1. A generator on the bus with a stricter
    limit tightens it (the model documents the same rule).

    Args:
        tables: Input tables.
        bus: Bus label.

    Returns:
        `(lower_pu, upper_pu)`.
    """
    bus_table = tables["bus"]
    lower = DEFAULT_MIN_VM_PU
    upper = DEFAULT_MAX_VM_PU
    if "min_vm_pu" in bus_table.columns:
        value = bus_table.at[bus, "min_vm_pu"]
        if not pd.isna(value):
            lower = float(value)
    if "max_vm_pu" in bus_table.columns:
        value = bus_table.at[bus, "max_vm_pu"]
        if not pd.isna(value):
            upper = float(value)
    gen_table = tables["gen"]
    if len(gen_table) > 0:
        on_bus = gen_table[
            (gen_table["bus"] == bus) & gen_table["in_service"].astype(bool)
        ]
        for _, generator in on_bus.iterrows():
            if "min_vm_pu" in gen_table.columns:
                value = generator["min_vm_pu"]
                if not pd.isna(value) and float(value) > lower:
                    lower = float(value)
            if "max_vm_pu" in gen_table.columns:
                value = generator["max_vm_pu"]
                if not pd.isna(value) and float(value) < upper:
                    upper = float(value)
    return lower, upper


def _parameter_value(model, name, index, time_step):
    """Return `value(model.<name>[index (, t)])` or None if absent."""
    component = getattr(model, name, None)
    if component is None:
        return None
    if time_step is None:
        key = index
    else:
        key = (index, time_step)
    if key not in component:
        return None
    return float(pyo.value(component[key]))


def declare_limit_checks(opf, builder, trait):
    """Declare all limit families with their expected comparison counts.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        trait: `"ac"`, `"dc"` or `"lpac"`.
    """
    tables = opf._validation_inputs["tables"]
    model = opf.model
    steps = len(horizon_labels(opf))
    is_ac = trait in ("ac", "lpac")
    lines = int(tables["line"]["in_service"].astype(bool).sum())
    trafos = int(tables["trafo"]["in_service"].astype(bool).sum())
    texts = [
        (VOLTAGE, "voltage magnitude inside its limits", "p.u."),
        (LINE_THERMAL, "line loading at both ends inside the rating", "kA"),
        (TRAFO_THERMAL, "trafo loading at both ends inside the rating", "kA"),
        (GENERATOR_P, "ext_grid/gen active power inside limits", "MW"),
        (GENERATOR_Q, "ext_grid/gen reactive power inside limits", "MVAr"),
        (SETPOINT_P, "load/sgen active power at set point or bounds", "MW"),
        (
            SETPOINT_Q,
            "load/sgen reactive power at set point or bounds",
            "MVAr",
        ),
        (INVERTER, "sgen apparent power inside the converter rating", "MVA"),
    ]
    for name, description, unit in texts:
        builder.declare_check(name, description, unit, LEVEL_PHYSICAL)
    generator_rows = len(list(model.G))
    builder.expect(GENERATOR_P, generator_rows * steps)
    builder.expect(LINE_THERMAL, lines * 2 * steps)
    builder.expect(TRAFO_THERMAL, trafos * 2 * steps)
    builder.expect(
        SETPOINT_P, (len(list(model.D)) + len(list(model.sG))) * steps
    )
    if is_ac:
        builder.expect(VOLTAGE, len(tables["bus"]) * steps)
        builder.expect(GENERATOR_Q, generator_rows * steps)
        builder.expect(
            SETPOINT_Q, (len(list(model.D)) + len(list(model.sG))) * steps
        )
    else:
        reason = "DC power flow has no voltage, reactive power or current"
        for name in (VOLTAGE, GENERATOR_Q, SETPOINT_Q):
            builder.mark_not_applicable(name, reason)
    inverter_count = len(list(getattr(model, "sGinv", [])))
    if inverter_count > 0 and is_ac:
        builder.expect(INVERTER, inverter_count * steps)
    else:
        builder.mark_not_applicable(
            INVERTER, "no sgen with a converter rating in this model"
        )


def check_step_limits(opf, builder, point, tables, flows, trait):
    """Check all operating limits of one time step.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        point: The `OperatingPoint` of the step.
        tables: Input tables.
        flows: Independent flows `{"line": ..., "trafo": ...}` from the
            physics check, or None (LPAC: the model flows are used).
        trait: `"ac"`, `"dc"` or `"lpac"`.
    """
    base_mva = float(opf._validation_inputs["sn_mva"])
    tolerance_mw = scaled_power_tolerance(builder.tolerances, base_mva)
    if trait in ("ac", "lpac"):
        _check_voltages(opf, builder, point, tables)
    _check_thermal(opf, builder, point, tables, flows, trait)
    _check_generators(builder, point, tables, tolerance_mw, trait)
    _check_setpoints(opf, builder, point, tolerance_mw, trait)


def _check_voltages(opf, builder, point, tables):
    """Voltage magnitude limits per bus."""
    tolerance = builder.tolerances.voltage_pu
    for bus, magnitude in point.bus_vm_pu.items():
        lower, upper = voltage_limits_of_bus(tables, bus)
        builder.compare_bounds(
            VOLTAGE,
            "VOLTAGE_LIMIT",
            magnitude,
            lower,
            upper,
            tolerance,
            "p.u.",
            element_type="bus",
            element_id=caller_bus_label(opf, bus),
            time_step=point.time_step,
            component="vm_pu",
        )


def _check_thermal(opf, builder, point, tables, flows, trait):
    """Thermal limits at both ends of lines and transformers."""
    mode = getattr(opf, "thermal_limit_mode", "current")
    current_tolerance = builder.tolerances.current_ka
    base_mva = float(opf._validation_inputs["sn_mva"])
    power_tolerance = scaled_power_tolerance(builder.tolerances, base_mva)
    step = point.time_step
    for label, model_power in point.line_power.items():
        current_limit_ka, power_limit_mva = line_rating(tables, label)
        for side, power_mw, power_mvar in (
            ("from", model_power.from_mw, model_power.from_mvar),
            ("to", model_power.to_mw, model_power.to_mvar),
        ):
            current_ka = None
            apparent = 0.0
            if trait == "ac" and flows is not None:
                flow = flows["line"].get(label)
                if flow is not None:
                    if side == "from":
                        current_ka = flow.from_current_ka
                        apparent = math.hypot(flow.from_mw, flow.from_mvar)
                    else:
                        current_ka = flow.to_current_ka
                        apparent = math.hypot(flow.to_mw, flow.to_mvar)
            if trait == "ac" and current_ka is not None and mode == "current":
                builder.compare_bounds(
                    LINE_THERMAL,
                    "LINE_CURRENT_MAX",
                    current_ka,
                    None,
                    current_limit_ka,
                    current_tolerance,
                    "kA",
                    element_type="line",
                    element_id=label,
                    side=side,
                    time_step=step,
                    component="current_ka",
                )
                continue
            if trait == "ac" and current_ka is not None:
                apparent_mva = apparent
            else:
                apparent_mva = math.hypot(power_mw, power_mvar)
            builder.compare_bounds(
                LINE_THERMAL,
                "LINE_POWER_MAX",
                apparent_mva,
                None,
                power_limit_mva,
                power_tolerance,
                "MVA",
                element_type="line",
                element_id=label,
                side=side,
                time_step=step,
                component="apparent_power_mva",
            )
    for label, model_power in point.trafo_power.items():
        rating_mva = trafo_rating(tables, label)
        trafo = tables["trafo"].loc[label]
        for side, bus_key, power_mw, power_mvar in (
            ("hv", "hv_bus", model_power.from_mw, model_power.from_mvar),
            ("lv", "lv_bus", model_power.to_mw, model_power.to_mvar),
        ):
            flow = None
            if trait == "ac" and flows is not None:
                flow = flows["trafo"].get(label)
            if flow is not None and mode == "current":
                bus_kv = float(tables["bus"].at[int(trafo[bus_key]), "vn_kv"])
                limit_ka = rating_mva / (math.sqrt(3.0) * bus_kv)
                if side == "hv":
                    current_ka = flow.from_current_ka
                else:
                    current_ka = flow.to_current_ka
                builder.compare_bounds(
                    TRAFO_THERMAL,
                    "TRAFO_CURRENT_MAX",
                    current_ka,
                    None,
                    limit_ka,
                    current_tolerance,
                    "kA",
                    element_type="trafo",
                    element_id=label,
                    side=side,
                    time_step=step,
                    component="current_ka",
                )
                continue
            if flow is not None:
                if side == "hv":
                    apparent_mva = math.hypot(flow.from_mw, flow.from_mvar)
                else:
                    apparent_mva = math.hypot(flow.to_mw, flow.to_mvar)
            else:
                apparent_mva = math.hypot(power_mw, power_mvar)
            builder.compare_bounds(
                TRAFO_THERMAL,
                "TRAFO_POWER_MAX",
                apparent_mva,
                None,
                rating_mva,
                power_tolerance,
                "MVA",
                element_type="trafo",
                element_id=label,
                side=side,
                time_step=step,
                component="apparent_power_mva",
            )


def _check_generators(builder, point, tables, tolerance_mw, trait):
    """Active and reactive power limits of ext_grid and gen elements."""
    step = point.time_step
    for (kind, label), power_mw in point.generator_mw.items():
        table = tables[kind]
        lower = None
        upper = None
        if "min_p_mw" in table.columns and not pd.isna(
            table.at[label, "min_p_mw"]
        ):
            lower = float(table.at[label, "min_p_mw"])
        if "max_p_mw" in table.columns and not pd.isna(
            table.at[label, "max_p_mw"]
        ):
            upper = float(table.at[label, "max_p_mw"])
        if kind == "gen" and "controllable" in table.columns:
            if not bool(table.at[label, "controllable"]):
                lower = float(table.at[label, "p_mw"])
                upper = float(table.at[label, "p_mw"])
        builder.compare_bounds(
            GENERATOR_P,
            "GENERATOR_P_LIMIT",
            power_mw,
            lower,
            upper,
            tolerance_mw,
            "MW",
            element_type=kind,
            element_id=label,
            time_step=step,
            component="p_mw",
        )
        if trait == "dc":
            continue
        reactive = point.generator_mvar.get((kind, label))
        if reactive is None:
            continue
        lower_q = None
        upper_q = None
        if "min_q_mvar" in table.columns and not pd.isna(
            table.at[label, "min_q_mvar"]
        ):
            lower_q = float(table.at[label, "min_q_mvar"])
        if "max_q_mvar" in table.columns and not pd.isna(
            table.at[label, "max_q_mvar"]
        ):
            upper_q = float(table.at[label, "max_q_mvar"])
        builder.compare_bounds(
            GENERATOR_Q,
            "GENERATOR_Q_LIMIT",
            reactive,
            lower_q,
            upper_q,
            tolerance_mw,
            "MVAr",
            element_type=kind,
            element_id=label,
            time_step=step,
            component="q_mvar",
        )


def _bounds_or_setpoint(
    model,
    controllable,
    lower_name,
    upper_name,
    setpoint_name,
    index,
    step,
    base_mva,
):
    """Return `(lower_mw, upper_mw)` of an element, or None if no data.

    A controllable element is bounded by its limit parameters, a
    non-controllable one is pinned to its set point.
    """
    if controllable:
        lower = _parameter_value(model, lower_name, index, step)
        upper = _parameter_value(model, upper_name, index, step)
        if lower is None or upper is None:
            return None
        return lower * base_mva, upper * base_mva
    setpoint = _parameter_value(model, setpoint_name, index, step)
    if setpoint is None:
        return None
    return setpoint * base_mva, setpoint * base_mva


def _check_setpoints(opf, builder, point, tolerance_mw, trait):
    """Loads and sgens: set points, bounds and the converter rating."""
    model = opf.model
    base_mva = float(opf._validation_inputs["sn_mva"])
    step = point.time_step
    controllable_loads = set(getattr(model, "Dc", []))
    if hasattr(opf, "demand_controllable_set") and (
        opf.demand_controllable_set is not None
    ):
        controllable_loads = set(opf.demand_controllable_set)
    controllable_sgens = set(getattr(model, "sGc", []))
    for label, power_mw in point.load_mw.items():
        bounds = _bounds_or_setpoint(
            model,
            label in controllable_loads,
            "PDmin",
            "PDmax",
            "PD",
            label,
            step,
            base_mva,
        )
        if bounds is not None:
            builder.compare_bounds(
                SETPOINT_P,
                "LOAD_P_SETPOINT",
                power_mw,
                bounds[0],
                bounds[1],
                tolerance_mw,
                "MW",
                element_type="load",
                element_id=label,
                time_step=step,
                component="p_mw",
            )
        if trait == "dc":
            continue
        reactive = point.load_mvar.get(label)
        bounds_q = _bounds_or_setpoint(
            model,
            label in controllable_loads,
            "QDmin",
            "QDmax",
            "QD",
            label,
            step,
            base_mva,
        )
        if reactive is not None and bounds_q is not None:
            builder.compare_bounds(
                SETPOINT_Q,
                "LOAD_Q_SETPOINT",
                reactive,
                bounds_q[0],
                bounds_q[1],
                tolerance_mw,
                "MVAr",
                element_type="load",
                element_id=label,
                time_step=step,
                component="q_mvar",
            )
    for position, power_mw in point.sgen_mw.items():
        label = caller_sgen_label(opf, position)
        bounds = _bounds_or_setpoint(
            model,
            position in controllable_sgens,
            "sPGmin",
            "sPGmax",
            "PsG",
            position,
            step,
            base_mva,
        )
        if bounds is not None:
            builder.compare_bounds(
                SETPOINT_P,
                "SGEN_P_SETPOINT",
                power_mw,
                bounds[0],
                bounds[1],
                tolerance_mw,
                "MW",
                element_type="sgen",
                element_id=label,
                time_step=step,
                component="p_mw",
            )
        if trait == "dc":
            continue
        reactive = point.sgen_mvar.get(position)
        bounds_q = _bounds_or_setpoint(
            model,
            position in controllable_sgens,
            "QsGmin",
            "QsGmax",
            "QsG",
            position,
            step,
            base_mva,
        )
        if reactive is not None and bounds_q is not None:
            builder.compare_bounds(
                SETPOINT_Q,
                "SGEN_Q_SETPOINT",
                reactive,
                bounds_q[0],
                bounds_q[1],
                tolerance_mw,
                "MVAr",
                element_type="sgen",
                element_id=label,
                time_step=step,
                component="q_mvar",
            )
        inverter_limit = _parameter_value(model, "S_inv", position, None)
        if inverter_limit is not None and reactive is not None:
            builder.compare_bounds(
                INVERTER,
                "SGEN_INVERTER_S",
                math.hypot(power_mw, reactive),
                None,
                inverter_limit * base_mva,
                tolerance_mw,
                "MVA",
                element_type="sgen",
                element_id=label,
                time_step=step,
                component="apparent_power_mva",
            )
