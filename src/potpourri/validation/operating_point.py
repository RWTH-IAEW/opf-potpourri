# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Read the raw operating point of one time step out of a solved model.

This module only *extracts*: it turns the Pyomo variables of one time step
into plain dictionaries keyed by the **pandapower labels** of the network the
model was built from, in MW / MVAr / p.u. / rad. It contains no physics; the
equations live in `physics_ac` and `physics_dc`, which never see Pyomo.

Index conventions of the model, as read from the code
-----------------------------------------------------
* `B` and the voltage variables `v`, `delta` use **ppc** bus numbers; the map
  from pandapower buses is `net._pd2ppc_lookups["bus"]` (shared with the
  model, see the data-source note in the documentation).
* `L` holds line labels (impedance rows are offset by the number of lines),
  `TRANSF` trafo labels, `D` load labels, `sG` sgen **positions**
  (the sgen table is position-indexed inside the model, see
  `potpourri.models.sgen_labels`), `G` ppc generator rows, mapped to
  ext_grid/gen elements through `net._gen_order`.
* A multi-period variable has the key `(index, t)` with `t` from `model.T`;
  the position of `t` is taken from the index set, not from the name.
* Sign conventions: `pD`, `qD` and the battery `BAT_P`, heat pump `hp_p`
  are **load-positive**; `pG`, `qG`, `psG`, `qsG`, `pPV`, `qPV` and the
  battery `BAT_Q` are **generation-positive**. Branch powers are **into the
  branch** at the named end.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Raw values of one step | `read_operating_point` |
| One variable value, or None if the key does not exist | `variable_value` |
| Original (caller) label of a model bus | `caller_bus_label` |
| Map `G` rows to ext_grid / gen elements | `map_generator_rows` |
"""

from dataclasses import dataclass, field

import numpy as np

from potpourri.models.bus_labels import BUS_ORIGIN_KEY
from potpourri.models.sgen_labels import SGEN_ORIGIN_KEY


@dataclass
class BranchPower:
    """Power into a branch at both ends, in MW and MVAr (load-positive).

    Attributes:
        from_mw: Active power into the branch at the from/HV end.
        from_mvar: Reactive power into the branch at the from/HV end.
        to_mw: Active power into the branch at the to/LV end.
        to_mvar: Reactive power into the branch at the to/LV end.
    """

    from_mw: float
    from_mvar: float
    to_mw: float
    to_mvar: float


@dataclass
class OperatingPoint:
    """Raw values of one time step with pandapower labels.

    Attributes:
        time_step: Label from `model.T`, or None (single period).
        is_ac: True if voltage magnitudes exist.
        bus_vm_pu: `{pandapower bus: |V| in p.u.}` (empty for DC).
        bus_angle_rad: `{pandapower bus: angle in rad}`.
        line_power: `{line label: BranchPower}` for in-service lines (the
            model's own flow variables).
        trafo_power: `{trafo label: BranchPower}`.
        load_mw: `{load label: P}`, load-positive.
        load_mvar: `{load label: Q}`, load-positive.
        sgen_mw: `{sgen position: P}`, generation-positive.
        sgen_mvar: `{sgen position: Q}`, generation-positive.
        generator_mw: `{("ext_grid"|"gen", label): P}`, generation-positive.
        generator_mvar: `{("ext_grid"|"gen", label): Q}`.
        device_mw: `{pandapower bus: P}` net **generation-positive** power
            of flexible devices (battery, heat pump, PV) at that bus.
        device_mvar: Same for reactive power.
        shunt_step: `{shunt label: step}` as used by the model.
        tap_position: `{trafo label: tap position}` of controllable taps.
        problems: Mapping problems found while reading (text).
    """

    time_step: object = None
    is_ac: bool = True
    bus_vm_pu: dict = field(default_factory=dict)
    bus_angle_rad: dict = field(default_factory=dict)
    line_power: dict = field(default_factory=dict)
    trafo_power: dict = field(default_factory=dict)
    load_mw: dict = field(default_factory=dict)
    load_mvar: dict = field(default_factory=dict)
    sgen_mw: dict = field(default_factory=dict)
    sgen_mvar: dict = field(default_factory=dict)
    generator_mw: dict = field(default_factory=dict)
    generator_mvar: dict = field(default_factory=dict)
    device_mw: dict = field(default_factory=dict)
    device_mvar: dict = field(default_factory=dict)
    shunt_step: dict = field(default_factory=dict)
    tap_position: dict = field(default_factory=dict)
    problems: list = field(default_factory=list)


def variable_value(model, name, index, time_step):
    """Return the value of `model.<name>[index (, t)]`, or None.

    Args:
        model: The Pyomo model.
        name: Component name.
        index: Element index without the time index.
        time_step: Time label, or None for a single-period model.

    Returns:
        The value as a float, or None if the component or the key does not
        exist or the variable has no value.
    """
    component = getattr(model, name, None)
    if component is None:
        return None
    if time_step is None:
        key = index
    else:
        key = (index, time_step)
    if key not in component:
        return None
    value = component[key].value
    if value is None:
        return None
    return float(value)


def caller_bus_label(opf, model_bus):
    """Return the caller's label of a model (pandapower-numbered) bus.

    Single-period models merge buses joined by closed zero-impedance switches
    and renumber the rest; the inverse of that map names the bus the caller
    knows. Multi-period models do not preprocess, so the label is unchanged.

    Args:
        opf: The model object.
        model_bus: Bus index in the model's network copy.

    Returns:
        The caller's bus label (the lowest one if several were merged).
    """
    origin = opf.net.get(BUS_ORIGIN_KEY)
    if origin is None:
        return int(model_bus)
    best = None
    for caller_label, mapped in origin.items():
        if int(mapped) == int(model_bus):
            if best is None or caller_label < best:
                best = caller_label
    if best is None:
        return int(model_bus)
    return int(best)


def caller_sgen_label(opf, position):
    """Return the caller's label of the sgen at a model position.

    Args:
        opf: The model object.
        position: Position `0..n-1` in the model's sgen table.

    Returns:
        The caller's sgen label.
    """
    labels = opf.net.get(SGEN_ORIGIN_KEY)
    if labels is None or position >= len(labels):
        return position
    return labels[position]


def map_generator_rows(opf, problems):
    """Map the ppc generator rows `G` to `("ext_grid"|"gen", label)`.

    pandapower writes the in-service elements of each kind to consecutive
    ppc rows, described by `net._gen_order`. The mapping is cross-checked
    against the bus of every row.

    Args:
        opf: The model object.
        problems: List that receives text for each inconsistency.

    Returns:
        `{ppc row: (kind, label)}`.
    """
    net = opf.net
    snapshot_tables = opf._validation_inputs["tables"]
    lookup = net._pd2ppc_lookups["bus"]
    ppc_gen = net._ppc["gen"]
    rows = {}
    order = net.get("_gen_order")
    if order is None:
        problems.append("net._gen_order is missing; generators not mapped")
        return rows
    for kind, (first, last) in order.items():
        table = snapshot_tables.get(kind)
        if table is None:
            continue
        in_service = table[table["in_service"].astype(bool)]
        ppc_rows = list(range(int(first), int(last)))
        if len(ppc_rows) != len(in_service):
            problems.append(
                f"{kind}: {len(in_service)} in-service elements but "
                f"{len(ppc_rows)} ppc rows in _gen_order"
            )
            continue
        for ppc_row, label in zip(ppc_rows, in_service.index):
            expected_bus = int(lookup[int(in_service.at[label, "bus"])])
            actual_bus = int(ppc_gen[ppc_row, 0])
            if expected_bus != actual_bus:
                problems.append(
                    f"{kind} {label}: ppc row {ppc_row} sits on bus "
                    f"{actual_bus}, the network says {expected_bus}"
                )
            rows[ppc_row] = (kind, label)
    return rows


def _add(dictionary, key, value):
    """Add `value` to `dictionary[key]` (starting at 0.0)."""
    dictionary[key] = dictionary.get(key, 0.0) + value


def read_operating_point(opf, time_step):
    """Read the raw operating point of one time step.

    Args:
        opf: The model object, with a loaded solution.
        time_step: Label from `model.T`, or None (single period).

    Returns:
        An `OperatingPoint`. Quantities of elements that do not exist in the
        model (out of service) are absent. Problems with the id mapping
        are listed in `problems` instead of raising.
    """
    model = opf.model
    net = opf.net
    snapshot = opf._validation_inputs
    tables = snapshot["tables"]
    base_mva = float(snapshot["sn_mva"])
    is_ac = hasattr(model, "qLfrom")
    point = OperatingPoint(time_step=time_step, is_ac=is_ac)

    def get(name, index):
        """Return `model.<name>` of this step at `index`, or None."""
        return variable_value(model, name, index, time_step)

    lookup = net._pd2ppc_lookups["bus"]
    for bus in tables["bus"].index:
        ppc_bus = int(lookup[int(bus)])
        angle = get("delta", ppc_bus)
        if angle is not None:
            point.bus_angle_rad[int(bus)] = angle
        if is_ac:
            magnitude = get("v", ppc_bus)
            if magnitude is not None:
                point.bus_vm_pu[int(bus)] = magnitude

    for label in model.L:
        p_from = get("pLfrom", label)
        p_to = get("pLto", label)
        if p_from is None or p_to is None:
            continue
        q_from = get("qLfrom", label) if is_ac else 0.0
        q_to = get("qLto", label) if is_ac else 0.0
        point.line_power[int(label)] = BranchPower(
            p_from * base_mva,
            (q_from or 0.0) * base_mva,
            p_to * base_mva,
            (q_to or 0.0) * base_mva,
        )
    for label in model.TRANSF:
        p_hv = get("pThv", label)
        p_lv = get("pTlv", label)
        if p_hv is None or p_lv is None:
            continue
        q_hv = get("qThv", label) if is_ac else 0.0
        q_lv = get("qTlv", label) if is_ac else 0.0
        point.trafo_power[int(label)] = BranchPower(
            p_hv * base_mva,
            (q_hv or 0.0) * base_mva,
            p_lv * base_mva,
            (q_lv or 0.0) * base_mva,
        )

    for label in model.D:
        p_value = get("pD", label)
        if p_value is not None:
            point.load_mw[int(label)] = p_value * base_mva
        if is_ac:
            q_value = get("qD", label)
            if q_value is not None:
                point.load_mvar[int(label)] = q_value * base_mva
    for position in model.sG:
        p_value = get("psG", position)
        if p_value is not None:
            point.sgen_mw[int(position)] = p_value * base_mva
        if is_ac:
            q_value = get("qsG", position)
            if q_value is not None:
                point.sgen_mvar[int(position)] = q_value * base_mva

    rows = map_generator_rows(opf, point.problems)
    for ppc_row in model.G:
        element = rows.get(int(ppc_row))
        if element is None:
            point.problems.append(
                f"generator row {ppc_row} could not be mapped to an element"
            )
            continue
        p_value = get("pG", ppc_row)
        if p_value is not None:
            point.generator_mw[element] = p_value * base_mva
        if is_ac:
            q_value = get("qG", ppc_row)
            if q_value is not None:
                point.generator_mvar[element] = q_value * base_mva

    _read_flexible_devices(opf, point, get, base_mva)
    return point


def _read_flexible_devices(opf, point, get, base_mva):
    """Add the injections of battery, heat pump and PV to the point.

    Sign conventions follow the code of the device modules: `BAT_P`
    (charge minus discharge) and `hp_p` are load-positive, `BAT_Q`, `pPV` and
    `qPV` are generation-positive.
    """
    model = opf.model
    if hasattr(model, "BAT"):
        for device, bus in model.BAT_bus:
            charge = get("BAT_Pchg", device)
            discharge = get("BAT_Pdis", device)
            if charge is not None and discharge is not None:
                _add(
                    point.device_mw,
                    int(bus),
                    -(charge - discharge) * base_mva,
                )
            reactive = get("BAT_Q", device)
            if reactive is not None and point.is_ac:
                _add(point.device_mvar, int(bus), reactive * base_mva)
    if hasattr(model, "HP"):
        for device, bus in model.HP_bus:
            power = get("hp_p", device)
            if power is not None:
                _add(point.device_mw, int(bus), -power * base_mva)
    if hasattr(model, "PV"):
        for device, bus in model.PV_bus:
            power = get("pPV", device)
            if power is not None:
                _add(point.device_mw, int(bus), power * base_mva)
            reactive = get("qPV", device)
            if reactive is not None and point.is_ac:
                _add(point.device_mvar, int(bus), reactive * base_mva)


def unwrap_angle_difference(angle_rad):
    """Return an angle wrapped to (-pi, pi].

    Args:
        angle_rad: Angle in rad.

    Returns:
        The equivalent angle in (-pi, pi].
    """
    wrapped = (float(angle_rad) + np.pi) % (2.0 * np.pi) - np.pi
    if wrapped == -np.pi:
        return np.pi
    return wrapped
