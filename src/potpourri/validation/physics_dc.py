# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Independent DC branch flows and nodal balances from raw element data.

Like `physics_ac`, this module imports nothing from the models. From the
copied input tables and bus angles it computes lossless active power flows
for the DC approximation the model declares (`dc_convention`):

* `"matpower"`: `P = (theta_i - theta_j - shift) / x` with the series
  reactance `x` only (resistance neglected), the transformer phase shift in
  the angle difference and no tap in `x`;
* `"powermodels"`: `P = (theta_i - theta_j) * x / (r^2 + x^2)` with the full
  series impedance at the nominal tap, no phase shift, no tap in `x`.

Per-unit: a line's impedance is referred to its from-bus nominal voltage, a
transformer's to the nominal voltage of its LV bus (rated LV voltage, so the
impedance does not change with the tap). Flows are in MW; the system base
cancels, so the module needs none. A line's `parallel` count divides the
series impedance. The flow into the far end is the negative of the near end
(lossless).

Reading guide
-------------
| Question | Function |
| --- | --- |
| DC flows of all lines | `compute_dc_line_flows` |
| DC flows of all transformers | `compute_dc_trafo_flows` |
| Active power balance per bus | `compute_dc_bus_residuals` |
"""

import math
from dataclasses import dataclass

DC_CONVENTIONS = ("matpower", "powermodels")


@dataclass
class DcBranchFlow:
    """Lossless active flow through one branch.

    Attributes:
        kind: `"line"` or `"trafo"`.
        label: pandapower label.
        from_bus: From/HV bus.
        to_bus: To/LV bus.
        from_mw: Active power into the branch at the from end, MW.
        to_mw: Active power into the branch at the to end, MW (= -from_mw).
    """

    kind: str
    label: int
    from_bus: int
    to_bus: int
    from_mw: float
    to_mw: float


def _check_convention(convention):
    """Raise ValueError for an unknown DC convention."""
    if convention not in DC_CONVENTIONS:
        raise ValueError(f"dc convention must be one of {DC_CONVENTIONS}")


def compute_dc_line_flows(tables, bus_angle_rad, convention):
    """Compute the DC flow of every in-service line.

    Args:
        tables: Dict of input tables (`line`, `bus`).
        bus_angle_rad: `{bus: angle in rad}`.
        convention: `"matpower"` or `"powermodels"`.

    Returns:
        `{line label: DcBranchFlow}`.
    """
    _check_convention(convention)
    flows = {}
    bus_table = tables["bus"]
    for label, line in tables["line"].iterrows():
        if not bool(line["in_service"]):
            continue
        from_bus = int(line["from_bus"])
        to_bus = int(line["to_bus"])
        if from_bus not in bus_angle_rad or to_bus not in bus_angle_rad:
            continue
        nominal_kv = float(bus_table.at[from_bus, "vn_kv"])
        length_km = float(line["length_km"])
        parallel = float(line["parallel"])
        resistance_ohm = float(line["r_ohm_per_km"]) * length_km / parallel
        reactance_ohm = float(line["x_ohm_per_km"]) * length_km / parallel
        if convention == "matpower":
            susceptance_s = 1.0 / reactance_ohm
        else:
            susceptance_s = reactance_ohm / (
                resistance_ohm**2 + reactance_ohm**2
            )
        angle_difference = bus_angle_rad[from_bus] - bus_angle_rad[to_bus]
        from_mw = angle_difference * susceptance_s * nominal_kv**2
        flows[int(label)] = DcBranchFlow(
            "line", int(label), from_bus, to_bus, from_mw, -from_mw
        )
    return flows


def compute_dc_trafo_flows(tables, bus_angle_rad, convention):
    """Compute the DC flow of every in-service two-winding transformer.

    Args:
        tables: Dict of input tables (`trafo`, `bus`).
        bus_angle_rad: `{bus: angle in rad}`.
        convention: `"matpower"` or `"powermodels"`.

    Returns:
        `{trafo label: DcBranchFlow}`.
    """
    _check_convention(convention)
    flows = {}
    bus_table = tables["bus"]
    for label, trafo in tables["trafo"].iterrows():
        if not bool(trafo["in_service"]):
            continue
        hv_bus = int(trafo["hv_bus"])
        lv_bus = int(trafo["lv_bus"])
        if hv_bus not in bus_angle_rad or lv_bus not in bus_angle_rad:
            continue
        rating_mva = float(trafo["sn_mva"]) * float(trafo.get("parallel", 1))
        bus_lv_kv = float(bus_table.at[lv_bus, "vn_kv"])
        rated_lv_kv = float(trafo["vn_lv_kv"])
        z_fraction = float(trafo["vk_percent"]) / 100.0
        r_fraction = float(trafo["vkr_percent"]) / 100.0
        x_fraction = math.sqrt(max(z_fraction**2 - r_fraction**2, 0.0))
        # Ohm referred to the LV bus nominal voltage, rated (untapped) LV.
        base_ohm = bus_lv_kv**2 / rating_mva
        scale = (rated_lv_kv / bus_lv_kv) ** 2
        resistance_ohm = r_fraction * scale * base_ohm
        reactance_ohm = x_fraction * scale * base_ohm
        angle_difference = bus_angle_rad[hv_bus] - bus_angle_rad[lv_bus]
        if convention == "matpower":
            shift_rad = math.radians(float(trafo["shift_degree"]))
            susceptance_s = 1.0 / reactance_ohm
            from_mw = (
                (angle_difference - shift_rad) * susceptance_s * bus_lv_kv**2
            )
        else:
            susceptance_s = reactance_ohm / (
                resistance_ohm**2 + reactance_ohm**2
            )
            from_mw = angle_difference * susceptance_s * bus_lv_kv**2
        flows[int(label)] = DcBranchFlow(
            "trafo", int(label), hv_bus, lv_bus, from_mw, -from_mw
        )
    return flows


def compute_dc_bus_residuals(bus_labels, branch_flows, injection_mw, shunt_mw):
    """Return the active power residual per bus, MW.

    Args:
        bus_labels: Iterable of bus labels to report.
        branch_flows: Iterable of `DcBranchFlow`.
        injection_mw: `{bus: generation-positive net injection, MW}`.
        shunt_mw: `{bus: shunt consumption, MW}` (constant, load-positive).

    Returns:
        `{bus: residual_mw}` with
        `residual = injection - flows into branches - shunt consumption`.
    """
    residual = {}
    for bus in bus_labels:
        residual[int(bus)] = float(injection_mw.get(int(bus), 0.0))
    for flow in branch_flows:
        residual[flow.from_bus] -= flow.from_mw
        residual[flow.to_bus] -= flow.to_mw
    for bus, power in shunt_mw.items():
        residual[bus] -= power
    return residual
