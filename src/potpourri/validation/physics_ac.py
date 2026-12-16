# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Independent AC branch flows and nodal balances from raw element data.

This module imports nothing from the models, no ppc table and no Ybus
helper. From the copied input tables (`line`, `trafo`, `shunt`, `bus`,
`switch`) and given complex bus voltages it computes, per branch and end,

```
V_i = vm_i * exp(j * theta_i)        (p.u.)
I_ij = y_ff * V_i + y_ft * V_j       I_ji = y_tf * V_i + y_tt * V_j
S_ij = V_i * conj(I_ij)              S_ji = V_j * conj(I_ji)
```

in a per-unit system of 1 MVA and each end's nominal voltage, so the flows
are in MW / MVAr and the currents in kA.

Conventions (load-positive): branch power `*_from_*` / `*_to_*` is the power
flowing **into** the branch at that end; a shunt consumes
`step * V_pu**2 * (p + j q)`; the bus residual is
`injection - sum(power into branches) - shunt consumption` with a
generation-positive `injection`.

Supported: `line` (pi model, `parallel`, `g_us_per_km`, `c_nf_per_km`, open
line switches), two-winding `trafo` (rating-plate data, ratio tap changer on
either side, phase shift, magnetising branch as T equivalent or pi). Anything
else raises `NotImplementedError`, so the caller can report the check as
incomplete instead of silently skipping the element.

Shared data: the element tables are the ones the model was built from (copied
at construction), so a wrong *input* is not found here; what is independent is
every equation derived from them. The checker was compared with
`pandapower.runpp` on the same voltages (see `tests/unit_tests`).

Reading guide
-------------
| Question | Function |
| --- | --- |
| Flows at both line ends | `compute_line_flows` |
| Flows at both transformer ends | `compute_trafo_flows` |
| Shunt consumption per bus | `compute_shunt_consumption` |
| Nodal P/Q residual | `compute_bus_residuals` |
"""

import cmath
import math
from dataclasses import dataclass

#: Per-unit system of this module: 1 MVA, so p.u. power equals MW.
SYSTEM_BASE_MVA = 1.0


@dataclass
class AcBranchFlow:
    """Complex flow at both ends of one branch.

    Attributes:
        kind: `"line"` or `"trafo"`.
        label: pandapower label of the element.
        from_bus: Bus of the from/HV end (pandapower label in the model net).
        to_bus: Bus of the to/LV end.
        from_mw: Active power into the branch at the from end, MW.
        from_mvar: Reactive power into the branch at the from end, MVAr.
        to_mw: Active power into the branch at the to end, MW.
        to_mvar: Reactive power into the branch at the to end, MVAr.
        from_current_ka: Current magnitude at the from end, kA.
        to_current_ka: Current magnitude at the to end, kA.
    """

    kind: str
    label: int
    from_bus: int
    to_bus: int
    from_mw: float
    from_mvar: float
    to_mw: float
    to_mvar: float
    from_current_ka: float
    to_current_ka: float


def complex_voltage(magnitude_pu, angle_rad):
    """Return `vm * exp(j * theta)`."""
    return magnitude_pu * cmath.exp(1j * angle_rad)


def _two_port_flow(
    kind,
    label,
    from_bus,
    to_bus,
    from_voltage_pu,
    to_voltage_pu,
    admittances,
    from_nominal_kv,
    to_nominal_kv,
):
    """Turn a per-unit two-port and two end voltages into end flows.

    Args:
        kind: `"line"` or `"trafo"`.
        label: Element label.
        from_bus: From bus.
        to_bus: To bus.
        from_voltage_pu: Complex voltage at the from end, p.u.
        to_voltage_pu: Complex voltage at the to end, p.u.
        admittances: `(y_ff, y_ft, y_tf, y_tt)` in p.u. of 1 MVA and each
            end's nominal voltage.
        from_nominal_kv: Nominal voltage of the from bus, kV.
        to_nominal_kv: Nominal voltage of the to bus, kV.

    Returns:
        An `AcBranchFlow`.
    """
    y_ff, y_ft, y_tf, y_tt = admittances
    current_from = y_ff * from_voltage_pu + y_ft * to_voltage_pu
    current_to = y_tf * from_voltage_pu + y_tt * to_voltage_pu
    power_from = from_voltage_pu * current_from.conjugate()
    power_to = to_voltage_pu * current_to.conjugate()
    base_current_from = SYSTEM_BASE_MVA / (math.sqrt(3.0) * from_nominal_kv)
    base_current_to = SYSTEM_BASE_MVA / (math.sqrt(3.0) * to_nominal_kv)
    return AcBranchFlow(
        kind=kind,
        label=int(label),
        from_bus=int(from_bus),
        to_bus=int(to_bus),
        from_mw=power_from.real * SYSTEM_BASE_MVA,
        from_mvar=power_from.imag * SYSTEM_BASE_MVA,
        to_mw=power_to.real * SYSTEM_BASE_MVA,
        to_mvar=power_to.imag * SYSTEM_BASE_MVA,
        from_current_ka=abs(current_from) * base_current_from,
        to_current_ka=abs(current_to) * base_current_to,
    )


def find_open_line_ends(switch_table):
    """Return the set of `(line label, bus)` whose line switch is open.

    Args:
        switch_table: The `switch` table, or None.

    Returns:
        A set of `(line label, bus label)` tuples.
    """
    open_ends = set()
    if switch_table is None or len(switch_table) == 0:
        return open_ends
    for _, switch in switch_table.iterrows():
        if switch["et"] != "l":
            continue
        if bool(switch["closed"]):
            continue
        open_ends.add((int(switch["element"]), int(switch["bus"])))
    return open_ends


def compute_line_flows(tables, f_hz, bus_vm_pu, bus_angle_rad):
    """Compute the end flows of every in-service line from raw line data.

    Args:
        tables: Dict of input tables (`line`, `bus`, `switch`).
        f_hz: System frequency, Hz.
        bus_vm_pu: `{bus: |V| in p.u.}`.
        bus_angle_rad: `{bus: angle in rad}`.

    Returns:
        `{line label: AcBranchFlow}` for in-service lines whose buses have a
        voltage.
    """
    flows = {}
    line_table = tables["line"]
    bus_table = tables["bus"]
    open_ends = find_open_line_ends(tables.get("switch"))
    for label, line in line_table.iterrows():
        if not bool(line["in_service"]):
            continue
        from_bus = int(line["from_bus"])
        to_bus = int(line["to_bus"])
        if from_bus not in bus_vm_pu or to_bus not in bus_vm_pu:
            continue
        from_open = (int(label), from_bus) in open_ends
        to_open = (int(label), to_bus) in open_ends
        nominal_kv = float(bus_table.at[from_bus, "vn_kv"])
        length_km = float(line["length_km"])
        parallel = float(line["parallel"])
        series_impedance_ohm = complex(
            float(line["r_ohm_per_km"]) * length_km / parallel,
            float(line["x_ohm_per_km"]) * length_km / parallel,
        )
        capacitance_f = (
            float(line["c_nf_per_km"]) * 1e-9 * length_km * parallel
        )
        conductance_s = 0.0
        if "g_us_per_km" in line.index:
            conductance_s = float(line["g_us_per_km"]) * 1e-6
            conductance_s *= length_km * parallel
        shunt_admittance_s = complex(
            conductance_s, 2.0 * math.pi * float(f_hz) * capacitance_f
        )
        base_impedance_ohm = nominal_kv**2 / SYSTEM_BASE_MVA
        series_admittance = (1.0 / series_impedance_ohm) * base_impedance_ohm
        half_shunt = 0.5 * shunt_admittance_s * base_impedance_ohm
        self_admittance = series_admittance + half_shunt
        from_voltage = complex_voltage(
            bus_vm_pu[from_bus], bus_angle_rad[from_bus]
        )
        to_voltage = complex_voltage(bus_vm_pu[to_bus], bus_angle_rad[to_bus])
        if from_open and to_open:
            flows[int(label)] = AcBranchFlow(
                "line", int(label), from_bus, to_bus, 0, 0, 0, 0, 0, 0
            )
            continue
        # With one end open no current leaves there; the internal node of
        # the open end floats at the voltage that makes that current zero.
        if to_open:
            to_voltage = series_admittance * from_voltage / self_admittance
        if from_open:
            from_voltage = series_admittance * to_voltage / self_admittance
        flow = _two_port_flow(
            "line",
            label,
            from_bus,
            to_bus,
            from_voltage,
            to_voltage,
            (
                self_admittance,
                -series_admittance,
                -series_admittance,
                self_admittance,
            ),
            nominal_kv,
            nominal_kv,
        )
        if to_open:
            flow.to_mw = flow.to_mvar = flow.to_current_ka = 0.0
        if from_open:
            flow.from_mw = flow.from_mvar = flow.from_current_ka = 0.0
        flows[int(label)] = flow
    return flows


def tap_factor_from_position(trafo, position):
    """Return the ratio factor of a ratio tap changer at a tap position.

    Args:
        trafo: One row of the `trafo` table.
        position: Tap position (may be fractional for a relaxed solve).

    Returns:
        `1 + (position - tap_neutral) * tap_step_percent / 100`.
    """
    steps = float(position) - float(trafo["tap_neutral"])
    return 1.0 + steps * float(trafo["tap_step_percent"]) / 100.0


def compute_trafo_flows(
    tables, bus_vm_pu, bus_angle_rad, tap_position=None, trafo_model="t"
):
    """Compute the end flows of every in-service two-winding transformer.

    The transformer is built from its rating plate (short-circuit voltage,
    copper losses, no-load current, iron losses), referred to the system base
    and the bus nominal voltages, with a ratio tap changer on the HV or LV
    side and the phase shift of the vector group.

    Args:
        tables: Dict of input tables (`trafo`, `bus`, `switch`).
        bus_vm_pu: `{bus: |V| in p.u.}`.
        bus_angle_rad: `{bus: angle in rad}`.
        tap_position: Optional `{trafo label: position}` that replaces the
            table's `tap_pos` (positions chosen by an optimisation).
        trafo_model: `"t"` (default, as `pandapower.runpp`): magnetising
            branch in the middle of the series impedance; `"pi"`: split
            half to each end.

    Returns:
        `{trafo label: AcBranchFlow}`.

    Raises:
        NotImplementedError: For an open transformer switch, a tap changer
            type other than ratio, or `trafo_model` other than t/pi.
    """
    if trafo_model not in ("t", "pi"):
        raise ValueError("trafo_model must be 't' or 'pi'")
    if tap_position is None:
        tap_position = {}
    switch_table = tables.get("switch")
    if switch_table is not None and len(switch_table) > 0:
        open_trafo_switch = switch_table[
            (switch_table["et"] == "t")
            & (~switch_table["closed"].astype(bool))
        ]
        if len(open_trafo_switch) > 0:
            raise NotImplementedError("open transformer switches")
    flows = {}
    bus_table = tables["bus"]
    for label, trafo in tables["trafo"].iterrows():
        if not bool(trafo["in_service"]):
            continue
        hv_bus = int(trafo["hv_bus"])
        lv_bus = int(trafo["lv_bus"])
        if hv_bus not in bus_vm_pu or lv_bus not in bus_vm_pu:
            continue
        bus_hv_kv = float(bus_table.at[hv_bus, "vn_kv"])
        bus_lv_kv = float(bus_table.at[lv_bus, "vn_kv"])
        rating_mva = float(trafo["sn_mva"]) * float(trafo.get("parallel", 1))
        rated_hv_kv = float(trafo["vn_hv_kv"])
        rated_lv_kv = float(trafo["vn_lv_kv"])
        z_percent = float(trafo["vk_percent"]) / 100.0
        r_percent = float(trafo["vkr_percent"]) / 100.0
        x_percent = math.sqrt(max(z_percent**2 - r_percent**2, 0.0))
        no_load_y = float(trafo["i0_percent"]) / 100.0
        iron_g = float(trafo["pfe_kw"]) / 1000.0 / rating_mva
        magnetising_b = math.sqrt(max(no_load_y**2 - iron_g**2, 0.0))
        tap_type = trafo.get("tap_changer_type", None)
        tap_factor = 1.0
        if tap_type == "Ratio":
            position = tap_position.get(int(label), trafo["tap_pos"])
            tap_factor = tap_factor_from_position(trafo, position)
        elif tap_type is not None and str(tap_type) not in ("None", "nan"):
            if float(trafo["tap_pos"]) != float(trafo["tap_neutral"]):
                raise NotImplementedError(
                    f"tap changer type {tap_type!r} of trafo {label}"
                )
        effective_hv_kv = rated_hv_kv
        effective_lv_kv = rated_lv_kv
        if trafo.get("tap_side", "hv") == "hv":
            effective_hv_kv = rated_hv_kv * tap_factor
        else:
            effective_lv_kv = rated_lv_kv * tap_factor
        impedance_scale = (
            (effective_lv_kv / bus_lv_kv) ** 2 * SYSTEM_BASE_MVA / rating_mva
        )
        series_impedance = complex(
            r_percent * impedance_scale, x_percent * impedance_scale
        )
        magnetising_admittance = (
            complex(
                iron_g * rating_mva / SYSTEM_BASE_MVA,
                -magnetising_b * rating_mva / SYSTEM_BASE_MVA,
            )
            / (effective_lv_kv / bus_lv_kv) ** 2
        )
        has_magnetising = abs(magnetising_admittance) > 0.0
        if trafo_model == "t" and has_magnetising:
            # T equivalent by star-delta: series z/2 on each side of the
            # shunt branch.
            half_series = series_impedance / 2.0
            shunt_impedance = 1.0 / magnetising_admittance
            star_sum = (
                half_series * half_series + 2.0 * half_series * shunt_impedance
            )
            series_impedance = star_sum / shunt_impedance
            half_magnetising = 1.0 / (star_sum / half_series)
        else:
            half_magnetising = 0.5 * magnetising_admittance
        series_admittance = 1.0 / series_impedance
        ratio = (effective_hv_kv / effective_lv_kv) / (bus_hv_kv / bus_lv_kv)
        shift_rad = math.radians(float(trafo["shift_degree"]))
        ideal = ratio * cmath.exp(1j * shift_rad)
        from_voltage = complex_voltage(
            bus_vm_pu[hv_bus], bus_angle_rad[hv_bus]
        )
        to_voltage = complex_voltage(bus_vm_pu[lv_bus], bus_angle_rad[lv_bus])
        flows[int(label)] = _two_port_flow(
            "trafo",
            label,
            hv_bus,
            lv_bus,
            from_voltage,
            to_voltage,
            (
                (series_admittance + half_magnetising) / ratio**2,
                -series_admittance / ideal.conjugate(),
                -series_admittance / ideal,
                series_admittance + half_magnetising,
            ),
            bus_hv_kv,
            bus_lv_kv,
        )
    return flows


def shunt_rating_factor(tables, shunt, bus):
    """Return `(bus_vn_kv / shunt_vn_kv)**2` of one shunt table row.

    Args:
        tables: Dict of input tables (`bus` is read for its `vn_kv`).
        shunt: Row of the shunt table.
        bus: Label of the bus the shunt is connected to.

    Returns:
        Dimensionless factor; 1.0 if the shunt has no usable `vn_kv` or the
        bus table is unavailable.
    """
    if "vn_kv" not in shunt.index:
        return 1.0
    rated_voltage_kv = shunt["vn_kv"]
    if rated_voltage_kv is None or rated_voltage_kv != rated_voltage_kv:
        return 1.0
    if float(rated_voltage_kv) <= 0.0:
        return 1.0
    bus_table = tables.get("bus")
    if bus_table is None:
        return 1.0
    bus_voltage_kv = float(bus_table.at[bus, "vn_kv"])
    return (bus_voltage_kv / float(rated_voltage_kv)) ** 2


def compute_shunt_consumption(tables, bus_vm_pu, step_override=None):
    """Return the shunt consumption per bus as `{bus: (p_mw, q_mvar)}`.

    A shunt is defined by the power it takes at rated voltage and scales with
    the voltage squared. The rated voltage `vn_kv` of the shunt may differ
    from the nominal voltage of its bus; the shunt then takes
    `S = step * (V_pu * bus_vn_kv / vn_kv)**2 * (p + j q)`, load-positive,
    exactly as pandapower does. A missing `vn_kv` means rated at the bus.

    Args:
        tables: Dict of input tables (`shunt`, and `bus` for `vn_kv`).
        bus_vm_pu: `{bus: |V| in p.u.}`.
        step_override: Optional `{shunt label: step}` replacing the table's
            `step` (steps chosen by an optimisation).

    Returns:
        `{bus: (P, Q)}` summed over the in-service shunts of each bus.
    """
    if step_override is None:
        step_override = {}
    consumption = {}
    shunt_table = tables.get("shunt")
    if shunt_table is None:
        return consumption
    for label, shunt in shunt_table.iterrows():
        if not bool(shunt["in_service"]):
            continue
        bus = int(shunt["bus"])
        if bus not in bus_vm_pu:
            continue
        step = step_override.get(int(label), shunt["step"])
        rating_factor = shunt_rating_factor(tables, shunt, bus)
        scale = float(step) * rating_factor * bus_vm_pu[bus] ** 2
        previous_p, previous_q = consumption.get(bus, (0.0, 0.0))
        consumption[bus] = (
            previous_p + scale * float(shunt["p_mw"]),
            previous_q + scale * float(shunt["q_mvar"]),
        )
    return consumption


def compute_bus_residuals(
    bus_labels,
    branch_flows,
    injection_mw,
    injection_mvar,
    shunt_consumption,
):
    """Return the nodal balance residual per bus, MW and MVAr.

    Args:
        bus_labels: Iterable of bus labels to report.
        branch_flows: Iterable of `AcBranchFlow` (lines and trafos).
        injection_mw: `{bus: generation-positive net injection, MW}`;
            missing buses have zero injection.
        injection_mvar: Same for MVAr.
        shunt_consumption: `{bus: (P, Q)}` from `compute_shunt_consumption`.

    Returns:
        `{bus: (residual_mw, residual_mvar)}` with
        `residual = injection - power into branches - shunt consumption`.
    """
    residual = {}
    for bus in bus_labels:
        residual[int(bus)] = [
            float(injection_mw.get(int(bus), 0.0)),
            float(injection_mvar.get(int(bus), 0.0)),
        ]
    for flow in branch_flows:
        residual[flow.from_bus][0] -= flow.from_mw
        residual[flow.from_bus][1] -= flow.from_mvar
        residual[flow.to_bus][0] -= flow.to_mw
        residual[flow.to_bus][1] -= flow.to_mvar
    for bus, (shunt_p, shunt_q) in shunt_consumption.items():
        residual[bus][0] -= shunt_p
        residual[bus][1] -= shunt_q
    return {bus: (values[0], values[1]) for bus, values in residual.items()}
