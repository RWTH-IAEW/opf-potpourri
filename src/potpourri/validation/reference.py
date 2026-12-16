# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Level `reference`: numerical recomputation of selected time steps.

**AC** (`ACOPF`, `HC_ACOPF` and their multi-period forms): for every
requested step a clean copy of the network is set to the optimised
operating point and solved with a local `pandapower.runpp`:

* loads and sgens get the optimised P and Q with `scaling = 1` (the model's
  powers are effective powers; the original scaling would count twice);
* `gen` elements keep the optimised P and the optimised voltage magnitude
  (PV role); the `ext_grid` gets the optimised voltage magnitude and angle
  (slack role), so the angle reference of the island is the model's;
* battery, heat pump and PV of the multi-period models are not rows of the
  net, so each bus gets one extra `sgen` with their summed net injection;
* tap positions and shunt steps chosen by the optimisation replace the
  table values;
* no controllers, no reactive power limit enforcement.

Compared: voltage magnitude and angle (modulo 360 degrees), end powers of
lines and transformers, line currents, slack P and Q and PV Q. A converged
power flow alone is not a success: a different solution branch shows up
as a deviation.

**DC**: the reduced linear system is solved per supplied island from the
adopted injections, with the angle of the island's slack bus fixed to the
model's value, and angles and flows are compared.

**LPAC** (linearised AC): no reference is defined; an AC power flow of an
LPAC dispatch is a separate study, so the family is INCOMPLETE.

Failure to converge, or a network that cannot be represented, leaves the
step unreferenced (INCOMPLETE); it does not claim infeasibility.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Run the reference level | `run_reference_checks` |
| Network set to the optimised point | `build_reference_network` |
| One AC step | `reference_ac_step` |
| One DC step | `reference_dc_step` |
"""

import copy
import math

import numpy as np
import pandapower as pp
from scipy import sparse
from scipy.sparse import csgraph
from scipy.sparse.linalg import spsolve

from potpourri.validation.core_support import (
    horizon_labels,
    scaled_power_tolerance,
)
from potpourri.validation.model_checks import formulation_trait
from potpourri.validation.operating_point import (
    caller_bus_label,
    read_operating_point,
)
from potpourri.validation.physics import (
    bus_injections,
    read_controllable_positions,
)
from potpourri.validation.physics_ac import compute_line_flows
from potpourri.validation.physics_dc import (
    compute_dc_line_flows,
    compute_dc_trafo_flows,
)
from potpourri.validation.report import LEVEL_REFERENCE

CONVERGENCE = "reference_convergence"
VOLTAGE = "reference_ac_voltage"
ANGLE = "reference_ac_angle"
LINE_FLOW = "reference_ac_line_flow"
TRAFO_FLOW = "reference_ac_trafo_flow"
LINE_CURRENT = "reference_ac_line_current"
SLACK = "reference_ac_slack_power"
PV_REACTIVE = "reference_ac_pv_reactive"
DC_ANGLE = "reference_dc_angle"
DC_FLOW = "reference_dc_flow"
LPAC_REFERENCE = "reference_lpac"


def wrapped_angle_difference_degree(first_degree, second_degree):
    """Return the angle difference in (-180, 180] degrees (modulo 360).

    Args:
        first_degree: Angle in degrees.
        second_degree: Angle in degrees.

    Returns:
        `first - second` wrapped to (-180, 180].
    """
    difference = (first_degree - second_degree + 180.0) % 360.0 - 180.0
    if difference == -180.0:
        return 180.0
    return difference


def build_reference_network(opf, point):
    """Return a clean network set to the optimised operating point.

    Args:
        opf: The model object.
        point: The `OperatingPoint` of the step.

    Returns:
        A pandapower network that does not share data with the model's.
    """
    snapshot = opf._validation_inputs["tables"]
    net = copy.deepcopy(opf.net)
    for name, table in snapshot.items():
        net[name] = table.copy()
    for name in list(net.keys()):
        if name.startswith("res_"):
            net[name] = net[name].iloc[0:0]
    for label, power_mw in point.load_mw.items():
        net.load.at[label, "p_mw"] = power_mw
        net.load.at[label, "q_mvar"] = point.load_mvar.get(label, 0.0)
        net.load.at[label, "scaling"] = 1.0
    for position, power_mw in point.sgen_mw.items():
        net.sgen.at[position, "p_mw"] = power_mw
        net.sgen.at[position, "q_mvar"] = point.sgen_mvar.get(position, 0.0)
        net.sgen.at[position, "scaling"] = 1.0
    for (kind, label), power_mw in point.generator_mw.items():
        if kind == "gen":
            net.gen.at[label, "p_mw"] = power_mw
            net.gen.at[label, "scaling"] = 1.0
            bus = int(net.gen.at[label, "bus"])
            net.gen.at[label, "vm_pu"] = point.bus_vm_pu[bus]
        else:
            bus = int(net.ext_grid.at[label, "bus"])
            net.ext_grid.at[label, "vm_pu"] = point.bus_vm_pu[bus]
            net.ext_grid.at[label, "va_degree"] = math.degrees(
                point.bus_angle_rad[bus]
            )
    for bus, power_mw in point.device_mw.items():
        pp.create_sgen(
            net,
            bus,
            p_mw=power_mw,
            q_mvar=point.device_mvar.get(bus, 0.0),
            scaling=1.0,
        )
    taps, steps = read_controllable_positions(opf, snapshot, point.time_step)
    for label, position in taps.items():
        net.trafo.at[label, "tap_pos"] = position
    for label, step_value in steps.items():
        net.shunt.at[label, "step"] = step_value
    return net


def run_reference_power_flow(net):
    """Run the local pandapower AC power flow of the reference.

    Args:
        net: The network from `build_reference_network`.

    Returns:
        None; the results are in `net.res_*`. Raises pandapower's
        `LoadflowNotConverged` if it does not converge.
    """
    pp.runpp(
        net,
        calculate_voltage_angles=True,
        trafo_model="t",
        enforce_q_lims=False,
    )


def _declare_ac_families(builder, steps):
    """Declare the AC reference families."""
    texts = [
        (CONVERGENCE, "the reference power flow converged", ""),
        (VOLTAGE, "voltage magnitude equals the power flow", "p.u."),
        (ANGLE, "voltage angle equals the power flow (mod 360)", "degree"),
        (LINE_FLOW, "line end powers equal the power flow", "MW/MVAr"),
        (TRAFO_FLOW, "transformer end powers equal the power flow", "MW/MVAr"),
        (LINE_CURRENT, "line end currents equal the power flow", "kA"),
        (SLACK, "slack P and Q equal the power flow", "MW/MVAr"),
        (PV_REACTIVE, "PV generator Q equals the power flow", "MVAr"),
    ]
    for name, description, unit in texts:
        builder.declare_check(name, description, unit, LEVEL_REFERENCE)


def _compare_ac(opf, builder, net, point, tables, step):
    """Compare the optimised point with a converged power flow."""
    tolerances = builder.tolerances
    base_mva = float(opf._validation_inputs["sn_mva"])
    power_tolerance = tolerances.reference_power_mw
    flows = compute_line_flows(
        tables,
        float(opf._validation_inputs["f_hz"]),
        point.bus_vm_pu,
        point.bus_angle_rad,
    )
    for bus in point.bus_vm_pu:
        label = caller_bus_label(opf, bus)
        builder.compare_equal(
            VOLTAGE,
            "REFERENCE_VOLTAGE_MISMATCH",
            point.bus_vm_pu[bus],
            float(net.res_bus.at[bus, "vm_pu"]),
            tolerances.reference_voltage_pu,
            "p.u.",
            element_type="bus",
            element_id=label,
            time_step=step,
            component="vm_pu",
        )
        difference = wrapped_angle_difference_degree(
            math.degrees(point.bus_angle_rad[bus]),
            float(net.res_bus.at[bus, "va_degree"]),
        )
        builder.compare_equal(
            ANGLE,
            "REFERENCE_ANGLE_MISMATCH",
            difference,
            0.0,
            tolerances.reference_angle_degree,
            "degree",
            element_type="bus",
            element_id=label,
            time_step=step,
            component="va_degree difference",
        )
    for label, power in point.line_power.items():
        for column, value in (
            ("p_from_mw", power.from_mw),
            ("q_from_mvar", power.from_mvar),
            ("p_to_mw", power.to_mw),
            ("q_to_mvar", power.to_mvar),
        ):
            builder.compare_equal(
                LINE_FLOW,
                "REFERENCE_LINE_FLOW_MISMATCH",
                value,
                float(net.res_line.at[label, column]),
                power_tolerance,
                "MW/MVAr",
                element_type="line",
                element_id=label,
                time_step=step,
                component=column,
            )
        flow = flows.get(label)
        if flow is None:
            continue
        for column, value in (
            ("i_from_ka", flow.from_current_ka),
            ("i_to_ka", flow.to_current_ka),
        ):
            builder.compare_equal(
                LINE_CURRENT,
                "REFERENCE_LINE_CURRENT_MISMATCH",
                value,
                float(net.res_line.at[label, column]),
                tolerances.reference_current_ka,
                "kA",
                element_type="line",
                element_id=label,
                time_step=step,
                component=column,
            )
    for label, power in point.trafo_power.items():
        for column, value in (
            ("p_hv_mw", power.from_mw),
            ("q_hv_mvar", power.from_mvar),
            ("p_lv_mw", power.to_mw),
            ("q_lv_mvar", power.to_mvar),
        ):
            builder.compare_equal(
                TRAFO_FLOW,
                "REFERENCE_TRAFO_FLOW_MISMATCH",
                value,
                float(net.res_trafo.at[label, column]),
                power_tolerance,
                "MW/MVAr",
                element_type="trafo",
                element_id=label,
                time_step=step,
                component=column,
            )
    for (kind, label), power_mw in point.generator_mw.items():
        reactive = point.generator_mvar.get((kind, label), 0.0)
        if kind == "ext_grid":
            for column, value in (("p_mw", power_mw), ("q_mvar", reactive)):
                builder.compare_equal(
                    SLACK,
                    "REFERENCE_SLACK_MISMATCH",
                    value,
                    float(net.res_ext_grid.at[label, column]),
                    power_tolerance,
                    "MW/MVAr",
                    element_type="ext_grid",
                    element_id=label,
                    time_step=step,
                    component=column,
                )
        else:
            builder.compare_equal(
                PV_REACTIVE,
                "REFERENCE_PV_Q_MISMATCH",
                reactive,
                float(net.res_gen.at[label, "q_mvar"]),
                power_tolerance,
                "MVAr",
                element_type="gen",
                element_id=label,
                time_step=step,
                component="q_mvar",
            )
    return base_mva


def _expected_ac_counts(tables):
    """Return the comparison counts per family for one step."""
    lines = int(tables["line"]["in_service"].astype(bool).sum())
    trafos = int(tables["trafo"]["in_service"].astype(bool).sum())
    buses = len(tables["bus"])
    ext_grids = int(tables["ext_grid"]["in_service"].astype(bool).sum())
    gens = int(tables["gen"]["in_service"].astype(bool).sum())
    return {
        VOLTAGE: buses,
        ANGLE: buses,
        LINE_FLOW: lines * 4,
        TRAFO_FLOW: trafos * 4,
        LINE_CURRENT: lines * 2,
        SLACK: ext_grids * 2,
        PV_REACTIVE: gens,
    }


def reference_ac_step(opf, builder, step, notes):
    """Recompute one AC step with `pandapower.runpp` and compare.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        step: Time label or None.
        notes: List that receives caveats.

    Returns:
        True if the power flow converged and the step was compared.
    """
    tables = opf._validation_inputs["tables"]
    point = read_operating_point(opf, step)
    net = build_reference_network(opf, point)
    try:
        run_reference_power_flow(net)
    except pp.LoadflowNotConverged:
        builder.add_finding(
            CONVERGENCE,
            "REFERENCE_NOT_CONVERGED",
            "the reference power flow did not converge; this does not "
            "prove the point infeasible",
            time_step=step,
        )
        return False
    builder.count_checked(CONVERGENCE)
    _compare_ac(opf, builder, net, point, tables, step)
    return True


def _island_labels(bus_labels, branch_pairs):
    """Return `{bus: island number}` from the branch connectivity."""
    index_of_bus = {}
    for position, bus in enumerate(bus_labels):
        index_of_bus[bus] = position
    rows = []
    columns = []
    for first, second in branch_pairs:
        rows.append(index_of_bus[first])
        columns.append(index_of_bus[second])
    size = len(bus_labels)
    graph = sparse.coo_matrix(
        (np.ones(len(rows)), (rows, columns)), shape=(size, size)
    )
    _, labels = csgraph.connected_components(graph, directed=False)
    island_of_bus = {}
    for bus, position in index_of_bus.items():
        island_of_bus[bus] = int(labels[position])
    return island_of_bus


def reference_dc_step(opf, builder, step, notes):
    """Solve the reduced linear DC system of one step and compare.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        step: Time label or None.
        notes: List that receives caveats.

    Returns:
        True if every island with injections was solved and compared.
    """
    tables = opf._validation_inputs["tables"]
    convention = getattr(opf, "dc_convention", "matpower")
    point = read_operating_point(opf, step)
    buses = sorted(point.bus_angle_rad.keys())
    zero_angles = {}
    for bus in buses:
        zero_angles[bus] = 0.0
    branches = []
    branches.append(("line", compute_dc_line_flows))
    branches.append(("trafo", compute_dc_trafo_flows))
    injection_mw, _ = bus_injections(opf, point)
    shunt_mw = {}
    for _, shunt in tables["shunt"].iterrows():
        if bool(shunt["in_service"]):
            bus = int(shunt["bus"])
            shunt_mw[bus] = shunt_mw.get(bus, 0.0) + float(
                shunt["p_mw"]
            ) * float(shunt["step"])
    # Branch data: susceptance b (MW/rad) and offset (MW) per branch, from
    # evaluating the independent DC flow at angles (1, 0) and (0, 0).
    entries = []
    for kind, compute in branches:
        table = tables[kind]
        from_key = "from_bus" if kind == "line" else "hv_bus"
        to_key = "to_bus" if kind == "line" else "lv_bus"
        for label, row in table.iterrows():
            if not bool(row["in_service"]):
                continue
            first = int(row[from_key])
            second = int(row[to_key])
            if first not in point.bus_angle_rad:
                continue
            if second not in point.bus_angle_rad:
                continue
            unit = {bus: 0.0 for bus in buses}
            unit[first] = 1.0
            at_unit = compute(tables, unit, convention)[int(label)]
            at_zero = compute(tables, zero_angles, convention)[int(label)]
            entries.append(
                (
                    kind,
                    int(label),
                    first,
                    second,
                    at_unit.from_mw - at_zero.from_mw,
                    at_zero.from_mw,
                )
            )
    island_of_bus = _island_labels(
        buses, [(entry[2], entry[3]) for entry in entries]
    )
    slack_angle = {}
    for _, row in tables["ext_grid"].iterrows():
        if bool(row["in_service"]):
            bus = int(row["bus"])
            slack_angle[island_of_bus[bus]] = point.bus_angle_rad[bus]
    size = len(buses)
    index_of_bus = {bus: position for position, bus in enumerate(buses)}
    laplacian = sparse.lil_matrix((size, size))
    right_side = np.zeros(size)
    for bus in buses:
        right_side[index_of_bus[bus]] = injection_mw.get(
            bus, 0.0
        ) - shunt_mw.get(bus, 0.0)
    for _, _, first, second, susceptance, offset in entries:
        i = index_of_bus[first]
        j = index_of_bus[second]
        laplacian[i, i] += susceptance
        laplacian[j, j] += susceptance
        laplacian[i, j] -= susceptance
        laplacian[j, i] -= susceptance
        right_side[i] -= offset
        right_side[j] += offset
    solved = {}
    for island in sorted(set(island_of_bus.values())):
        members = [b for b in buses if island_of_bus[b] == island]
        if island not in slack_angle:
            builder.add_finding(
                DC_ANGLE,
                "REFERENCE_ISLAND_WITHOUT_SLACK",
                f"island of bus {caller_bus_label(opf, members[0])} has "
                "no slack bus; its angles are not determined",
                element_type="bus",
                element_id=caller_bus_label(opf, members[0]),
                time_step=step,
            )
            continue
        slack_bus = [
            b
            for b in members
            if abs(point.bus_angle_rad[b] - slack_angle[island]) < 1e-12
        ][0]
        free = [b for b in members if b != slack_bus]
        angles = {slack_bus: slack_angle[island]}
        if len(free) > 0:
            free_index = [index_of_bus[b] for b in free]
            reduced = laplacian.tocsr()[free_index, :][:, free_index]
            slack_column = laplacian.tocsr()[
                free_index, index_of_bus[slack_bus]
            ]
            rhs = right_side[free_index] - (
                slack_column.toarray().ravel() * slack_angle[island]
            )
            values = spsolve(reduced.tocsc(), rhs)
            for bus, value in zip(free, np.atleast_1d(values)):
                angles[bus] = float(value)
        solved.update(angles)
    tolerance_mw = scaled_power_tolerance(
        builder.tolerances, float(opf._validation_inputs["sn_mva"])
    )
    for bus, angle in solved.items():
        builder.compare_equal(
            DC_ANGLE,
            "REFERENCE_DC_ANGLE_MISMATCH",
            point.bus_angle_rad[bus],
            angle,
            builder.tolerances.angle_rad,
            "rad",
            element_type="bus",
            element_id=caller_bus_label(opf, bus),
            time_step=step,
            component="delta_rad",
        )
    for kind, label, first, second, susceptance, offset in entries:
        if first not in solved or second not in solved:
            continue
        reference_mw = susceptance * (solved[first] - solved[second]) + offset
        power = (
            point.line_power if kind == "line" else point.trafo_power
        ).get(label)
        if power is None:
            continue
        builder.compare_equal(
            DC_FLOW,
            "REFERENCE_DC_FLOW_MISMATCH",
            power.from_mw,
            reference_mw,
            tolerance_mw,
            "MW",
            element_type=kind,
            element_id=label,
            side="from",
            time_step=step,
            component="p_mw",
        )
    return True


def run_reference_checks(
    opf, builder, record, coverage, notes, reference_labels
):
    """Run the numerical reference for the requested steps.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
        record: The `SolveRecord` or None.
        coverage: The `CoverageSummary`, updated in place.
        notes: List that receives caveats.
        reference_labels: Steps to recompute; None means all.
    """
    trait = formulation_trait(opf)
    labels = horizon_labels(opf)
    if reference_labels is None:
        requested = list(labels)
    else:
        requested = list(reference_labels)
    coverage.reference_requested = list(requested)
    tables = opf._validation_inputs["tables"]
    if trait == "lpac":
        builder.declare_check(
            LPAC_REFERENCE,
            "numerical reference of the linearised AC formulation",
            level=LEVEL_REFERENCE,
        )
        builder.expect(LPAC_REFERENCE, 1)
        builder.mark_incomplete(
            LPAC_REFERENCE,
            "no reference is defined for the LPAC approximation; an AC "
            "power flow of its dispatch is a separate study",
        )
        return
    if trait == "dc":
        builder.declare_check(
            DC_ANGLE,
            "DC angles equal the reduced linear solve",
            "rad",
            LEVEL_REFERENCE,
        )
        builder.declare_check(
            DC_FLOW,
            "DC flows equal the reduced linear solve",
            "MW",
            LEVEL_REFERENCE,
        )
        buses = len(tables["bus"])
        branches = int(tables["line"]["in_service"].astype(bool).sum()) + int(
            tables["trafo"]["in_service"].astype(bool).sum()
        )
        builder.expect(DC_ANGLE, buses * len(requested))
        builder.expect(DC_FLOW, branches * len(requested))
        for step in requested:
            reference_dc_step(opf, builder, step, notes)
            coverage.reference_steps_checked.append(step)
        return
    _declare_ac_families(builder, len(requested))
    builder.expect(CONVERGENCE, len(requested))
    for name, count in _expected_ac_counts(tables).items():
        builder.expect(name, count * len(requested))
    for step in requested:
        if reference_ac_step(opf, builder, step, notes):
            coverage.reference_steps_checked.append(step)
