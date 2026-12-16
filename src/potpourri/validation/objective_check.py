# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Rebuild the supported standard objectives from the solved point.

The Pyomo value of every active objective is compared with a value rebuilt
here from the **raw variable values** and the **input tables**, never from
the model's own objective expression:

* `obj_v_deviation` (squared): `sum (v_b - 1)^2` over all ppc buses
  except the reference buses, plus `sum (v_b - v_ref)^2` over the reference
  buses, where `v_ref` is the `vm_pu` of the `ext_grid` (not 1), summed over
  the horizon.
* `obj_v_deviation` with `v_dev_pos` (L1): `sum |v_b - 1|` over all ppc
  buses (no slack special case).
* `Objective` (multi-period): the total served demand `sum pD` over loads
  and steps.
* `obj_poly_cost`: `sum cp0 + cp1 * P + cp2 * P^2` per `poly_cost` row, with
  P in MW and rows mapped by element label to the in-service ppc row (the
  model adds the label to the first row of its kind).

Any other active objective is evaluated numerically (finite value) but is
**not** reconstructed independently: the family is then INCOMPLETE and the
name is listed in the report, so a user cannot read the PASS as "objective
verified".

Reading guide
-------------
| Question | Function |
| --- | --- |
| Check all active objectives | `check_objective` |
| Reference voltage of the slack bus | `reference_voltage_by_ppc_bus` |
| Poly cost from the raw point | `rebuild_poly_cost` |
"""

import math

import pyomo.environ as pyo

from potpourri.validation.core_support import horizon_labels
from potpourri.validation.operating_point import (
    map_generator_rows,
    variable_value,
)
from potpourri.validation.report import LEVEL_PHYSICAL

OBJECTIVE_VALUE = "objective_value"


def reference_voltage_by_ppc_bus(opf):
    """Return `{ppc bus: vm_pu}` of the in-service ext_grid buses.

    Args:
        opf: The model object.

    Returns:
        The slack set points, taken from the copied `ext_grid` table.
    """
    tables = opf._validation_inputs["tables"]
    lookup = opf.net._pd2ppc_lookups["bus"]
    reference = {}
    ext_grid = tables["ext_grid"]
    for _, row in ext_grid.iterrows():
        if not bool(row["in_service"]):
            continue
        reference[int(lookup[int(row["bus"])])] = float(row["vm_pu"])
    return reference


def rebuild_poly_cost(opf, step=None):
    """Rebuild the polynomial generation cost from the raw point.

    Args:
        opf: The model object.
        step: Time label or None.

    Returns:
        The cost in currency per hour for that step, or None if a
        `poly_cost` row names an element that does not exist in service.
    """
    tables = opf._validation_inputs["tables"]
    base_mva = float(opf._validation_inputs["sn_mva"])
    poly_cost = tables.get("poly_cost")
    if poly_cost is None or len(poly_cost) == 0:
        return 0.0
    problems = []
    rows = map_generator_rows(opf, problems)
    row_of_element = {}
    for ppc_row, element in rows.items():
        row_of_element[element] = ppc_row
    sgen_positions = {}
    for position, label in enumerate(tables["sgen"].index):
        sgen_positions[int(label)] = position
    total = 0.0
    for _, row in poly_cost.iterrows():
        element_type = row["et"]
        label = int(row["element"])
        if element_type in ("ext_grid", "gen"):
            ppc_row = row_of_element.get((element_type, label))
            if ppc_row is None:
                continue
            power_pu = variable_value(opf.model, "pG", ppc_row, step)
        elif element_type == "sgen":
            position = sgen_positions.get(label)
            if position is None:
                return None
            power_pu = variable_value(opf.model, "psG", position, step)
        else:
            continue
        if power_pu is None:
            continue
        power_mw = power_pu * base_mva
        total += (
            float(row.get("cp0_eur", 0.0))
            + float(row.get("cp1_eur_per_mw", 0.0)) * power_mw
            + float(row.get("cp2_eur_per_mw2", 0.0)) * power_mw**2
        )
    return total


def _voltage(opf, bus, step):
    """Voltage magnitude of a ppc bus, p.u."""
    return variable_value(opf.model, "v", bus, step)


def _rebuild_voltage_deviation(opf, labels, l1):
    """Rebuild the voltage-deviation objective, or None if values missing."""
    model = opf.model
    reference = reference_voltage_by_ppc_bus(opf)
    total = 0.0
    for step in labels:
        for bus in model.B:
            magnitude = _voltage(opf, bus, step)
            if magnitude is None:
                return None
            if l1:
                total += abs(magnitude - 1.0)
            elif bus in reference:
                total += (magnitude - reference[bus]) ** 2
            else:
                total += (magnitude - 1.0) ** 2
    return total


def _rebuild_served_demand(opf, labels):
    """Rebuild the total demand objective, p.u., or None."""
    total = 0.0
    for step in labels:
        for load in opf.model.D:
            value = variable_value(opf.model, "pD", load, step)
            if value is None:
                return None
            total += value
    return total


def check_objective(opf, builder):
    """Compare every active objective with its independent rebuild.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
    """
    model = opf.model
    builder.declare_check(
        OBJECTIVE_VALUE,
        "Pyomo objective value equals an independent rebuild from the "
        "solved point and the input tables",
        level=LEVEL_PHYSICAL,
    )
    objectives = list(model.component_data_objects(pyo.Objective, active=True))
    if len(objectives) == 0:
        builder.mark_not_applicable(
            OBJECTIVE_VALUE, "the model has no active objective (power flow)"
        )
        return
    builder.expect(OBJECTIVE_VALUE, len(objectives))
    labels = horizon_labels(opf)
    unsupported = []
    for objective in objectives:
        name = objective.parent_component().local_name
        value = float(pyo.value(objective))
        if not math.isfinite(value):
            builder.add_finding(
                OBJECTIVE_VALUE,
                "OBJECTIVE_NOT_FINITE",
                f"objective '{name}' is not finite",
                component=name,
            )
            continue
        rebuilt = None
        if name == "obj_v_deviation":
            l1 = hasattr(model, "v_dev_pos")
            rebuilt = _rebuild_voltage_deviation(opf, labels, l1)
        elif name == "Objective" and hasattr(model, "D"):
            rebuilt = _rebuild_served_demand(opf, labels)
        elif name == "obj_poly_cost":
            rebuilt = rebuild_poly_cost(opf, labels[0])
        if rebuilt is None:
            unsupported.append(name)
            continue
        builder.compare_equal(
            OBJECTIVE_VALUE,
            "OBJECTIVE_MISMATCH",
            value,
            rebuilt,
            builder.tolerances.objective,
            "objective unit",
            element_type="objective",
            element_id=name,
            component=name,
        )
    if len(unsupported) > 0:
        builder.mark_incomplete(
            OBJECTIVE_VALUE,
            "not reconstructed independently: " + ", ".join(unsupported),
        )
