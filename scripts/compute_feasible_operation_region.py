# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Computation and plotting of the Feasible Operation Region (FOR).

The Feasible Operation Region is the set of all active / reactive power
(P, Q) combinations that the external grid connection points can realise
while satisfying all network constraints (voltage limits, line loading
limits, generator capability curves).

This module provides several sampling strategies for approximating the FOR
boundary:

* ``run_feasible_operation_region`` – angle-based sampling (36 directions).
* ``for_angle_based_sampling`` – refined angle-based sampling split into four
  quadrants.
* ``for_setpoint_based`` – eight cardinal direction setpoint optimisations.
* ``for_setpoint_based_with_directions`` – adaptive refinement that starts
  from eight directions and inserts additional samples between points that
  are too far apart on the boundary.
* ``node_for_setpoint_based_with_directions`` – same as above but for a
  single static generator node instead of the external grid.

Plotting
--------
``get_pq_to_plot`` flattens the nested boundary lists into plottable arrays.
``plot_hull`` visualises individual grid connection points plus their convex
or concave hull (requires *shapely* and *geopandas*).

Usage example
-------------
::

    net = sb.get_simbench_net("1-HV-mixed--0-no_sw")
    acopf = ACOPF(net)
    acopf.add_OPF()
    p, q, u, nets = for_setpoint_based_with_directions(acopf, stepsize=40)

Institut für Elektrische Anlagen und Netze, Digitalisierung und
Energiewirtschaft (IAEW)
Author: Steffen Kortmann (2023)
"""

import os
import warnings
import copy
import math

import matplotlib.pyplot as plt
import numpy as np
import simbench as sb
import pyomo.environ as pyo

# from shapely import concave_hull, MultiPoint, convex_hull
# import geopandas as gpd

from potpourri.models.ACOPF_base import ACOPF

os.environ.setdefault("NEOS_EMAIL", "your@email.com")
warnings.filterwarnings("ignore")

# ── Configuration ─────────────────────────────────────────────────────────────
SOLVER = "ipopt"
NET_NAME = "1-LV-rural1--0-sw"
LOAD_CASE = "lW"  # simbench load-case key: "lW", "hW", "hL", etc.
STEPSIZE = 100  # number of angle/direction samples for the FOR boundary
# ──────────────────────────────────────────────────────────────────────────────


def run_feasible_operation_region(opf):
    """Sample the FOR boundary by sweeping 36 power-factor angles.

    For each angle θ ∈ [0, 2π) a power-factor constraint
    Q = tan(θ)·P is imposed on every external-grid bus and the
    squared apparent power is maximised.  The resulting (P, Q) pairs
    trace the FOR boundary.

    Args:
        opf: A solved ``ACOPF`` (or compatible) instance whose Pyomo model
            contains ``eG``, ``pG``, and ``qG`` components.

    Returns:
        A tuple ``(boundary_P_values, boundary_Q_values)`` where each
        element is a list of lists indexed by external-grid index.
    """
    theta_values = np.linspace(0, 2 * np.pi, 36)
    n_ext_grids = len(list(opf.model.eG))
    boundary_P_values = [[] for _ in range(n_ext_grids)]
    boundary_Q_values = [[] for _ in range(n_ext_grids)]

    opf.model.obj = pyo.Objective(
        expr=sum(
            opf.model.pG[b0] ** 2 + opf.model.qG[b0] ** 2
            for b0 in opf.model.eG
        ),
        sense=pyo.maximize,
    )

    opf.model.tan_theta = pyo.Param(mutable=True, initialize=0.0)

    @opf.model.Constraint(opf.model.eG)
    def power_factor_constraint(model, b0):
        return model.qG[b0] == model.tan_theta * model.pG[b0]

    for theta in theta_values:
        opf.model.tan_theta = np.tan(theta)
        opf.solve()

        for g in opf.model.eG:
            print(pyo.value(opf.model.pG[g]))

        for b0 in opf.model.eG:
            boundary_P_values[b0].append(pyo.value(opf.model.pG[b0]))
            boundary_Q_values[b0].append(pyo.value(opf.model.qG[b0]))

    return boundary_P_values, boundary_Q_values


def for_angle_based_sampling(opf, n=36):
    """Sample the FOR boundary using angle-based optimisation in four quadrants.

    Splits *n* evenly spaced angles into four quadrant groups.  Each quadrant
    uses a sign combination (a, b) so that the linear objective
    ``a·P + b·|tan(θ)|·Q`` points into the correct half-plane, avoiding
    degenerate solutions near the axes.

    Args:
        opf: A solved ``ACOPF`` instance.
        n: Number of angle samples.  Must be a multiple of 4.

    Returns:
        A tuple ``(boundary_P_values, boundary_Q_values, boundary_U_values)``
        where each element is a list of lists indexed by external-grid index.
    """
    theta_values = np.linspace(0, 2 * np.pi, n)
    if n % 4 == 0:
        theta_splits = np.split(theta_values, 4)
    else:
        print("n has to be a multiple of 4")
        return [], [], []

    a = [-1, 1, 1, -1]
    b = [-1, -1, 1, 1]

    n_ext_grids = len(list(opf.model.eG))
    boundary_P_values = [[] for _ in range(n_ext_grids)]
    boundary_Q_values = [[] for _ in range(n_ext_grids)]
    boundary_U_values = [[] for _ in range(n_ext_grids)]

    opf.model.tan_theta = pyo.Param(mutable=True, initialize=0.0)

    @opf.model.Constraint(opf.model.eG)
    def power_factor_constraint(model, b0):
        return model.qG[b0] == model.tan_theta * model.pG[b0]

    opf.model.a = pyo.Param(initialize=-1, mutable=True)
    opf.model.b = pyo.Param(initialize=-1, mutable=True)
    opf.model.obj = pyo.Objective(
        expr=sum(
            opf.model.a * opf.model.pG[b0]
            + opf.model.b * abs(opf.model.tan_theta) * opf.model.qG[b0]
            for b0 in opf.model.eG
        ),
        sense=pyo.minimize,
    )

    for quad_idx, theta_i in enumerate(theta_splits):
        opf.model.a = a[quad_idx]
        opf.model.b = b[quad_idx]

        for theta in theta_i:
            opf.model.tan_theta = np.tan(theta)
            opf.solve()

            for g in opf.model.eG:
                print(pyo.value(opf.model.pG[g]))

            for b0 in opf.model.eG:
                boundary_P_values[b0].append(pyo.value(opf.model.pG[b0]))
                boundary_Q_values[b0].append(pyo.value(opf.model.qG[b0]))
                boundary_U_values[b0].append(ext_grid_bus_voltage_pu(opf, b0))

    return boundary_P_values, boundary_Q_values, boundary_U_values


def for_setpoint_based(opf, n=36):
    """Approximate the FOR using eight cardinal setpoint directions.

    Minimises ``-alpha·P - beta·Q`` for each of the eight (alpha, beta)
    combinations that point into the eight cardinal directions of the (P, Q)
    plane.

    Args:
        opf: A solved ``ACOPF`` instance.
        n: Unused parameter kept for API compatibility.

    Returns:
        A tuple ``(boundary_P_values, boundary_Q_values)`` where each
        element is a list of lists indexed by external-grid index.
    """
    alpha_beta = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
    ]
    opf.model.alpha = pyo.Param(initialize=0, mutable=True)
    opf.model.beta = pyo.Param(initialize=0, mutable=True)

    def setpoint_based(model):
        return sum(
            -model.pG[g] * model.alpha + -model.qG[g] * model.beta
            for g in model.eG
        )

    opf.model.obj = pyo.Objective(expr=setpoint_based, sense=pyo.minimize)

    n_ext_grids = len(list(opf.model.eG))
    boundary_P_values = [[] for _ in range(n_ext_grids)]
    boundary_Q_values = [[] for _ in range(n_ext_grids)]

    for alpha, beta in alpha_beta:
        opf.model.alpha = alpha
        opf.model.beta = beta
        opf.solve()
        print(pyo.value(opf.model.obj))

        for g in opf.model.eG:
            print(pyo.value(opf.model.pG[g]))

        for b0 in opf.model.eG:
            boundary_P_values[b0].append(pyo.value(opf.model.pG[b0]))
            boundary_Q_values[b0].append(pyo.value(opf.model.qG[b0]))

    return boundary_P_values, boundary_Q_values


def ext_grid_bus_voltage_pu(opf, ext_grid_label):
    """Return the solved voltage magnitude at the bus of one slack generator.

    The voltage variable `opf.model.v` is indexed by **ppc bus number**,
    whereas `opf.model.eG` holds slack generator labels. The two numberings
    only coincide by accident, so the bus is looked up in `opf.model.Gbs`.

    Args:
        opf: A solved `ACOPF` instance.
        ext_grid_label: Label from `opf.model.eG`.

    Returns:
        Voltage magnitude in p.u. at the bus the generator is connected to.
    """
    for generator_label, bus_number in opf.model.Gbs:
        if generator_label == ext_grid_label:
            return pyo.value(opf.model.v[bus_number])
    raise KeyError(f"slack generator {ext_grid_label} has no bus in Gbs")


def for_setpoint_based_with_directions(opf, stepsize=100, solver="ipopt"):
    """Compute an adaptive FOR boundary with automatic gap refinement.

    Algorithm
    ---------
    1. Solve the OPF for eight cardinal (alpha, beta) directions to obtain
       coarse boundary samples.
    2. Close the polygon by appending the first point at the end.
    3. Compute the normalised arc-length step ``d`` between consecutive
       points.  Insert additional samples wherever ``d >= stepsize / delta_max``.
    4. For gaps where ΔP dominates, sweep P linearly between the bounding
       points while optimising Q freely.
    5. For gaps where ΔQ dominates, sweep Q linearly while optimising P freely.

    Args:
        opf: An ``ACOPF`` instance with OPF constraints already added.
        stepsize: Target normalised step size.  Smaller values → denser
            sampling.
        solver: Pyomo solver name passed to ``opf.solve``.

    Returns:
        A tuple ``(boundary_P_values, boundary_Q_values, boundary_V_values,
        nets)`` where boundary lists are indexed as
        ``[ext_grid_index][refinement_pass]`` and *nets* contains deep-copied
        network states at each coarse corner point.
    """
    alpha_beta = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
    ]

    n_ext_grids = len(opf.model.eG)
    range_ext_grids = range(n_ext_grids)

    def _set_objective_function(model):
        model.alpha = pyo.Param(initialize=0, mutable=True)
        model.beta = pyo.Param(initialize=0, mutable=True)

        def setpoint_based(model):
            return sum(
                model.pG[g] * model.alpha + model.qG[g] * model.beta
                for g in model.eG
            )

        model.obj = pyo.Objective(expr=setpoint_based, sense=pyo.maximize)

    _set_objective_function(opf.model)

    boundary_P_values = [[] for _ in range_ext_grids]
    boundary_Q_values = [[] for _ in range_ext_grids]
    boundary_V_values = [[] for _ in range_ext_grids]
    nets = []
    p = [[] for _ in range_ext_grids]
    q = [[] for _ in range_ext_grids]
    v = [[] for _ in range_ext_grids]

    # ---- coarse pass: eight cardinal directions ---- #
    for alpha, beta in alpha_beta:
        opf.model.alpha = alpha
        opf.model.beta = beta
        opf.solve(solver=solver)

        for b0 in opf.model.eG:
            p[b0].append(pyo.value(opf.model.pG[b0]))
            q[b0].append(pyo.value(opf.model.qG[b0]))
            v[b0].append(ext_grid_bus_voltage_pu(opf, b0))

    for g in range_ext_grids:
        boundary_P_values[g].append(p[g])
        boundary_Q_values[g].append(q[g])
        boundary_V_values[g].append(v[g])

        # Close the polygon for gap detection.
        boundary_P_values[g][-1].append(boundary_P_values[g][-1][0])
        boundary_Q_values[g][-1].append(boundary_Q_values[g][-1][0])
        boundary_V_values[g][-1].append(boundary_V_values[g][-1][0])

    p_max = np.array([max(boundary_P_values[i][0]) for i in range_ext_grids])
    p_min = np.array([min(boundary_P_values[i][0]) for i in range_ext_grids])
    q_max = np.array([max(boundary_Q_values[i][0]) for i in range_ext_grids])
    q_min = np.array([min(boundary_Q_values[i][0]) for i in range_ext_grids])

    delta_p = abs(p_max - p_min)
    delta_q = abs(q_max - q_min)
    delta_max = np.max((delta_p, delta_q))
    d_max = stepsize / delta_max

    p_diff = [np.diff(boundary_P_values[i][0]) for i in range_ext_grids]
    q_diff = [np.diff(boundary_Q_values[i][0]) for i in range_ext_grids]
    ds = [
        np.sqrt((p_diff[g] / delta_p[g]) ** 2 + (q_diff[g] / delta_q[g]) ** 2)
        for g in range_ext_grids
    ]
    ind_next = [np.argwhere(ds[g] >= d_max) for g in range_ext_grids]
    ind_next = np.unique(np.concatenate(ind_next))

    tol = 0.1

    def _add_setpoint_constraints(model):
        """Add mutable P and Q setpoint band constraints to the model."""
        model.p_sp = pyo.Param(model.eG, initialize=0.0, mutable=True)

        @model.Constraint(model.eG)
        def p_eg_max(model, g):
            return model.pG[g] <= model.p_sp[g] + tol

        @model.Constraint(model.eG)
        def p_eg_min(model, g):
            return model.pG[g] >= model.p_sp[g] - tol

        model.q_sp = pyo.Param(model.eG, initialize=0.0, mutable=True)

        @model.Constraint(model.eG)
        def q_eg_max(model, g):
            return model.qG[g] <= model.q_sp[g] + tol

        @model.Constraint(model.eG)
        def q_eg_min(model, g):
            return model.qG[g] >= model.q_sp[g] - tol

    _add_setpoint_constraints(opf.model)

    opf.model.q_eg_min.deactivate()
    opf.model.q_eg_max.deactivate()

    # ---- refinement pass: P-dominated gaps ---- #
    p = [[] for _ in range_ext_grids]
    q = [[] for _ in range_ext_grids]
    v = [[] for _ in range_ext_grids]

    ind_alpha_0 = np.argwhere(
        abs(p_diff[0][ind_next]) >= abs(q_diff[0][ind_next])
    )

    for row in ind_alpha_0:
        ind = ind_next[row[0]]
        alpha = alpha_beta[ind][0]
        beta = alpha_beta[ind][1]

        opf.model.alpha = alpha
        opf.model.beta = beta

        opf.model.p_eg_min.deactivate()
        opf.model.p_eg_max.deactivate()
        opf.solve(solver=solver)

        nets.append(copy.deepcopy(opf.net))

        opf.model.p_eg_min.activate()
        opf.model.p_eg_max.activate()

        n_steps = math.ceil(
            max(abs(p_diff[g][ind]) for g in range(len(p_diff))) / stepsize
        )
        p_sp = np.array(
            [
                np.linspace(
                    boundary_P_values[g][0][ind],
                    boundary_P_values[g][0][ind + 1],
                    n_steps,
                )
                for g in range(len(boundary_P_values))
            ]
        )

        opf.model.alpha = 0

        for step in range(len(p_sp[0])):
            for g in opf.model.eG:
                opf.model.p_sp[g] = p_sp[g, step]
            opf.solve(solver=solver)

            if pyo.check_optimal_termination(opf.results):
                for g in opf.model.eG:
                    p[g].append(pyo.value(opf.model.pG[g]))
                    q[g].append(pyo.value(opf.model.qG[g]))
                for g in opf.model.eG:
                    v[g].append(ext_grid_bus_voltage_pu(opf, g))

    for i in range_ext_grids:
        boundary_P_values[i].append(p[i])
        boundary_Q_values[i].append(q[i])
        boundary_V_values[i].append(v[i])

    opf.model.p_eg_max.deactivate()
    opf.model.p_eg_min.deactivate()

    # ---- refinement pass: Q-dominated gaps ---- #
    p = [[] for _ in range_ext_grids]
    q = [[] for _ in range_ext_grids]
    v = [[] for _ in range_ext_grids]

    ind_beta_0 = np.argwhere(
        abs(p_diff[0][ind_next]) <= abs(q_diff[0][ind_next])
    )
    for row in ind_beta_0:
        ind = ind_next[row[0]]
        beta = alpha_beta[ind][1]
        alpha = alpha_beta[ind][0]

        n_steps = math.ceil(
            max(abs(q_diff[g][ind]) for g in range(len(q_diff))) / stepsize
        )

        q_sp = np.array(
            [
                np.linspace(
                    boundary_Q_values[g][0][ind],
                    boundary_Q_values[g][0][ind + 1],
                    n_steps,
                )
                for g in range(len(boundary_Q_values))
            ]
        )

        opf.model.alpha = alpha
        opf.model.beta = beta

        opf.model.q_eg_min.deactivate()
        opf.model.q_eg_max.deactivate()
        opf.solve(solver=solver)

        nets.append(copy.deepcopy(opf.net))

        opf.model.q_eg_min.activate()
        opf.model.q_eg_max.activate()

        opf.model.beta = 0

        for step in range(len(q_sp[0])):
            for g in opf.model.eG:
                opf.model.q_sp[g] = q_sp[g, step]
            opf.solve(solver=solver)
            for g in opf.model.eG:
                print(pyo.value(opf.model.pG[g]))
            if pyo.check_optimal_termination(opf.results):
                for g in opf.model.eG:
                    p[g].append(pyo.value(opf.model.pG[g]))
                    q[g].append(pyo.value(opf.model.qG[g]))
                for g in opf.model.eG:
                    v[g].append(ext_grid_bus_voltage_pu(opf, g))

    for i in range_ext_grids:
        boundary_P_values[i].append(p[i])
        boundary_Q_values[i].append(q[i])
        boundary_V_values[i].append(v[i])

    return boundary_P_values, boundary_Q_values, boundary_V_values, nets


def node_for_setpoint_based_with_directions(opf, w, stepsize=100):
    """Compute the FOR for a single static generator node *w*.

    Mirrors ``for_setpoint_based_with_directions`` but sweeps the capability
    region of one static generator (indexed *w* in ``opf.model.sG``) rather
    than the aggregated external-grid injection.

    Args:
        opf: An ``ACOPF`` instance with OPF constraints already added.
            Must already have ``p_eg_min``/``p_eg_max`` and
            ``q_eg_min``/``q_eg_max`` constraints (added externally before
            calling this function).
        w: Integer index of the static generator in ``opf.model.sG``.
        stepsize: Target normalised step size for gap refinement.

    Returns:
        A tuple ``(boundary_P_values, boundary_Q_values, boundary_V_values,
        nets)`` for the single generator node.
    """
    alpha_beta = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
    ]

    n_ext_grids = 1
    range_ext_grids = range(n_ext_grids)

    def _set_objective_function(model):
        model.alpha = pyo.Param(initialize=0, mutable=True)
        model.beta = pyo.Param(initialize=0, mutable=True)

        def setpoint_based(model):
            return model.psG[w] * model.alpha + model.qsG[w] * model.beta

        model.obj = pyo.Objective(expr=setpoint_based, sense=pyo.maximize)

    _set_objective_function(opf.model)

    boundary_P_values = [[] for _ in range_ext_grids]
    boundary_Q_values = [[] for _ in range_ext_grids]
    boundary_V_values = [[] for _ in range_ext_grids]
    nets = []
    p = [[] for _ in range_ext_grids]
    q = [[] for _ in range_ext_grids]
    v = [[] for _ in range_ext_grids]

    # ---- coarse pass ---- #
    for alpha, beta in alpha_beta:
        opf.model.alpha = alpha
        opf.model.beta = beta
        opf.solve()

        for b0 in range_ext_grids:
            p[b0].append(pyo.value(opf.model.psG[w]))
            q[b0].append(pyo.value(opf.model.qsG[w]))

    for g in range_ext_grids:
        boundary_P_values[g].append(p[g])
        boundary_Q_values[g].append(q[g])
        boundary_V_values[g].append(v[g])

        boundary_P_values[g][-1].append(boundary_P_values[g][-1][0])
        boundary_Q_values[g][-1].append(boundary_Q_values[g][-1][0])

    p_max = np.array([max(boundary_P_values[i][0]) for i in range_ext_grids])
    p_min = np.array([min(boundary_P_values[i][0]) for i in range_ext_grids])
    q_max = np.array([max(boundary_Q_values[i][0]) for i in range_ext_grids])
    q_min = np.array([min(boundary_Q_values[i][0]) for i in range_ext_grids])

    delta_p = abs(p_max - p_min)
    delta_q = abs(q_max - q_min)
    delta_max = np.max((delta_p, delta_q))
    d_max = stepsize / delta_max

    p_diff = [np.diff(boundary_P_values[i][0]) for i in range_ext_grids]
    q_diff = [np.diff(boundary_Q_values[i][0]) for i in range_ext_grids]
    ds = [
        np.sqrt((p_diff[g] / delta_p[g]) ** 2 + (q_diff[g] / delta_q[g]) ** 2)
        for g in range_ext_grids
    ]
    ind_next = [np.argwhere(ds[g] >= d_max) for g in range_ext_grids]
    ind_next = np.unique(np.concatenate(ind_next))

    opf.model.q_eg_min.deactivate()
    opf.model.q_eg_max.deactivate()

    # ---- refinement: P-dominated gaps ---- #
    p = [[], [], []]
    q = [[], [], []]
    v = [[], [], []]

    ind_alpha_0 = np.argwhere(
        abs(p_diff[0][ind_next]) >= abs(q_diff[0][ind_next])
    )

    for row in ind_alpha_0:
        ind = ind_next[row[0]]
        alpha = alpha_beta[ind][0]
        beta = alpha_beta[ind][1]

        opf.model.alpha = alpha
        opf.model.beta = beta

        opf.model.p_eg_min.deactivate()
        opf.model.p_eg_max.deactivate()
        opf.solve()

        nets.append(copy.deepcopy(opf.net))

        opf.model.p_eg_min[w].activate()
        opf.model.p_eg_max[w].activate()

        n_steps = math.ceil(
            max(abs(p_diff[g][ind]) for g in range(len(p_diff))) / stepsize
        )
        p_sp = np.array(
            [
                np.linspace(
                    boundary_P_values[g][0][ind],
                    boundary_P_values[g][0][ind + 1],
                    n_steps,
                )
                for g in range(len(boundary_P_values))
            ]
        )

        opf.model.alpha = 0

        for step in range(len(p_sp[0])):
            for g in range_ext_grids:
                opf.model.p_sp[w] = p_sp[g, step]
            opf.solve()

            if pyo.check_optimal_termination(opf.results):
                for g in range_ext_grids:
                    p[g].append(pyo.value(opf.model.psG[w]))
                    q[g].append(pyo.value(opf.model.qsG[w]))

    for i in range_ext_grids:
        boundary_P_values[i].append(p[i])
        boundary_Q_values[i].append(q[i])
        boundary_V_values[i].append(v[i])

    opf.model.p_eg_max.deactivate()
    opf.model.p_eg_min.deactivate()

    # ---- refinement: Q-dominated gaps ---- #
    ind_beta_0 = np.argwhere(
        abs(p_diff[0][ind_next]) <= abs(q_diff[0][ind_next])
    )
    for row in ind_beta_0:
        ind = ind_next[row[0]]
        beta = alpha_beta[ind][1]
        alpha = alpha_beta[ind][0]

        n_steps = math.ceil(
            max(abs(q_diff[g][ind]) for g in range(len(q_diff))) / stepsize
        )

        q_sp = np.array(
            [
                np.linspace(
                    boundary_Q_values[g][0][ind],
                    boundary_Q_values[g][0][ind + 1],
                    n_steps,
                )
                for g in range(len(boundary_Q_values))
            ]
        )

        opf.model.alpha = alpha
        opf.model.beta = beta

        opf.model.q_eg_min.deactivate()
        opf.model.q_eg_max.deactivate()
        opf.solve()

        nets.append(copy.deepcopy(opf.net))

        opf.model.q_eg_min[w].activate()
        opf.model.q_eg_max[w].activate()

        opf.model.beta = 0

        for step in range(len(q_sp[0])):
            for g in range_ext_grids:
                opf.model.q_sp[w] = q_sp[g, step]
            opf.solve()

            if pyo.check_optimal_termination(opf.results):
                for g in range_ext_grids:
                    p[g].append(pyo.value(opf.model.psG[w]))
                    q[g].append(pyo.value(opf.model.qsG[w]))

    for i in range_ext_grids:
        boundary_P_values[i].append(p[i])
        boundary_Q_values[i].append(q[i])
        boundary_V_values[i].append(v[i])

    return boundary_P_values, boundary_Q_values, boundary_V_values, nets


def get_pq_to_plot(p, q):
    """Flatten FOR boundary lists into plottable (P, Q) arrays.

    Accepts both the flat ``[v1, v2, ...]`` structure returned by
    ``for_setpoint_based`` and the nested ``[[v1, ...], [v2, ...]]``
    structure returned by ``for_setpoint_based_with_directions``.

    Args:
        p: List indexed by ext_grid, each element either a flat list of
            P-values or a list of lists (one per refinement pass).
        q: Corresponding structure for Q values.

    Returns:
        A tuple ``(pq, pq_tot)`` where *pq* is a list of Nx2 arrays (one per
        external grid) and *pq_tot* is the element-wise sum of all grids.
    """
    pq = []
    for i in range(len(p)):
        # Flat list when elements are scalars; nested list otherwise.
        if p[i] and isinstance(p[i][0], (int, float, np.floating)):
            p_i = list(p[i])
            q_i = list(q[i])
        else:
            p_i = [v for p_list in p[i] for v in p_list]
            q_i = [v for q_list in q[i] for v in q_list]
        pq.append(np.array((p_i, q_i)).T)

    pq_tot = sum(pq_i for pq_i in pq)
    return pq, pq_tot


def plot_for(p, q, baseMVA, save_path=None):
    """Plot FOR boundary samples and filled polygon for every external grid.

    Converts per-unit boundary lists to MW / MVAr, sorts all samples by
    angle from their centroid to form a closed polygon, and plots one
    colour per external-grid connection point.

    Args:
        p: Nested boundary P list (per-unit) from a sampling function.
        q: Corresponding nested boundary Q list (per-unit).
        baseMVA: System base MVA used for the p.u. conversion.
        save_path: File path (string) to save the figure; parent directory
            is created automatically.  If *None* the figure is not saved.

    Returns:
        tuple: ``(fig, ax)`` – Matplotlib Figure and Axes objects.
    """
    pq, _ = get_pq_to_plot(p, q)

    colors = [
        "#00549F",
        "#E30066",
        "#57AB27",
        "#F6A800",
        "#0098A1",
        "#612158",
        "#CC071E",
    ]

    fig, ax = plt.subplots(figsize=(7, 6))

    for i, pts in enumerate(pq):
        pts_mw = pts * baseMVA
        clr = colors[i % len(colors)]

        centroid = pts_mw.mean(axis=0)
        angles = np.arctan2(
            pts_mw[:, 1] - centroid[1], pts_mw[:, 0] - centroid[0]
        )
        order = np.argsort(angles)
        poly = np.vstack([pts_mw[order], pts_mw[order[0]]])

        ax.fill(poly[:, 0], poly[:, 1], alpha=0.15, color=clr)
        ax.plot(poly[:, 0], poly[:, 1], "-", color=clr, linewidth=1.5)
        ax.scatter(
            pts_mw[:, 0],
            pts_mw[:, 1],
            s=20,
            color=clr,
            zorder=3,
            label=f"Ext. grid {i}",
        )

    ax.set_xlabel("P [MW]")
    ax.set_ylabel("Q [MVAr]")
    ax.set_title("Feasible Operation Region")
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.set_aspect("equal")
    fig.tight_layout()

    if save_path is not None:
        os.makedirs(os.path.dirname(save_path) or ".", exist_ok=True)
        fig.savefig(save_path, dpi=150, bbox_inches="tight")

    return fig, ax


def plot_hull(p, q, ratio=0.1):
    """Plot the FOR boundary points and their convex / concave hulls.

    Requires *shapely* and *geopandas* (commented-out imports at the top of
    this module).  Falls back to convex hull if a concave hull cannot be
    computed.

    Args:
        p: Nested boundary P list as returned by the sampling functions.
        q: Corresponding nested boundary Q list.
        ratio: Concave-hull ratio passed to ``shapely.concave_hull``.  A
            value of 0 gives a convex hull; 1 gives the tightest fit.

    Returns:
        A tuple ``(figs, axs)`` – lists of Matplotlib Figure and Axes objects,
        one entry per external grid plus one combined figure.
    """
    pq = []
    for i in range(len(p)):
        p_i = [p_mw for p_list in p[i] for p_mw in p_list]
        q_i = [q_mw for q_list in q[i] for q_mw in q_list]
        pq.append(np.array((p_i, q_i)).T)

    clrs = [
        "#00549F",
        "#000000",
        "#E30066",
        "#FFED00",
        "#006165",
        "#0098A1",
        "#57AB27",
        "#BDCD00",
        "#F6A800",
        "#CC071E",
        "#A11035",
        "#612158",
        "#7A6FAC",
    ]

    fig, ax = plt.subplots()
    figs = [fig]
    axs = [ax]

    for i, points in enumerate(pq):
        fig_i, ax_i = plt.subplots()
        clr = clrs[i + 6]

        ax.plot(
            points[:, 0],
            points[:, 1],
            ".",
            label="Slack #" + str(i),
            color=clr,
        )
        ax.legend()

        ax_i.plot(
            points[:, 0],
            points[:, 1],
            ".",
            label="Slack #" + str(i),
            color=clr,
        )

        try:
            hull = concave_hull(MultiPoint(points), ratio)  # noqa: F821
        except Exception as e:
            print("Creating convex hull instead of concave hull: " + str(e))
            hull = convex_hull(MultiPoint(points))  # noqa: F821

        polygon = gpd.GeoSeries(hull)  # noqa: F821
        polygon.plot(ax=ax, alpha=0.2, color=clr)
        polygon.boundary.plot(ax=ax, edgecolor=clr, linewidth=2)

        polygon.plot(ax=ax_i, alpha=0.2, color=clr)
        polygon.boundary.plot(ax=ax_i, edgecolor=clr, linewidth=2)
        ax_i.set_xlabel("P [MW]")
        ax_i.set_ylabel("Q [MVar]")
        figs.append(fig_i)
        axs.append(ax_i)

        ax.set_xlabel("P [MW]")
        ax.set_ylabel("Q [MVar]")

    for axes in axs:
        axes.grid()
        axes.set_aspect("equal")

    return figs, axs


if __name__ == "__main__":
    # ------------------------------------------------------------------ #
    # Network setup                                                        #
    # ------------------------------------------------------------------ #
    # 1-LV-rural1--0-sw: 15 buses, 1 ext grid, 4 PV sgens.
    # PV is set controllable so the OPF can curtail active power and vary
    # reactive power to reach FOR boundary points.

    net = sb.get_simbench_net(NET_NAME)

    factors = net.loadcases.loc[LOAD_CASE]
    net.load.p_mw *= factors["pload"]
    net.load.q_mvar *= factors["qload"]
    net.sgen.loc[net.sgen.type == "PV", "scaling"] = factors["PV_p"]
    net.ext_grid.vm_pu = factors["Slack_vm"]

    # ---- FOR computation on the LV network with controllable PV ---- #
    net_for = copy.deepcopy(net)
    net_for.sgen["controllable"] = True
    net_for.sgen["p_inst_mw"] = net_for.sgen["p_mw"]
    net_for.load["controllable"] = True
    # SimBench leaves tap_changer_type None, which pandapower 3.x reads as
    # "no tap changer"; the OPF only controls a tap pandapower would apply.
    net_for.trafo["tap_changer_type"] = "Ratio"

    acopf = ACOPF(net_for)
    acopf.add_OPF()
    acopf.enable_oltc(mode="continuous")

    p, q, u, nets = for_setpoint_based_with_directions(
        acopf, stepsize=STEPSIZE, solver=SOLVER
    )

    # ---- Plot and save the FOR ---- #
    os.makedirs("results", exist_ok=True)
    save_path = "results/for_lv_rural1_lw.png"
    plot_for(p, q, baseMVA=acopf.baseMVA, save_path=save_path)
    plt.close("all")
    print(f"FOR plot saved to {save_path}")
