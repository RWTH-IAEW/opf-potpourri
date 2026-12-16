# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Plots of networks, grid-code envelopes and OPF results.

Plotting utilities for pandapower networks and OPF results (wind HC,
PQ/QU grid codes, generation bars).
"""

from dataclasses import dataclass
import copy

import pandapower as pp
import numpy as np
import matplotlib.pyplot as plt

from potpourri.models.bus_labels import (
    caller_bus_label_of_model_bus,
    res_bus_by_model_bus,
)
from potpourri.technologies.q_control import (
    hosting_capacity_q_bounds,
    hosting_capacity_qu_lines,
)


def set_plt_config():
    """Apply the RWTH Aachen corporate-design matplotlib style.

    Configure matplotlib rcParams with RWTH Aachen corporate-design
    colours and fonts.
    """
    config = {}
    config["textbreite"] = 16
    config["textbreite"] = config["textbreite"] / 2.54  # Umrechnung inches
    # Schriftreihenfolge für Plots (für Boxplots evt extra noch übergeben)
    colors = ["#00549F", "#407FB7", "#8EBAE5", "#C7DDF2", "#E8F1FA"]
    #  KL    OPF   AU    AUP  Q(U)  P(U)  BL  GR1 GR2
    #  Blau  Hell  Rot  Org  Viol  Grn  Gelb Lila Türk
    colors = [
        "#00549F",
        "#8EBAE5",
        "#CC071E",
        "#F6A800",
        "#612158",
        "#BDCD00",
        "#0098A1",
        "#FFED00",
        "#7A6FAC",
        #       AB37        AB74        AB22        ZH
        #          Grün    #Grün75    Grün50     Schwarz
        "#57AB27",
        "#8DC060",
        "#B8D698",
        "#000000",
    ]
    default_cycler = plt.cycler(color=colors)
    config["plot_settings"] = {
        # Select Backend
        # 'backend': 'pgf',
        # "pgf.texsystem": "pdflatex",
        # Text and Font
        # 'text.usetex': True,
        "text.latex.preamble": r"\usepackage{lmodern}",
        "font.family": "sans-serif",  #'serif',
        "font.style": "normal",
        "text.color": "000000",
        # 'axes.formatter.use_mathtext': True,
        # Font sizes
        "font.size": 10,
        "axes.titlesize": 10,
        "axes.labelsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 10,
        "figure.titlesize": 10,
        # Size
        "figure.constrained_layout.use": True,
        "savefig.dpi": 400,
        # Grid Lines
        "axes.axisbelow": True,
        "grid.linestyle": "--",
        "grid.linewidth": 0.5,
        # Legend
        "legend.fancybox": False,
        "legend.edgecolor": "black",
        "legend.framealpha": 1,
        "legend.labelspacing": 0.2,
        "legend.columnspacing": 0.5,
        ""
        # # Colors
        "axes.prop_cycle": default_cycler,
        # Boxplots
        # 'boxplot.flierprops.marker': '+',
        "boxplot.flierprops.markersize": 3.0,
    }
    plt.rcParams.update(config["plot_settings"])

    return config


def caller_bus_labels_of_model_buses(net, model_buses):
    """Translate model bus numbers into the labels of `net.res_bus`.

    A single-period model keeps `net.bus` and the `bus` columns of its
    element tables in its own `0..n-1` numbering, while `net.res_bus` is
    indexed by the caller's labels (`potpourri.models.bus_labels`). Use this
    before reading `net.res_bus` for a bus taken from an element table.

    Args:
        net: The model's network copy (for example `opf.net`).
        model_buses: Iterable of model bus numbers.

    Returns:
        List of `net.res_bus` index labels, in the order of `model_buses`.
        The numbers are returned unchanged when the network carries no bus
        origin (multi-period models, or networks that were not relabelled).
    """
    label_of_model_bus = caller_bus_label_of_model_bus(net)
    labels = []
    for model_bus in model_buses:
        if len(label_of_model_bus) == 0:
            labels.append(model_bus)
        else:
            labels.append(label_of_model_bus[int(model_bus)])
    return labels


def _copy_with_model_numbered_res_bus(net):
    """Return a copy of `net` whose `res_bus` uses the model bus numbers.

    The pandapower plot helpers look up bus geodata and element buses by the
    model numbers, so they need `res_bus` in that numbering as well.

    Args:
        net: The model's network copy.

    Returns:
        A deep copy; `net` itself is not changed.
    """
    net_copy = copy.deepcopy(net)
    net_copy.res_bus = res_bus_by_model_bus(net_copy)
    return net_copy


def plot_wind_potential(net):
    """Network map with markers scaled by wind potential.

    Plot a network map with marker size scaled to windpot_p_mw bus
    attribute.
    """
    # create marker trace with marker size scaled according to wind generation
    wind_pot_trace = pp.plotting.create_weighted_marker_trace(
        net,
        "bus",
        column_to_plot="windpot_p_mw",
        marker_scaling=2,
        trace_name="Wind potential",
    )
    pp.plotting.simple_plotly(
        net,
        bus_size=3,
        bus_color="black",
        additional_traces=wind_pot_trace,
        showlegend=False,
    )


def plot_wind_hc_results(nets, offset=None):
    """Plot HC wind generation on the network map for each net in nets."""
    # get maximum wind generation from all wind generator from all nets
    max_wind_gen = max([net.sgen[net.sgen.wind_hc].p_mw.max() for net in nets])
    figs = []
    for caller_net in nets:
        net = _copy_with_model_numbered_res_bus(caller_net)
        wind_index = net.sgen[net.sgen.wind_hc].index
        sgen_wind_bus = net.sgen.bus[wind_index]
        sgen_wind_p = net.res_sgen.p_mw[wind_index]
        net.res_bus.loc[sgen_wind_bus, "p_wind_mw"] = (
            sgen_wind_p.values.astype(float)
        )

        # create marker trace with marker size scaled to wind generation
        marker_trace = pp.plotting.create_weighted_marker_trace(
            net,
            "res_bus",
            elm_ids=net.res_bus.index[net.res_bus.p_wind_mw > 0],
            column_to_plot="p_wind_mw",
            marker_scaling=2,
            trace_name="P_wind",
        )

        # create bus trace with color map for wind generation
        bt = pp.plotting.create_bus_trace(
            net,
            buses=net.res_bus.index[net.res_bus.p_wind_mw > 0],
            cmap="ylorrd",
            colormap_column="p_wind_mw",
            cbar_title="Winderzeugung [MW]",
            cmax=max_wind_gen,
        )

        # add marker size information to bus trace
        bt[0]["marker"]["size"] = marker_trace["marker"]["size"]
        bt[0]["marker"]["sizemode"] = marker_trace["marker"]["sizemode"]
        bt[0]["text"] = marker_trace["text"]

        # adjust the position of the bus trace
        if offset:
            # offset = 0.01  # adjust this value as needed
            bt[0]["x"] = [x + offset for x in bt[0]["x"]]
            bt[0]["y"] = [y + offset for y in bt[0]["y"]]

        fig = pp.plotting.simple_plotly(
            net,
            bus_size=3,
            bus_color="black",
            additional_traces=bt,
            showlegend=False,
            auto_open=False,
        )
        fig.update_layout(
            {
                "paper_bgcolor": "rgba(0, 0, 0, 0)",
                "plot_bgcolor": "rgba(0, 0, 0, 0)",
            }
        )
        fig.show(renderer="browser")
        figs.append(fig)
    return figs


def _create_sgen_load_trace(net):
    """Return (sgen_trace, load_trace) marker traces for the given network."""
    load_trace = pp.plotting.create_weighted_marker_trace(
        net, "load", column_to_plot="p_mw", marker_scaling=2, color="green"
    )

    if "wind_hc" in net.sgen:
        sgen_ids = net.sgen.index[~net.sgen.wind_hc]
        sgen_trace = pp.plotting.create_weighted_marker_trace(
            net,
            "sgen",
            elm_ids=sgen_ids,
            column_to_plot="p_mw",
            marker_scaling=2,
            color="blue",
        )
    else:
        sgen_trace = pp.plotting.create_weighted_marker_trace(
            net, "sgen", column_to_plot="p_mw", marker_scaling=2, color="blue"
        )

    return sgen_trace, load_trace


def plot_wind_hc_sgens_loads(net):
    """Plot wind HC generators, other sgens, and loads on the network map."""
    net = _copy_with_model_numbered_res_bus(net)
    sgen_trace, load_trace = _create_sgen_load_trace(net)

    sgen_wind = net.sgen[net.sgen.wind_hc]
    net.res_bus.loc[sgen_wind.bus, "p_wind_mw"] = sgen_wind["p_mw"].values
    wind_trace = pp.plotting.create_weighted_marker_trace(
        net,
        "res_bus",
        elm_ids=net.res_bus.index[net.res_bus.p_wind_mw > 0],
        column_to_plot="p_wind_mw",
        marker_scaling=2,
        trace_name="P_wind",
    )

    pp.plotting.simple_plotly(
        net, bus_size=3, additional_traces=[wind_trace, sgen_trace, load_trace]
    )


def plot_sgen_load(net):
    """Plot sgen and load markers on the network map."""
    sgen_trace, load_trace = _create_sgen_load_trace(net)
    pp.plotting.simple_plotly(
        net, bus_size=3, additional_traces=[sgen_trace, load_trace]
    )


def plot_pq_gridcodes():
    """Grid-code P(Q) envelopes for wind variants 1-3.

    Plot P(Q) grid-code characteristic curves for wind generator
    variants 1-3.
    """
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

    # Variant 1
    ax.vlines(1.0, -0.23, 0.48, color=clrs[8])  # Pmax
    ax.vlines(0.1, -0.1, 0.1, color=clrs[8])  # Pmin
    ax.plot(
        [0.1, 0.2, 1], [-0.1, -0.23, -0.23], color=clrs[8], label="Variante 1"
    )  # Qmin(P)
    ax.plot([0.1, 0.2, 1], [0.1, 0.48, 0.48], color=clrs[8])  # Qmax(P)

    # Variant 2
    ax.vlines(1.0, -0.33, 0.41, color=clrs[7])  # Pmax
    ax.vlines(0.1, -0.1, 0.1, color=clrs[7])  # Pmin
    ax.plot(
        [0.1, 0.2, 1], [-0.1, -0.33, -0.33], color=clrs[7], label="Variante 2"
    )  # Qmin(P)
    ax.plot([0.1, 0.2, 1], [0.1, 0.41, 0.41], color=clrs[7])  # Qmax(P)

    # Variant 3
    ax.vlines(1.0, -0.41, 0.33, color=clrs[0])  # Pmax
    ax.vlines(0.1, -0.1, 0.1, color=clrs[0])  # Pmin
    ax.plot(
        [0.1, 0.2, 1], [-0.1, -0.41, -0.41], color=clrs[0], label="Variante 3"
    )  # Qmin(P)
    ax.plot([0.1, 0.2, 1], [0.1, 0.33, 0.33], color=clrs[0])  # Qmax(P)

    plt.xlabel("$P_{mom} / P_{inst}$")
    plt.ylabel("$Q / P_{inst}$")
    plt.yticks(np.arange(-0.5, 0.6, 0.1))
    plt.ylim(-0.5, 0.5)
    plt.legend(loc="center left", bbox_to_anchor=(0.6, 0.5))
    plt.show()


def plot_pq_res(nets, labels=None):
    """Scatter of P/Q operating points across networks.

    Scatter plot of P/Q operating points for HC and regular wind generators
    across nets.
    """
    clrs = [
        "#00549F",
        "#E30066",
        "#BDCD00",
        "#000000",
        "#FFED00",
        "#006165",
        "#0098A1",
        "#57AB27",
        "#F6A800",
        "#CC071E",
        "#A11035",
        "#612158",
        "#7A6FAC",
    ]
    marker = ["o", "*", "+", ".", ","]

    fig, ax = plt.subplots()

    # Variant 1
    ax.vlines(1.0, -0.23, 0.48, color=clrs[8])  # Pmax
    ax.vlines(0.1, -0.1, 0.1, color=clrs[8])  # Pmin
    ax.plot(
        [0.1, 0.2, 1], [-0.1, -0.23, -0.23], color=clrs[8], label="Variante 1"
    )  # Qmin(P)
    ax.plot([0.1, 0.2, 1], [0.1, 0.48, 0.48], color=clrs[8])  # Qmax(P)

    for i, net in enumerate(nets):
        if hasattr(net.sgen, "p_inst_mw") and (net.sgen.p_inst_mw != 0).any():
            net.sgen.p_inst_mw.fillna(0, inplace=True)
            sgens_to_plot = net.sgen.index[
                net.sgen.wind_hc
                & net.sgen.in_service
                & ((net.sgen.p_mw != 0) | (net.sgen.p_inst_mw != 0))
            ]
            sgen_wind = net.sgen.index[
                (net.sgen.type == "Wind")
                & ~net.sgen.wind_hc
                & net.sgen.in_service
                & ((net.sgen.p_mw != 0) | (net.sgen.p_inst_mw != 0))
            ]
        else:
            sgens_to_plot = net.sgen.index[
                net.sgen.wind_hc & net.sgen.in_service & net.sgen.p_mw != 0
            ]
            sgen_wind = net.sgen.index[
                (net.sgen.type == "Wind")
                & ~net.sgen.wind_hc
                & net.sgen.in_service
                & net.sgen.p_mw
                != 0
            ]
        # sgens = net.sgen.index[
        #     net.sgen.wind_hc & net.sgen.in_service
        #     & (net.sgen.p_mw != 0 or net.sgen.p_inst_mw != 0)
        # ]
        sgens = sgens_to_plot
        try:
            p_mw_wind_hc = (
                net.sgen.p_inst_mw[sgens].fillna(net.sgen.p_mw).values
            )
        except Exception:
            p_mw_wind_hc = net.sgen.p_mw[sgens].values
        line = ax.scatter(
            net.res_sgen.p_mw[sgens].values / p_mw_wind_hc,
            net.res_sgen.q_mvar[sgens].values / p_mw_wind_hc,
            color=clrs[i],
            marker=marker[0],
        )

        # sgen_wind = net.sgen.index[
        #     (net.sgen.type == 'Wind') & ~net.sgen.wind_hc
        #     & net.sgen.in_service
        #     & (net.sgen.p_mw != 0 or net.sgen.p_inst_mw != 0)
        # ]
        try:
            p_mw_wind = net.sgen.p_inst_mw[sgen_wind].values
        except Exception:
            p_mw_wind = net.sgen.p_mw[sgen_wind].values
        ax.scatter(
            net.res_sgen.p_mw[sgen_wind].values / p_mw_wind,
            net.res_sgen.q_mvar[sgen_wind].values / p_mw_wind,
            color=clrs[i + 1],
            marker=marker[1],
        )

        if labels:
            line.set_label(labels[i])

    if labels:
        plt.legend()

    plt.xlabel("$P/P_{inst}$")
    plt.ylabel("$Q/P_{inst}$")


def plot_qu_gridcodes():
    """Grid-code Q(U) envelopes for wind variants 1-3.

    Plot Q(U) grid-code characteristic curves for wind generator
    variants 1-3.
    """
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

    # Variant 1
    ax.plot(
        [96, 120, 127], [0.48, 0.48, -0.23], color=clrs[8], label="Variante 1"
    )  # Qmin(P)
    ax.plot([96, 103, 127], [0.48, -0.23, -0.23], color=clrs[8])  # Qmax(P)

    # Variant 2
    ax.plot(
        [96, 120, 127], [0.41, 0.41, -0.33], color=clrs[7], label="Variante 2"
    )  # Qmin(P)
    ax.plot([96, 103, 127], [0.41, -0.33, -0.33], color=clrs[7])  # Qmax(P)

    # Variant 3
    ax.plot(
        [96, 120, 127], [0.33, 0.33, -0.41], color=clrs[0], label="Variante 3"
    )  # Qmin(P)
    ax.plot([96, 103, 127], [0.33, -0.41, -0.41], color=clrs[0])  # Qmax(P)

    plt.xlabel("$U_{b} [kV]$")
    plt.ylabel("$Q / P_{inst}$")
    plt.yticks(np.arange(-0.5, 0.6, 0.1))
    plt.ylim(-0.5, 0.5)
    plt.legend(loc="center")
    plt.show()


@dataclass
class HostingCapacityQuEnvelope:
    """Corner points of the Q(U) envelope drawn by `plot_qu_res`.

    All voltages are in p.u. and all `Q/P` ratios are dimensionless
    (generator-positive: positive is capacitive).

    Attributes:
        q_max: Flat upper shelf of `Q/P`.
        q_min: Flat lower shelf of `Q/P` (negative).
        upper_shelf_left_at_pu: Voltage at which the upper ramp line falls
            below the upper shelf.
        lower_shelf_reached_at_pu: Voltage at which the lower ramp line
            reaches the lower shelf.
        upper_ratio_at_1p1_pu: Upper ramp line evaluated at 1.1 p.u.
        lower_ratio_at_0p9_pu: Lower ramp line evaluated at 0.9 p.u.
    """

    q_max: float
    q_min: float
    upper_shelf_left_at_pu: float
    lower_shelf_reached_at_pu: float
    upper_ratio_at_1p1_pu: float
    lower_ratio_at_0p9_pu: float


def hosting_capacity_qu_envelope(grid_code=None):
    """Compute the Q(U) envelope of the hosting-capacity check for plotting.

    The numbers come from
    [`hosting_capacity_qu_lines`][potpourri.technologies.q_control.hosting_capacity_qu_lines]
    and
    [`hosting_capacity_q_bounds`][potpourri.technologies.q_control.hosting_capacity_q_bounds],
    so the plot shows exactly the constraints the model uses.

    Args:
        grid_code: A grid code, a registry name or `None` for the default
            (VDE-AR-N 4120).

    Returns:
        A `HostingCapacityQuEnvelope`.
    """
    lines = hosting_capacity_qu_lines(grid_code)
    q_max, q_min = hosting_capacity_q_bounds(grid_code)
    upper_shelf_left_at_pu = (
        q_max - lines.upper_intercept
    ) / lines.upper_slope_per_pu
    lower_shelf_reached_at_pu = (
        q_min - lines.lower_intercept
    ) / lines.lower_slope_per_pu
    return HostingCapacityQuEnvelope(
        q_max=q_max,
        q_min=q_min,
        upper_shelf_left_at_pu=upper_shelf_left_at_pu,
        lower_shelf_reached_at_pu=lower_shelf_reached_at_pu,
        upper_ratio_at_1p1_pu=lines.upper_slope_per_pu * 1.1
        + lines.upper_intercept,
        lower_ratio_at_0p9_pu=lines.lower_slope_per_pu * 0.9
        + lines.lower_intercept,
    )


def plot_qu_res(nets, labels=None):
    """Scatter of Q/V operating points across networks.

    Scatter plot of Q/V operating points for HC and regular wind generators
    across nets.
    """
    envelope = hosting_capacity_qu_envelope()
    ymax = envelope.upper_ratio_at_1p1_pu
    ymin = envelope.lower_ratio_at_0p9_pu

    plt.style.use("rwth-word")
    clrs = [
        "#00549F",
        "#E30066",
        "#BDCD00",
        "#000000",
        "#FFED00",
        "#006165",
        "#0098A1",
        "#57AB27",
        "#F6A800",
        "#CC071E",
        "#A11035",
        "#612158",
        "#7A6FAC",
    ]
    marker = ["o", "*", "+", ".", ","]

    fig, ax = plt.subplots()
    ax.fill_between(
        [
            0.9,
            envelope.lower_shelf_reached_at_pu,
            envelope.upper_shelf_left_at_pu,
            1.1,
        ],
        [envelope.q_max, envelope.q_max, envelope.q_max, ymax],
        [ymin, envelope.q_min, envelope.q_min, envelope.q_min],
        color=clrs[8],
        alpha=0.2,
    )

    ax.plot(
        [0.9, envelope.upper_shelf_left_at_pu, 1.1, 1.1],
        [envelope.q_max, envelope.q_max, ymax, envelope.q_min],
        color=clrs[8],
    )  # Qmax(P)
    ax.plot(
        [0.9, 0.9, envelope.lower_shelf_reached_at_pu, 1.1],
        [envelope.q_max, ymin, envelope.q_min, envelope.q_min],
        color=clrs[8],
    )  # Qmin(P)

    plt.xticks(np.arange(0.9, 1.1, 0.05))
    plt.xlabel("$U_{b}$ [p.u.]")
    plt.ylabel("$Q_{w} / P_{w}$")

    for i, net in enumerate(nets):
        sgens_to_plot = net.sgen.index[
            net.sgen.wind_hc & net.sgen.in_service & net.sgen.p_mw
        ]
        try:
            p_mw = net.sgen.p_inst_mw[sgens_to_plot].values
        except Exception:
            p_mw = net.sgen.p_mw[sgens_to_plot].values
        line = ax.scatter(
            net.res_bus.vm_pu[
                caller_bus_labels_of_model_buses(
                    net, net.sgen.bus[sgens_to_plot]
                )
            ],
            net.res_sgen.q_mvar[sgens_to_plot].values / p_mw,
            color=clrs[i],
            marker=marker[0],
        )

        sgen_wind = net.sgen.index[
            (net.sgen.type == "Wind")
            & ~net.sgen.wind_hc
            & net.sgen.in_service
            & net.sgen.p_mw
        ]
        try:
            p_mw_wind = net.sgen.p_inst_mw[sgen_wind].values
        except Exception:
            p_mw_wind = net.sgen.p_mw[sgen_wind].values
        ax.scatter(
            net.res_bus.vm_pu[
                caller_bus_labels_of_model_buses(net, net.sgen.bus[sgen_wind])
            ],
            net.res_sgen.q_mvar[sgen_wind].values / p_mw_wind,
            color=clrs[i + 1],
            marker=marker[1],
        )
        if labels:
            line.set_label(labels[i])

    if labels:
        plt.legend()


def plot_all_pG(hcs):  # noqa: F811 — intentional override below
    """Bar chart of wind active power, from a dict of solutions.

    Bar plot of wind generator active power across multiple HC solution
    objects (dict-based version).
    """
    # Initialize an empty dictionary to store the values
    values = {}
    # Exclude list
    exclude_w = [105, 106, 110]
    # Iterate over all hcs
    for hc in hcs:
        # Iterate over all w in hc.model.WIND
        for w in hc.model.WIND:
            # Skip if w is in the exclude list
            if w in exclude_w:
                continue
            # If w is not in the dictionary, add it with an empty list as value
            if w not in values:
                values[w] = []
            # Append hc.model.pG[w] to the list corresponding to w
            values[w].append(hc.model.pG[w].value)
    # Create a bar plot for each w
    plot_index = 0
    plot_w = []
    for i, (w, vals) in enumerate(values.items()):
        # Skip if all values are smaller than 1e-3
        if all(val < 1e-3 for val in vals):
            continue
        # Plot a light-colored bar as background
        for j in range(len(vals)):
            plt.bar(
                plot_index + j / len(vals),
                max(vals),
                width=1 / len(vals),
                color="lightgray",
            )
        # Plot the actual bars
        plt.bar(
            [plot_index + j / len(vals) for j in range(len(vals))],
            vals,
            width=1 / len(vals),
        )
        plot_w.append(w)
        plot_index += 1

    plt.xlabel("Generator")
    plt.xticks(ticks=[])
    plt.ylabel("$P_{wind}$ [MW]")
    plt.show()


def plot_all_pG(hcs):  # noqa: F811
    """Bar chart of wind active power, from a list of solutions.

    Bar plot of wind generator active power across multiple HC solution
    objects (list-based version).
    """
    # Initialize an empty dictionary to store the values
    values = [[] for _ in range(len(hcs[0].model.WIND))]
    ws = list(hcs[0].model.WIND)

    # Iterate over all hcs
    for hc in hcs:
        # Iterate over all w in hc.model.WINDhcs
        for i, w in enumerate(ws):
            if hc.model.y[w].value:
                # Append hc.model.pG[w] to the list corresponding to w
                values[i].append(hc.model.pG[w].value)
            else:
                values[i].append(0)
    # Create a bar plot for each w
    for i, (i, vals) in enumerate(values):
        # Skip if all values are smaller than 1e-3
        if all(val < 1e-3 for val in vals):
            continue
        # Plot a light-colored bar as background
        for j in range(len(vals)):
            plt.bar(
                i + j / len(vals),
                max(vals),
                width=1 / len(vals),
                color="lightgray",
            )
        # Plot the actual bars
        plt.bar(
            [i + j / len(vals) for j in range(len(vals))],
            vals,
            width=1 / len(vals),
        )
    plt.xlabel("Generator Number")
    plt.ylabel("pG Value")
    plt.title("pG values for all w")
    plt.show()
