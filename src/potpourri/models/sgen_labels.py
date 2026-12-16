# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Sgen labels versus model positions.

pandapower addresses a static generator by its **label**, the row index of
`net.sgen`. The Pyomo models address it by its **position**: the set `sG` and
every sgen variable (`psG`, `qsG`, ...) and parameter (`PsG`, ...) are indexed
`0..n-1` in table order. The two agree only when the labels are exactly
`0, 1, ..., n-1` in table order, which is the case for freshly built or
SimBench networks but not for filtered, sorted or concatenated tables.

Reading a position as a label (or the reverse) is silent: the solve reports
success and the wrong plant receives a cost, a profile, a rating or a result.
To make that impossible the models **renumber the sgen table of their own
network copy to positions when they are built** and remember the caller's
labels under `SGEN_ORIGIN_KEY`.
Everything inside the model (including `net.sgen.at[position, ...]` lookups in
the device modules) is then position-consistent. Cost rows in
`net.poly_cost` keep the caller's labels and are translated through the same
map. When results are written back, the caller's labels are restored on
`net.sgen` and `net.res_sgen`, so `net.res_sgen.loc[label]` means what the
caller expects.

| Question | Function |
| --- | --- |
| Renumber sgens to positions at build time | `normalise_sgen_index` |
| Which position belongs to a caller label | `sgen_position_of_label` |
| Position-index `net.sgen` before writing | `use_model_sgen_positions` |
| Give the caller's labels back afterwards | `restore_caller_sgen_labels` |
"""

import pandas as pd

#: Key under which a model's network copy stores the caller's sgen labels, as a
#: list in model position order (`labels[position]` is the caller's label).
SGEN_ORIGIN_KEY = "_potpourri_sgen_origin"


def normalise_sgen_index(net):
    """Renumber `net.sgen` to positions and remember the caller's labels.

    Call this once on the model's own copy of the network, before any
    power flow or model construction. The table order is kept.

    Args:
        net: The model's deep copy of the caller's pandapower network. Its
            `sgen` table is renumbered in place.

    Returns:
        The same network, for chaining. `net[SGEN_ORIGIN_KEY]` holds the
        caller's labels in position order (also when they already were
        `0..n-1`).
    """
    caller_labels = list(net.sgen.index)
    net[SGEN_ORIGIN_KEY] = caller_labels
    net.sgen.index = pd.RangeIndex(len(caller_labels))
    return net


def _caller_labels(net):
    """Return the caller's sgen labels in position order, or None if unknown.

    Args:
        net: A network, possibly built by a potpourri model.

    Returns:
        The stored list, or None when the network was not normalised or the
        sgen table has changed length since (then the map is not trusted).
    """
    stored_labels = net.get(SGEN_ORIGIN_KEY)
    if stored_labels is None:
        return None
    if len(stored_labels) != len(net.sgen):
        return None
    return stored_labels


def sgen_position_of_label(net):
    """Map each caller sgen label to its model position.

    Args:
        net: The model's network copy.

    Returns:
        Dict `{caller label: position}`. Without a stored origin the labels
        of `net.sgen` themselves are the keys (identity for a table that was
        never renumbered).
    """
    labels = _caller_labels(net)
    if labels is None:
        labels = list(net.sgen.index)
    position_of_label = {}
    for position, label in enumerate(labels):
        position_of_label[label] = position
    return position_of_label


def use_model_sgen_positions(net):
    """Make `net.sgen` position-indexed (`0..n-1`) before results are written.

    Idempotent. The result writers address sgens by model position, so they
    call this first; `restore_caller_sgen_labels` undoes it at the end. Does
    nothing when no origin is stored (a network that was not built by a
    model keeps its labels), exactly like its counterpart.

    Args:
        net: The model's network copy. `net.sgen` is renumbered in place.
    """
    labels = _caller_labels(net)
    if labels is None:
        return
    net.sgen.index = pd.RangeIndex(len(net.sgen))


def restore_caller_sgen_labels(net):
    """Give `net.sgen` and `net.res_sgen` the caller's labels back.

    Idempotent. Does nothing when no origin is stored (a network that was not
    built by a model).

    Args:
        net: The model's network copy, with position-indexed `sgen` and a
            `res_sgen` of the same length.
    """
    labels = _caller_labels(net)
    if labels is None:
        return
    caller_index = pd.Index(labels)
    net.sgen.index = caller_index
    if len(net.res_sgen) == len(caller_index):
        net.res_sgen.index = caller_index
