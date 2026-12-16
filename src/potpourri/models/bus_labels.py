# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Bus labels versus model bus numbers (single-period models).

The single-period models merge buses that a closed zero-impedance bus-bus
switch joins and renumber the remaining buses to `0..n-1` inside their own
copy of the network (`preprocess_grid`). The caller's labels are remembered
under `BUS_ORIGIN_KEY` as `{caller bus label: model bus number}`.

Everything inside the model (element tables, `net._pd2ppc_lookups`, the Pyomo
sets) uses the model numbers. The table the caller reads, `net.res_bus`, must
use the caller's labels, otherwise `res_bus.loc[1]` silently shows another
bus whenever the labels are not already `0..n-1` in sorted order. The result
writer therefore calls `restore_caller_bus_labels` after everything has been
written, in the same way `potpourri.models.sgen_labels` restores sgen labels.

If several caller buses were fused into one model bus, `res_bus` carries one
row for the fused bus, labelled with the lowest of the fused caller labels.
Networks without renumbering (multi-period models, or buses that already are
`0..n-1` without fusion) are not changed at all.

| Question | Function |
| --- | --- |
| Which caller label names a model bus | `caller_bus_label_of_model_bus` |
| Give `res_bus` the caller's labels | `restore_caller_bus_labels` |
| `res_bus` indexed by model bus numbers again | `res_bus_by_model_bus` |
"""

#: Key under which `preprocess_grid` stores `{caller bus index: model bus
#: index}` on the preprocessed network. Read it through
#: `potpourri.diagnostics.mappings`, which also handles the models that do
#: no preprocessing at all.
BUS_ORIGIN_KEY = "_potpourri_bus_origin"


def caller_bus_label_of_model_bus(net):
    """Map each model bus number to the caller label that names it.

    Args:
        net: The model's network copy.

    Returns:
        Dict `{model bus number: caller bus label}`. When several caller
        buses were fused into one model bus, the lowest label is used.
        Empty when the network carries no bus origin.
    """
    origin = net.get(BUS_ORIGIN_KEY)
    label_of_model_bus = {}
    if origin is None:
        return label_of_model_bus
    for caller_label, model_bus in origin.items():
        model_bus = int(model_bus)
        if model_bus not in label_of_model_bus:
            label_of_model_bus[model_bus] = caller_label
        elif caller_label < label_of_model_bus[model_bus]:
            label_of_model_bus[model_bus] = caller_label
    return label_of_model_bus


def _res_bus_is_labelled_by_caller(net, label_of_model_bus):
    """Whether `net.res_bus` already carries the caller's labels.

    Args:
        net: The model's network copy.
        label_of_model_bus: Result of `caller_bus_label_of_model_bus`.

    Returns:
        True if the index of `res_bus` equals the caller labels in model bus
        order and differs from the model numbers.
    """
    model_numbers = list(net.bus.index)
    expected_labels = []
    for model_bus in model_numbers:
        expected_labels.append(label_of_model_bus[model_bus])
    return list(net.res_bus.index) == expected_labels


def restore_caller_bus_labels(net):
    """Index `net.res_bus` by the caller's bus labels.

    Call this after every result table has been written, because the writers
    address buses by model number. Does nothing when no origin is stored
    or when `res_bus` does not have one row per model bus.

    Args:
        net: The model's network copy. `net.res_bus` is re-indexed in place;
            the row order (model bus order) is kept.
    """
    label_of_model_bus = caller_bus_label_of_model_bus(net)
    if len(label_of_model_bus) == 0:
        return
    if len(net.res_bus) != len(net.bus):
        return
    new_labels = []
    for model_bus in net.res_bus.index:
        if model_bus not in label_of_model_bus:
            return
        new_labels.append(label_of_model_bus[model_bus])
    net.res_bus.index = new_labels


def res_bus_by_model_bus(net):
    """Return `net.res_bus` indexed by model bus numbers.

    Diagnostics relate bus results to the model's element tables, which use
    the model numbers. This gives them that view without touching the table
    the caller reads.

    Args:
        net: The model's network copy.

    Returns:
        A copy of `net.res_bus` indexed by model bus numbers, or the table
        itself when no relabelling applies.
    """
    label_of_model_bus = caller_bus_label_of_model_bus(net)
    if len(label_of_model_bus) == 0:
        return net.res_bus
    if len(net.res_bus) != len(net.bus):
        return net.res_bus
    if not _res_bus_is_labelled_by_caller(net, label_of_model_bus):
        return net.res_bus
    table = net.res_bus.copy()
    table.index = list(net.bus.index)
    return table
