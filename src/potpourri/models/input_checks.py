# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Refuse network elements that the OPF models cannot represent.

pandapower solves a power flow with several element types that the Pyomo
models do not know. Silently ignoring them gives a power balance that does not
match the caller's network (for example a `ward` equivalent changes the
external-grid power by hundreds of kW), so the models refuse such a network
when they are built, with a message that names the element and what to do.

| Question | Function |
| --- | --- |
| What would the model ignore | `find_unsupported_elements` |
| Raise if the network holds any | `check_network_is_supported` |

Documented model limits (see `docs/user-guide/single-period.md`):

* `ward`, `xward`, `trafo3w`, `dcline` elements in service are refused.
* A closed bus-bus switch with `z_ohm > 0` is refused. A closed one with
  `z_ohm` 0 or NaN is modelled by merging its two buses (single-period) or
  by pandapower's own bus fusion (multi-period).
"""

#: Element tables that the models do not represent, with the reason shown to
#: the caller.
UNSUPPORTED_ELEMENT_TABLES = {
    "ward": "ward equivalents are not modelled; replace them by an equivalent "
    "load (and shunt) before building the model",
    "xward": "extended ward equivalents are not modelled; replace them by an "
    "equivalent load, shunt and PV generator before building the model",
    "trafo3w": "three-winding transformers are not modelled; replace them by "
    "three two-winding transformers "
    "(pandapower.toolbox.replace_trafo3w_by_trafos)",
    "dcline": "DC lines are not modelled; replace them by a pair of "
    "controllable generators or a load and a generator",
}


def _in_service_row_count(table):
    """Count the in-service rows of an element table.

    Args:
        table: A pandapower element table.

    Returns:
        Number of rows with `in_service` true (all rows without that column).
    """
    if "in_service" not in table.columns:
        return len(table)
    return int(table["in_service"].astype(bool).sum())


def find_unsupported_elements(net):
    """List what the models would silently ignore or mishandle.

    Args:
        net: The caller's pandapower network (not modified).

    Returns:
        List of text lines, one per problem; empty if the network is fine.
    """
    problems = []
    for table_name, advice in UNSUPPORTED_ELEMENT_TABLES.items():
        table = net.get(table_name)
        if table is None:
            continue
        if not hasattr(table, "columns"):
            continue
        count = _in_service_row_count(table)
        if count > 0:
            problems.append(
                f"{count} in-service {table_name} element(s): {advice}"
            )
    switch_table = net.get("switch")
    if switch_table is not None and len(switch_table) > 0:
        if "z_ohm" in switch_table.columns:
            impedance_ohm = switch_table["z_ohm"].fillna(0.0).astype(float)
            is_closed = switch_table["closed"].astype(bool)
            is_bus_bus = switch_table["et"] == "b"
            impedant_rows = switch_table.index[
                is_closed & is_bus_bus & (impedance_ohm > 0.0)
            ]
            if len(impedant_rows) > 0:
                labels = [int(label) for label in impedant_rows]
                problems.append(
                    f"closed bus-bus switch(es) {labels} with z_ohm > 0: a "
                    "switch impedance is not modelled; set z_ohm to 0 or "
                    "replace the switch by a pandapower impedance or line"
                )
    return problems


def check_network_is_supported(net):
    """Raise a ValueError if the network holds elements the models cannot map.

    Args:
        net: The caller's pandapower network (not modified).

    Raises:
        ValueError: Listing every unsupported element group found.
    """
    problems = find_unsupported_elements(net)
    if len(problems) == 0:
        return
    text = "; ".join(problems)
    raise ValueError(
        "The network contains elements that potpourri does not model and "
        f"would silently ignore: {text}"
    )
