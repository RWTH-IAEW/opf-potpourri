# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Prepare a pandapower network before building an OPF model.

Utility functions for augmenting pandapower networks before OPF model
construction.
"""

import pandas as pd
import pandapower as pp


def _sgen_technology_masks(net):
    """Classify the static generators by technology from their `type` text.

    SimBench writes the technology together with the voltage level, e.g.
    `Wind_MV`, `PV_MV`, `PV_LV` or `lv_RES`, so the type is matched by its
    prefix: `Wind...` is wind, `PV...` is photovoltaics, everything else is
    treated as other renewables.

    Args:
        net: A pandapower network with an `sgen` table.

    Returns:
        Tuple `(is_wind, is_pv, is_other)` of boolean Series over
        `net.sgen.index`.
    """
    type_text = net.sgen["type"].astype(str)
    is_wind = type_text.str.startswith("Wind")
    is_pv = type_text.str.startswith("PV")
    is_other = ~(is_wind | is_pv)
    return is_wind, is_pv, is_other


def apply_loadcase_to_sb_net(net, case):
    """Scale loads and sgens by a named load case.

    Scale loads and sgen by the factors of a named load case from
    net.loadcases. Wind sgens (`type` starting with `Wind`, e.g. `Wind_MV`)
    get `Wind_p`, photovoltaics (`type` starting with `PV`, e.g. `PV_MV`) get
    `PV_p`, every other sgen gets `RES_p`.

    Args:
        net: A SimBench pandapower network with `net.loadcases`. It is
            modified **in place** and returned.
        case: Name of the load case, e.g. `"hPV"`.

    Returns:
        The same network object that was passed in.
    """
    # apply loadcase to net
    factors = net.loadcases.loc[case]
    net.load.p_mw *= factors["pload"]
    net.load.q_mvar *= factors["qload"]
    is_wind, is_pv, is_other = _sgen_technology_masks(net)
    net.sgen.loc[is_wind, "scaling"] = factors["Wind_p"]
    net.sgen.loc[is_pv, "scaling"] = factors["PV_p"]
    net.sgen.loc[is_other, "scaling"] = factors["RES_p"]
    net.ext_grid.loc[:, "vm_pu"] = factors["Slack_vm"]

    return net


def add_regulatory_q_control_to_wind(net, variant):
    """Add the regulatory Q-control variant column to wind sgens.

    Add regulatory Q-control variant column to wind generators in
    net.sgen. Wind sgens are those whose `type` starts with `Wind`
    (SimBench: `Wind_MV`).

    Args:
        net: A pandapower network, modified **in place** and returned.
        variant: Name of the Q-control variant stored in `net.sgen.var_q`
            for the wind sgens, e.g. `"cosphi"`.

    Returns:
        The same network object that was passed in.
    """
    # add wind control variant to existing wind generators
    is_wind, _, _ = _sgen_technology_masks(net)
    net.sgen["controllable"] = False
    net.sgen.loc[is_wind, "controllable"] = True
    net.sgen["p_inst_mw"] = net.sgen["p_mw"]
    net.sgen["var_q"] = pd.Series(None, index=net.sgen.index, dtype=object)
    net.sgen.loc[is_wind, "var_q"] = variant

    return net


def upgrade_pandapower_net(old_net):
    """Migrate an older pandapower network to the current version."""
    # Create a new empty pandapowerNet with the current version of pandapower
    new_net = pp.create_empty_network()

    # Iterate through each key in the old net and copy it to the new net
    for key, value in old_net.items():
        # If the attribute exists in the new net, copy the data
        if isinstance(value, pd.DataFrame):
            new_net[key] = value.copy()  # Copy DataFrame
        else:
            new_net[key] = value  # Copy other data

    return new_net
