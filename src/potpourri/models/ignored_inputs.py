# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Say so when a network input has no effect on the chosen formulation.

The full AC OPF reads the grid-code column `net.sgen.var_q` and adds Q(P) and
Q(U) capability constraints. The linearised formulations (DC, LPAC) have no
such constraints. Silently dropping the column would make a grid-code study
look supported when it changed nothing, so these models warn instead.
"""

import warnings


def warn_if_grid_code_is_ignored(net, formulation_name, reason):
    """Warn when `net.sgen.var_q` is set but the formulation ignores it.

    Args:
        net: The pandapower network the model was built from.
        formulation_name: Name of the model class, used in the message.
        reason: Short statement of why the formulation cannot use the
            column, e.g. "has no reactive power".

    Returns:
        True if a warning was issued, False otherwise.
    """
    if "var_q" not in net.sgen:
        return False
    sgens_with_grid_code = net.sgen.index[net.sgen["var_q"].notna()]
    if len(sgens_with_grid_code) == 0:
        return False
    warnings.warn(
        f"{formulation_name} ignores net.sgen.var_q (Q(P)/Q(U) grid code) "
        f"set on {len(sgens_with_grid_code)} sgen(s): the formulation "
        f"{reason}. Only the full AC OPF adds the capability constraints.",
        UserWarning,
        stacklevel=3,
    )
    return True


LOAD_VOLTAGE_DEPENDENCE_COLUMNS = [
    "const_z_p_percent",
    "const_i_p_percent",
    "const_z_q_percent",
    "const_i_q_percent",
]


def warn_if_loads_are_voltage_dependent(net):
    """Warn when `net.load` asks for voltage-dependent (ZIP) loads.

    The OPF models treat every load as constant power, whatever
    `const_z_*_percent` or `const_i_*_percent` say (design decision: a
    voltage-dependent load makes the balance depend on the voltage in a
    way the formulations do not carry). The base power flow is run with
    `voltage_depend_loads=False` accordingly. A network with ZIP loads
    therefore differs from `pandapower.runpp` with its defaults.

    Args:
        net: The pandapower network the model is built from.

    Returns:
        True if a warning was issued, False otherwise.
    """
    for column in LOAD_VOLTAGE_DEPENDENCE_COLUMNS:
        if column not in net.load:
            continue
        percentages = net.load[column].fillna(0.0).astype(float)
        if (percentages.abs() > 0.0).any():
            warnings.warn(
                f"net.load.{column} is non-zero: potpourri models every "
                "load as constant power and ignores the voltage-dependent "
                "(ZIP) share; results differ from pandapower.runpp() with "
                "its default voltage_depend_loads=True.",
                UserWarning,
                stacklevel=3,
            )
            return True
    return False
