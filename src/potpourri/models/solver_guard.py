# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Refuse to hand integer variables to a solver that would ignore them.

Pyomo's NL writer flags integer and binary variables as such, but IPOPT and
the other continuous NLP codes simply treat them as continuous, so a
discrete tap position, shunt step or placement binary comes back fractional
and is reported as if it were a solution of the discrete model. Both
`Basemodel.solve` and `Basemodel_multi_period.solve` call
`check_integrality_support` before invoking the solver, so that combination
raises a `ValueError` naming the offending variables unless the caller asks
for the continuous relaxation explicitly (`relax_integrality=True`).

Two further guards live here. `handle_non_optimal_termination` makes a
solve that did not terminate optimally visible (a `UserWarning`, which the
silenced library logger cannot hide) and wipes the `net.res_*` tables, so the
power flow of the base case or of an earlier solve cannot be mistaken for the
new dispatch. `check_energised_islands_have_reference` refuses to solve a
network that contains an energised island without any reference bus.

The module is deliberately separate from the model classes: it is about
solver capability, not about reading a network, and it has no dependency on
anything else in the package.
"""

import warnings

import pyomo.environ as pyo
from loguru import logger

#: Solver names (prefixes, lower case) that solve continuous problems only.
#: Pyomo's NL writer flags integer variables as integer, and these solvers
#: ignore the flag, so a model with free integer variables would be solved
#: as its continuous relaxation without anyone noticing. `solve` refuses
#: that combination unless asked for the relaxation explicitly.
CONTINUOUS_ONLY_SOLVERS = ("ipopt", "conopt", "snopt", "minos")


def free_integer_variables(model):
    """Names of the integer and binary variables of `model` that are free.

    A fixed variable is a constant to every writer and solver, so only the
    unfixed ones count. Walks every active block of the model.

    Args:
        model: A Pyomo `ConcreteModel`.

    Returns:
        A sorted list of fully qualified variable names, e.g.
        `["trafo_tap_position[0]", "y[3]"]`. Empty when the model is
        continuous.
    """
    names = []
    for var in model.component_data_objects(
        pyo.Var, active=True, descend_into=True
    ):
        if var.fixed:
            continue
        if var.is_integer() or var.is_binary():
            names.append(var.name)
    return sorted(names)


def check_integrality_support(
    model, solver, relax_integrality=False, neos_opt=None
):
    """Refuse to hand free integer variables to a continuous-only solver.

    IPOPT and the other NLP codes in `CONTINUOUS_ONLY_SOLVERS` ignore the
    integrality of a variable, so a discrete tap position or a binary
    placement variable would come back fractional and be reported as if it
    were a solution of the discrete model. That used to happen silently.

    Args:
        model: The Pyomo model about to be solved.
        solver: Solver name as passed to `solve`.
        relax_integrality: Pass `True` to solve the continuous relaxation
            knowingly; the names of the relaxed variables are then logged
            and returned instead of raising.
        neos_opt: The remote solver name when `solver == "neos"`.

    Returns:
        The names of the integer variables that are being relaxed (empty
        when the solver can handle them or the model has none).

    Raises:
        ValueError: If the solver is continuous-only, the model has free
            integer variables and `relax_integrality` is `False`.
    """
    name = (neos_opt if solver == "neos" else solver) or ""
    if not str(name).lower().startswith(CONTINUOUS_ONLY_SOLVERS):
        return []
    free = free_integer_variables(model)
    if not free:
        return []
    families = sorted({n.split("[", 1)[0] for n in free})
    if relax_integrality:
        logger.warning(
            "Solving the continuous relaxation: {} integer variable(s) "
            "({}) are treated as continuous by solver '{}'.",
            len(free),
            ", ".join(families),
            name,
        )
        return free
    raise ValueError(
        f"The model has {len(free)} free integer variable(s) "
        f"({', '.join(families)}) but solver {str(name)!r} solves "
        "continuous problems only and would silently ignore their "
        "integrality. Use a MINLP solver ('gurobi_direct_minlp', "
        "'mindtpy', or NEOS with 'bonmin'/'couenne'), pass "
        "relax_integrality=True to solve the continuous relaxation "
        "knowingly, or, for tap changers, call "
        "solve_oltc_round_and_fix()."
    )


def invalidate_result_tables(net):
    """Overwrite every numeric value in the `net.res_*` tables with NaN.

    The tables keep their index and columns, so `net.res_line.at[0,
    "p_from_mw"]` still works but answers NaN ("no result") instead of a
    number that belongs to another problem. Integer and boolean columns
    cannot hold NaN and are left alone.

    Args:
        net: A pandapower network. Modified in place.
    """
    for table_name in list(net.keys()):
        if not str(table_name).startswith("res_"):
            continue
        table = net[table_name]
        if not hasattr(table, "columns"):
            continue
        for column_name in table.columns:
            if table[column_name].dtype.kind == "f":
                table[column_name] = float("nan")


def handle_non_optimal_termination(net, results, write_to_net, model_name):
    """Report a solve that did not end optimally and drop stale results.

    Called by `solve()` when the termination condition is not optimal
    (infeasible, iteration or time limit, solver error). The model's
    variables hold whatever iterate the solver left behind, and `net.res_*`
    still hold the base-case power flow or the dispatch of an earlier solve;
    neither may pass as the answer to the current problem. This function

    1. emits a `UserWarning` naming the termination condition (the library
       logger is disabled by default, so a log line alone is invisible),
    2. sets all numeric `net.res_*` values to NaN when the caller asked for
       the results to be written (`write_to_net`), and
    3. leaves the returned solver results and the exception behaviour of
       `solve()` unchanged: no exception is raised.

    `validate_solution()` keeps reporting such a state as FAIL or INCOMPLETE.

    Args:
        net: The model's pandapower network. Modified in place when
            `write_to_net` is true.
        results: The Pyomo solver results.
        write_to_net: The caller's `to_net` request (`False` means "do not
            touch `net.res_*`").
        model_name: Name of the Pyomo model, for the message.
    """
    condition = results.solver.termination_condition
    message = (
        f"Solver did not reach optimal termination for model "
        f"'{model_name}' (condition: {condition}). "
    )
    if write_to_net:
        invalidate_result_tables(net)
        message += (
            "net.res_* were set to NaN: the values on the model are not a "
            "valid dispatch."
        )
    else:
        message += (
            "net.res_* were not touched (to_net=False); the values on the "
            "model are not a valid dispatch."
        )
    logger.warning(message)
    warnings.warn(message, UserWarning, stacklevel=3)


def find_energised_islands_without_reference(opf):
    """List in-service buses that pandapower leaves without any reference.

    pandapower marks a connected group of buses without an external grid or
    slack generator as isolated (ppc bus type 4). If such a group still
    carries an in-service load, static generator, storage, generator or
    shunt, an OPF over it has no angle reference and no balancing source:
    IPOPT happily returns an "optimal" point with arbitrary angles.

    Args:
        opf: A single-period model object (`bus_data`, `bus_lookup`, `net`).

    Returns:
        A sorted list of pandapower bus labels of the affected buses with
        in-service elements. Empty for a healthy network.
    """
    net = opf.net
    affected_buses = set()
    element_tables = ["load", "sgen", "storage", "gen", "shunt"]
    for table_name in element_tables:
        table = net[table_name]
        for element_label in table.index:
            if not bool(table.at[element_label, "in_service"]):
                continue
            bus_label = int(table.at[element_label, "bus"])
            if not bool(net.bus.at[bus_label, "in_service"]):
                continue
            ppc_bus = int(opf.bus_lookup[bus_label])
            bus_type = int(opf.bus_data.at[ppc_bus, "type"])
            if bus_type == 4:
                affected_buses.add(bus_label)
    return sorted(affected_buses)


def check_energised_islands_have_reference(opf):
    """Refuse to solve a network with an energised island but no reference.

    Args:
        opf: A single-period model object.

    Raises:
        ValueError: If a bus with an in-service element is isolated from
            every external grid and slack generator. The multi-period model
            already rejects such a network as infeasible; the single-period
            model used to report it as optimal.
    """
    buses = find_energised_islands_without_reference(opf)
    if len(buses) == 0:
        return
    raise ValueError(
        f"Bus(es) {buses[:10]} carry in-service elements but are isolated "
        "from every reference bus (external grid or slack generator); an "
        "OPF over them has no angle reference and would report arbitrary "
        "voltages as optimal. Connect them to a source or take the elements "
        "(or the buses) out of service."
    )
