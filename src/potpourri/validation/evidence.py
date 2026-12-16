# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Evidence that a solution belongs to a solve run, and that it is current.

`solve()` calls three functions of this module:

1. [`begin_solve_attempt`][potpourri.validation.evidence.begin_solve_attempt]
   at the very start. It **withdraws** the evidence of the previous run, so
   that a run that raises an exception (or never reaches the solver) cannot
   inherit the earlier success.
2. [`finish_solve_attempt`][potpourri.validation.evidence.finish_solve_attempt]
   right after the solver returned. It records what the solver said, whether
   a new solution vector was *actually loaded* into the model, whether the
   solve was a relaxation, and compact fingerprints of the loaded values and
   of everything a check depends on.
3. [`record_export`][potpourri.validation.evidence.record_export] after
   results were written to `net.res_*`.

`validate_solution` later compares the stored fingerprints with the current
state of the model object. A termination code alone is not evidence:
Pyomo loads a solution vector even for a locally infeasible termination, and
leaves the values untouched with `load_solutions=False`.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Start a solve attempt (withdraws the old evidence) | `begin_solve_attempt` |
| Record what the solver returned | `finish_solve_attempt` |
| Mark the last solve as a heuristic result | `mark_heuristic` |
| Remember which step was written to `net.res_*` | `record_export` |
| Copy the input data before conversion | `capture_input_snapshot` |
| Has anything changed since the solve | `describe_staleness` |

Limits
------
The fingerprints cover variable values, variable bounds, fixings, domains,
parameter values, constraint and objective activity, constraint bounds and
the objective value. A *replaced constraint body* (new expression, same
bounds) is not detected; the independent physical checks catch its effect
instead.
"""

import hashlib
import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import pyomo.environ as pyo

from potpourri.models.solver_guard import (
    CONTINUOUS_ONLY_SOLVERS,
    free_integer_variables,
)

RECORD_ATTRIBUTE = "_validation_record"
EXPORT_ATTRIBUTE = "_validation_export"
INPUT_ATTRIBUTE = "_validation_inputs"

#: Network tables whose content the checks depend on. `res_*` tables are
#: outputs and are deliberately not part of the fingerprint.
INPUT_TABLE_NAMES = (
    "bus",
    "line",
    "trafo",
    "trafo3w",
    "impedance",
    "dcline",
    "ward",
    "xward",
    "load",
    "sgen",
    "gen",
    "ext_grid",
    "shunt",
    "storage",
    "switch",
    "poly_cost",
    "pwl_cost",
)

#: Termination conditions after which a loaded vector is a usable point.
USABLE_TERMINATIONS = (
    "optimal",
    "locallyOptimal",
    "globallyOptimal",
    "feasible",
    "maxTimeLimit",
    "maxIterations",
    "maxEvaluations",
    "other",
    "userInterrupt",
)

#: Terminations that mean the solver gave up before proving optimality.
LIMIT_TERMINATIONS = (
    "maxTimeLimit",
    "maxIterations",
    "maxEvaluations",
    "userInterrupt",
)


@dataclass
class SolveRecord:
    """Everything remembered about one solve attempt on one model object.

    Attributes:
        solve_id: Counter of the attempt on this object (1, 2, ...).
        finished: True once the solver returned (False after an exception).
        model: The model instance the attempt ran on.
        solver_name: Name passed to `solve()`.
        load_solutions_requested: The `load_solutions` argument.
        relax_integrality_requested: The `relax_integrality` argument.
        export_requested: The `to_net` argument (True/False/int label).
        results: The solver results object, or None.
        results_are_new: False if `self.results` did not change (e.g. a
            swallowed solver error).
        solve_status: Solver status text.
        termination_condition: Termination condition text.
        solution_loaded: True / False / None (unknown).
        loaded_evidence: How `solution_loaded` was decided.
        relaxation: True if free integer variables were solved as
            continuous.
        relaxed_variables: Their names.
        heuristic: `"none"` or the heuristic's name.
        gap: Relative gap reported by the solver, or None.
        optimality_claim: `"global"`, `"local"`, `"none"` or `"unknown"`.
        note: Caveats as text.
        values_fingerprint: Hash of all variable values after the solve.
        model_fingerprint: Hash of bounds, fixings, parameters, activity.
        net_fingerprint: Hash of the input tables of the network.
        objective_values: `{objective name: value}` after the solve.
        formulation: Class name of the model object.
        overhead_s: Time spent in this module for this attempt, seconds.
    """

    solve_id: int = 0
    finished: bool = False
    model: object = None
    solver_name: object = None
    load_solutions_requested: object = None
    relax_integrality_requested: bool = False
    export_requested: object = None
    results: object = None
    results_are_new: bool = False
    solve_status: object = None
    termination_condition: object = None
    solution_loaded: object = None
    loaded_evidence: str = ""
    relaxation: bool = False
    relaxed_variables: list = field(default_factory=list)
    heuristic: str = "none"
    gap: object = None
    optimality_claim: str = "unknown"
    note: str = ""
    values_fingerprint: str = ""
    model_fingerprint: str = ""
    net_fingerprint: str = ""
    objective_values: dict = field(default_factory=dict)
    formulation: str = ""
    overhead_s: float = 0.0
    _results_before: object = None
    _solutions_before: int = 0
    _values_before: str = ""


@dataclass
class ExportRecord:
    """Which step was last written to `net.res_*`, and by which solve.

    Attributes:
        solve_id: Solve attempt whose values were written.
        time_step: Original label from `model.T`, or None (single period).
    """

    solve_id: int = 0
    time_step: object = None


def _digest():
    """Return a fresh hash object."""
    return hashlib.blake2b(digest_size=16)


def values_fingerprint(model):
    """Hash the current value of every variable of `model`.

    Args:
        model: A Pyomo model.

    Returns:
        A hex digest. A variable without a value hashes as NaN, so a model
        that was never solved differs from a solved one.
    """
    values = []
    for variable in model.component_data_objects(pyo.Var, descend_into=True):
        value = variable.value
        if value is None:
            values.append(np.nan)
        else:
            values.append(float(value))
    digest = _digest()
    digest.update(np.asarray(values, dtype=float).tobytes())
    digest.update(str(len(values)).encode())
    return digest.hexdigest()


def model_fingerprint(model):
    """Hash what the model's constraints and checks depend on.

    Covers variable bounds, fixings and domains, parameter values,
    constraint and objective activity and constraint bounds, and the number
    of components per type. A mutable parameter without a value counts as
    "unset" (it does not raise).

    Args:
        model: A Pyomo model.

    Returns:
        A hex digest.
    """
    digest = _digest()
    counts = {}
    for variable in model.component_data_objects(pyo.Var, descend_into=True):
        digest.update(
            repr(
                (
                    variable.lb,
                    variable.ub,
                    bool(variable.fixed),
                    type(variable.domain).__name__,
                    bool(variable.is_integer()),
                )
            ).encode()
        )
        counts["Var"] = counts.get("Var", 0) + 1
    for parameter in model.component_data_objects(
        pyo.Param, descend_into=True
    ):
        # Immutable parameters come back as plain numbers, mutable ones as
        # objects; pyo.value() reads both. A mutable parameter that was
        # never given a value makes pyo.value() raise ValueError; with
        # exception=False it returns None, which is hashed as a defined
        # "unset" marker, so the fingerprint changes when the value is set
        # later but never fails.
        parameter_value = pyo.value(parameter, exception=False)
        if parameter_value is None:
            digest.update(b"<unset>")
        else:
            digest.update(repr(parameter_value).encode())
        counts["Param"] = counts.get("Param", 0) + 1
    for constraint in model.component_data_objects(
        pyo.Constraint, descend_into=True
    ):
        digest.update(
            repr(
                (
                    constraint.name,
                    bool(constraint.active),
                    constraint.lb,
                    constraint.ub,
                )
            ).encode()
        )
        counts["Constraint"] = counts.get("Constraint", 0) + 1
    for objective in model.component_data_objects(
        pyo.Objective, descend_into=True
    ):
        digest.update(
            repr(
                (objective.name, bool(objective.active), objective.sense)
            ).encode()
        )
        counts["Objective"] = counts.get("Objective", 0) + 1
    digest.update(repr(sorted(counts.items())).encode())
    return digest.hexdigest()


def _frame_digest(digest, frame):
    """Add a DataFrame to a hash, tolerating odd column types."""
    digest.update(",".join(str(column) for column in frame.columns).encode())
    try:
        hashed = pd.util.hash_pandas_object(frame, index=True)
        digest.update(hashed.values.tobytes())
    except TypeError:
        digest.update(frame.to_json(default_handler=str).encode())


def net_fingerprint(opf):
    """Hash the input tables of the network (and multi-period profiles).

    Args:
        opf: The model object (`Basemodel` or `Basemodel_multi_period`).

    Returns:
        A hex digest. `res_*` tables are not part of it.
    """
    digest = _digest()
    net = opf.net
    digest.update(repr(float(net.sn_mva)).encode())
    digest.update(repr(float(net.f_hz)).encode())
    for name in INPUT_TABLE_NAMES:
        table = net.get(name)
        if table is None or not hasattr(table, "columns"):
            continue
        digest.update(name.encode())
        _frame_digest(digest, table)
    profiles = getattr(opf, "profiles", None)
    if profiles is not None and hasattr(profiles, "items"):
        for key, frame in profiles.items():
            digest.update(str(key).encode())
            if hasattr(frame, "columns"):
                _frame_digest(digest, frame)
            else:
                digest.update(np.asarray(frame).tobytes())
    return digest.hexdigest()


def _objective_values(model):
    """Return `{objective name: current value}` for the active objectives."""
    values = {}
    for objective in model.component_data_objects(
        pyo.Objective, active=True, descend_into=True
    ):
        try:
            values[objective.name] = float(pyo.value(objective))
        except (ValueError, TypeError):
            values[objective.name] = float("nan")
    return values


def begin_solve_attempt(
    opf, solver_name, load_solutions, relax_integrality, to_net
):
    """Withdraw the previous evidence and open a new attempt.

    Called first thing in `solve()`, before anything can raise.

    Args:
        opf: The model object.
        solver_name: The `solver` argument.
        load_solutions: The `load_solutions` argument.
        relax_integrality: The `relax_integrality` argument.
        to_net: The `to_net` argument.
    """
    started = time.perf_counter()
    previous = getattr(opf, RECORD_ATTRIBUTE, None)
    solve_id = 1
    if previous is not None:
        solve_id = previous.solve_id + 1
    record = SolveRecord(
        solve_id=solve_id,
        model=opf.model,
        solver_name=solver_name,
        load_solutions_requested=load_solutions,
        relax_integrality_requested=bool(relax_integrality),
        export_requested=to_net,
        formulation=type(opf).__name__,
    )
    record._results_before = getattr(opf, "results", None)
    record._solutions_before = len(opf.model.solutions.solutions)
    record._values_before = values_fingerprint(opf.model)
    setattr(opf, RECORD_ATTRIBUTE, record)
    record.overhead_s += time.perf_counter() - started


def _text(value):
    """Return the string form of a Pyomo enum-like value, or None."""
    if value is None:
        return None
    return str(value)


def _gap_from_results(results):
    """Return the relative gap from `results.problem`, or None."""
    try:
        lower = float(results.problem.lower_bound)
        upper = float(results.problem.upper_bound)
    except (AttributeError, TypeError, ValueError):
        return None
    if not (np.isfinite(lower) and np.isfinite(upper)):
        return None
    return abs(upper - lower) / max(abs(upper), 1e-10)


def _optimality_claim(solver_name, termination, formulation):
    """Say what kind of optimality the solver's own statement supports.

    Args:
        solver_name: Name given to `solve()`.
        termination: Termination condition text.
        formulation: Model class name.

    Returns:
        `"global"` only for an exact LP/QP solver on a convex formulation
        that reports optimality; `"local"` for NLP solvers; `"none"` when
        the solver did not report optimality; `"unknown"` otherwise.
    """
    if termination not in ("optimal", "locallyOptimal", "globallyOptimal"):
        return "none"
    name = str(solver_name).lower()
    if name.startswith(CONTINUOUS_ONLY_SOLVERS) or name.startswith("mindtpy"):
        return "local"
    convex = "DC" in formulation or "LPAC" in formulation
    if name.startswith(("glpk", "cbc", "highs", "appsi_highs")) and convex:
        return "global"
    if name == "gurobi_direct_minlp" and termination == "globallyOptimal":
        return "global"
    if name.startswith("gurobi") and convex:
        return "global"
    return "unknown"


def finish_solve_attempt(opf, results):
    """Record what the solver returned and fingerprint the loaded state.

    Called right after the solver returned (also when the result object is
    stale because the solver call was swallowed), before results are
    exported.

    Args:
        opf: The model object.
        results: `opf.results` after the solver call, or None.
    """
    started = time.perf_counter()
    record = getattr(opf, RECORD_ATTRIBUTE, None)
    if record is None or record.model is not opf.model:
        return
    model = opf.model
    record.finished = True
    record.results = results
    record.results_are_new = (
        results is not None and results is not record._results_before
    )
    note_parts = []
    if record.results_are_new:
        try:
            record.solve_status = _text(results.solver.status)
            record.termination_condition = _text(
                results.solver.termination_condition
            )
        except AttributeError:
            record.solve_status = None
            record.termination_condition = None
        record.gap = _gap_from_results(results)
    else:
        note_parts.append(
            "the solver call produced no new result object (the call "
            "raised and was swallowed, or the solver is unsupported)"
        )

    values_now = values_fingerprint(model)
    solutions_now = len(model.solutions.solutions)
    solution_objects = 0
    if record.results_are_new:
        try:
            solution_objects = len(results.solution)
        except (AttributeError, TypeError):
            solution_objects = 0
    if not record.results_are_new:
        record.solution_loaded = False
        record.loaded_evidence = "no new result object"
    elif solutions_now > record._solutions_before:
        record.solution_loaded = True
        record.loaded_evidence = "model.solutions grew by this solve"
    elif values_now != record._values_before:
        record.solution_loaded = True
        record.loaded_evidence = "variable values changed during the solve"
    elif solution_objects > 0:
        record.solution_loaded = False
        record.loaded_evidence = (
            "a solution is held in the result object but was not loaded "
            "(load_solutions=False)"
        )
    else:
        record.solution_loaded = None
        record.loaded_evidence = (
            "no change in variable values and no solution object: cannot "
            "tell whether a vector was loaded"
        )

    solver_text = str(record.solver_name).lower()
    free_integer = free_integer_variables(model)
    if free_integer and (
        solver_text.startswith(CONTINUOUS_ONLY_SOLVERS)
        or record.relax_integrality_requested
    ):
        record.relaxation = True
        record.relaxed_variables = free_integer
        note_parts.append(
            f"{len(free_integer)} free integer variable(s) were solved "
            "as continuous (relaxation)"
        )
    termination = record.termination_condition
    if termination in LIMIT_TERMINATIONS:
        note_parts.append(
            f"the solver stopped at a limit ({termination}); the point is "
            "not certified optimal"
        )
    record.optimality_claim = _optimality_claim(
        record.solver_name, termination, record.formulation
    )
    record.note = "; ".join(note_parts)
    record.values_fingerprint = values_now
    record.model_fingerprint = model_fingerprint(model)
    record.net_fingerprint = net_fingerprint(opf)
    record.objective_values = _objective_values(model)
    record.overhead_s += time.perf_counter() - started


def mark_heuristic(opf, heuristic_name):
    """Mark the most recent finished solve as the result of a heuristic.

    Args:
        opf: The model object.
        heuristic_name: Name of the heuristic, e.g. `"round_and_fix"`.
    """
    record = getattr(opf, RECORD_ATTRIBUTE, None)
    if record is None or not record.finished:
        return
    record.heuristic = heuristic_name


def record_export(opf, time_step):
    """Remember that results of the current solve were written to `net.res_*`.

    Also refreshes the network fingerprint, because exporting itself changes
    some input columns (hosting-capacity sgens) and restores sgen labels.

    Args:
        opf: The model object.
        time_step: Original label from `model.T`, or None (single period).
    """
    started = time.perf_counter()
    record = getattr(opf, RECORD_ATTRIBUTE, None)
    solve_id = 0
    if record is not None and record.model is opf.model:
        solve_id = record.solve_id
        record.net_fingerprint = net_fingerprint(opf)
    setattr(opf, EXPORT_ATTRIBUTE, ExportRecord(solve_id, time_step))
    if record is not None:
        record.overhead_s += time.perf_counter() - started


def capture_input_snapshot(opf):
    """Copy the network tables the independent checks read.

    Called at the end of the model's `__init__`, i.e. before a model
    layer or device can overwrite a column. Only the tables of
    `INPUT_TABLE_NAMES` and the two global scalars are kept.

    Args:
        opf: The model object, with `opf.net` set.
    """
    snapshot = {"sn_mva": float(opf.net.sn_mva), "f_hz": float(opf.net.f_hz)}
    tables = {}
    for name in INPUT_TABLE_NAMES:
        table = opf.net.get(name)
        if table is None or not hasattr(table, "columns"):
            continue
        tables[name] = table.copy()
    snapshot["tables"] = tables
    setattr(opf, INPUT_ATTRIBUTE, snapshot)


def describe_staleness(opf):
    """Compare the stored fingerprints with the current state.

    Args:
        opf: The model object.

    Returns:
        A dict with the booleans `model_replaced`, `values_changed`,
        `model_changed`, `net_changed`, `objective_changed`. All False means
        the state is the one the last solve left behind (apart from
        replaced constraint bodies, see the module docstring). Empty dict if
        there is no finished record.
    """
    record = getattr(opf, RECORD_ATTRIBUTE, None)
    if record is None or not record.finished:
        return {}
    if record.model is not opf.model:
        return {
            "model_replaced": True,
            "values_changed": False,
            "model_changed": False,
            "net_changed": False,
            "objective_changed": False,
        }
    objective_now = _objective_values(opf.model)
    objective_changed = set(objective_now) != set(record.objective_values)
    if not objective_changed:
        for name, value in objective_now.items():
            stored = record.objective_values[name]
            if not (value == stored or (value != value and stored != stored)):
                objective_changed = True
    return {
        "model_replaced": False,
        "values_changed": values_fingerprint(opf.model)
        != record.values_fingerprint,
        "model_changed": model_fingerprint(opf.model)
        != record.model_fingerprint,
        "net_changed": net_fingerprint(opf) != record.net_fingerprint,
        "objective_changed": objective_changed,
    }
