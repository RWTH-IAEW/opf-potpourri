# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Keep exactly one objective active when an `add_*_objective` is called.

Every `add_*_objective` method of the ACOPF and LPAC classes creates a new
Pyomo `Objective`. Before this module existed a second call left the first
objective active as well, so the model carried two active objectives, the
solver reported the status `other`, and no solution was produced. Now a
later call **replaces** the earlier objective: the earlier one is removed
from the model, so it no longer appears in `model.component_data_objects`
and `solve()` sees exactly one objective.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Make room for a new objective | `replace_active_objectives` |
"""

import warnings

from loguru import logger
import pyomo.environ as pyo


def replace_active_objectives(model, new_objective_name, helper_names=()):
    """Remove every objective of `model`, so a new one can take its place.

    Call this first thing in an `add_*_objective` method. All existing
    `Objective` components are deleted (deleting, not just deactivating,
    so the same method can be called twice in a row without Pyomo
    complaining that the component name is taken). Components named in
    `helper_names` (parameters the objective method re-creates) are
    deleted as well.

    Args:
        model: The Pyomo `ConcreteModel` the objective is added to.
        new_objective_name: Name of the objective component that the
            calling method is about to create; used in the log message.
        helper_names: Names of auxiliary components the calling method
            creates unconditionally and that must therefore not exist yet.

    Emits a `UserWarning` naming the replaced objectives, so the replacement
    is never silent. Calling an `add_*_objective` method again on purpose
    (to switch the goal) is allowed; filter the warning if that is intended.

    Returns:
        The list of names of the objectives that were removed (empty when
        the model had none).
    """
    removed_names = []
    for objective in list(model.component_objects(pyo.Objective)):
        removed_names.append(objective.name)
    for objective_name in removed_names:
        model.del_component(objective_name)
    for helper_name in helper_names:
        if model.component(helper_name) is not None:
            model.del_component(helper_name)
    if len(removed_names) > 0:
        logger.info(
            "Objective '{}' replaces the earlier objective(s) {}",
            new_objective_name,
            removed_names,
        )
        warnings.warn(
            f"Objective '{new_objective_name}' replaces the earlier "
            f"objective(s) {removed_names}: a model has exactly one "
            "objective, so only the last add_*_objective call counts. To "
            "combine goals, use one weighted objective instead of several "
            "calls.",
            UserWarning,
            stacklevel=3,
        )
    return removed_names
