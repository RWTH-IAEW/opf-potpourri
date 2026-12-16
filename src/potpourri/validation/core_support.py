# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Small helpers shared by the orchestrator and the check modules.

They live here, not in `core`, so that the check modules can use them
without importing the orchestrator (which imports them lazily).

Reading guide
-------------
| Question | Function |
| --- | --- |
| Does the model have a time dimension? | `is_multi_period` |
| Which time labels does the horizon have? | `horizon_labels` |
| What is the power tolerance in MW? | `scaled_power_tolerance` |
"""

from potpourri.validation.report import Tolerance


def is_multi_period(opf):
    """Return True if the model object has a time dimension (`model.T`)."""
    return hasattr(opf.model, "T")


def horizon_labels(opf):
    """Return the original time labels of the model, or `[None]`.

    Args:
        opf: The model object.

    Returns:
        `list(model.T)` for a multi-period model, else `[None]`.
    """
    if is_multi_period(opf):
        return list(opf.model.T)
    return [None]


def scaled_power_tolerance(tolerances, base_mva):
    """Convert the per-unit power tolerance to MW / MVAr.

    Args:
        tolerances: A `ValidationTolerances`.
        base_mva: System base of the model, MVA.

    Returns:
        A `Tolerance` whose absolute part is in MW (or MVAr); the relative
        part is dimensionless and unchanged.
    """
    power_pu = tolerances.power_pu
    return Tolerance(power_pu.absolute * float(base_mva), power_pu.relative)
