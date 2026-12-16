# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Validation of a single computed solution.

After `solve()`, `opf.validate_solution()` tells whether the current
solution satisfies the generated Pyomo model, whether it agrees with an
independent recomputation of the physics and the operating limits, and
whether the values written to `net.res_*` are the values in the model.

```python
opf.solve(solver="ipopt", to_net=False)
report = opf.validate_solution()
print(report.summary())
print(report.to_dataframe())
report.raise_for_status()
```

See [`validate_solution`][potpourri.validation.core.validate_solution] for
the levels and the status rules, and `docs/user-guide/validation.md` for
what each model and feature is checked against and where the limits are.
A PASS is never an optimality certificate.
"""

from potpourri.validation.core import validate_solution
from potpourri.validation.report import (
    CheckResult,
    CoverageSummary,
    SolutionValidationError,
    SolverEvidence,
    Tolerance,
    ValidationIssue,
    ValidationReport,
    ValidationTolerances,
)

__all__ = [
    "CheckResult",
    "CoverageSummary",
    "SolutionValidationError",
    "SolverEvidence",
    "Tolerance",
    "ValidationIssue",
    "ValidationReport",
    "ValidationTolerances",
    "validate_solution",
]
