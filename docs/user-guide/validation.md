# Validating a Solution

`opf.validate_solution()` answers one question after a solve: **may I trust
this dispatch?** It is explicit (nothing calls it for you), it runs no extra
solve, and it never changes the model, the network or the result tables.

```python
opf.solve(solver="ipopt", to_net=False)
report = opf.validate_solution()
print(report.summary())
print(report.to_dataframe())
report.raise_for_status()
```

## What a verdict means

| Status | Meaning |
| --- | --- |
| `PASS` | No violated comparison among the checks that ran, and every check the active model features call for ran. |
| `FAIL` | At least one comparison is violated. `FAIL` wins over `INCOMPLETE`; both are reported. |
| `INCOMPLETE` | Something required could not be shown: no current solution, fewer comparisons than expected, an element the checker cannot represent, a failed reference power flow. |

A `PASS` is **not** an optimality certificate. Optimality is reported
separately (`report.solver`): IPOPT's answer on a non-convex AC model is
`local`; a solve that stopped on a limit, a relaxation and a rounding
heuristic are labelled as such. `bool(report)` raises `TypeError` on purpose,
read `report.status`.

## Three levels

| Level | Checks | Cost |
| --- | --- | --- |
| `"model"` | The loaded values satisfy the generated Pyomo model: bounds, fixings, domains and every active constraint, evaluated unrounded. A `PASS` says nothing about physics. | cheap |
| `"physical"` (default) | `model` plus an independent recomputation of the physics, the operating limits, the device time coupling, the supported objectives and the export to `net.res_*`. Always the **whole horizon**. No power flow. | cheap |
| `"reference"` | `physical` plus a numerical recomputation: a local `pandapower.runpp` per AC step, a reduced linear solve per DC island. `reference_steps` restricts only this part. | one power flow per step |

```python
steps = list(mpopf.model.T)
selected = list(dict.fromkeys([steps[0], steps[len(steps) // 2], steps[-1]]))
report = mpopf.validate_solution(level="reference", reference_steps=selected)
print(report.coverage)   # Physik 96/96, Referenz 3/96, angefordert 3
```

`reference_steps` takes the labels of `model.T` (not positions). Empty,
duplicate, boolean or unknown labels, a selection on a single-period model and
a selection on another level raise `ValueError`. A sample is stated as a
sample: the verdict covers exactly what `coverage` says.

## Is it a solution of *this* run?

The model object remembers the last solve attempt. `validate_solution` only
treats the values as a result if

* a solver actually **loaded** a vector (a termination code, non-empty
  variables or `len(results.solution)` are not enough; `load_solutions=False`
  and a missing incumbent give `INCOMPLETE`);
* the attempt ended in a usable point (`optimal`, or a limit with an
  incumbent, labelled as such);
* nothing was changed since: values, bounds, fixings, parameters, activity of
  constraints and objectives, and the input tables are compared with
  fingerprints taken right after the solve. If something changed the checks
  still run as a **diagnosis**, but the status cannot be `PASS`.

A new solve attempt withdraws the old evidence first, also if it raises.
Old `net.res_*` tables are never evidence.

Mutations that are detected after the solve (the report then says so and
cannot be `PASS`):

| Detected | Not detected |
| --- | --- |
| a variable value set by hand; a bound, a fixing or the domain of a variable changed; a parameter value changed; a constraint or objective (de)activated or given other limits or sense; a constraint or objective added or removed; a column of the network tables or of the profiles changed; a new solve attempt, also one that failed | the **expression** of a constraint or objective replaced by another one of the same name and limits |

The extra work in the solve path is a handful of fingerprints per attempt:
about 20 ms on a two-bus case and 0.2 s on the 96-step LV-rural1 feeder with
a battery (measured, see the pull-request notes).

## What is checked independently, and what is shared

The independent physics (`potpourri.validation.physics_ac`, `physics_dc`)
imports nothing from the models. It takes **raw element data** (copied when
the model was built, before any layer could overwrite a column) and the
bus voltages and angles of the solution, and computes the branch flows at
both ends from `S_ij = V_i conj(I_ij)`, the nodal balances, losses, currents
and the limits. It is compared against `pandapower.runpp` in
`tests/unit_tests/test_validation_physics_independent.py` (lines, transformers
with HV and LV tap, phase shift 0/30/150 degrees, magnetising branch, shunts).

| Family | Independent of the model? | Shared data |
| --- | --- | --- |
| Line and trafo flows (AC) | yes, from `line`/`trafo` tables and voltages | element tables |
| Flows and balance (DC) | yes, `matpower` or `powermodels` convention as declared | element tables |
| Voltage and thermal limits | yes, from `bus`, `line`, `trafo`, `gen` tables and `thermal_limit_mode` | element tables |
| Generator limits (`ext_grid`, `gen`) | yes | tables |
| Load and sgen set points and bounds | **no**: profile values are not in the tables | model parameters `PD, QD, PsG, QsG, ...` |
| Converter rating of sgens | **no** | model parameter `S_inv` |
| Battery, heat pump, PV | dynamics re-integrated from the dispatched powers | device parameters in the model (the devices are not net elements) |
| Objective | `obj_v_deviation` (squared and L1), `Objective` (served demand), `obj_poly_cost` rebuilt from the tables | `poly_cost` table |
| Export `net.res_*` | compared with the raw variables of the exported step only | none |

### Model by model

| Model | `model` | `physical` | `reference` |
| --- | --- | --- | --- |
| `ACOPF`, `ACOPF_multi_period` | yes | yes | `pp.runpp` per step |
| `HC_ACOPF` (+ multi-period) | yes | physics and limits yes; the site-selection coupling is reported `INCOMPLETE` | `pp.runpp` per step |
| `DCOPF`, `DCOPF_multi_period` | yes | yes (no Q, no voltage, no current) | reduced linear solve per island |
| `enable_oltc`, `enable_shunt_control` | discrete steps and heuristic marker | tap/step enter the independent flows | taps and steps are set in the reference net |

### Limits

* The independent checker does not represent `impedance`, `trafo3w`, `dcline`,
  `ward`, `xward` elements, open transformer switches, or tap changers other
  than `Ratio`. An in-service element of such a type makes the family
  `INCOMPLETE`; it is never skipped silently.
* A solution found by a local solver is a feasible point, not a global
  optimum, whatever the verdict.
* Objectives other than the four listed are evaluated numerically but not
  rebuilt: the family is `INCOMPLETE` and the name is listed.
* Single-period models renumber buses internally; `opf.net.res_bus` is
  indexed by the **caller's** bus labels (a group of fused buses by its lowest
  label), and the report names the same labels (see
  `potpourri.models.bus_labels`).

## The report

| Member | Content |
| --- | --- |
| `status`, `level`, `solve_id`, `formulation` | verdict and which run it belongs to |
| `solver` | name, status, termination, solution loaded, relaxation, heuristic, gap, optimality claim |
| `checks` | one `CheckResult` per family: expected and checked count, violations, worst case, reason |
| `coverage` | steps of the horizon, of the physics, of the reference, the exported step |
| `issues` | the worst `max_issues` findings, worst first (`max_issues=0` keeps only totals and worst cases) |
| `summary()`, `to_dataframe()`, `to_dict()` | text; one row per finding with a stable schema; JSON without NaN/Inf |
| `raise_for_status()` | raises `SolutionValidationError` (with `.report`) on `FAIL` and `INCOMPLETE` |

A finding names the original id, side and time step, for example

```text
LINE_CURRENT_MAX   line=0   side=from   t=None
actual=0.1826 kA   upper=0.1 kA   violation=0.0826 kA   tolerance=1e-05 kA
```

Tolerances are absolute plus relative (`atol + rtol * |reference|`) per
quantity in `ValidationTolerances` and are never widened behind your back.
The defaults hold for a solve that converged with IPOPT's default `tol`.

## Reading guide

| Question | Function |
| --- | --- |
| Is this the solution of the last solve? | `potpourri.validation.evidence.describe_staleness` |
| Does it satisfy the Pyomo model? | `potpourri.validation.model_checks.run_model_checks` |
| What are the flows and balances, recomputed? | `physics_ac.compute_line_flows`, `compute_trafo_flows`, `compute_bus_residuals`; `physics_dc` for DC |
| Are the operating limits kept? | `potpourri.validation.limits.check_step_limits` |
| Is the battery energy consistent over time? | `potpourri.validation.device_checks.rebuild_battery_energy_trajectory_mwh` |
| Does the objective value equal its rebuild? | `potpourri.validation.objective_check.check_objective` |
| Do the result tables show the solution? | `potpourri.validation.export_checks.check_export` |
| Does a power flow agree? | `potpourri.validation.reference.reference_ac_step`, `reference_dc_step` |

## Examples

`scripts/validate_solution_single_period.py` and
`scripts/validate_solution_multi_period.py` run the calls above, including a
deliberately falsified `res_line` cell that the report names.

::: potpourri.validation
