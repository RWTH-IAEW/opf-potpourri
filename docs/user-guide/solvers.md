# Solving Models

Every `potpourri` model (single-period and multi-period) exposes a `solve()` method that wraps Pyomo's `SolverFactory` and handles result mapping back to the pandapower network.

## Basic usage

```python
opf.solve(solver='ipopt', print_solver_output=False)
```

After a successful solve, `net.res_bus`, `net.res_line`, etc. are populated automatically (unless `to_net=False`).

## Which IPOPT is used?

Pyomo resolves the solver name `ipopt` to an executable itself, and it
searches its configuration directory (`~/.pyomo/bin`, or
`$PYOMO_CONFIG_DIR/bin` when that variable is set) **before** `PATH`. A link
left in `~/.pyomo/bin` by an earlier installation therefore shadows the IPOPT
of the active conda environment. Measured on this project's workstation:
`~/.pyomo/bin/ipopt` pointed to IPOPT 3.14.6 while the environment provides
3.14.20.

`potpourri` does not change this choice or any solver option, but it reports
it:

```python
from potpourri.solver_environment import check_ipopt_environment

environment = check_ipopt_environment()
print(environment.executable_path, environment.version_text)
```

- The first `solve(solver="ipopt")` of a process runs the check once and
  emits a `UserWarning` if the resolved IPOPT is older than the documented
  3.14.20 (`potpourri.solver_environment.DOCUMENTED_IPOPT_VERSION`).
  `import potpourri` itself starts nothing. Set `POTPOURRI_SKIP_SOLVER_CHECK=1`
  to switch the check off.
- With `logger.enable("potpourri")` the resolved path and version are logged.
- The pytest header shows the same line (`IPOPT: <path> (<version>)`).

To use the environment's IPOPT, point `PYOMO_CONFIG_DIR` at an empty
directory (nothing in your home directory has to change):

```bash
export PYOMO_CONFIG_DIR="$(mktemp -d)"   # no bin/ipopt in it, Pyomo falls back to PATH
which ipopt && ipopt --version           # the environment's IPOPT
```

### Running the tests without solvers

`pytest -m "not integration"` deselects only the tests that need a remote
solver or network access (NEOS). Tests that need a local solver (IPOPT, GLPK)
still run when the executable exists. When it does not, Pyomo raises
`No executable found for solver ...`; `tests/conftest.py` reports exactly that
error as a **skip with the reason**, never as a pass. Any other error, also
one from a solver that is installed but fails, remains a failure.

### Multi-period: the solve is warm-started

`solve()` seeds every state variable from a pandapower power flow at each time
step before handing the model to the solver, controlled by `warm_start` (default
`True`).

This is a correctness matter, not a speed optimisation. A cold-started
multi-period AC OPF begins with the bus voltages of the base power flow repeated
over the horizon and no branch-flow values at all, so Kirchhoff's laws are
violated at every bus by the full nodal injection — and IPOPT does not always
recover. Starting flat (`v = 1`, every angle at zero, the cold start in 0.8.0
and earlier) on a 12-step midday window of `1-LV-rural1--0-sw` it reported a
locally infeasible point even though curtailing the PV to zero is available and
feasible, and on every SimBench MV network a flat start fails outright, because
the angles behind the 110/20 kV Dyn5 transformers sit at about −150°. With the
seed it converges. (It is also markedly faster: the unit suite went from ~8 to
~3 minutes.)

The seed does not need to be near the optimum — an uncurtailed and a fully
curtailed seed converge to the same solution — it only has to satisfy the power
flow. It has to satisfy it at *every* bus of the model, though: the seed reads
pandapower's internal ppc bus table rather than `net.res_bus`, because the ppc
can hold auxiliary buses that `net.bus` does not (pandapower reconnects the open
end of a line with an open switch to one so the line charging stays in the
power flow). Seeding only the `net.res_bus` buses left those at the flat start
and made every SimBench MV network end at a locally infeasible point.

```python
mpopf.solve(solver="ipopt")                    # seeded (default)
mpopf.solve(solver="ipopt", warm_start=False)  # keep existing initial values
mpopf.warm_start_from_pf()                     # seed explicitly
```

Pass `warm_start=False` when the variables already hold something better, such
as a previous solution you want to re-solve from.

!!! note "Compare the model's objective, not a hand-rolled metric"

    `add_voltage_deviation_objective()` is **not** `Σ(v − 1)²` over every bus.
    It leaves the slack out of that term and instead penalises the slack's
    distance from its base-case magnitude `v_b0`:

    ```
    Σ_{b ∉ b0} Σ_t (v[b,t] − 1)²  +  Σ_{b ∈ b0} Σ_t (v[b,t] − v_b0[b])²
    ```

    With `free_slack_vm=True` the slack magnitude moves, so a re-derived
    `Σ(v − 1)²` over *all* buses measures a different quantity and can move in
    the **opposite direction** to the value actually being minimised. Read
    `pyo.value(model.obj_v_deviation)` when comparing two runs.

    The AC OPF is also nonconvex, so IPOPT returns a local solution — worth
    keeping in mind, though on the cases tested here adding a device does
    improve the objective as expected.

### Multi-period: one time step at a time

The pandapower result tables have no time dimension, so a multi-period solve
cannot write a whole horizon into them. `to_net=True` therefore maps the
**last** time step of the horizon; pass an integer to pick a different one:

```python
mpopf.solve(solver='ipopt', to_net=2)   # write time step 2
```

To read several steps, call `map_to_net()` for each and consume `net.res_*`
in between:

```python
for t in mpopf.model.T:
    mpopf.map_to_net(t)
    print(t, mpopf.net.res_bus.vm_pu.max())
```

`map_to_net()` returns the step it wrote, and raises `ValueError` for a step
outside `model.T`.

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `solver` | `str` | `'ipopt'` | Solver name: `'ipopt'`, `'glpk'`, `'cbc'`, `'gurobi'`, `'gurobi_direct_minlp'`, `'mindtpy'`, or `'neos'` |
| `print_solver_output` | `bool` | `False` single-period, **`True` multi-period** | Stream solver log to stdout. The multi-period `solve()` prints the log by default; pass `False` to silence it |
| `to_net` | `bool` \| `int` | `True` | Write solution back to `net.res_*` DataFrames. Multi-period: `True` writes the last time step, an `int` writes that step |
| `warm_start` | `bool` | `True` | Multi-period only: seed every state variable from a per-step power flow before solving |
| `load_solutions` | `bool` | `True` | Load variable values from solver into Pyomo model |
| `time_limit` | `float` | `None` single-period, `600` multi-period | Wall-clock time limit in seconds. Honoured by `mindtpy` and by `gurobi*` (sent as `TimeLimit`), which keep 600 s when single-period `None` is passed. The single-period `solve()` also hands it to IPOPT as `max_wall_time` (IPOPT 3.14 or newer); the multi-period `solve()` does **not** pass it to IPOPT. GLPK and CBC ignore it |
| `max_iter` | `int` | `None` | Maximum solver iterations (sent as `max_iter`, or as `IterationLimit` for `gurobi*`) |
| `mip_solver` | `str` | `'gurobi'` | MIP sub-solver for `mindtpy` |
| `init_strategy` | `str` | `'rNLP'` | Initialisation strategy for `mindtpy` |
| `neos_opt` | `str` | `'ipopt'` single-period, `'bonmin'` multi-period | Solver requested from the NEOS server |

## Local solvers

Install one of the following before calling `solve()`:

| Solver | Problem type | Install |
|--------|-------------|---------|
| **IPOPT** | NLP (AC OPF) | `conda install -c conda-forge ipopt` |
| **GLPK** | LP / MIP (DC OPF) | `conda install -c conda-forge glpk` |
| **CBC** | LP / MIP | `conda install -c conda-forge coincbc` |
| **Gurobi** | LP / MIP / MINLP | `pip install "gurobipy>=12"` (licence required) |

### Continuous NLP (AC OPF)

```python
opf.solve(solver='ipopt', time_limit=300)
```

### Linear / MIP (DC OPF, hosting capacity binary relaxation)

```python
dcopf.solve(solver='glpk')
```

### Mixed-integer nonlinear (HC_ACOPF, discrete tap changers)

Two routes are available.

**Gurobi global MINLP (recommended).** Pyomo's `gurobi_direct_minlp` interface maps Pyomo's `sin`, `cos`, `exp`, `log` and `sqrt` onto `gurobipy.nlfunc`, so the polar-form AC power flow goes to Gurobi unchanged and is solved by global spatial branch-and-bound:

```python
hc.solve(solver='gurobi_direct_minlp', time_limit=300)
```

Requires **Pyomo >= 6.10** and **gurobipy >= 12**. The older `gurobi`, `gurobi_direct` and `gurobi_persistent` interfaces are limited to expressions of degree 2 and reject the AC power flow with `DegreeError` — use them only for `DCOPF`.

Unsupported functions: `asin`, `acos`, `atan`, `sinh`, `cosh` and their inverses are not in Pyomo's dispatcher and will fail. The AC models use only `sin`/`cos`, so this does not affect them.

**MindtPy decomposition.** Alternates between an NLP and a MIP sub-solver:

```python
hc.solve(
    solver='mindtpy',
    mip_solver='gurobi',   # or 'glpk', 'cbc'
    max_iter=50,
    init_strategy='rNLP',
)
```

Outer approximation is only globally valid for *convex* MINLP. The AC OPF is nonconvex, so MindtPy returns a local solution and may terminate `feasible` rather than `optimal`.

### Choosing between them

Measured on SimBench `1-LV-rural1--0-sw` (15 buses) with a 120 s limit, Gurobi 14 and IPOPT 3.14, on a shared 64-core machine. The first two rows are one snapshot (`scripts/hosting_capacity_opf.py`), the last is the 24-step sunny window of `scripts/oltc_voltage_control_demo.py`:

| Model | `gurobi_direct_minlp` | `mindtpy` | IPOPT |
|-------|----------------------|-----------|-------|
| ACOPF (continuous) | same optimum as IPOPT, but runs into the time limit proving global optimality | — | optimal in 0.1 s |
| HC_ACOPF (14 binaries) | `optimal` in 1.6 s | `optimal` in 0.9 s, same objective (an independent re-run on 2026-12-15 ended `feasible` in 0.6 s with the same objective 0.160893, as expected for a local method) | — (integer variables) |
| ACOPF_multi_period, discrete tap (24 steps) | `maxTimeLimit` after 122 s, objective `0.283`, no better than the fixed tap | — | `solve_oltc_round_and_fix`: optimal in 2.4 s, objective `0.00242` (relaxation `0.00237`) |

Rules of thumb: use **IPOPT** for continuous AC OPF — Gurobi finds the same optimum but burns the rest of the budget closing the global gap. Use **`gurobi_direct_minlp`** once integer variables are present; `mindtpy` solved the hosting-capacity instance as well, but outer approximation is only a local method here. For discrete taps over a horizon, `solve_oltc_round_and_fix` was faster and far better than the global solver's incumbent within the budget. Always pass `time_limit`, and check `termination_condition`: `maxTimeLimit` means the incumbent is feasible but not proven globally optimal.

### Integer variables and continuous solvers

`solve()` counts the free integer and binary variables of the model before
calling the solver. If there are any and the solver is continuous-only
(IPOPT, CONOPT, SNOPT, MINOS — also through NEOS), it raises a `ValueError`
naming them, because such a solver silently ignores integrality and would
return the continuous relaxation as if it were a solution. Pass
`relax_integrality=True` to request that relaxation knowingly.

For the discrete tap positions and shunt steps of
[Controllable Network Equipment](controllable-equipment.md) there is a third
route that needs IPOPT only: `solve_oltc_round_and_fix()` /
`solve_shunt_round_and_fix()` solve the relaxation, round the controls (in
time order and within their change limits), fix them and re-solve. It is a
heuristic; the relaxed objective it reports is a bound. On the 24-step window
of `scripts/oltc_voltage_control_demo.py` the global MINLP had not improved on
the fixed-tap solution after 122 s, while the heuristic ended 2 % above its
own relaxation after 2.4 s. The heuristic is therefore the practical default
for horizons, and the global solver is for single-period cases, where it
solved the hosting-capacity instance in under two seconds.

## NEOS — remote solver

[NEOS](https://neos-server.org/) is a free public optimisation server. It accepts Pyomo models over the network and returns results without requiring a local solver installation.

### Requirements

NEOS requires a registered e-mail address, passed via the `NEOS_EMAIL` environment variable:

```bash
export NEOS_EMAIL="your@email.address"
```

Or set it in Python before calling `solve()`:

```python
import os
os.environ["NEOS_EMAIL"] = "your@email.address"
```

### Usage

```python
opf.solve(solver='neos', neos_opt='ipopt')
```

`neos_opt` selects the solver on the NEOS side. Common choices are `'ipopt'` (NLP), `'knitro'` (NLP), `'cplex'` (MIP), and `'couenne'` (MINLP).

!!! note
    NEOS solves run on shared public infrastructure. For large multi-period problems or time-sensitive work, a local solver installation is strongly preferred.

## Checking the result

The raw Pyomo result object is stored on the model instance:

```python
import pyomo.environ as pyo

opf.solve(solver='ipopt')

print(opf.results.solver.termination_condition)   # TerminationCondition.optimal
print(pyo.value(opf.model.obj))                    # objective value
```

If the solve is **infeasible** or the solver **times out** or hits its iteration limit, `solve()` does not raise: it returns the solver results as before, but

- it emits a `UserWarning` naming the termination condition (the library logger is silenced by default, so a log line alone would go unnoticed);
- with `to_net=True` (single period) or any `to_net` other than `False` (multi-period) it sets every numeric value in the `net.res_*` tables to NaN. The tables keep their index and columns, so reading them does not fail, but they no longer show the base-case power flow or the dispatch of an earlier solve as if it answered the new problem. With `to_net=False` the tables are left untouched;
- the variable values on `opf.model` are the solver's last iterate and are **not** a valid dispatch.

`opf.validate_solution()` keeps reporting such a state as FAIL or INCOMPLETE. Increase `time_limit` or `max_iter`, or relax constraints, if this happens.

A single-period network with an energised island that has no reference bus (no external grid or slack generator, but in-service loads or generators) is rejected by `solve()` with a `ValueError`; the single-period model used to report such a network as optimal with arbitrary voltages.
