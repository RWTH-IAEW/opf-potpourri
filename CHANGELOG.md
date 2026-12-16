# Changelog

All notable changes to `potpourri` are documented here.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

## [0.11.0] — 2026-12-16

A validation release. `opf.validate_solution()` checks a solved model against
an independent recomputation of the physics, and an audit of the whole package
with it led to two wrong-answer fixes (static generators, battery energy) and
a series of smaller corrections.

**Behaviour changes to check before updating.** The following can change the
numbers or the interface of code that worked before:

* Static generators in a table that is not in label order are now matched
  correctly (costs, limits, profiles); results of such networks change.
* The first step of a battery now moves its state of charge
  (`BAT_SOC[b, t0]` is no longer the start value).
* `opf.net.res_bus` of a single-period model is indexed by your bus labels.
* A non-optimal solve now sets `net.res_*` to NaN and warns.
* Controllable loads are free in the single-period OPF; fixed shunts are scaled
  by `(V_bus,n / vn_kv)^2`; `add_loss_obj` counts transformer losses; the
  hosting-capacity Q(U) lines and `qp_max` / `qp_min` defaults changed.
* `load_pglib_case` returns different data for transformers with positive
  `BR_B`, parallel branches, `status=0` and angle limits; PGLib objective values
  of affected cases change and the benchmark numbers were not re-measured.
* New refusals (`ValueError`): `ward`, `xward`, `trafo3w`, `dcline`, closed
  bus-bus switches with `z_ohm > 0`, a second PV or heat-pump object on one
  model, an energised island without a reference bus (single-period).
* A second `add_*_objective` replaces the first and warns;
  `add_poly_cost_objective` refuses unknown sgen labels.

**Remaining limits.** The PGLib benchmark values were not re-measured, heat pump
and PV do not appear in `res_*`, and `validate_solution()` reports `impedance`, and other tap changers than
`Ratio` as `INCOMPLETE`.

### Added

- **`opf.validate_solution()`** on every single- and multi-period model.
  After a solve it answers whether the dispatch may be trusted:
  `level="model"` (the loaded values satisfy the generated Pyomo model),
  `"physical"` (default; plus an independent recomputation of branch flows,
  nodal balances, operating limits, battery and heat-pump dynamics, the
  supported objectives and the export to `net.res_*`, always over the whole
  horizon) and `"reference"` (plus a local `pandapower.runpp` per AC step, a
  reduced linear solve per DC island; `reference_steps` restricts only this
  part). It returns a `ValidationReport` (`status` PASS / FAIL / INCOMPLETE,
  `summary()`, `to_dataframe()`, `to_dict()`, `raise_for_status()`) whose
  findings name the original element id, side, time step, actual, limit,
  violation, tolerance and unit. It is explicit: no extra solve, no
  `runpp` unless the reference level is asked for, no change to the model,
  the network or `net.res_*`. A PASS is not an optimality certificate. The
  solve methods record a small amount of evidence per attempt (a few
  fingerprints, about 20 ms on a two-bus case and 0.2 s on a 96-step feeder
  with a battery). New module `potpourri.validation`; see
  `docs/user-guide/validation.md` and `scripts/validate_solution_*.py`.

- **The first IPOPT `solve()` of a process reports which IPOPT Pyomo will
  start** and warns (`UserWarning`) if it is older than the documented
  3.14.20. Pyomo looks in `$PYOMO_CONFIG_DIR/bin` (default `~/.pyomo/bin`)
  before `PATH`, so a stale `ipopt` there silently shadowed the environment's.
  `import potpourri` itself starts nothing. Nothing about the chosen
  executable or the solver options changes. Opt out with
  `POTPOURRI_SKIP_SOLVER_CHECK=1`. New module `potpourri.solver_environment`.

### Changed

- **Tests that need a solver executable that is not installed are skipped with
  a reason** instead of failing, so `pytest -m "not integration"` behaves as
  documented on a machine without IPOPT/GLPK. Any other failure, including a
  solver that is installed but crashes, still fails.

- **`opf.net.res_bus` of a single-period model carries the caller's bus
  labels.** The model renumbers buses to `0..n-1` internally and used to write
  `res_bus` in that numbering, which was undocumented. `res_bus` is now indexed
  by the labels of the network you passed in (merged buses appear once, under
  the lowest label); the result writer restores them the way it already does
  for sgens (new module `potpourri.models.bus_labels`). Networks whose buses
  are already `0..n-1` without merging are unchanged. The element tables of
  `opf.net` (`net.bus`, `net.load.bus`, ...) keep the internal numbers, so
  `res_bus` and `net.bus` are no longer row-aligned in `opf.net`; join through
  the labels of your original network. Scripts that use `res_bus.iloc[...]`
  should be checked.
- **`ward`, `xward`, `trafo3w`, `dcline` and closed bus-bus switches with
  `z_ohm > 0` are rejected with a `ValueError` when the model is built.**
  They were silently ignored or dropped (a 0.31 MW `ext_grid` deviation in the
  audit case). Elements that are out of service and switches with `z_ohm` 0 or
  NaN are still accepted.
- **`apply_loadcase_to_sb_net` and `add_regulatory_q_control_to_wind` match
  SimBench types by prefix** (`PV_MV`, `Wind_MV`, ...), so those plants are
  scaled and regulated instead of being missed; the assignments no longer use
  chained indexing.
- **Controllable sgens without Q limits and with `q_mvar = 0` raise a
  `UserWarning`:** the model gives them the range `[0, 0]` (the documented
  fallback is `±|q_mvar|`).

- **Controllable loads are free in the single-period OPF.** `PD_Constraint`
  never released `pD`, so `controllable` loads stayed at their set point
  although the docstring promised otherwise. They now range over
  `min_p_mw .. max_p_mw` (load-positive, p.u. inside the model); loads that are
  not controllable stay fixed. **Results change for networks with loads marked
  `controllable`.**
- **Several battery groups per model are supported** and each contributes
  exactly once. A second `Battery_multi_period` on the same model used to
  replace the `BAT_*` components by name while the first group's balance term
  stayed registered, so one variable fed two buses (twice the injection
  against the SOC energy). Units of a later group continue the index and keep
  their group's parameters. A second PV or heat-pump object on one model is
  refused with a `RuntimeError`. A device attached after `add_OPF()` now
  enters the nodal balance (it was dropped before).
- **`add_loss_obj` counts transformer losses** (`pThv`/`pTlv`) in the single-
  and multi-period model, like the standard objective. The objective value
  changes for networks with transformers.
- **`res_storage` is filled** (`p_mw` charge minus discharge, load-positive,
  and `q_mvar`; multi-period: one row per battery with an extra column `bus`),
  and `res_bus.p_mw` / `q_mvar` include storage and batteries. Heat pumps and
  PV still do not appear in `res_*`.
- **New warnings for inputs the models ignore:** `net.sgen.var_q` in DCOPF,
  and voltage-dependent load shares (`const_z_*`, `const_i_*`) in
  both base models.
- The single-period `OPF._calc_opf_parameters` raises `TypeError` for options
  it does not know (it swallowed them before), like the multi-period model.

- **Fixed shunts are scaled by their rated voltage**, as pandapower does: a
  shunt with `vn_kv` different from the nominal voltage of its bus takes
  `(V_bus,n / vn_kv)^2` times its rated power. The factor was only applied to
  controllable shunts; fixed shunts ignored `vn_kv` (+0.99 / -1.33 MVAr slack Q
  at 22 / 18 kV on a 20 kV bus in the audit case). Applies to the AC and DC
  single- and multi-period models. **Results change for networks whose
  shunts have a `vn_kv` that differs from the bus voltage.** A missing, NaN or
  non-positive `vn_kv` still means "rated at the bus voltage".
- **Hosting-capacity Q(U) lines were anchored at the wrong points and are
  rebuilt from the documented 4120 ramps** (`hosting_capacity_qu_lines`,
  `hosting_capacity_q_bounds` in `potpourri.technologies.q_control`). The
  implementation, not the documentation, was wrong: above V3 up to
  0.5 Q/Pn too much capacitive power was allowed and 0.31 Q/Pn of inductive
  absorption was missing in the normal range. The single- and multi-period
  defaults now agree (`qp_max` / `qp_min` = 0.484322 / -0.410775). **Hosting-
  capacity results change** (stricter above V3, more inductive room below).
  The test that pinned the old, wrongly derived slopes now pins the geometry
  of the documented ramps.

### Documentation

- The `docs/index.md` example reads the results from `opf.net.res_bus` (the
  model works on a deep copy); the unsupported "electric vehicles"
  statement is removed from `CITATION.cff`; the Pyomo search order for `ipopt`
  is documented.
- The missing PGLib data directory now gives
  an error message that says where to get it. The model limits (constant-power
  loads, battery groups) are stated in the user guide.

- The `solve()` defaults are documented per model class (single- and
  multi-period differ in `print_solver_output`, `time_limit`, `neos_opt`); the
  claim that IPOPT ignores `time_limit` was wrong for the single-period model
  (it passes `max_wall_time`). `load_pglib_case` by name works from a source
  checkout only; with a pip install pass the path of the `.m` file. The
  docstring of `add_minimize_power_objective` states what it minimises (sum of
  `pD`, load-positive; constant for fixed loads; rewards load shedding for
  flexible loads). Dead references and undated measurements are corrected.
  **Correction to earlier release notes:** the 0.10.x entry that speaks of
  "making all 198 cases agree" compares the termination status, not the
  physics, and the link to `docs/scripts/pglib-validation.md` there has no
  target.
- Packaging: the ineffective `[tool.setuptools.package-data]` section was
  removed.

### Fixed

- **The power of a battery's first step now changes its state of charge.**
  `Battery_multi_period` pinned `BAT_SOC[b, t0]` to `BAT_SOC_init` and started
  the energy balance at the second step, so the first step's charge or
  discharge moved no energy. With the default cyclic terminal condition the
  battery could create or destroy up to one step's worth of energy per
  horizon (about 10 % of the capacity in a 12 kW / 30 kWh test case).
  `BAT_SOC[b, t]` is now the state of charge at the end of step `t`, the
  first step included, with `BAT_SOC_init` as its predecessor, as in
  `Heatpump_multi_period`. **Behaviour change:** `BAT_SOC[b, t0]` is no longer
  equal to `BAT_SOC_init`; and the constraint `bat_soc_update_con[b, t0]` now
  exists. Applies to the AC and DC multi-period models alike.

- **Static generators are now addressed correctly when `net.sgen` is not in
  label order or its labels are not `0..n-1`.** The models index sgens by
  position (`model.sG`, `psG`, `PsG`); pandapower, `net.poly_cost` and the
  profile columns use the label. The two were mixed up silently, so a solve
  reported success with a wrong answer: for reversed rows the cost objective
  charged each sgen's cost to the other one and `res_sgen` showed a plant above
  its own limit; for labels such as `3, 9` the costs were dropped (objective
  0.0) and writing the results raised a `KeyError`; in the multi-period model
  a plant received another plant's profile (up to 0.037 MW on SimBench
  `1-LV-rural1--0-sw` with reversed rows). Both base models now renumber the
  sgen table of their own network copy to positions when they are built, and
  the result writers restore the caller's labels on `net.sgen` and
  `net.res_sgen` (new module `potpourri.models.sgen_labels`). The caller's
  network is not modified, and nothing changes for tables that were already in
  label order.
- **`add_poly_cost_objective` refuses a `poly_cost` row for an sgen label that
  is not in `net.sgen`** (`ValueError`) instead of silently dropping its
  cost. Rows for sgens that are out of service are still skipped.

- **A solve that ends non-optimal no longer leaves old results looking like a
  new dispatch.** After `infeasible`, a limit or any other non-optimal
  termination, `solve()` now emits a `UserWarning` naming the termination
  condition and sets every numeric value of `net.res_*` to NaN (index and
  columns stay, so `res_line.at[0, ...]` still works; with `to_net=False` the
  tables are left untouched). Before, the logger message was switched off by
  the library and `net.res_*` kept the base-case power flow or the dispatch of
  an earlier solve, so a failed solve looked like a result. Return value and
  exceptions are unchanged. The Pyomo variables keep the last solver iterate
  (Pyomo loads it); `validate_solution()` reports such a state as FAIL or
  INCOMPLETE.
- **`solve()` on a single-period model with an energised island that has no
  reference bus raises `ValueError`** instead of reporting "optimal" with
  arbitrary voltages. Empty islands are not flagged.
- **`solve_oltc_round_and_fix` warns when the rounded problem is infeasible**
  and records `rounding_info["rounded_solve_optimal"]`.
- **A second `add_*_objective` call replaces the first objective and emits a
  `UserWarning` naming the replaced one.** Before, both stayed active and the
  solver reported the status `other`.

- **`load_pglib_case` no longer loses branch data.** The loader matched
  MATPOWER branches to pandapower tables by bus pair and consumed elements
  wrongly; it now uses the exact branch-row to element lookup of
  `from_mpc`. Fixed: transformers with positive `BR_B` (pandapower makes the
  magnetising branch always inductive; the sign is kept in the new column
  `net.trafo["capacitive_magnetising"]` and honoured by the AC
  model), tap sides next to a parallel untapped branch, `status=0` of
  impedance branches, and angle limits of every branch type (also with an
  empty `net.line`, and mirrored where pandapower flips a branch).
  **Objective values and solutions of affected cases change** (for example
  `case500_goc`, `case197_snem`, `case793_goc`, `case1803_snem`); earlier
  benchmark numbers for those cases no longer hold and have not been
  re-measured yet.
- **`ACOPF.add_OPF` warns when a PGLib network is solved with options that do
  not honour its limits** (`thermal_limit="current"` or `angle_limits=False`).
  The new constant `potpourri.benchmarks.PGLIB_OPF_OPTIONS`
  (`thermal_limit="mva"`, `angle_limits=True`, `free_slack_vm=True`) holds the
  options the benchmark uses; the defaults of `add_OPF` are unchanged.
  `scripts/pglib_benchmark.py` uses the constant, and its "agree" column is
  now named "status-agree" because it compares the termination status only.

- **The result export no longer breaks with a switched-off `ext_grid` or
  `gen`** (the table had the in-service rows only while the index had all of
  them); switched-off rows report 0 MW and 0 MVAr, single- and multi-period.
- **The multi-period `solve()` no longer aborts with a `KeyError` when a line
  or transformer is out of service.**
- **The multi-period model applies `net.load.scaling`** to the absolute load
  profiles, as the single-period model does.

- **A deselected hosting-capacity candidate now carries exactly zero power.**
  The quadratic limit `p^2 + q^2 <= S^2 y` is degenerate at `y = 0`, so a
  deselected site could keep a phantom injection. New linear gates
  `SW_p_gate_max/min` and `SW_q_gate_max/min` (single-period; multi-period with
  the time index) force `|p|, |q| <= S_max * y`.
- **`scripts/compute_feasible_operation_region.py` no longer aborts with an
  `IndexError` on refinement** (it indexed the voltage list by a ppc bus
  number and read the voltage at the wrong bus).

- **The input/model fingerprint behind `validate_solution()` no longer aborts
  on a mutable Pyomo `Param` without a value**; an unset value counts as a
  defined marker and the fingerprint changes once a value is set.
- **The wind hosting-capacity plots, `plot_qu_res` and `scripts/dc_opf.py`
  read `res_bus` by the caller's bus labels** (after the
  relabelling of `res_bus`). The plot functions no longer write a helper
  column into the caller's `net.res_bus`, and `plot_qu_res` draws the lines of
  the hosting-capacity model (lower shoulder at -0.411 instead of -0.23, upper
  edge at 0.484 instead of 0.48).

## [0.10.3] — 2026-11-29

Faster IPOPT solves, a transformer results fix, and re-measured numbers in the
example scripts and the solver comparison.

### Added

- **`solve(limits_as_bounds=True)` hands single-variable limits to IPOPT as
  variable bounds.** Voltage and generator limits are constraints of the form
  `lo <= x <= hi` (`v_pyo`, `PG_Constraint`, `QG_pyo`); in the NL file they
  are general inequalities with a slack variable and a KKT row each. For the
  duration of an IPOPT solve every active constraint of that form becomes a
  bound of `x` (new module `potpourri.models.bound_presolve`), and the model
  is restored afterwards: constraints, names and `active` flags are unchanged,
  `model.v_pyo.deactivate()` still switches the voltage limits off, and
  deactivated constraints are left alone. The optimum is the same; on PGLib
  case9241_pegase the solve takes about 20 % less time and on case2869_pegase
  about 12 % (IPOPT 3.14.20, MUMPS, flat start, repeated runs). On by default
  for `Basemodel.solve` and the multi-period `solve`; pass
  `limits_as_bounds=False` to get the previous behaviour. Other solvers are
  not affected.

### Fixed

- **Transformer results are written for every transformer, also when the
  model has no base power flow.** `_trafo_results_to_net` reindexes
  `net.res_trafo` to `net.trafo.index` first, so the writer no longer raises
  on a network whose result tables are empty (the four Polish PGLib cases hit
  this; they now solve, AC gaps at most 0.01 %). Out-of-service transformers
  get 0.0.
- `ACOPF` sets the wind `max_q_mvar`/`min_q_mvar` with `.loc` instead of
  chained assignment, which warns under pandas 2.x and stops working under
  copy-on-write.

### Changed

- The example scripts and `docs/user-guide/solvers.md` carry re-measured
  numbers (LPAC speed-up 13-18x, multi-period LPAC timings, the solver
  comparison table, hosting capacity needs Gurobi 12+ and about 20 min). The
  `grid_code_q_strategies` docstring no longer calls the result provisional.

## [0.10.2] — 2026-11-29

Correct the phase shift of transformers in the PGLib loader.

### Fixed

- `load_pglib_case` now negates a transformer's `shift_degree` when
  MATPOWER's from bus is the pandapower `lv_bus`. MATPOWER's `SHIFT` runs from
  the from bus to the to bus, pandapower's from `hv_bus` to `lv_bus`, and the
  converter copied the value unchanged, so a phase shifter whose from bus is
  on the low-voltage side pushed power the wrong way. On PGLib
  case10480_goc, three pairs of parallel 5 degree shifters left up to 730 MW
  of power-balance residual at six buses; the solution now satisfies the
  case's equations and an independent oracle accepts it (gap 2e-5). Of the ten
  PGLib files with active phase shifters, only case10480_goc and
  case24464_goc have shifters with the from bus on the lower-voltage side (six
  each); case300_ieee with its api and sad variants, case1354, case2869,
  case9241 and case19402_goc solve as before. The 0.10.1 release contains the
  old behaviour.

## [0.10.1] — 2026-11-29

Python 3.13 is supported, and the PGLib loader builds transformers the way
MATPOWER does.

### Changed

- **Python 3.13 is supported.** `requires-python` is `>=3.10,<3.14` (it was
  `<3.13`; nothing in the dependency set excluded 3.13). The unit suite passes
  on 3.13 with the pinned dependencies, and CI runs it there next to 3.12,
  which stays the development interpreter (`environment.yaml`,
  `.python-version`, `uv.lock`).

### Fixed

- `load_pglib_case` now builds the base power flow's branch table with the pi
  transformer model, as MATPOWER does (new `TRAFO_MODEL_KEY` on the network;
  absent keeps pandapower's T model). The T model gave transformers with a
  magnetising branch a series impedance about 0.1 % off, which left a 0.12 MW
  power-balance residual on PGLib case300_ieee. The solved objective was
  already on the reference; the solution now also satisfies the case's own
  equations.

## [0.10.0] — 2026-11-17

Correct multi-period reference angles, thermal dynamics and dispatch handling,
and use lightsim2grid as the default AC power-flow backend where supported.
The dependency set is refreshed to current compatible releases.

### Fixed

- Fix the slack-bus voltage angle in every time step of the multi-period
  models. Previously, a leaked transformer-loop index fixed only the last
  step, leaving the other steps without an angle reference; networks without
  transformers raised `UnboundLocalError` during model construction.
- Correct heat-pump thermal capacity from kWh/K to MWh/K and convert p.u.
  power to MW in the temperature balance. Every interval, including the first,
  now contributes to the temperature. The new `initial_temp_c` argument sets
  the temperature before the first interval (default: midpoint of the bounds).
  Previous heat-pump studies used incorrect thermal dynamics and should be
  rerun.
- Map multi-period transformer results by model position while preserving
  pandapower table indices, including nonzero/non-contiguous indices.
- Preserve fixed dispatch and state variables during multi-period warm starts;
  changing the seed's curtailment must not change fixed injections.
- Exclude out-of-service sgens from the bus mapping and out-of-service loads
  from the controllable subset. Inactive loads report zero power.
- Honour `net.load` active/reactive power bounds in multi-period OPF and
  convert explicit MW/MVAr overrides to p.u. Missing bounds retain the
  profile-based defaults.

### Changed

- Refresh the dependency floors, Python 3.12 environment pins, development
  tools and `uv.lock` to the latest compatible stable releases. Development
  uses Python 3.12.16; pandapower 3.5.6 still requires pandas 2.3 and NumPy
  below 2.5. IPOPT 3.14.20 and GLPK 5.0 remain the latest stable releases.
- Install lightsim2grid 1.3.1 by default and select its automatic backend
  for initial AC power flows, per-step warm starts and diagnostics.
  Unsupported networks fall back to pandapower's Newton solver.

## [0.9.0] — 2026-11-12

Faster model construction and a corrected VDE-AR-N 4110 grid code. Building
the single-period AC OPF is now linear in network size
(`ACOPF(net)` on `pglib_opf_case2869_pegase` drops from about 20 s to 1 s),
and the 4110 capability areas follow pandapower 3.5.6, which changes results
for `grid_code="4110"`. Models, constraint names and solver files are
otherwise unchanged.

### Changed

- **`environment.yaml` pins pandapower 3.5.6** (was 3.5.4). Power-flow,
  DC power-flow and ACOPF results on the SimBench HV/MV/LV test networks are
  bit-identical to 3.5.4.
- **VDE-AR-N 4110 capability areas follow pandapower 3.5.6's correction.**
  Q is now bounded at ±0.33 Pn (was ±0.484 Pn, the 4120 cos φ 0.90 value),
  the Q(U) breakpoints are 0.90/0.925/1.075/1.10 p.u. (was
  0.90/0.95/1.05/1.10), and the Q(P) area has the standard's low-power
  shelf (+0.02/−0.05 Pn below 0.099 Pn, ±0.1 Pn at 0.1 Pn). This changes
  results for `grid_code="4110"`, and the default dead band becomes
  0.925–1.075 p.u. `qp_p_high` for 4110 is now 0 (was 0.05), so wind sgens no
  longer get a forced minimum output under 4110.
- **Known limitation:** the 4110 Q(P) area is non-concave (a step at 0.1 Pn),
  so the constraint pieces use its hull and the model permits more reactive
  power than the rule for P < 0.2 Pn. `Envelope.is_linearisable()` is `False`
  for it, and results depending on low-output Q under 4110 are optimistic. An
  exact formulation needs binaries and is not implemented.

- **Model construction is linear in network size.** The nodal balances
  (`KCL_real`, `KCL_reactive`, `KCL_const`, `KCL_def`) used to scan every
  element for every bus; they now sum over bus incidence lists computed once
  per build (`potpourri.models.incidence`). The branch admittance parameters
  are initialised with Python floats instead of numpy scalars, and the
  single-period result writer no longer does per-element pandas look-ups for
  static generators and shunt voltages. The generated constraints, variables
  and `.nl`/`.row`/`.col` files are byte-identical to the previous release;
  `ACOPF(net)` on `pglib_opf_case2869_pegase` drops from about 20 s to 1 s.

## [0.8.1] — 2026-10-01

Makes the multi-period AC OPF converge on the SimBench MV networks: the
per-step warm start left pandapower's auxiliary buses (the open ends of open
line switches) at the flat start, 150° away from their neighbours, and IPOPT
reported a feasible model as locally infeasible. The multi-period models now
also start from the base power flow instead of a flat profile, and two
documentation references to a non-existent `pyo_to_net()` function are
corrected.

0.8.0 was not published: it was tagged in the development repository only.
0.8.1 is the first release since 0.7.0 on PyPI and Zenodo and carries both
sets of changes.

### Fixed

- `ACOPF_multi_period` converges on the SimBench MV networks. The
  per-step warm start (`warm_start_from_pf`) seeded bus voltages through
  `net.res_bus`, which has no row for the auxiliary ppc buses pandapower
  adds at the open end of a line with an open switch. Those buses stayed at
  the flat start, about 150° away from their neighbours behind the HV/MV
  Dyn5 transformers, and IPOPT reported a locally infeasible point on a
  feasible model (`1-MV-rural--0-sw`, `1-MV-rural--0-no_sw`). The seed now
  reads pandapower's ppc bus table, which covers every bus the model has,
  as the single-period model always did.

- **The README and `docs/architecture.md` named a `pyo_to_net()` function
  that does not exist.** `pyo_to_net` is the module; the function `solve()`
  calls to write results into `net.res_*` is `pyo_sol_to_net_res()`.

### Changed

- The multi-period models initialise `v` and `delta` from the base power
  flow run at construction instead of a flat start, as the single-period
  models do. The default solve overwrites both with the per-step seed, so
  its results do not change; `solve(warm_start=False)` on a freshly built
  model now starts from a consistent operating point and converges on the
  SimBench MV networks, where the flat start did not.

## [0.8.0] — 2026-10-01

Makes the equipment a distribution system operator actually operates part of
the OPF. On-load tap changers (`enable_oltc`) and switched capacitor banks or
reactors (`enable_shunt_control`) become decision variables of the AC
formulations — continuous for a relaxation, integer for the physical device —
with movement limits, operation limits and switching costs over a horizon,
results written back in pandapower terms, and every tap position validated
against `pp.runpp` on both tap sides. Nothing changes unless the control is
enabled; the default model is numerically identical to 0.7.0.

Also in this release: `solve()` refuses to hand integer variables to a
continuous-only solver instead of silently relaxing them; the two legacy
`add_tap_changer_*` methods are removed (they mis-modelled LV-side taps and
rated-voltage mismatches); the NEOS integration tests skip, with the reason,
when the public server is unavailable; and the Docker image is rebuilt with a
working SHOT solver.

### Added

- **Opt-in on-load tap changer control** (`enable_oltc` on `ACOPF`,
  `HC_ACOPF` and `ACOPF_multi_period`; module `potpourri.models.oltc`).
  Selected transformers get an integer (`mode="discrete"`) or real
  (`mode="continuous"`) tap position `trafo_tap_position` bounded by
  `tap_min`/`tap_max`, tied to the transformer equations through the tap
  factor `1 + (k − tap_neutral)·tap_step_percent/100` exactly as pandapower
  applies it — on the HV-side ratio for `tap_side="hv"`, on a new LV-side
  ratio for `tap_side="lv"`, where pandapower refers the impedance to the
  tapped winding. Multi-period models add per-step change limits
  (`max_change_per_step`), a horizon operation limit (`max_operations`) and
  a priced movement term (`penalize_tap_movement`). Results land in
  `res_trafo["tap_pos"]` / `["tap_factor"]`; `tap_schedule()`,
  `tap_operations()` and `apply_tap_positions()` read them back;
  `solve_oltc_round_and_fix()` gives an integer schedule with IPOPT alone.
  `oltc_eligibility(net)` reports which transformers qualify and why not —
  a transformer whose `tap_changer_type` is None (every SimBench network as
  delivered) is not eligible because pandapower 3.x ignores its `tap_pos`.
  Validated against `pp.runpp` at every position for both tap sides,
  non-unity nominal ratios, a 150° vector-group shift and magnetising
  losses (`tests/unit_tests/test_oltc.py`).
- **Opt-in switched-shunt control** (`enable_shunt_control`; module
  `potpourri.models.shunt_control`): the `step` of selected capacitor banks
  or reactors becomes an integer or real variable in `[0, max_step]`, with
  the voltage-squared consumption and the `(V_bus/vn_kv)²` factor pandapower
  uses, the same movement limits and switching cost as the tap changers,
  `res_shunt["step"]`, `shunt_schedule()`, `apply_shunt_steps()` and
  `solve_shunt_round_and_fix()`.
- `solve()` on every model takes `relax_integrality`. A model with free
  integer variables handed to a continuous-only solver (IPOPT, or NEOS with
  one) now raises a `ValueError` naming them instead of silently returning
  the continuous relaxation; passing `relax_integrality=True` requests the
  relaxation knowingly.
- A new transformer ratio variable `Tap_lv` (LV-side ideal transformer) in
  every model, fixed at 1.0 by default; the single-period AC balance is
  built by `build_kcl()` / `rebuild_kcl()` like the multi-period one. The
  default model is numerically identical to before (checked against
  pre-change solutions of six reference cases).
- `opf.diagnose()` replays optimised tap positions and shunt steps on the
  pandapower check network; the diagnostics metadata knows the new
  components.
- Documentation: `docs/user-guide/controllable-equipment.md`, Section 8 of
  the mathematical modelling page, and the survey/design note
  `docs/research/dso_controllable_equipment.md` with the verified
  references; demonstration `scripts/oltc_voltage_control_demo.py`.

### Changed

- The two NEOS integration tests (`test_acopf_solves_with_neos`,
  `test_dcopf_solves_with_neos`) now **skip with the reason** when the public
  NEOS server is unreachable or accepts the job and returns no solution,
  instead of failing the suite; they check the transport to NEOS, and every
  model they submit is solved locally elsewhere. The DC test submits to
  NEOS's CBC queue: the CPLEX queue started rejecting every submission on
  2026-10-01 and turned `test_unit` red on unrelated merge requests.
- The Dockerfile moves from the deprecated `continuumio/miniconda3` base
  image to its successor `anaconda/miniconda` (26.7.1, Debian 13) and now
  delivers a working SHOT: the MINLP solver is built from a pinned master
  commit against IPOPT 3.14.20 (compiled with MUMPS and ASL), Debian's
  CBC 2.10.12 and its bundled HiGHS, and is reachable from Pyomo as
  `solve(solver="shot")` (SHOT assumes convexity; the Docker section of
  Getting Started records what that means for the nonconvex AC OPF). The
  previous recipe pointed SHOT's CMake at
  `/opt/cbc` and `/opt/Ipopt`, neither of which existed in the image, left
  SHOT's `HAS_GAMS` default on (CMake then fails without a GAMS
  installation), and configured IPOPT without a linear solver. Solver
  versions are build
  arguments, the solver layers are built before the sources are copied so
  that code edits no longer trigger a recompile, the package is installed
  (editable) into the conda environment, and a new `.dockerignore` keeps
  the local virtualenv, git history and result archives out of the image.

### Removed

- **BREAKING:** `add_tap_changer_linear()` and `add_tap_changer_discrete()`
  (single- and multi-period), together with the Pyomo components they
  built (`Tap_min`, `Tap_max`, `Tap_linear_constr`, `Tap_pos`,
  `Tap_pos_constr`, `Tap_discrete_constr`, `tap_rate_up/down`) and the
  `res_trafo["tap"]` result column. They freed every transformer whether or
  not pandapower would apply its tap, and the discrete variant built the
  ratio without the rated-to-bus voltage mismatch and without the LV-side
  impedance referral. Migration: `enable_oltc(mode="continuous")` replaces
  `add_tap_changer_linear()`, `enable_oltc(mode="discrete")` replaces
  `add_tap_changer_discrete()`, `max_tap_change_per_step` (a ratio
  increment) becomes `max_change_per_step` (tap positions), and the results
  are in `res_trafo["tap_pos"]` / `["tap_factor"]`. SimBench transformers
  need `net.trafo["tap_changer_type"] = "Ratio"` first.

### Fixed

- The result mappers (`pyo_to_net`, `pyo_to_net_multi_period`) no longer use
  chained assignment for DC bus voltages and hosting-capacity candidate
  dispatch. Under pandas 3's copy-on-write those writes would have been
  silently dropped, leaving 1.0 p.u. at generator and slack buses of a DC
  model and stale candidate powers in `net.sgen`. pandas stays capped at
  `<3`; a new test runs the mappers with copy-on-write on.
- **`CLAUDE.md` stated five things the tree contradicts.** The conda
  environment has installed IPOPT and GLPK (plus the `gurobipy` bindings)
  since the 3.14.20 pin, yet the file still said every solver must be
  installed separately. `pytest -m "not integration"` was described as
  skipping solver-dependent tests; the marker covers tests that need a
  remote solver or network access, and local IPOPT tests still run. The
  data-flow diagram and the module list named a `pyo_to_net()` function
  that does not exist (`solve()` calls `pyo_sol_to_net_res()`), the result
  mappers and warm-start helpers were listed as package-root files although
  they live under `models/` and `models_multi_period/`, and the
  single-period class list named `ACOPF_base`, which is the module; the
  class is `ACOPF`.

## [0.7.0] — 2026-09-22

Adds `opf.diagnose()`, a diagnostic framework for working out why an OPF
did not solve or why its answer looks wrong, answering GitHub issue #1.
A solver says `infeasible`; this says which bus, which line and which
limit, in terms of the pandapower network the user built, while keeping
the Pyomo identifier alongside so the trail back to the formulation
stays intact.

Also in this release: multi-period hosting capacity, which could not run
at all before, is formulated over the horizon; the release workflow now
fails on a tag that disagrees with the tree instead of publishing
nothing and reporting success; and the Scientific Work page renders its
bibliography again after a duplicate YAML key had silently disabled the
plugin.

### Added

- **`opf.diagnose()` explains why an OPF failed, or why its answer looks
  wrong** (GitHub #1). An OPF that does not solve tells you almost nothing
  by itself: `infeasible` is a verdict, and the solver has no idea that
  `line_lim_from[23]` is the from-side current limit of a particular cable.
  The new `potpourri.diagnostics` package closes that gap, reporting in
  terms of the pandapower objects the user built while keeping the Pyomo
  identifier alongside, so the trail from report to constraint to
  formulation stays intact.

  Findings are typed, not strings: a `DiagnosticIssue` carries a stable
  `code`, the pandapower element, the Pyomo component and index, the
  measured value, the bounds, the violation in absolute and relative terms,
  the unit, and the time step for multi-period models.
  `report.to_dict()` and `report.to_dataframe()` make them machine-readable;
  printing the report gives a terminal summary.

  Three levels keep the default worth running: `basic` calls no solver and
  no power flow, `standard` (the default) adds plausibility checks and an
  independent pandapower cross-check, and `deep` adds structural and
  conditioning analysis plus a feasibility relaxation that quantifies what
  would have to give. Checks that cannot run in the current state — no
  solution loaded, SciPy absent, `add_OPF()` not yet called — are recorded
  in `report.skipped` with the reason rather than raising or staying
  silent, and nothing the diagnostics do modifies the model.

  The part that makes it trustworthy is the index mapping. potpourri
  renumbers buses internally: `preprocess_grid` merges buses joined by
  closed zero-impedance switches and reindexes the rest to `0..n-1`, and
  `model.B` is in ppc numbering on top of that. A report naming
  `net.bus[2]` when the user's network has buses 10, 20 and 30 would be
  worse than no report, so `preprocess_grid` now records the caller's
  bus mapping and `potpourri.diagnostics.mappings` composes the spaces
  back together — including auxiliary ppc buses, which resolve to
  "unmapped" rather than to a wrong bus, and `model.L`, which spans both
  `net.line` and `net.impedance` and is resolved positionally.

  Deliberately not claimed: none of this proves feasibility. The adequacy
  and island checks are necessary conditions, and say so. Nothing
  establishes causality — the report says which limits are in tension, not
  which one caused the failure. And "locally infeasible" is reported as
  what it is, a statement about where a local solver stopped, not about
  the problem.

- **The tag creates the GitHub release.** `publish.yml` published to PyPI
  and archived to Zenodo but created no release, so pushing a tag left the
  releases page showing the previous version as Latest until somebody
  noticed — missed for 0.5.0 and again for 0.6.0. A `github-release` job
  now takes the notes from the matching `CHANGELOG.md` section, so the
  release page and the changelog cannot drift apart, and titles the release
  plainly `vX.Y.Z`. It depends on the PyPI job rather than on Zenodo, so a
  Zenodo hiccup is not what leaves the releases page stale all over again,
  and it updates an existing release instead of failing, so re-running the
  job is safe.

### Changed

- **Hosting capacity is formulated over the horizon.** The whole
  capability layer in `Windpower_multi_period` was single-period code
  sitting in a multi-period class — the module said so itself, with a
  `# TODO make multiperiod` — and eleven constraints, the objective and
  the unfix helper all indexed `psG[w]` against a model whose `psG` is
  indexed `(g, t)`. Its sets and parameters also read
  `static_generation_data` as a DataFrame, which in the multi-period sgen
  class is a dict of time-indexed arrays.

  What replaces it separates the two decisions a hosting-capacity study
  actually makes. **Sizing happens once per candidate:** the selection
  `y[w]` and the squared installed rating `SW2[w]` carry no time index,
  because a plant is built once. **Dispatch happens per step:**
  `psG[w, t]` and `qsG[w, t]` move over the horizon, bounded at every step
  by `p² + q² ≤ SW2[w]`, with the grid-code Q(P) and Q(U) limits binding
  per `(w, t)` and the objective summing infeed over `model.T` against the
  losses it causes. Holding the rating as its *square* is what keeps that
  per-step limit a convex quadratic; the binary is the only nonconvexity
  the layer adds.

  The old per-step `SW_min` is gone. A minimum *dispatch* at every step is
  wrong for wind, which is zero at night; the minimum now applies to the
  installed size, as `hc_size_lower`. `HC_ACOPF_multi_period.hosting_capacity_mva()`
  returns the apparent power each candidate reaches, which is the
  meaningful capacity figure — the objective rewards energy and nothing
  prices `SW2`, so `SW2` is an upper envelope rather than a tight rating.
  Maximising installed capacity directly would need a wind-availability
  profile per candidate; see issue #22.

  Verified against a 52-configuration model fingerprint: 51 are
  byte-identical and only the hosting-capacity one changes, from a model
  with no such layer to one with it. `tests/unit_tests/test_hc_multi_period.py`
  pins each of the failures above.

- **Hosting capacity is formulated over the horizon.** The whole
  capability layer in `Windpower_multi_period` was single-period code
  sitting in a multi-period class — the module said so itself, with a
  `# TODO make multiperiod` — and eleven constraints, the objective and
  the unfix helper all indexed `psG[w]` against a model whose `psG` is
  indexed `(g, t)`. Its sets and parameters also read
  `static_generation_data` as a DataFrame, which in the multi-period sgen
  class is a dict of time-indexed arrays.

  What replaces it separates the two decisions a hosting-capacity study
  actually makes. **Sizing happens once per candidate:** the selection
  `y[w]` and the squared installed rating `SW2[w]` carry no time index,
  because a plant is built once. **Dispatch happens per step:**
  `psG[w, t]` and `qsG[w, t]` move over the horizon, bounded at every step
  by `p² + q² ≤ SW2[w]`, with the grid-code Q(P) and Q(U) limits binding
  per `(w, t)` and the objective summing infeed over `model.T` against the
  losses it causes. Holding the rating as its *square* is what keeps that
  per-step limit a convex quadratic; the binary is the only nonconvexity
  the layer adds.

  The old per-step `SW_min` is gone. A minimum *dispatch* at every step is
  wrong for wind, which is zero at night; the minimum now applies to the
  installed size, as `hc_size_lower`. `HC_ACOPF_multi_period.hosting_capacity_mva()`
  returns the apparent power each candidate reaches, which is the
  meaningful capacity figure — the objective rewards energy and nothing
  prices `SW2`, so `SW2` is an upper envelope rather than a tight rating.
  Maximising installed capacity directly would need a wind-availability
  profile per candidate; see issue #22.

  Verified against a 52-configuration model fingerprint: 51 are
  byte-identical and only the hosting-capacity one changes, from a model
  with no such layer to one with it. `tests/unit_tests/test_hc_multi_period.py`
  pins each of the failures above.

### Fixed

- **`pandapower.diagnostic()` was left to mutate the network it inspected.**
  It runs trial power flows and leaves their results behind, which poisoned
  the warm start the new cross-check takes from `net.res_bus` and made an
  otherwise healthy model report a failed power-flow replay. It now runs on
  a copy.

- **`HC_ACOPF_multi_period` works.** It could not run at all: every path
  through it raised, and the failures were independent, so fixing one only
  exposed the next. The constructor placed a candidate sgen on every
  non-slack bus with no SimBench profile, and the multi-period base
  resolves a profile for every sgen, so construction died on any network
  without a `wind_hc` column. `_calc_opf_parameters` called
  `_calc_wind_opf_parameters(self.net, SWmax=…, SWmin=…)` against a
  signature of `(model, sw_max_mva=…, sw_min_mva=…)`. The wind device was
  attached only when `net.bus` carried the optional `windpot_p_mw` column,
  so without it `add_OPF()` returned a plain ACOPF that looked like a
  hosting-capacity model and had none of its variables — wind potential
  caps hosting capacity, it is not a precondition for computing it, and a
  model that cannot answer the question now says so instead of reporting
  success. `add_loss_obj()` deactivated `obj_hc`, a name nothing in the
  package creates; the objective is `obj`.

- **`HC_ACOPF_multi_period` works.** It could not run at all: every path
  through it raised, and the failures were independent, so fixing one only
  exposed the next. The constructor placed a candidate sgen on every
  non-slack bus with no SimBench profile, and the multi-period base
  resolves a profile for every sgen, so construction died on any network
  without a `wind_hc` column. `_calc_opf_parameters` called
  `_calc_wind_opf_parameters(self.net, SWmax=…, SWmin=…)` against a
  signature of `(model, sw_max_mva=…, sw_min_mva=…)`. The wind device was
  attached only when `net.bus` carried the optional `windpot_p_mw` column,
  so without it `add_OPF()` returned a plain ACOPF that looked like a
  hosting-capacity model and had none of its variables — wind potential
  caps hosting capacity, it is not a precondition for computing it, and a
  model that cannot answer the question now says so instead of reporting
  success. `add_loss_obj()` deactivated `obj_hc`, a name nothing in the
  package creates; the objective is `obj`.

- **A release tag that disagrees with the tree no longer publishes nothing
  and reports success.** The version guard in `publish.yml` ended in
  `exit 0`, and every later step was gated on the variable it set, so a
  mismatched tag finished the workflow green having published nothing — the
  only trace a line in a step log nobody reads when the tick is green.
  Pushing a tag is deliberate; a mismatch is a mistake, so the guard now
  fails. It also checks `CITATION.cff`, which the Zenodo job builds its
  metadata from and which nothing compared with the tag before: cutting
  0.6.0 nearly archived the release under the previous version because that
  file was still reading `0.5.3`. It additionally requires a `CHANGELOG.md`
  section for the version, since that is where the release notes now come
  from. `tests/unit_tests/test_release_scripts.py` covers it, including the
  exact 0.6.0 shape — `pyproject.toml` bumped, `CITATION.cff` left behind.
## [0.6.0] — 2026-09-21

A housekeeping release: licensing metadata, documentation, and the Pyomo
style of the modelling code. No behaviour changed and no public name moved.
Every Python file now carries an SPDX header and a gate keeps it that way;
every public object is documented and a coverage gate keeps it that way; and
the model files follow the community Pyomo style guide — one import
convention, component decorators instead of `rule=`, `domain=` instead of
`within=` — with the generated optimisation problem verified byte-identical
across 35 model configurations and seven reference solves.

Pyomo is pinned at 6.10.1, the current release; the package uses none of the
APIs removed in 6.10 and raises no deprecation warning against it.

### Added

- **Every Python file carries an SPDX licensing header.** pandapower's
  maintainers asked us to carry proper copyright and licensing information
  and keep it consistent; none of the tracked Python files had any. Each
  file now opens with an `SPDX-FileCopyrightText` line and an
  `SPDX-License-Identifier` line naming MIT, as real comments, with the
  holder wording taken verbatim from `LICENSE`. The 15 example scripts that already carried
  a personal `(c) YEAR, ...` notice in their docstring keep it and gain a
  second copyright line mirroring it, so both holders are recorded and
  neither replaces the other. `LICENSES/MIT.txt` adds the licence text in
  the REUSE layout.
- **A `Pyomo Conventions` page under Contributing.**
  `docs/contributing-pyomo.md` states the conventions, links the upstream
  MO-book style guide, and records what a reader would otherwise have to
  rediscover: that component names are public API, that the decorator goes on
  the expression already holding the model rather than on a
  `model = self.model` binding (`create_model()` overrides replace
  `self.model` partway through), that a decorator constructs where the `def`
  is, and that `rule=` is still right for a run-time component name. It also
  records the two deliberate departures from the guide — maths-derived names
  (`qsG`, `pTlv`, `SLmax`, `l`) and class-plus-mix-in model construction — so
  neither is "fixed" later. `CLAUDE.md` carries the short form.
- **A licensing gate runs in pre-commit and CI.** `tools/` holds the policy,
  a read-only checker, a writer that previews by default, and the inventory
  generator. The gate covers every tracked and newly added Python file, only
  counts a notice that is physically in the comment header, validates the
  expression with `packaging.licenses`, and treats a broken or empty scan as
  an error rather than a pass. CI never repairs a file. `docs/licensing.md`
  documents the policy, how to handle copied third-party code, and the
  ownership questions that remain open; `docs/licensing-inventory.csv` is
  the per-file record.

### Fixed

- **The build declared a setuptools floor too low for the metadata it
  uses.** `requires` asked for `setuptools>=69` while `project.license` and
  `project.license-files` are PEP 639 fields that setuptools only supports
  from 77.0.0; below that it silently emits legacy `License:` metadata
  instead of `License-Expression:`. Raised to `>=77` and confirmed against a
  real build.

### Changed

- **The modelling code follows the Pyomo style guide.** It used to mix three
  idioms for the same job, which made the model files harder to read than the
  mathematics they encode and left a new contributor guessing which pattern to
  copy. Nothing about the generated model changed: a 35-scenario fingerprint —
  component declaration order, index sets, rendered constraint and objective
  expressions, variable domains, bounds and fixed state — is byte-identical
  before and after, and the objective and `net.res_*` of seven reference
  solves agree to nine significant digits.
    - *One import convention.* `import pyomo.environ as pyo` everywhere,
      replacing `from pyomo.environ import *` in seven multi-period modules,
      explicit-name imports in three, and `as pe` in six scripts. With the
      star imports gone, `F403`/`F405` come out of ruff's ignore list, so the
      linter now holds the convention instead of review.
    - *Decorators instead of `rule=`.* All 256 registrations. The component
      name appears once instead of three times and the indexing set sits next
      to the rule that consumes it. **Component names are unchanged** — under
      a decorator the function name becomes the component name, so each
      decorated rule takes the old component name and `model.line_lim_from`
      still resolves. One `rule=` survives, in `technologies/q_control.py`,
      where the component name is built at run time.
    - *`domain=` rather than `within=` on a `Var`*, 12 sites.
      `Set(within=...)` is untouched: there it declares a super-set
      containment check, which is a different thing.
- **Copyright is institutional, and `LICENSE` carries the project's real
  span.** Settled by the maintainer on 2026-09-21, resolving two of the
  three questions the licensing audit raised. The 15 personal
  `(c) YEAR, Steffen Kortmann` claims in example-script docstrings were
  retired in favour of the holder named in `LICENSE`; the names stay as
  `Author: Name (YEAR)`, which is attribution and asserts no rights. The
  checker now reports a personal copyright claim in prose instead of
  mirroring it into the header, and the fixer refuses such a file rather
  than rewriting someone's notice. `LICENSE` and `LICENSES/MIT.txt` read
  `2023-2026` instead of `2024`, matching the headers and the repository's
  history. Contributions from outside IAEW are accepted inbound = outbound
  under MIT with the contributor keeping their copyright; `CONTRIBUTING.md`
  and `docs/licensing.md` say so explicitly.
- **The issue-16 window converges from the cold start.** A side effect of
  0.5.3's static-generator fix: with the lower bound expressed as a constraint
  instead of a variable domain, IPOPT takes a different path and the 12-step
  `1-LV-rural1--0-sw` window that motivated `warm_start_from_pf()` now solves
  without the seed. The canary test that pinned the old failure asserts the
  new behaviour; the seed remains the default.

## [0.5.3] — 2026-09-21

A patch release around the PGLib-OPF benchmark. The benchmark now covers the
Typical, Congested and Small-Angle-Difference groups and every case size, and
the work of making all 198 cases agree with the published references exposed
six model defects (angle limits missing on impedance branches, an
out-of-bounds start after the DC fallback, a nodal balance without variables
that Pyomo refused, no model at all for a network with a zero-reactance
branch, a solver time limit that never reached IPOPT, and static generators
clipped at zero), two loader defects (no reference bus when the slack bus has
no usable generator) and one convention difference (the DC linearisation),
all fixed below. The only API additions are `DCOPF(net, dc_convention=...)` and
the benchmark's configuration constants.

17 new regression tests, suite at 377.

### Added

- **The PGLib benchmark covers all three operating conditions and every case
  size.** `scripts/pglib_benchmark.py` runs the Typical (TYP), Congested (API)
  and Small Angle Difference (SAD) groups, all 66 cases each by default
  (`MAX_BUSES = None`), in parallel worker processes with the largest cases
  dispatched first, an IPOPT time limit per solve and build/solve times per
  model; one results table per group. `parse_baseline_md` now keeps the rows
  whose reference reads `inf.` (PowerModels.jl found the problem infeasible;
  45 SAD cases have no DC-OPF solution), returning `inf`, and the script counts
  an infeasible potpourri result on such a row as agreement. Two details the
  full run needed: the solver's own threads are pinned to one per worker
  (IPOPT's linear solver and the BLAS underneath it take about ten cores each
  by default, so the workers spent their time fighting over the machine), and
  an AC solve that does not reach optimality is repeated from the starts in
  `RETRY_STARTS`: flat voltages with every unit at the middle of its range by
  default, with the DC-OPF solution of the same case available as a second
  start (it rescued nothing in the full run and costs a model build on the
  largest cases, so it is off). The congested files' shipped
  setpoint is far from feasible and IPOPT stops at a locally infeasible point
  on cases that do have a solution; `case179_goc__api` reaches the published
  value exactly from the mid-range start. The results table gains a `start`
  column saying which start produced each row.
- **`DCOPF(net, dc_convention="powermodels")` selects the DC linearisation
  convention.** The default stays MATPOWER's `-1/x` with the phase shift. PowerModels'
  `DCPPowerModel`, which produced the PGLib DC references, uses the series
  susceptance of the full impedance at the nominal tap position,
  `-x/(r²+x²)`, and lets neither the tap nor the transformer phase shift
  enter the DC flow; pandapower refers a transformer's impedance to the
  tapped LV voltage when the tap sits on the LV side, and that factor is
  removed as well (it made `case24_ieee_rts__sad` infeasible and left
  `case2383wp_k` 0.4 % below the reference). The two conventions agree
  where r ≪ x and no phase shifters exist, and differ by several percent on
  high-r/x networks; the difference accounted for the DC gaps in the benchmark
  (up to −2.8 % on the API cases, the SAD cases PowerModels reports
  infeasible, and the RTE cases with their phase shifters). The benchmark uses
  the PowerModels convention so its DC column is a like-for-like comparison.

### Fixed

- **Angle limits reach the branches pandapower stores as impedance
  elements.** A MATPOWER branch between different voltage levels without a
  tap becomes a `net.impedance` row. The PGLib loader attached
  `ANGMIN`/`ANGMAX` to lines and transformers only, and both the AC and the DC
  model skipped the synthetic line indices that carry impedance rows, so those
  branches had no angle limit at all. On `case60_c__sad` 27 of 88 branches
  were unconstrained: the AC-OPF settled 3.7 % below the PGLib reference with
  six limits violated, and DC cases PowerModels reports infeasible solved. The
  loader now writes the limits to `net.impedance` and both models enforce
  them; `case60_c__sad` matches the reference and its DC-OPF is infeasible as
  published.
- **PGLib cases without a usable slack generator now load.** MATPOWER and
  PowerModels use the type-3 bus only as the angle reference; pandapower
  derives `net.ext_grid` from the first generator sitting there. The eight RTE
  cases have no generator at that bus and came out without a reference bus;
  in `case2746wop_k` and `case500_goc` the first unit is out of service, so
  the external grid was created out of service, with the same effect. In both
  situations `load_pglib_case` now leaves an in-service external grid with
  zero active and reactive capacity and no cost row, an angle reference only.
  The other units at the bus, which pandapower keeps as `sgen` rows, are
  untouched.
- **The DC power-flow fallback hands the model a start inside the angle
  bounds.** DC angles are unbounded and reached −22 rad on the largest PGLib
  cases; `Basemodel` bounds the angle variables to (−π, π), so Pyomo logged a
  warning for every bus. The fallback now wraps the start into (−180°, 180°],
  which leaves every branch's starting residual unchanged because the flows
  depend on angle differences only.
- **Buses without a variable in their balance no longer break model
  construction.** A bus whose every branch is out of service (six of them in
  PGLib `case78484_epigrids`) has a nodal balance of constants only. Those
  constants are numpy floats, so the equality was a numpy bool that the
  `isinstance(kcl, bool)` guard in the KCL rules did not recognise, and Pyomo
  refused the constraint. The DC and AC rules now skip numpy bools as well.
- **Networks with a zero-reactance branch build without a power flow.**
  pandapower's DC initialisation and its DC power flow both divide by `1/x`,
  so on PGLib `case1803_snem` (two purely resistive ties) neither the AC power
  flow nor the DC fallback could run and no model could be built. `Basemodel`
  now falls back a level further and takes pandapower's network tables without
  solving anything, with a flat start; the OPF solver does the rest.
- **`solve(time_limit=...)` reaches IPOPT.** The keyword was honoured by
  Gurobi (`TimeLimit`) and mindtpy only and silently dropped for IPOPT, so
  the PGLib benchmark's `TIME_LIMIT_S` never applied and AC solves of the
  largest cases ran for up to 2.6 h before IPOPT stopped on its own. IPOPT
  now receives it as `max_wall_time` (IPOPT 3.14 or newer). The default
  changed from 600 to `None`: IPOPT runs that never passed a limit behave as
  before, Gurobi and mindtpy keep their 600 s default when none is given.
- **Static generators may run below zero when their data says so.** The
  `psG` variable was declared over the non-negative reals, which silently
  overrode `net.sgen.min_p_mw` whenever that bound was negative, so a unit
  able to consume was held at zero. The OPF's own default for a missing or
  `NaN` lower bound is still 0, so distribution networks are unaffected; only
  an explicitly negative bound behaves differently. Four units of PGLib
  `case588_sdet` are of that kind, and the case now matches the reference in
  both formulations (DC and AC were 1.6 % and 1.5 % above it). The
  multi-period `Sgens_multi_period` carried the same clip and is fixed with
  it.

## [0.5.2] — 2026-09-20

A patch release. The single-period model no longer fails to build when the
flat-start power flow diverges, the PGLib loader converts MATPOWER cases
faithfully (all 18 Typical-Operations cases up to 300 buses now match
PowerModels.jl), and the declared Python floor moves to 3.10, which the
pinned dependencies already required. The only API addition is the
`align_tap_sides` keyword of `load_pglib_case`.

8 new regression tests, suite at 360.

### Fixed

- **Model construction no longer fails when the base power flow diverges.**
  `Basemodel` runs a flat-start pandapower power flow only to obtain the
  `ppc` tables and a starting point, yet a `LoadflowNotConverged` there
  aborted the whole model. On heavily loaded transmission cases such as
  PGLib `case162_ieee_dtc`, `case240_pserc` and `case300_ieee` Newton-Raphson
  diverges with the shipped setpoints (PYPOWER diverges on the same files),
  so no OPF could be attempted. `Basemodel` now falls back to a DC power
  flow, which yields identical bus, branch and generator tables with the DC
  angles and flat voltage magnitudes as the start, and logs a warning. The
  multi-period model is unchanged.
- **PGLib cases are loaded the way MATPOWER describes them.** Four defects in
  `load_pglib_case` distorted the benchmark networks: out-of-service
  generators were dropped without renumbering `net.poly_cost`, so cost curves
  landed on the wrong units and the constant terms of dead units kept being
  charged (`case200_activ` was 14 % above the PGLib reference); the sgens
  that `from_mpc` creates from negative demand were rebalanced to zero
  because they carry no `max_p_mw` (`case240_pserc` lost 4.6 GW of injection,
  +4.9 %) and were marked controllable although they are fixed injections;
  and every transformer tap was encoded on the high-voltage side although
  MATPOWER's `TAP` acts on the from bus, which for 18 transformers in
  `case162_ieee_dtc` and 16 in `case300_ieee` is the low-voltage side, so the
  wrong diagonal of the admittance matrix was divided by `TAP²` and the
  AC-OPF was locally infeasible within `[Vmin, Vmax]`. With the loader
  fixed (new keyword `align_tap_sides`, default on) all 18 TYP cases up to
  300 buses solve and every AC objective is within 0.02 % of PowerModels.jl;
  see `docs/scripts/pglib-validation.md`.

### Changed

- **Python 3.10 is now the minimum.** `requires-python` declared `>=3.9,<3.13`,
  but the pinned pyomo 6.10 and simbench 1.6 both require 3.10, so a 3.9
  install resolved to older releases of both that the suite has never been run
  against. Continuous integration exercises 3.10–3.12 only; the declaration,
  the classifiers, `environment.yaml` and the docs now match. The upper bound
  is unchanged.

## [0.5.1] — 2026-09-20

A patch release: three model fixes found while cross-checking the single-period
models against pandapower power flows on SimBench networks, and an IPOPT pin.
No API changes. Results change only on networks that hit one of the bugs below;
each entry names the affected networks.

10 new regression tests, suite at 352.

### Fixed

- **Single-period models wired branches to the wrong buses on networks with
  switches or orphan buses.** `Basemodel` keyed its line and transformer
  endpoint maps by pandapower bus index while `model.B` and the load and
  generator maps use ppc bus numbers. pandapower moves orphan buses to the end
  of its numbering and routes branches with an open switch to auxiliary buses,
  so on `1-MV-rural--0-sw` every line was attached to the wrong bus pair and the
  AC-OPF was infeasible. Endpoints now come from the ppc branch table, matching
  the multi-period model, and open line switches are honoured. `preprocess_grid`
  also left the merged-away bus of a closed bus-bus switch behind as an orphan
  (the cause of the shifted numbering), did not move switches sitting on it,
  could pick an already removed bus as survivor in chained merges and skipped
  switches with `NaN` `z_ohm`; the survivor now inherits the tightest voltage
  band of the pair. Networks without switches or orphan buses are unaffected.
- **Transformer iron losses were dropped from the AC models.** The AC
  power-flow equations read the charging admittance from ppc column `BR_B` only
  and treated it as purely imaginary, while pandapower stores the shunt
  conductance from `pfe_kw` in column `BR_G`. The models therefore disagreed
  with pandapower's own power flow at the slack by the iron loss: 0.46 kW on a
  160 kVA SimBench LV transformer, 14 kW on a 25 MVA MV one. A new
  `branch_charging_admittance()` in `basemodel` reads both columns (purely
  imaginary for MATPOWER-style arrays without `BR_G`) and feeds the single- and
  multi-period AC models.
- **Storage reactive power entered the AC reactive balance with the generator
  sign.** pandapower treats storage `q_mvar` like a load (positive =
  consumption), and the active-power balance already subtracted `pSTOR`
  accordingly; the reactive balance added `qSTOR`. A storage unit with
  `q_mvar = 0.04` therefore injected 40 kvar instead of drawing it. The
  reactive balance now uses the load convention too. Only networks with
  storage units carrying a non-zero `q_mvar` are affected.

### Changed

- **IPOPT pinned to 3.14.20** (released 2026-08-27) in `environment.yaml` and
  the Dockerfile, up from 3.14.19. The README, `CLAUDE.md` and the
  getting-started guide still quoted 3.14.16 and now name the same version.
  3.14.20 makes the `max_filter_resets` limit effective (it was silently
  ignored before), so a run that relied on unlimited filter resets may take a
  different iteration path; set `max_filter_resets` to a large value to
  restore the old behaviour.

## [0.5.0] — 2026-08-03

A minor rather than a patch release: it adds battery reactive-power capability,
warm starting, seeded device placement and three `add_OPF` options, and changes
five defaults. Each behaviour change is reversible with one argument; they are
collected under *Changed*.

74 new regression tests, suite at 351.

### Fixed

- **pandapower 3.5 broke every single-period model constructor.** 3.5 removed
  `create_continuous_bus_index` from its top-level namespace, and
  `preprocess_grid` — which every single-period constructor runs — called it
  there, so a fresh install produced a package that could not build a model at
  all. It also removed `clear_result_tables`, the first call in **both** result
  mappers, so on 3.5 `solve(to_net=True)` silently left the base-case power flow
  in `net.res_*`. Both are now imported from `pandapower.toolbox`, which carries
  them on every supported version, and the `pandapower` requirement gained the
  upper bound it was missing.
- **`solve()` reported success when result mapping failed.** Both `solve()`
  methods wrapped the termination check *and* the mapping in one
  `except AttributeError`, so a failure while writing `net.res_*` was logged
  into a logger this package disables by default and then discarded. That is
  what hid the breakage above. The guard now covers only the termination check.
- **Multi-period `solve(to_net=True)` never wrote `net.res_*`.** It logged
  `"Solution mapped to net.res_*"` and called no mapper. Because the constructor
  runs `pp.runpp`, callers read **base-case** values as if they were the
  optimisation result. `solve()` now maps, and a new `map_to_net(t)` writes any
  chosen step — `net.res_*` has no time dimension, so `to_net=True` writes the
  last step of the horizon and an `int` selects another.
- **The multi-period battery efficiency produced no round-trip loss.** The
  one-way efficiency was applied to a single *signed* power variable, so the same
  factor scaled both directions and a charge/discharge cycle returned the state
  of charge exactly to its start — an implied round trip of 100 % for any value
  of `efficiency`. Charging and discharging are now separate non-negative legs
  with `η·Pchg − Pdis/η`, matching the single-period storage block, so the round
  trip costs `η²`. Nothing constrained the final state of charge either, so the
  optimiser could drain the battery and export the stored energy for free.
- **Multi-period sgen power parameters were in MW while demand was per-unit.**
  Every other quantity in the model — demand, generator limits, shunt data, line
  and transformer ratings, and the capability data derived from `net.sgen` — is
  per-unit, and the result mapper multiplies by the base on the way out. On any
  network with `sn_mva != 1` the nodal balance therefore added quantities on two
  scales, with no error and no warning. A fully pinned model missed pandapower's
  own power flow by 6.3e-2 p.u. at `sn_mva = 10` and was driven to a locally
  infeasible point; it now reproduces it at any base. Every SimBench network has
  `sn_mva == 1`, which is why this stayed invisible. The same slip is fixed for
  the PV profile, the heat pump's heat-loss profile and the wind potential.
- **`Battery`, `Heatpump` and `PV` were not coupled to the power balance.**
  `KCL_flexibility()` returned `0`, so the devices attached their variables and
  internal dynamics but their power never entered the Kirchhoff constraints —
  feasible trajectories with no effect on voltages, line loading or the
  objective. Devices now register a coupling term and `add_OPF` rebuilds the
  balance, so a device attached after the power-flow equations still reaches
  them. The DC formulation, which had no hook at all, gets the same treatment.
- **PV's active power had the opposite sign to its own Q characteristics**, so
  the Q(P) envelope was mirrored; its bound arguments were also ordered so that
  Pyomo read the maximum as the lower bound. And **every PV Q(U) constraint was
  silently skipped**, because a lookup built with `dict()` over a scalar Pyomo
  Set yields no members and the rule took its skip branch.
- **A multi-period AC OPF could report infeasible on a feasible model.** A cold
  start puts every voltage at 1.0, every angle at 0 and leaves the branch flows
  with no value at all, so Kirchhoff's laws are violated at every bus by the full
  nodal injection, and IPOPT does not always recover on a nonconvex problem. On a
  midday window it reported a locally infeasible point even though curtailing the
  PV to zero is available and feasible. `solve()` now seeds a consistent
  operating point from a power flow at each step first; the seed need not be near
  the optimum, only satisfy the power flow. Also much faster — the unit suite
  went from roughly eight minutes to three.
- **Device placement drew from the unseeded global NumPy generator**, so two runs
  of the same script equipped different buses and gave different results. It
  changed conclusions rather than only bus numbers: the same converter
  configuration in the battery example came out infeasible on one run and optimal
  on the next.
- **The AC model could not be built on a network with shunts.** The conductance
  and susceptance parameters were declared with opposite index sets, and each
  consumer used the wrong one for one of them, so construction raised
  `KeyError`. The LPAC formulation declared the susceptance a third way. All of
  them now agree. Invisible because every SimBench network has no shunts, so the
  loop over them never iterated.
- **Filling `net.res_*` mutated temporaries.** Both mappers used chained
  `inplace=True` calls, which operate on the object the column access returns.
  pandas warns today and makes it a silent no-op under copy-on-write, which
  would leave `NaN` where a value was meant to be — and in one case would have
  replaced a curtailed sgen dispatch with its uncurtailed profile. Replaced with
  assignment, the result frames are built with a float dtype so filling no longer
  downcasts, and `pandas` gained an upper bound.
- **`potpourri.__version__` was hard-coded** and had drifted three releases
  behind `pyproject.toml`, sending bug reports to the wrong changelog entries. It
  now comes from the installed distribution metadata and cannot drift.
- **Documented names and capabilities that do not exist.** EV support was
  advertised in the README, the architecture diagram and the docs index; there is
  no EV module. The README named a heat-pump class whose real name differs in
  case, so copying it raised `ImportError`, omitted the shunt device, and showed
  the wind device inheriting from the wrong base. The multi-period `add_OPF`
  surface also diverged from single-period: `thermal_limit` and `angle_limits`
  raised `TypeError` naming a private method, `net.sgen.min_p_mw` was silently
  ignored, and the slack voltage was pinned with no way to free it — so the same
  snapshot gave materially different voltages depending on the period kind.
- **`performance_test_solver.py` could not run as shipped.** Every case is
  submitted to the NEOS remote service with a placeholder address, which NEOS
  rejects; the rejection surfaced as a bare Pyomo `ActionManagerError` saying
  nothing about the cause. It now explains what to set and skips.

### Added

- **Battery converter reactive power.** `BAT_Q` in the generator sign
  convention, bounded by the apparent-power circle `P² + Q² ≤ S_inv²`, an
  optional power-factor floor, and the grid-code Q(P) and Q(U) capability areas.
  The Q(P) area is keyed on the discharging leg, the mode in which a storage unit
  acts as a generating unit under VDE-AR-N 4105/4110/4120. New arguments
  `s_inv_pu`, `q_control`, `var_q`, `cos_phi_min` and `grid_code`; `s_inv_pu`
  defaults to the active-power limit, which deliberately leaves no reactive
  headroom at full charge or discharge.
- **`warm_start_from_pf()`** on the multi-period models, and `warm_start` on
  `solve()`.
- **`seed` and `rng` on every placing device.** `rng` takes precedence, so one
  generator threaded through a Monte Carlo sweep gives independent scenarios from
  a run that replays exactly — which a single seed cannot express.
- **`thermal_limit`, `angle_limits` and `free_slack_vm`** on the multi-period
  models, matching the single-period surface, plus `angle_limits` on the DC one.
- **`map_to_net(t)`** for reading a chosen time step into `net.res_*`.
- **`terminal_soc` on the battery**, and a single-period-versus-multi-period
  differences table in the user guide.

### Changed

Five defaults move. Each is reversible with one argument:

- `solve(warm_start=True)` — every multi-period solve now runs one power flow per
  time step first. Pass `False` to keep existing initial values.
- `Battery_multi_period(terminal_soc="cyclic")` — the final state of charge
  returns to its initial value. Always feasible, since holding both legs at zero
  satisfies it. `None` restores the previous freedom.
- PV's `pPV` is a generator-convention injection rather than a negated load, so
  its sign flips for anyone reading it.
- Device placement is seeded, so default placements differ from previous runs.
  Nobody can have depended on a specific draw, because there was no way to
  obtain one twice.
- Unsupported `add_OPF` options raise `TypeError` naming the option and the model
  class, instead of being silently discarded.

`environment.yaml` moves to pandapower 3.5.4, which brings `scipy`, `tqdm` and
`geojson` with it, so CI exercises the version a fresh install resolves to.

## [0.4.2] — 2026-07-31

### Fixed

- **A dead-band Q(U) characteristic could silently conflict with the Q(P)
  area.**  Both are imposed on the same reactive power: the area *bounds* Q
  from active power, the characteristic *assigns* it from voltage.  Where
  the assigned value falls outside the bound there is no feasible Q at all
  and the solver reports a plain infeasibility.  For VDE-AR-N 4110 with its
  default dead band the curve assigns +0.484 Pn at 0.90 p.u., which the
  Q(P) area permits only at rated output.  Building such a model now emits
  a `QuCurveOutsidePqAreaWarning` naming the voltage and the active power
  required, so the conflict is diagnosable before solving.  Widening the
  dead band does not help — the curve still assigns its full reactive limit
  at its outermost breakpoints.
- **The multi-period reactive-bound override failed silently when called out
  of order.**  `static_generation_q_ctrl_data()` mutates the dicts built by
  `static_generation_reactive_power_limits()`; running it first left them
  absent and the override became a no-op, restoring exactly the defect
  0.4.1 fixed.  It now raises `RuntimeError` naming the required order.

## [0.4.1] — 2026-07-31

### Added

- **Operating-area figures in the reactive-power-control user guide** —
  one figure per constraint group, showing the region each permits and what it
  leaves unbounded: the Q(P) envelope per `var_q` variant, the Q(U) droop
  across the code's own voltage breakpoints, the inverter S² circle and
  cos(φ) cone separately and then intersected into the PV operating region,
  P(U) curtailment, and the two equality modes whose locus is a line rather
  than an area.  Generated by `scripts/generate_qcontrol_figures.py` directly
  from the grid-code registry, so they cannot drift from the implementation;
  rendered with rwthplots (RWTH style, LaTeX, IEEE column width).

- **Global MINLP solving via `gurobi_direct_minlp`.**  Pyomo's
  `gurobi_direct_minlp` interface (Pyomo >= 6.10, gurobipy >= 12) maps
  sin/cos/exp/log/sqrt onto `gurobipy.nlfunc`, so the polar-form AC power
  flow reaches Gurobi's global spatial branch-and-bound unchanged rather
  than going through IPOPT or MindtPy.  The older `gurobi`,
  `gurobi_direct` and `gurobi_persistent` interfaces are limited to
  expressions of degree 2 and reject the model with `DegreeError`; they
  remain usable for DCOPF and LPACOPF.  `max_iter` and `time_limit` now
  route to Gurobi's own parameter names in both `solve()` implementations
  — `time_limit` was previously dropped for every solver except MindtPy,
  leaving the branch-and-bound unbounded, and `max_iter` was forwarded
  under IPOPT's name and raised `GurobiError`.

- **Q(U) characteristic with a dead band** (`qu_deadband` on both
  `add_OPF` methods).  Where a capability *area* bounds Q and leaves the
  optimiser free inside it, a characteristic *assigns* Q from voltage,
  which is what makes a dead band expressible — a voltage span around
  nominal over which Q is held at zero.  Accepts `True` (the grid code's
  own QV plateau), a `(v_low, v_high)` pair, or a `QVCurve` built with
  `GridCode.deadband_curve()`.  The feasible set pinches to a point in the
  dead band and is therefore not convex, so the constraint is built with
  `pyomo.Piecewise` and needs a MIP-capable solver; `gurobi_direct_minlp`
  solves the documented examples in about a second.  MindtPy's outer
  approximation is unsound on the AC power flow's non-convex nonlinear
  equalities and can report `infeasible` for a feasible model.
- **Capability areas aligned with pandapower.**  The registry now carries
  `Envelope` objects — piecewise-linear Q bounds over active power
  (`pq_area`) and voltage (`qv_area`) — that reproduce
  `pandapower.control.controller.DERController`'s `PQArea4105/4110/4120`
  and `QVArea4105/4110/4120` to machine precision.  pandapower models these
  as shapely polygons (LV/MV) or explicit branch logic (HV); both collapse
  to the same `numpy.interp` envelope, which is the form the Pyomo
  constraints need.  `Envelope.q_flexibility()` mirrors pandapower's method
  of the same name.
- **VDE-AR-N 4110 has real values.**  It was a placeholder copy of the
  (mislabelled) 4105 entry; it now carries the medium-voltage rule's own
  parameters, including the 0.05 p.u. active-power threshold that neither
  other code shares.  Nothing in the registry is provisional any more, so
  `ProvisionalGridCodeWarning` no longer fires for a shipped code.
- **VDE-AR-N 4120** (high voltage, 110 kV, three variants) is registered
  under `"4120"`.
- `check_var_q()` validates `net.sgen.var_q` against the selected code's
  variant count, and `bus_voltage_range()` reads the operating band a
  network permits.
- A dead-band figure in the user guide, drawn against the capability area
  it sits inside, and the Q(P) / Q(U) figures regenerated from the
  corrected envelopes — the previous pair drew the unclipped bug.

### Fixed

- **Multi-period Q-control dispatched no reactive power at all**
  (`src/potpourri/technologies/sgens.py`).  `QsGmax` / `QsGmin` were derived
  from the `q_mvar` profile, which SimBench ships as **zero** for PV, so
  `qsG` was pinned to zero and every multi-period Q-control constraint —
  Q(P), Q(U), the inverter S² circle — was satisfied trivially.  The model
  looked Q-controlled and was not: on `1-LV-rural1` the solver could reach
  only 5.1e-27 p.u. of reactive power where the grid code permits 3.8e-2.
  The single-period path had always overridden these bounds from the
  capability table; the multi-period one now does the same, and the two
  produce identical bounds for the same network.  **Any multi-period
  Q-control result from an earlier version should be rerun.**
- **Q(P) and Q(U) bounds ran past the grid code**
  (`src/potpourri/technologies/q_control.py` and the five constraint sites).
  Each bound was a single unclipped straight line, so the saturation shelves
  the standards define were missing.  Q(P) reached **+3.52·Pn** at rated
  output against a limit of +0.484, and the Q(U) band was **3.4× too wide at
  every voltage**, including nominal, where it spanned [−0.940, +1.494]
  instead of [−0.228, +0.484].  Both are now piecewise-linear envelopes,
  imposed as one linear inequality per affine piece.
- **No reactive power was feasible below P = 0.061·Pn.**  Because the
  pieces extrapolated below the standard's first active-power breakpoint,
  the lower bound rose above the upper one and the two crossed, so any sgen
  curtailed below that point made the model infeasible with nothing in the
  solver output pointing at the cause.  Each bound is now taken over the
  operating range, which substitutes its concave majorant / convex minorant
  where the exact area is non-convex.  The substitution can only widen the
  feasible band, never narrow it, and is exact from the reference point
  (0.2·Pn) to rated output.
- **The default grid code was mislabelled.**  The parameter set named
  `VDE_AR_N_4105` carried the **VDE-AR-N 4120** values: voltage breakpoints
  at 96 / 103 / 120 / 127 kV on the 110 kV base and the three 4120 variant
  pairs.  It is renamed `VDE_AR_N_4120` and remains the default, so models
  that relied on those numbers are unaffected beyond the saturation fix.
  `grid_code="4105"` now selects the real low-voltage rule.
- **Fractional `var_q` was silently truncated.**  `var_q=0.9` was accepted
  and mapped to variant 0, selecting the wrong capability column with no
  error anywhere.  Fractional values are now rejected; integral floats keep
  working, since pandas stores the column as `float64` whenever it holds
  NaN.  Out-of-range values name the code and its variant count.
- **The Q(U) pieces demanded reactive power the standard does not.**  Below
  a code's own voltage span the end segment was extrapolated rather than
  relaxed: for VDE-AR-N 4105 at 0.85 p.u. the model required Q ≥ +0.329·Pn
  where the standard requires nothing, forbidding dispatch the code
  permits.  The bus voltage range is now passed through to the Q(U) pieces,
  as it already was for Q(P).
- **`_grid_code` meant different things on the two models.**  The
  single-period model stored the resolved `GridCode`, the multi-period one
  the raw selector, so `mp._grid_code.pq_area` raised `AttributeError`.
  Both now store the resolved object.

## [0.4.0] — 2026-07-30

### Added

- **Selectable grid codes** (`src/potpourri/technologies/q_control.py`): the
  connection rules are now `GridCode` parameter sets in a `GRID_CODES`
  registry instead of module-level constants, selected model-wide via
  `ACOPF.add_OPF(grid_code=…)` or `ACOPF_multi_period.add_OPF(grid_code=…)`.
  Accepts `None` (VDE-AR-N 4105, the default, so existing models are
  unaffected), a short name (`"4105"`, `"4110"`), or a `GridCode`; unknown
  names raise `ValueError`. A `GridCode` carries the Q(U) breakpoints, the
  Q/Pn capability table and its variants, the Q(P) breakpoints, and the P(U)
  and cos(φ)(P) thresholds.
  - **`VDE_AR_N_4110` (medium voltage) is provisional**: it is registered but
    reuses the VDE-AR-N 4105 values as a placeholder, because its normative
    medium-voltage figures have not been entered yet. Results obtained with
    `grid_code="4110"` are **not** 4110-compliant. Selecting it emits a
    `ProvisionalGridCodeWarning` instead of failing.
  - `ACOPF.static_generation_wind_var_q()` previously reimplemented the
    Q-curve maths inline with hard-coded constants, so the single-period path
    would have ignored the selected code; it now routes through
    `compute_q_curves()`. Numerically identical for VDE-AR-N 4105.
  - The module-level constants (`VQU_Q_MAX`, `QP_P_HIGH`, `VPU_V_CURTAIL`, …)
    are retained as aliases of the default grid code, so existing imports
    keep working.
  - `windpower.py` no longer keeps a private copy of the VDE-AR-N 4105 table,
    nor its own reimplementation of the Q-curve maths -- the third
    byte-identical copy in the codebase. Both now come from the registry, so
    `grid_code` reaches the wind and hosting-capacity paths too. The
    simplified HC check derives its Q/P bounds from the selected code (widest
    capacitive and most negative inductive entry), and the public `qp_max` /
    `qp_min` keyword defaults on `Windpower_multi_period` follow the default
    code. Verified bit-identical for VDE-AR-N 4105: all four Q(U)
    hosting-capacity slopes match the previous hard-coded values to 1e-12, and
    the defaults still resolve to +0.48 / -0.41.
- **`ACOPF.add_OPF(sgen_types=…)`** — the sgen `type` values that
  `pv_q_control` treats as PV, defaulting to `DEFAULT_PV_SGEN_TYPES`
  (`("PV", "PV_MV", "pv")`). Previously the filter matched `type == "PV"` exactly,
  which reached **zero** sgens on every SimBench medium-voltage grid (they are
  labelled `PV_MV`, `Wind_MV`, `lv_RES`, …), so `pv_q_control` silently built
  no constraints there and raised no warning. The new default reaches 2–5
  units per MV grid; pass a wider list such as
  `("PV", "PV_MV", "Wind_MV", "lv_RES")` to include the aggregated
  LV-renewable and MV wind units, raising the reach to 87–133. LV grids are
  unaffected. Note that the wind Q-control path is selected separately and
  still matches `type == "Wind"` exactly, and that the multi-period model
  applies no type filter at all.
- **`ACOPF.add_OPF(wind_sgen_types=…)`** — the sgen `type` values treated as
  wind by the wind Q-control path (`model.WIND` / `model.WINDc`), defaulting to
  `DEFAULT_WIND_SGEN_TYPES`
  (`("Wind", "Wind_MV", "wind onshore", "wind offshore")`). The path previously
  matched `type == "Wind"` exactly — the same defect fixed for PV — so it
  reached **zero** sgens on every SimBench MV and EHV grid. Measured reach is
  now 6 / 5 / 0 / 3 on the four MV grids, previously 0 throughout. The constant
  lives in `q_control` so the single- and multi-period wind paths cannot drift
  apart; both now use it.
  - Because both paths impose the same characteristic on the same `qsG`, an
    sgen matching `sgen_types` *and* `wind_sgen_types` would get duplicate
    constraints. That now raises `SgenTypeOverlapWarning`, names the sgens and
    leaves them to the wind path. The defaults are disjoint, so it can only
    arise from a widened `sgen_types`; the documented widening example no
    longer suggests `Wind_MV` for that reason.
- **`tests/unit_tests/test_q_control.py`** — 81 solver-free unit tests for the
  Q-control code, which previously had no automated coverage at all. Covers
  the grid-code registry (capability curves against the VDE-AR-N 4105 table,
  variant ordering, alias resolution, unknown-code `ValueError`, the
  provisional-value warning contract), single-period activation for every
  `add_OPF` argument, and multi-period column-driven activation. Includes
  regression tests for the two failure modes that are otherwise silent: the
  cos(φ) cone quietly not being added without `inverter_s2=True`, and the
  `var_q` reactive-bound path, which a refactor once broke while the whole
  suite still passed.
- **`scripts/grid_code_q_strategies.py`** — worked example of both selection
  mechanisms: one snapshot solved under each registered grid code (surfacing
  the provisional-values warning rather than silencing it), then Q(P)/Q(U),
  fixed cos(φ), cos(φ)(P) and P(U) curtailment assigned to different PV units
  within a single multi-period model.
- **Documentation** for per-sgen strategy assignment in
  `docs/user-guide/reactive-power-control.md`, including which strategies may
  share an sgen: fixed cos(φ) and the cos(φ)(P) profile must not (both are
  equalities on the same reactive power), while P(U) curtailment may be
  combined with a Q rule since it constrains active power. Per-row assignment
  is a multi-period feature; in the single-period model `pu_curtail` and
  `cos_phi_p_profile` are model-wide switches.
- **VDE-AR-N 4105 / BDEW reactive-power control for PV and wind sgens**
  (`src/potpourri/technologies/q_control.py`,
  `src/potpourri/technologies/pv.py`,
  `src/potpourri/technologies/sgens.py`):
  - `compute_q_curves()` returns the slope/intercept coefficients for all
    three Q-control variants (`var_q` 0–2).
  - `ACOPF.add_OPF(pv_q_control=…)` accepts `None` (off), `"qp"` (Q(P)
    only), `"qu"` (Q(U) only), or `"both"`. Adds `PV_QP_pos/neg` and
    `PV_QU_min/max` on set `PVc`.
  - `ACOPF_multi_period` detects `var_q` in `net.sgen` automatically and
    adds the time-indexed `sG_QP_pos/neg` / `sG_QU_min/max` constraints.
- **Inverter S² apparent-power circle**: `ACOPF.add_OPF(inverter_s2=True)`
  (opt-in; defaults to `False`) reads `net.sgen.sn_mva` and
  `net.sgen.converter_sizing_pu` and adds
  `psG[g]² + qsG[g]² ≤ S_inv[g]²`. The multi-period model enables the
  time-indexed form automatically when `sn_mva` is present.
- **cos(φ) cone** completing the PV operating region (P ≥ 0 ∩ S² circle ∩
  cone): `|qsG[g]| ≤ psG[g] · tan(arccos(cos_phi_min))`, from
  `net.sgen["cos_phi_min"]` or the `cos_phi_min` keyword. In the
  single-period model the cone sits inside the S² block, so it also
  requires `inverter_s2=True` and a usable `sn_mva`.
- **P(U) active-power curtailment** (VDE-AR-N 4105 §8.5): above a voltage
  threshold the allowed active output falls linearly to zero.
  `add_OPF(pu_curtail=True)`, thresholds from `net.sgen.v_curtail_pu` /
  `v_max_curtail_pu` (defaults 1.06 / 1.10 p.u.). Bilinear — needs an NLP
  solver.
- **Fixed cos(φ) mode**: `qsG[g] = psG[g] · tan(arccos(cos_phi))` as an
  equality, via `add_OPF(fixed_cos_phi=…)` or `net.sgen["fixed_cos_phi"]`.
- **cos(φ)(P) profile**: quadratic equality
  `qsG · (Pn − Pt) = tan_phi · psG · (psG − Pt)`, via
  `add_OPF(cos_phi_p_profile=True)`.
- **Multi-period OLTC tap optimisation**: `add_tap_changer_linear()` and
  `add_tap_changer_discrete()` now use the time-indexed `Tap[tr, t]`
  variable, and `add_tap_changer_linear()` accepts an optional
  `max_tap_change_per_step` rate limit.
- **`scripts/q_control_opf.py`** — compares the Q-control modes in the
  single-period case, then the PV inverter controller modes, then runs a
  24-step multi-period AC OPF with automatic Q-control detection.
- **`docs/user-guide/reactive-power-control.md`** — user-guide page for all
  of the above, including an activation-reference table giving the exact
  precondition for each constraint group in both the single- and
  multi-period model, since a missing precondition is silent (the
  constraint is simply not added, with no warning).
- **Docs CI**: `.github/workflows/ci.yml` gained a `docs` job running
  `mkdocs build --strict`, so broken internal links and invalid navigation
  now fail the build.

### Fixed

- **Bus numbering: the auxiliary buses that pandapower inserts for node-node
  switches are handled correctly.** Previously this left every medium-voltage
  grid either wrong or unusable.

  `Basemodel.__init__` truncated the ppc bus table to `len(net.bus)` rows and
  used those ppc bus numbers as `model.B`. Where the ppc table is longer —
  `1-MV-rural--0-sw` has 103 ppc buses for 97 pandapower buses — that slice
  kept auxiliary buses while **dropping real pandapower buses along with the
  in-service branches attached to them**, so the optimisation ran on an
  incomplete network. It also let `net._pd2ppc_lookups["bus"]` resolve to a bus
  the model did not contain, raising `KeyError` in `pyo_to_net` on write-back
  (observed on `1-MV-rural--0-sw`, latent on `1-MV-comm--0-sw`). The
  multi-period model already used the full ppc table but failed earlier still,
  with `IndexError` in `add_OPF`, so multi-period AC OPF had never run on any
  SimBench MV grid.

  SimBench documents these nodes: in its CSV format all switches are modelled
  as node-node switches, which inserts `auxiliary`-type nodes between busbars
  and the edge elements attached through them. SimBench's `no_sw` variant reduces its
  own auxiliary nodes, as its documentation describes — 95 rather than 97
  pandapower buses for `1-MV-rural` — but pandapower still derives the
  same number of auxiliary ppc buses either way (6 in both), so choosing
  `no_sw` does not avoid this defect.

  `model.B` now spans the whole ppc bus table, and a new set `model.Bpd` holds
  the buses that a pandapower bus maps onto. Voltage limits and their bound
  constraints are indexed over `Bpd`, because auxiliary nodes have no
  pandapower row and hence no user-supplied limits; their voltage follows from
  the power-flow equations. Where the ppc has no auxiliary buses `Bpd == B` and
  nothing changes, which covers every LV grid.

  `get_v_limits()` now returns `pandas.Series` keyed by ppc bus number instead
  of arrays in pandapower positional order. That also repairs
  `add_generator_v_limits()`, which indexed a positional array with ppc bus
  numbers — correct only while the two numbering spaces coincided. Where
  several pandapower buses fuse onto one ppc bus (the multi-period path, which
  does not run `preprocess_grid`), the tightest band is kept.

  Eight regression tests cover the ppc/pandapower split, including the
  compatibility guarantee that `Bpd == B` without auxiliary buses.

- `Basemodel` no longer deletes buses aggressively during network
  preparation, which raised `KeyError` on HV/MV grids.
- `mkdocs.yml` now enables the `admonition` markdown extension. It was
  missing, so every `!!! note` block in the documentation rendered as
  literal text.
- `mkdocs.yml` disables `mkdocs-bibtex` inline citations. Inline (bare)
  `@key` parsing runs on the raw markdown before code fences are handled, so
  the Pyomo decorator `@model.Constraint(...)` in the device-development
  example was read as a citation key and failed a strict docs build.
  Bracketed `[@key]` citations are unaffected.

### Changed

- Example scripts in `scripts/` use a uniform style: tunable parameters sit
  in a configuration block of module-level constants instead of
  command-line arguments. Some previously infeasible example setups were
  corrected.

## [0.3.1] — 2026-05-23

### Added

- **PGLib-OPF git submodule** at `benchmarks/pglib-opf/` — the
  [IEEE PES Power Grid Library](https://github.com/power-grid-lib/pglib-opf)
  benchmark dataset is now included as a submodule. Clone with
  `git clone --recurse-submodules` to enable benchmark runs. The submodule
  is not part of the PyPI package; `pip install opf-potpourri` is unaffected.
- Documentation updates: README "Benchmarking against PGLib-OPF" section,
  `docs/scripts/examples.md` entries for `pglib_benchmark.py` and
  `timeseries_acopf.py`, developer clone command updated to
  `--recurse-submodules`.

## [0.3.0] — 2026-05-23

### Added

- `scripts/timeseries_acopf.py` — pandapower `run_timeseries` demo that
  drives loads and sgens from SimBench profiles via
  `ConstControl` / `DFData`, runs the potpourri AC OPF at every step via
  a custom `run=run_acopf` callback, and logs results with
  `OutputWriter`.
- **PGLib-OPF benchmark integration**
  - New `potpourri.benchmarks` package with `load_pglib_case`, which parses
    a PGLib `.m` file (via `pandapower.converter.matpower.from_mpc`) into a
    pandapower network ready for OPF, attaches MATPOWER `ANGMIN` / `ANGMAX`
    onto `net.line` / `net.trafo`, and rebalances the initial dispatch so
    `pp.runpp` converges on PGLib snapshots.
  - `PGLIB_BASELINE_TYP` / `PGLIB_BASELINE_API` / `PGLIB_BASELINE_SAD` dicts
    parsed from upstream `BASELINE.md`, plus `parse_baseline_md` helper.
  - `scripts/pglib_benchmark.py` runs DC and AC OPF on a configurable
    PGLib subset and writes `results/pglib_benchmark.{csv,md}` with a
    BASELINE.md-style markdown table.
- **Polynomial generator cost objective**
  - `potpourri.models.cost_objective.add_poly_cost_objective` wires
    `net.poly_cost` polynomial coefficients (`c2·P² + c1·P + c0`) into a
    Pyomo objective over `ext_grid + gen + sgen`. Raises a clear error if
    `net.pwl_cost` is non-empty (PWL costs not yet supported).
- **Configurable AC-OPF flags** on `ACOPF.add_OPF`:
  - `thermal_limit="current"|"mva"` — choose between the current-based
    constraint `|S|² ≤ SLmax²·v²` (default, physically meaningful for
    distribution conductors) and the MATPOWER / PowerModels-compatible
    constant-MVA limit `|S|² ≤ SLmax²`.
  - `free_slack_vm=True` (new default) — the slack-bus voltage magnitude
    floats within `[Vmin, Vmax]` for AC OPF, while the reference angle
    remains fixed. Set `False` to reproduce the legacy AC-PF behaviour
    where the slack `vm` is pinned to its base-case value.
  - `fix_hv_buses=False` (new default) / `hv_bus_kv=110.0` — replace the
    hardcoded 110 kV bus pinning with an explicit opt-in flag.
  - `angle_limits=False` — optional enforcement of branch
    phase-angle-difference constraints `angmin ≤ δ_from − δ_to ≤ angmax`
    from `net.line.angmin_degree` / `net.line.angmax_degree`. Available
    on both AC and DC OPF.
- **`net.impedance` branch support** in single- and multi-period AC / DC
  OPF. pandapower's third branch table — used for branches whose
  from/to buses have different nominal voltage but no off-nominal tap —
  is now treated as additional lines (per-unit physics is identical) and
  enters `model.L` with synthetic indices `≥ len(net.line)`. Without
  this, several PGLib cases (e.g. `case118_ieee`, `case89_pegase`,
  `case200_activ`) had electrically isolated buses or under-modelled
  parallel paths.
- **Regression test suite for the formulation audit fixes** in
  `tests/unit_tests/test_audit_fixes.py` — covers D1–D14 plus the
  impedance-branch fix and the multi-period DC OPF construction path.
- **CHANGELOG.md** (this file).

### Changed

- **Slack-bus voltage in AC OPF** is now free within `[Vmin, Vmax]` by
  default; the reference angle stays fixed. The previous pinning is
  available via `free_slack_vm=False`.
- **110 kV bus voltage pinning** is no longer applied by default. Re-enable
  with `fix_hv_buses=True` (and optionally `hv_bus_kv=...`).
- **Storage docstring** in `Basemodel.add_storage` now states explicitly
  the round-trip-efficiency convention (`η·Pchg − Pdis/η`), the convex
  relaxation `Pchg + Pdis ≤ Pmax` used in place of complementarity, and
  the single-period nature of the SOC update.
- **AC branch admittance comment** in `AC.py` now documents the explicit
  assumption that branch shunt conductance is zero (the standard MATPOWER
  convention).
- **`Basemodel.preprocess_grid`** now references a comprehensive list of
  element tables (lines, trafos, trafo3w, impedance, dcline, load, sgen,
  gen, ext_grid, shunt, storage, ward, xward, motor, asymmetric loads
  and sgens) for both the bus-bus switch merge and the orphan-bus prune.
- **PGLib benchmark script** no longer monkey-patches the model;
  PGLib-compatible behaviour is now driven entirely by the new
  `ACOPF.add_OPF` flags (`thermal_limit="mva"`, `free_slack_vm=True`,
  `fix_hv_buses=False`, `angle_limits=True`).
- **Generator-cost helper** writes the polynomial cost in MW units
  (per-unit pyomo variables multiplied by `baseMVA`), matching the
  MATPOWER `mpc.gencost` polynomial convention.

### Fixed

- **`OPF.generation_real_power_limits`** and
  **`ACOPF_base.generation_reactive_power_limits`** now filter source
  tables to in-service rows before broadcasting into the
  `net._gen_order[element]` slice. Out-of-service generators no longer
  trigger `ValueError: could not broadcast …` (e.g. PGLib
  `case200_activ` with 11 OOS gens).
- **Degenerate generator P-range** (`Pmin == Pmax`) — synchronous
  condensers in PGLib (`case30_ieee`, `case60_c`, `case240_pserc`, …)
  no longer drive IPOPT into `TOO_FEW_DEGREES_OF_FREEDOM`. The variable
  is pinned via tight ε-padded bounds while the redundant range
  constraint is skipped; the variable remains in the NL file so IPOPT
  doesn't lose a degree of freedom to Pyomo's fixed-variable elimination.
- **`Basemodel.preprocess_grid`** no longer silently drops buses that
  are referenced only by `shunt` or `storage` (the prior
  `referenced_buses` union omitted those tables, which crashed
  `pp.create_continuous_bus_index` on, e.g., PGLib `case200_activ`).
- **Bus-bus switch merging** now updates `shunt`, `storage`, `trafo`,
  `trafo3w`, `ward`, `xward`, and the asymmetric load/sgen tables when
  remapping a removed bus, not only `line` / `load` / `sgen` / `gen` /
  `ext_grid`.
- **`pyo_to_net._generation_results_to_net`** now uses key-aware
  iteration (`model.G` ∩ `_gen_order[et]` slice) rather than positional
  `range(f, t)` indexing, making it robust to non-contiguous generator
  indices.
- **`pyo_to_net._line_results_to_net`** now writes back line flows via
  `net.line.index`-keyed lookup with `dict.get(idx, 0.0)`. Out-of-service
  lines and impedance-only synthetic indices in `model.L` no longer
  produce length mismatches.
- **DC line-susceptance lookup** (`DC.BL_data`, `DC_multi_period.BL_data`)
  is now a `pd.Series` keyed by the actual `model.L` indices, so cases
  with out-of-service lines (e.g. PGLib `case2000_goc` with 6 OOS lines)
  no longer fail with `KeyError: Index 'k' is not valid for indexed
  component 'BL'`.
- **`DC_multi_period.create_model`** has been rewritten:
  - The dead `if self.T is None: ... else: ...` split has been removed
    (`self.T` is always an int set by `Basemodel_multi_period.__init__`).
  - Constraint indexing now uses the Pyomo Set `self.model.T` rather
    than the bare int `self.T` (the cause of
    `TypeError: Cannot create a Set from data that does not support
    __contains__. ... received 'int'`).
  - Single-period parameters (`BL[l]`, `BLT[l]`, `shift[l]`, `GB[s]`)
    are no longer accessed with a spurious time index.
  - Time-indexed variables (`delta[bus, t]`, `deltaL[l, t]`,
    `deltaLT[l, t]`, `pLfrom/pLto/pThv/pTlv[l, t]`) are correctly
    addressed throughout.
- **`DC_multi_period.__init__`** now accepts a `pf=1` keyword so
  subclasses (`DCOPF_multi_period`) can forward it through the MRO.
- **`DCOPF_multi_period`** rewritten to follow the single-period DCOPF
  pattern: `__init__` no longer triggers a duplicate `create_model()`,
  and an explicit `add_OPF` method attaches the line/transformer
  thermal limits using the correct variable names (`pLfrom`, `pThv`
  instead of the previously non-existent `pL`, `pLT`).
- **`Sgens_multi_period.get_opf_parameters`** no longer references
  `self.QsGmax_tuple` / `self.QsGmin_tuple`, which are populated only
  by the AC-only step `static_generation_reactive_power_limits`.
  Reactive-power parameter setup has moved into a new
  `get_acopf_parameters` hook called only via `get_all_acopf`. Without
  this, any multi-period DC OPF call raised
  `AttributeError: 'Sgens_multi_period' object has no attribute
  'QsGmax_tuple'`.

### Notes / unresolved

- For several large PGLib transmission cases with many `net.impedance`
  rows (`case200_activ`, `case588_sdet`, `case793_goc`, `case2312_goc`),
  the AC and DC objectives match the PGLib reference within a consistent
  ±8 % to ±32 % band rather than to machine precision. case197_snem
  (55 impedance rows) and case118_ieee (2 impedance rows) match to
  ≤ 0.01 %, indicating the impedance-branch fix is mathematically
  correct; the remaining gap on the larger cases is the most plausibly
  explained by PowerModels.jl's input-preprocessing pipeline
  (e.g. topology simplification, low-impedance branch merging) that
  potpourri does not perform. Side-by-side investigation against
  PowerModels.jl is the recommended next step.
- The pandapower import warning `some BR_B of transformers in
  ppc['branch'] are positive, but transformers are inductive` was
  investigated and confirmed to be **benign**: it reflects pandapower's
  internal `i0_percent` interpretation. potpourri reads `BR_B` directly
  from `_ppc['branch']` and treats it as the generic line-charging
  susceptance, matching MATPOWER and PowerModels conventions. The
  underlying data is roundtripped to float epsilon.

## [0.2.1]

### Changed
- README: split installation into a user section (`pip install opf-potpourri`)
  and a developer section (conda environment + editable install).
- README: added PyPI badge and direct links to the Read the Docs sections.
- README: moved solver installation guidance into a dedicated Solvers section
  and noted that PyPI users must install solvers separately.

## [0.2.0] — initial public release

### Added
- Single-period AC OPF (`ACOPF`, `HC_ACOPF`) and DC OPF (`DCOPF`) models.
- Multi-period AC OPF (`ACOPF_multi_period`) with a configurable time horizon
  and SimBench profile integration.
- Flexible-resource mix-in modules: `Battery_multi_period`,
  `HeatPump_multi_period`, `PV_multi_period`, `Windpower_multi_period`,
  `Demand_multi_period`, `Sgens_multi_period`, `Generator_multi_period`.
- Hosting-capacity OPF (`HC_ACOPF`, `HC_ACOPF_multi_period`) with binary
  placement variables and VDE-AR-N 4105 reactive-power constraints.
- Post-processing utilities (`pyo_to_net`, `pyo_to_net_multi_period`) that
  write Pyomo solutions back to `net.res_*` DataFrames.
- Warm-start helpers (`init_pyo_from_pp_res`,
  `init_pyo_from_pp_res_multi_period`) based on pandapower power-flow results.
- Runnable example scripts covering single-period OPF, multi-period planning,
  hosting-capacity analysis, feasible-operation-region computation, and
  solver benchmarking.
- MkDocs documentation with API reference, mathematical formulations, and
  class architecture diagrams.
- GitHub Actions CI: lint (Ruff), unit tests (Python 3.10–3.12), and
  installation smoke test.
- MIT licence.
