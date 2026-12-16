# Utilities API

Supporting modules: network preparation, plotting and the
PGLib-OPF benchmark loader.

---

::: potpourri.net_augmentation.prepare_net

---

::: potpourri.plotting.plot_functions

---

!!! note "PGLib data are not shipped with the package"

    `load_pglib_case("case5_pjm")` (lookup by name) only works in a source
    checkout that contains `benchmarks/pglib-opf`. With a pip installation,
    clone <https://github.com/power-grid-lib/pglib-opf> and pass the path of
    the `.m` file: `load_pglib_case("/data/pglib-opf/pglib_opf_case5_pjm.m")`.

::: potpourri.benchmarks.pglib

## Solver environment

::: potpourri.solver_environment
