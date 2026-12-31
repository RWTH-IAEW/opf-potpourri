# potpourri

![docs coverage](docs/assets/interrogate_badge.svg)

**Multi-Period Optimal Power Flow for Distribution Grids with Storage Application**

> *Potpourri — piece of music composed from various popular smaller works or melodies*

[![CI](https://github.com/RWTH-IAEW/opf-potpourri/actions/workflows/ci.yml/badge.svg)](https://github.com/RWTH-IAEW/opf-potpourri/actions/workflows/ci.yml)
[![Documentation Status](https://readthedocs.org/projects/opf-potpourri/badge/?version=latest)](https://opf-potpourri.readthedocs.io/)
[![PyPI](https://img.shields.io/pypi/v/opf-potpourri)](https://pypi.org/project/opf-potpourri/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20357011.svg)](https://doi.org/10.5281/zenodo.20357011)

`potpourri` is a Python library for AC/DC Optimal Power Flow (OPF) in distribution grids, with support for multi-period planning and flexible resources (batteries, heat pumps, PV, wind). It wraps [Pyomo](https://pyomo.readthedocs.io/) for optimisation modelling over [pandapower](https://pandapower.readthedocs.io/) network objects.

**Documentation:** <https://opf-potpourri.readthedocs.io/>  
**Repository:** <https://github.com/RWTH-IAEW/opf-potpourri>  
**PyPI:** <https://pypi.org/project/opf-potpourri/>

---

## Installation

### For users

Install from PyPI with pip or uv. Python 3.10–3.13 is supported.

```bash
pip install opf-potpourri
```

or with [uv](https://docs.astral.sh/uv/):

```bash
uv pip install opf-potpourri
```

Solvers are **not** bundled. Install at least one separately before calling
`solve()` — see [Solvers](#solvers) below.

### For developers

Clone the repository and create the Conda environment, which includes IPOPT
and GLPK:

```bash
git clone --recurse-submodules https://github.com/RWTH-IAEW/opf-potpourri.git
cd opf-potpourri

conda env create -f environment.yaml   # creates potpourri_env, includes solvers
conda activate potpourri_env
pip install -e ".[dev]"                # editable install + ruff, pytest, pre-commit
```

To update an existing environment:

```bash
conda env update -f environment.yaml --prune
```

A Dockerfile is provided for a fully containerised setup with IPOPT 3.14.20
compiled from source (with MUMPS and ASL), CBC, and the SHOT MINLP solver;
see [Getting Started](docs/getting-started.md) for build and usage notes.

---

## Documentation

Full documentation is available at <https://opf-potpourri.readthedocs.io/>, including:

- [Getting Started](https://opf-potpourri.readthedocs.io/en/latest/getting-started/)
- [Mathematical Modelling](https://opf-potpourri.readthedocs.io/en/latest/mathematical-modelling/)
- [User Guide](https://opf-potpourri.readthedocs.io/en/latest/user-guide/single-period/)
- [API Reference](https://opf-potpourri.readthedocs.io/en/latest/api/models/)

To build and serve the documentation locally (contributors):

```bash
pip install -e ".[docs]"
mkdocs serve          # available at http://127.0.0.1:8000/
```

---

## Quick start

### Single-period AC OPF

```python
import simbench as sb
from potpourri.models.ACOPF_base import ACOPF

net = sb.get_simbench_net("1-LV-rural1--0-sw")
opf = ACOPF(net)
opf.add_OPF()
opf.add_voltage_deviation_objective()
opf.solve(solver="ipopt", print_solver_output=False)

# results available in net.res_bus, net.res_line, net.res_sgen, ...
print(opf.net.res_bus[["vm_pu", "va_degree"]])
```

### Multi-period AC OPF with battery storage

```python
import simbench as sb
from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period
from potpourri.technologies.battery import Battery_multi_period

net = sb.get_simbench_net("1-LV-urban6--0-sw")
opf = ACOPF_multi_period(net, toT=96, fromT=0)   # 96 × 15 min = 1 day

battery = Battery_multi_period(opf.net, T=96, scenario=1)
battery.get_all(opf.model)

opf.add_OPF()
opf.add_voltage_deviation_objective()
opf.solve(solver="ipopt")
```

See `scripts/` for runnable examples covering each feature area.

---

## Solvers

`potpourri` does not bundle any solvers. Install at least one before
calling `solve()`.

| Solver | Type | Install |
|---|---|---|
| **IPOPT** | NLP — AC OPF | `conda install -c conda-forge ipopt` |
| **GLPK** | LP / MIP — DC OPF | `conda install -c conda-forge glpk` |
| **CBC** | LP / MIP | `conda install -c conda-forge coincbc` |
| **Gurobi** | LP / MIP / NLP | `pip install gurobipy` (licence required) |
| **NEOS** | Remote (free) | `opf.solve(solver='neos', neos_opt='ipopt')` |

IPOPT and GLPK are included automatically in the developer Conda environment
(`environment.yaml`). PyPI users must install solvers separately.

---

## Architecture

### Single-period models (`src/potpourri/models/`)

```
Basemodel     creates ConcreteModel, maps pandapower → Pyomo sets/params, solve()
  ├── AC      full AC power flow (KCL/KVL, voltage magnitudes, reactive power)
  ├── DC      linearised DC power flow (no reactive power)
  └── OPF     operational constraints (P/Q limits, line loading, voltage bounds)

ACOPF    = AC + OPF   (multiple inheritance)
DCOPF    = DC + OPF
HC_ACOPF = ACOPF + binary variables for hosting-capacity analysis

OPF also carries the opt-in network controls: enable_oltc() makes
transformer tap positions decision variables (continuous or integer, with
movement limits over a horizon) and enable_shunt_control() does the same
for switched capacitor banks and reactors. Nothing changes unless enabled.
```

### Multi-period models (`src/potpourri/models_multi_period/`)

```
Basemodel_multi_period    adds time index T, integrates SimBench profiles
  └── ACOPF_multi_period  (AC_multi_period + OPF_multi_period)

Flexibility_multi_period  abstract base for all flexible devices
  ├── Battery_multi_period
  ├── Heatpump_multi_period
  ├── PV_multi_period
  ├── Sgens_multi_period
  │     └── Windpower_multi_period
  ├── Demand_multi_period
  ├── Shunts_multi_period
  └── Generator_multi_period
```

Flexible devices are **composed, not inherited** — each is instantiated
separately and attaches its own Pyomo Sets/Params/Vars/Constraints to the
parent model.

### Data flow

```
pandapower net
  → Basemodel.__init__()    pp.runpp(), extract admittance data
  → create_model()          Pyomo ConcreteModel + sets/params/vars
  → add_OPF()               unfix controllable vars, add limits/objectives
  → .solve(solver)          SolverFactory → NLP/MIP
  → pyo_sol_to_net_res()    write solution back to net.res_*
```

---

## Benchmarking against PGLib-OPF

[PGLib-OPF](https://github.com/power-grid-lib/pglib-opf) is the IEEE PES
Power Grid Library benchmark suite for optimal power flow. Each case ships
with a published reference objective (DC and AC, solved by PowerModels.jl +
IPOPT) so results from different solvers and formulations can be compared
directly.

The repository includes PGLib-OPF as a git submodule under `benchmarks/pglib-opf/`.
Clone with submodules to enable it:

```bash
git clone --recurse-submodules https://github.com/RWTH-IAEW/opf-potpourri.git
```

Run the benchmark script against a configurable PGLib subset:

```bash
python scripts/pglib_benchmark.py
```

This solves DC and AC OPF on each case with PGLib-compatible flags
(`thermal_limit='mva'`, `free_slack_vm=True`, `angle_limits=True`) and writes
`results/pglib_benchmark.{csv,md}` with a BASELINE.md-style comparison table.

The `potpourri.benchmarks` package provides `load_pglib_case` for loading any
`.m` case file into a pandapower network ready for OPF, and reference baseline
dicts (`PGLIB_BASELINE_TYP`, `PGLIB_BASELINE_API`, `PGLIB_BASELINE_SAD`)
parsed from PGLib's upstream `BASELINE.md`.

The PGLib submodule is only needed for benchmarking. Normal `pip install
opf-potpourri` is unaffected — the submodule is not part of the PyPI package.

---

## External dependencies

| Package | Role |
|---|---|
| `pandapower >= 3.5.6, < 3.6` | Network data model, initial power flow |
| `lightsim2grid >= 1.3.1` | Default AC power-flow backend where supported |
| `pyomo >= 6.10.1` | Optimisation modelling |
| `simbench >= 1.6.2` | Benchmark networks and time-series profiles |
| `numpy`, `pandas` | Numerical / data processing |
| `matplotlib` | Plotting |

---

## Development

```bash
ruff check .                          # lint
ruff format .                         # format
pytest -m "not integration"           # skips tests that need a remote solver (NEOS) or network access;
                                      # local IPOPT/GLPK tests are skipped with a reason if the
                                      # executable is missing, and run otherwise
pytest                                # all tests (integration tests need IPOPT)
```

Analysis and example scripts are in `scripts/`. See `scripts/README.md`
for an overview of what each example demonstrates.

## Getting help and contributing

Questions about usage or the mathematics behind the models, bug reports and
feature requests go to the [GitHub issue tracker](https://github.com/RWTH-IAEW/opf-potpourri/issues)
(use the label `question` for questions). How to report a bug, how to propose a
change and the code and documentation conventions are in
[`CONTRIBUTING.md`](CONTRIBUTING.md); the code of conduct is in
[`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).

---

## Authors

- Steffen Kortmann — IAEW, RWTH Aachen University
- Andreas Bong — IAEW, RWTH Aachen University
- Simon Braun — IAEW, RWTH Aachen University
- Alexander Och — IAEW, RWTH Aachen University
- Farah Nasr — IAEW, RWTH Aachen University
- Philip Kvesic — IAEW, RWTH Aachen University
- Nina Stumberger — IAEW, RWTH Aachen University

---

## Citation

If you use `potpourri` in your research, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff). A BibTeX entry will be available once a
Zenodo DOI is registered for the release.

---

## License

`potpourri` is released under the [MIT License](LICENSE).

Every Python file carries an SPDX header, and `LICENSES/MIT.txt` holds the
licence text in the [REUSE](https://reuse.software/) layout. The header
policy, how to handle copied third-party code, and the open ownership
questions are documented in [`docs/licensing.md`](docs/licensing.md).

```bash
python tools/check_license_headers.py   # verify SPDX headers
```
