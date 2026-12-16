# Reactive-Power Control for PV and Wind

German grid codes require PV and wind plants to control their reactive power,
depending on active output or on the voltage at the connection point.
potpourri adds these rules to the OPF as constraints, so the optimiser chooses
reactive power inside what the rule allows. The rules of VDE-AR-N 4105 (low
voltage), 4110 (medium voltage) and 4120 (high voltage) are included.

## Quick start

```python
import simbench as sb
from potpourri.models.ACOPF_base import ACOPF

net = sb.get_simbench_net("1-LV-rural1--0-sw")

pv = net.sgen["type"] == "PV"
net.sgen["var_q"] = None                         # capability variant, see "Grid codes"
net.sgen.loc[pv, "var_q"] = 0
net.sgen["p_inst_mw"] = net.sgen["p_mw"].abs()   # installed power P_n
net.sgen["controllable"] = True
net.bus["min_vm_pu"], net.bus["max_vm_pu"] = 0.95, 1.05

opf = ACOPF(net)
opf.add_OPF(pv_q_control="both")                 # "qp", "qu" or "both"
opf.add_voltage_deviation_objective()
opf.solve(solver="ipopt")
```

`ACOPF_multi_period` needs no keyword: it builds the same constraints from the
`net.sgen` columns (see [Multi-period](#multi-period)).

!!! note "Only the full AC OPF applies the grid code"
    `net.sgen.var_q` and the Q(P)/Q(U) rules below exist in `ACOPF` and
    `ACOPF_multi_period` only. `LPACOPF`, `DCOPF` and their multi-period
    versions ignore the column and say so with a `UserWarning`.

## Rules and how to switch them on

| Rule | Single-period `ACOPF.add_OPF` | Multi-period `ACOPF_multi_period` |
|---|---|---|
| Q(P) and Q(U) areas | `pv_q_control="qp"`, `"qu"` or `"both"`, `var_q` set, and the sgen `type` in `sgen_types` | from `net.sgen.var_q`, no type filter |
| Q(U) dead band | `qu_deadband=True`, `(v_lo, v_hi)` or a `QVCurve` | same argument, model-wide |
| Inverter S² circle | `inverter_s2=True` and `net.sgen.sn_mva` | from `sn_mva` |
| cos(φ) cone | `inverter_s2=True`, `sn_mva`, and `cos_phi_min` | from `sn_mva` and `net.sgen.cos_phi_min` |
| P(U) curtailment | `pu_curtail=True` | from `net.sgen.pu_curtail` |
| Fixed cos(φ) | `fixed_cos_phi=…` or `net.sgen.fixed_cos_phi` | from `net.sgen.fixed_cos_phi` |
| cos(φ)(P) profile | `cos_phi_p_profile=True` and `net.sgen.cos_phi_min` | from `net.sgen.cos_phi_p_profile` |

If a precondition is missing, the constraint is simply not built and no
warning is raised. When a rule seems to have no effect, check this table first.
Two cases come up often: `inverter_s2` is `False` by default in the
single-period model, and the cos(φ) cone is built inside the S² circle, so
`cos_phi_min` alone adds nothing.

## Q(P) and Q(U)

The Q(P) area bounds reactive power by active power. Between two breakpoints
the bound ramps up, above the second one it stays at the variant's limit. For
VDE-AR-N 4120 the breakpoints are 0.1 and 0.2 P_n.

![Q(P) capability area for the three var_q variants](../assets/q-control/qp-characteristic.svg)

The Q(U) area bounds reactive power by the bus voltage. It is a hexagon over
the four voltage breakpoints of the code: capacitive limit below V₁, widening
between V₁ and V₂, full range between V₂ and V₃, narrowing between V₃ and V₄,
inductive limit above V₄. For 4120 the breakpoints are 96, 103, 120 and 127 kV
on the 110 kV base, so the span is 0.87 to 1.15 p.u.

![Q(U) capability area over the voltage breakpoints](../assets/q-control/qu-droop.svg)

Below its first breakpoint the standard's Q(P) area is not convex, so it
cannot be written as linear inequalities. potpourri uses the hull there, which
allows more reactive power than the standard: for 4120 at 0.1 P_n the model
permits −0.164 to +0.292 P_n where the standard asks for ±0.1. From 0.2 P_n up
to rated output it is exact. Results that depend on low-output reactive power
are therefore optimistic.

### Q(U) dead band

The areas above are bounds, so the optimiser is free inside them. A real Q(U)
controller assigns Q from the voltage, and that allows a dead band around
nominal voltage in which Q is held at zero. `qu_deadband` replaces the Q(U)
area with such a characteristic:

```python
opf.add_OPF(pv_q_control="both", qu_deadband=True)             # dead band of the code's QV plateau
opf.add_OPF(pv_q_control="both", qu_deadband=(0.98, 1.02))     # explicit
mpopf.add_OPF(qu_deadband=(0.98, 1.02))                        # multi-period, model-wide

from potpourri.technologies.q_control import VDE_AR_N_4110
curve = VDE_AR_N_4110.deadband_curve(deadband=(0.97, 1.03))    # or build the curve yourself
mpopf.add_OPF(grid_code="4110", qu_deadband=curve)
```

![Q(U) characteristic with a dead band inside its capability area](../assets/q-control/qu-deadband.svg)

The position of the dead band is up to the network operator, the default only
reproduces the plateau of the selected code.

!!! warning "A dead band needs a MIP-capable solver"
    A curve that is flat at zero makes the feasible set non-convex. The
    constraint is built with `pyomo.Piecewise` and binary variables, which
    IPOPT cannot handle. `gurobi_direct_minlp` (Gurobi 12 or newer) solves the
    models in this guide in about a second. MindtPy can report `infeasible` for
    a feasible AC model, so do not trust a negative result from it.

The characteristic and the Q(P) area can contradict each other. Both act on the
same Q, the area as a bound and the curve as an assignment. Where the curve
assigns more than the area allows at low active power, no Q is feasible and
the solver only reports infeasibility. Building such a model raises a
`QuCurveOutsidePqAreaWarning` that names the voltage and the active power it
needs. Widening the dead band does not help. Raise the minimum active power of
the sgens, keep the voltage away from the curve's extremes, or use the Q(U)
area instead.

## Inverter limits

The operating region of a PV inverter is the intersection of three
constraints.

1. P ≥ 0.
2. The S² circle: P² + Q² ≤ S_inv², with S_inv = `sn_mva` · `converter_sizing_pu`.
3. The cos(φ) cone: |Q| ≤ P · tan(arccos(cos φ_min)).

Below P_cross = S_inv · cos φ_min the cone binds, above it the circle.

![PV operating region: half-plane, S² circle and cos(φ) cone](../assets/q-control/pv-operating-region.svg)

```python
net.sgen["sn_mva"] = net.sgen["p_mw"].abs() / 0.9    # rating of the inverter
net.sgen["converter_sizing_pu"] = 1.0                # optional, no derating by default
net.sgen["cos_phi_min"] = 0.9                        # per sgen, or pass cos_phi_min=0.9 below

opf = ACOPF(net)
opf.add_OPF(inverter_s2=True)                        # circle; the cone needs cos_phi_min as well
```

A column takes precedence over the `cos_phi_min` argument. The cone creates
`sgen_cos_phi_upper` and `sgen_cos_phi_lower` over the set `sGpf`.
Battery inverters work in all four quadrants, so only the circle applies to
them. `add_storage()` adds it automatically.

## Other controller modes

**P(U) curtailment** reduces active power linearly to zero when the voltage
exceeds a threshold:

$$P \le P_n \cdot \frac{V_{\max} - v}{V_{\max} - V_{\rm curtail}}$$

The defaults are `V_curtail` = 1.06 and `V_max` = 1.10 p.u., or per sgen from
`v_curtail_pu` and `v_max_curtail_pu`. The constraint is bilinear, so it
needs an NLP solver such as IPOPT. It limits active power only, so it can be
combined with any of the Q rules.

**Fixed cos(φ)** fixes Q to P with an equality, Q = P · tan(arccos(cos φ)):

```python
opf.add_OPF(fixed_cos_phi=0.95)                 # all controllable sgens
net.sgen["fixed_cos_phi"] = 0.95                # or per sgen; the column wins
```

**cos(φ)(P) profile** keeps Q at zero up to a threshold P_t (default
0.2 P_n, `cpp_p_threshold_pu` per sgen) and then raises it quadratically to the
target power factor at full output, Q · (P_n − P_t) = tan φ · P · (P − P_t).
It is also an equality:

```python
net.sgen["cos_phi_min"] = 0.9
net.sgen["p_inst_mw"] = net.sgen["p_mw"].abs()
opf.add_OPF(cos_phi_p_profile=True)
```

!!! warning "Do not combine two equality rules"
    Fixed cos(φ) and the cos(φ)(P) profile both fix Q. On one sgen they
    over-determine it and the model is infeasible or numerically degenerate.
    The same holds for either of them together with the Q(P) area, since Q
    can no longer move inside the band. `scripts/q_control_opf.py` solves each
    mode on its own copy of the network.

## Which sgens are reached

The single-period model only applies the rules to sgens whose `type` is in
`sgen_types`. The default, `DEFAULT_PV_SGEN_TYPES` in
`potpourri.models.ACOPF_base`, is `("PV", "PV_MV", "pv")`; the match is exact.
SimBench uses different spellings per voltage level and files the aggregated
low-voltage plants of its MV grids under `lv_RES`, which is the largest group
there. `1-MV-urban` has no `PV_MV` at all, so nothing is reached by default.
To include `lv_RES`:

```python
opf.add_OPF(pv_q_control="both", sgen_types=("PV", "PV_MV", "pv", "lv_RES"))
```

Wind has its own list, `wind_sgen_types`, with the default
`("Wind", "Wind_MV", "wind onshore", "wind offshore")` (`DEFAULT_WIND_SGEN_TYPES`
in `potpourri.technologies.q_control`). Units flagged with
`net.sgen.wind_hc` are always included. Do not list a wind type in `sgen_types`:
an sgen that matches both lists is handled by the wind path, and potpourri
raises a `SgenTypeOverlapWarning` naming it.

The multi-period model has no type filter and reaches every sgen with `var_q`
set. An sgen with `var_q` set takes its reactive limits from the grid code,
leave `var_q` as NaN where the profile-derived limits should stay.

## Grid codes

| Code | Name | Voltage level | `var_q` variants |
|---|---|---|---|
| VDE-AR-N 4105 | `"4105"` | low voltage | 2 (cos φ 0.95 and 0.90) |
| VDE-AR-N 4110 | `"4110"` | medium voltage | 1 |
| VDE-AR-N 4120 | `"4120"` | high voltage, 110 kV | 3 (default) |

```python
opf.add_OPF(pv_q_control="both", grid_code="4110")   # single-period
mpopf.add_OPF(grid_code="4110")                       # multi-period
```

`grid_code` takes a short name, the full name (`"VDE-AR-N 4110"`) or a
`GridCode` object. `None` selects 4120. An unknown name raises `ValueError`.
One code applies to the whole model, not per sgen.

`var_q` selects a variant of the chosen code. A value that the code does not
define, or a fractional one, raises an error. For 4120, above 0.2 P_n:

| `var_q` | Q_max / P_n | Q_min / P_n |
|---|---|---|
| 0 | +0.484 | −0.228 |
| 1 | +0.411 | −0.329 |
| 2 | +0.329 | −0.411 |

All areas reproduce the corresponding classes of pandapower's `DERController`,
the tests compare them with `q_flexibility()`. The 4110 Q(P) area steps from
±0.02/−0.05 P_n to ±0.1 P_n at 0.1 P_n, which linear inequalities cannot
represent. The model uses the hull and therefore allows more reactive power
below 0.2 P_n than the rule (−0.19 to +0.175 P_n instead of ±0.1 at 0.1 P_n).
VDE-AR-N 4130 (extra-high voltage) is not included; pandapower's
`PQVArea4130*` covers it.

To add a rule, build a `GridCode` from two `Envelope` objects (Q against
P/P_n and Q against voltage, one row per variant), set the P(U) and cos(φ)(P)
thresholds and put it into `GRID_CODES`. `Envelope` checks that the breakpoints
ascend and that `q_min <= q_max`. The fields are described in
`potpourri.technologies.q_control`.

## Multi-period

`ACOPF_multi_period` reads everything from `net.sgen`. Annotate the sgens as
in the quick start and add the columns of the rules you want:

```python
from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period

net.sgen["sn_mva"] = net.sgen["p_mw"].abs() / 0.9
net.sgen["cos_phi_min"] = 0.9
net.sgen["max_p_mw"] = net.sgen["p_mw"]
net.sgen["min_p_mw"] = 0.0

mpopf = ACOPF_multi_period(net, toT=24)
mpopf.add_OPF(grid_code="4105")
mpopf.add_voltage_deviation_objective()
mpopf.solve(solver="ipopt")
```

The grid code is model-wide, but each sgen can follow its own controller,
because every strategy is switched by a column:

```python
net.sgen.at[0, "var_q"] = 0                  # Q(P) and Q(U) area
net.sgen.at[1, "fixed_cos_phi"] = 0.95       # fixed power factor
net.sgen.at[2, "cos_phi_p_profile"] = True   # cos(φ)(P) profile
net.sgen.at[2, "cos_phi_min"] = 0.90
net.sgen.at[3, "pu_curtail"] = True          # P(U) curtailment, may share a Q rule
net.sgen.at[3, "var_q"] = 0
```

In the single-period model `pu_curtail` and `cos_phi_p_profile` are switches
of `add_OPF`, so only `var_q` and `fixed_cos_phi` can differ per row there. A
fixed power factor ties Q to P. If the feeder sits above 1.0 p.u. and the
objective penalises voltage deviation, such a unit can only reduce its reactive
power by curtailing active power. That is the usual reason to prefer the
bound-type rules when active yield matters.

Tap changers can be optimised alongside, see
[Controllable Network Equipment](controllable-equipment.md).

## Constraint names

| Rule | Single-period | Multi-period (indexed `[g, t]`) |
|---|---|---|
| Q(P), Q(U) | `PV_QP_pos`, `PV_QP_neg`, `PV_QU_min`, `PV_QU_max` (PV); `sG_QP_*`, `sG_QU_*` (wind) | `sG_QP_pos`, `sG_QP_neg`, `sG_QU_min`, `sG_QU_max` |
| S² circle | `sgen_inverter_s2` | `sgen_inverter_s2` |
| cos(φ) cone | `sgen_cos_phi_upper`, `sgen_cos_phi_lower` | same |
| P(U) curtailment | `sgen_pu_curtail` | `sgen_pu_curtail` |
| Fixed cos(φ) | `sgen_fixed_cos_phi` | `sgen_fixed_cos_phi` |
| cos(φ)(P) profile | `sgen_cpp` | `sgen_cpp` |

The single-period sets are `PVc` (controllable PV), `sGinv` (with inverter
rating), `sGpf` (with cos(φ) limit), `sGpu`, `sGfcf` and `sGcpp`; the
multi-period model uses `sGqc` for all Q-controlled sgens. Parameters and
variables are in the [API reference](../api/models.md).

## Example scripts

- `scripts/q_control_opf.py` compares uncontrolled, Q(P), Q(U) and Q(P)+Q(U)
  in the single-period model and runs a 24-step multi-period case.
- `scripts/grid_code_q_strategies.py` solves one snapshot under every grid code
  and assigns a different strategy to different PV units.
- `scripts/generate_qcontrol_figures.py` draws the figures of this page from
  the grid-code definitions, so they follow the code. It needs `matplotlib`,
  `rwthplots` and a LaTeX installation.

The full list is in the [Scripts reference](../scripts/examples.md).
