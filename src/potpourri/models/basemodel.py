# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Turn a pandapower network into a Pyomo model, and solve it.

[`Basemodel`][potpourri.models.basemodel.Basemodel] is the bottom of the
single-period stack. It owns everything that is about *reading a
network* rather than about physics: it copies and preprocesses the
network, runs a base power flow to obtain pandapower's internal tables,
and turns those into Pyomo sets, parameters and active-power variables.
It also provides the shared `solve` entry point.

It is not usable on its own. `Basemodel` contains no power-flow
equations at all -- a formulation layer supplies those:

```text
Basemodel                        <- here: data, sets, active power
  ├── AC    (+ DC, LPAC)         power-flow equations
  └── OPF                        limits and objectives
        └── ACOPF, DCOPF, ...    the classes users instantiate
```

## Conventions this module establishes

Everything downstream inherits these, so they are worth stating once.

| topic | convention |
|-------|------------|
| Power base | `net.sn_mva`, exposed as `self.baseMVA` |
| Power | per unit; `p`/`q` prefixes for active/reactive |
| Angles | radians (pandapower stores degrees; converted here) |
| Load sign | positive = consumption, as pandapower |
| Storage sign | positive = charging (a load), see `add_storage` |
| Bus index | **ppc** bus numbers, not `net.bus` labels |

That last row causes the most confusion. `model.B` is indexed by
pandapower's *internal* ppc bus numbers, because the admittance data
comes from `net._ppc`. pandapower may insert auxiliary buses for
node-node switches, so the ppc bus table can be longer than `net.bus`;
`model.Bpd` is the subset that corresponds to real pandapower buses and
therefore carries user data such as voltage limits. `self.bus_lookup`
maps a pandapower bus to its ppc number.

## The network is copied

The constructor deep copies the network it is given, so the caller's
object is never modified. The consequence at the other end is that
`solve(to_net=True)` writes results to **the model's** copy: read
`model.net.res_bus`, not the network you passed in.

See Also:
    - [`AC`][potpourri.models.AC.AC]: the AC power-flow layer.
    - [`OPF`][potpourri.models.OPF.OPF]: operating limits and
      objectives.
    - [`pyo_sol_to_net_res`][potpourri.models.pyo_to_net.pyo_sol_to_net_res]:
      writes a solved model back into `net.res_*`.
"""

import copy
from contextlib import nullcontext
from math import pi

import numpy as np
import pandas as pd
import pandapower as pp
import pyomo.environ as pyo
from loguru import logger

# pandapower 3.5 dropped create_continuous_bus_index from the top-level
# namespace; pandapower.toolbox carries it on every version we support.
from pandapower.toolbox import create_continuous_bus_index

from potpourri.models.ignored_inputs import warn_if_loads_are_voltage_dependent
from potpourri.models.bound_presolve import limits_as_bounds_for_solve
from potpourri.models.bus_labels import BUS_ORIGIN_KEY
from potpourri.models.input_checks import check_network_is_supported
from potpourri.models.pyo_to_net import pyo_sol_to_net_res
from potpourri.models.sgen_labels import normalise_sgen_index
from potpourri.models.solver_guard import (
    check_energised_islands_have_reference,
    check_integrality_support,
    handle_non_optimal_termination,
)
from potpourri.solver_environment import (
    check_ipopt_environment_before_first_solve,
)
from potpourri.validation.core import validate_solution
from potpourri.validation.evidence import (
    begin_solve_attempt,
    capture_input_snapshot,
    finish_solve_attempt,
    record_export,
)

#: Key under which a caller can store the transformer model (`"t"` or `"pi"`)
#: that the base power flow builds the `ppc` branch table with. Absent means
#: pandapower's default (`"t"`). Set to `"pi"` for networks that come from
#: MATPOWER data, whose branch model is the pi-equivalent: the T model turns
#: a transformer's magnetising branch into a slightly different series
#: impedance (about $b x / 4$ relative, 0.1 % on PGLib case300_ieee), which
#: shows up as a power-balance residual of the order of 0.1 MW.
TRAFO_MODEL_KEY = "_potpourri_trafo_model"

#: Key under which `potpourri.benchmarks.load_pglib_case` stores the case name
#: (a string) on the network. `ACOPF.add_OPF` reads it to warn when a PGLib
#: network is solved without the benchmark's thermal and angle limits.
PGLIB_CASE_KEY = "_potpourri_pglib_case"


class Basemodel:
    """Pyomo-based optimization model for single-period power system analysis.

    Extracts buses, lines, transformers, loads, and generators from a
    pandapower network into Pyomo sets and parameters. Subclasses add
    power-flow equations
    and OPF constraints on top.

    Attributes:
        net: Deep-copied pandapower network (pp.runpp already executed).
        model: Pyomo ConcreteModel populated by create_model().
        results: Solver result object populated by solve().
    """

    #: Whether the formulation can carry a variable transformer tap. Only the
    #: polar AC layers set this to `True`; `enable_oltc` refuses otherwise.
    OLTC_SUPPORTED = False
    #: Whether the formulation can carry a variable shunt step (AC only).
    SHUNT_CONTROL_SUPPORTED = False

    def __init__(self, net):
        if not isinstance(net, pp.pandapowerNet):
            raise ValueError("Input network must be a pandapower network.")
        # Make sure bus-to-bus switches are handled correctly by merging them
        check_network_is_supported(net)
        self.net = preprocess_grid(copy.deepcopy(net))
        # The model addresses sgens by position 0..n-1; the caller's labels
        # are kept in the network copy and restored when results are written.
        normalise_sgen_index(self.net)
        self._run_base_power_flow()

        # --- pyo.Sets ---
        # Every ppc bus, not the first len(net.bus) rows.  pandapower's ppc
        # conversion can add auxiliary buses (switch handling), so the ppc bus
        # table is longer than net.bus on some grids — 103 rows for 97
        # pandapower buses on 1-MV-rural--0-sw.  Truncating took the wrong
        # subset there: it kept auxiliary buses while dropping real pandapower
        # buses together with the in-service branches attached to them, and
        # left `_pd2ppc_lookups` able to resolve to a bus the model did not
        # contain (KeyError when writing results back).  The multi-period
        # Basemodel has always used the full table; this matches it.
        bus_set = self.net._ppc["bus"][:, [0, 1, 7, 8]]
        bus_set[:, -1] *= pi / 180
        self.bus_data = pd.DataFrame(
            bus_set[:, 1:],
            index=bus_set[:, 0].astype(int),
            columns=["type", "v_m", "v_a_rad"],
        )

        self.bus_lookup = self.net._pd2ppc_lookups["bus"]
        # ppc bus number carrying each pandapower bus, and the subset of ppc
        # buses that a pandapower bus maps onto.  Auxiliary ppc buses are
        # absent from the latter: they are internal nodes with no pandapower
        # row, so no user-supplied per-bus data (voltage limits in
        # particular) exists for them.
        self.pd_bus_to_ppc = self.bus_lookup[self.net.bus.index.values]
        self.ppc_buses_with_pd = pd.Index(
            sorted({int(b) for b in self.pd_bus_to_ppc})
        )
        self.demand_set = self.net.load.index[self.net.load.in_service]
        self.shunt_set = self.net.shunt.index[self.net.shunt.in_service]
        self.storage_set = self.net.storage.index[self.net.storage.in_service]

        self.bus_demand_set = list(
            zip(
                self.bus_lookup[self.net.load.bus[self.demand_set].values],
                self.demand_set,
            )
        )
        self.bus_shunt_set = list(
            zip(
                self.bus_lookup[self.net.shunt.bus[self.shunt_set].values],
                self.shunt_set,
            )
        )
        self.bus_storage_set = list(
            zip(
                self.bus_lookup[self.net.storage.bus[self.storage_set].values],
                self.storage_set,
            )
        )

        # --- pyo.Param Data ---
        self.baseMVA = self.net.sn_mva

        self.PD_data = (
            self.net.load.p_mw * self.net.load.scaling / self.baseMVA
        )

        self.GB_data = (
            self.net.shunt.p_mw
            * self.net.shunt.step
            * shunt_rated_voltage_factor(self.net)
            / self.baseMVA
        )

        # --- generation ---
        pg = self.net._ppc["gen"][:, 1] / self.baseMVA
        ref_gens = self.net._ppc["internal"]["ref_gens"]
        in_service_gens = self.net._ppc["gen"][:, 7].astype(bool)
        gen_bus = self.net._ppc["gen"][:, 0].astype(int)
        self.generation_data = pd.DataFrame(
            {
                "pg": pg,
                "ref": False,
                "in_service": in_service_gens,
                "bus": gen_bus,
            }
        )
        self.generation_data.loc[ref_gens, "ref"] = True
        gen_bus_tuples = list(enumerate(self.generation_data["bus"]))
        self.generation_data["gen_bus"] = gen_bus_tuples

        # --- static generation ---
        psg = self.net.sgen.p_mw * self.net.sgen.scaling / self.baseMVA
        sgen_bus = self.bus_lookup[self.net.sgen.bus.values]
        self.static_generation_data = pd.DataFrame(
            {
                "p": psg.values,
                "in_service": self.net.sgen.in_service.values,
                "bus": sgen_bus,
            }
        )
        self.static_generation_data["gen_bus"] = list(
            enumerate(self.static_generation_data["bus"])
        )

        self.p_ref = (net.sgen.p_mw * net.sgen.scaling) / self.baseMVA
        self.total = (
            (net.sgen.p_mw * net.sgen.scaling).sum() + net.storage.p_mw.sum()
        ) / self.baseMVA
        self.q_ref = net.sgen.q_mvar * net.sgen.scaling / self.baseMVA

        # --- line ---
        hv_bus = self.net._ppc["branch"][:, 0].real
        lv_bus = self.net._ppc["branch"][:, 1].real
        # hv_bus = self.net._ppc['branch'][:, 0].real
        # lv_bus = self.net._ppc['branch'][:, 1].real
        trafo_start = len(self.net.line.index)
        trafo_end = trafo_start + len(self.net.trafo.index)

        # We treat ``net.impedance`` rows as additional "lines" in the model.
        # pandapower puts these in a separate table when ``from_vn_kv !=
        # to_vn_kv`` (and the branch has no off-nominal tap or phase shift),
        # but in per-unit on the system base they obey exactly the same
        # ``y = 1/(r + jx) + j·b/2`` model as a normal line, so we include
        # them in ``model.L`` to honour the full network topology. (Skipping
        # them caused PGLib case118_ieee bus 115 to be isolated and case89
        # to find suboptimal dispatches via 15 missing parallel paths.)
        n_line = len(self.net.line.index)
        line_in_service = self.net.line["in_service"].astype(bool).values
        imp_table = self.net.get("impedance")
        has_impedance = imp_table is not None and not imp_table.empty
        n_imp = len(imp_table) if has_impedance else 0
        if has_impedance:
            imp_in_service = (
                imp_table["in_service"].astype(bool).values
                if "in_service" in imp_table.columns
                else np.ones(n_imp, dtype=bool)
            )
            ext_index = pd.Index(
                list(self.net.line.index) + [n_line + i for i in range(n_imp)]
            )
            ext_in_service = np.concatenate([line_in_service, imp_in_service])
        else:
            ext_index = self.net.line.index
            ext_in_service = line_in_service
        self.line_data = pd.DataFrame(
            {"in_service": ext_in_service}, index=ext_index
        )
        # Branch endpoints are read from the ppc branch table (F_BUS / T_BUS),
        # i.e. in *ppc* bus numbering — the numbering ``model.B`` and the
        # load / generator bus maps (``bus_lookup``) use.  Reading
        # ``net.line.from_bus`` (pandapower numbering) instead mis-wired the
        # network whenever pandapower's bus lookup is not the identity:
        # pandapower moves orphan buses to the end of its numbering, so the
        # merged-away bus that a bus-bus switch leaves behind shifted every
        # later bus by one and lines ended up attached to the wrong loads
        # (1-MV-rural--0-sw became infeasible).  It also silently closed open
        # line switches, which pandapower represents by routing the branch to
        # an auxiliary bus.  ``_pd2ppc_lookups["branch"]`` gives the row range
        # of each element table inside ``_ppc["branch"]``.
        br_lookup = self.net._pd2ppc_lookups.get("branch", {})
        line_rows = np.arange(*br_lookup.get("line", (0, n_line)))
        imp_first = br_lookup.get("impedance", (trafo_end, trafo_end + n_imp))[
            0
        ]
        imp_rows = np.arange(imp_first, imp_first + n_imp)
        self._line_rows_ppc = np.concatenate([line_rows, imp_rows]).astype(int)
        self.bus_line_dict = {}
        for pos, line_idx in enumerate(self.line_data.index):
            if not bool(self.line_data["in_service"].iloc[pos]):
                continue
            row = self._line_rows_ppc[pos]
            self.bus_line_dict[(int(line_idx), 1)] = int(hv_bus[row])
            self.bus_line_dict[(int(line_idx), 2)] = int(lv_bus[row])
        self._n_native_lines = n_line  # used by subclasses to slice _ppc

        # --- transformer ---
        shift = (
            self.net._ppc["branch"][trafo_start:trafo_end, 9].real * pi / 180
        )
        tap = self.net._ppc["branch"][trafo_start:trafo_end, 8].real
        self.trafo_data = pd.DataFrame(
            {
                "in_service": self.net.trafo.in_service.values,
                "shift_rad": shift,
                "tap": tap,
            }
        )
        # Same for the bus_trafo_dict (ppc numbering, see the line map above)
        self.trafo_data = pd.DataFrame(
            {
                "in_service": self.net.trafo["in_service"].astype(bool),
                "shift_rad": shift,
                "tap": tap,
            },
            index=self.net.trafo.index,
        )
        trafo_rows = np.arange(
            *br_lookup.get("trafo", (trafo_start, trafo_end))
        ).astype(int)
        self._trafo_rows_ppc = trafo_rows
        self.bus_trafo_dict = {}
        for pos, trafo_idx in enumerate(self.trafo_data.index):
            if not bool(self.trafo_data["in_service"].iloc[pos]):
                continue
            row = trafo_rows[pos]
            self.bus_trafo_dict[(int(trafo_idx), 1)] = int(hv_bus[row])
            self.bus_trafo_dict[(int(trafo_idx), 2)] = int(lv_bus[row])

        # Input data for validate_solution, copied before any model layer
        # or device can change a column.
        capture_input_snapshot(self)

    def _run_base_power_flow(self):
        """Run the power flow that supplies the ``ppc`` tables and the start.

        The OPF solver finds the operating point itself; the power flow here
        only has to deliver pandapower's bus, branch and generator tables and
        a starting point. Three levels:

        1. AC power flow (normal case).
        2. Newton-Raphson diverges from the flat start (heavily loaded
           transmission cases such as PGLib case300_ieee, on which PYPOWER
           diverges as well): a DC power flow yields the same tables, with
           the DC angles and flat voltage magnitudes as the start.
        3. No power flow can run at all because a branch has zero reactance
           (PGLib case1803_snem): pandapower's DC initialisation and its DC
           power flow both divide by ``1/x``. The tables are then built
           without a power flow and the start is flat.
        """
        warn_if_loads_are_voltage_dependent(self.net)
        try:
            pp.runpp(
                self.net,
                voltage_depend_loads=False,
                lightsim2grid="auto",
                trafo_model=self.net.get(TRAFO_MODEL_KEY, "t"),
            )
            return
        except pp.LoadflowNotConverged:
            logger.warning(
                "AC power flow did not converge while building the model; "
                "using a DC power flow for the network tables and the "
                "starting point instead."
            )
            try:
                pp.rundcpp(
                    self.net, trafo_model=self.net.get(TRAFO_MODEL_KEY, "t")
                )
            except FloatingPointError:
                self._tables_without_power_flow()
                return
            # DC angles are unbounded and reach far beyond ±π on heavily
            # loaded networks; the model bounds delta to (-π, π), so wrap
            # the start into (-180°, 180°]. Every branch flow depends on the
            # angle difference only, so wrapping leaves the starting
            # residuals unchanged.
            va = self.net._ppc["bus"][:, 8]
            self.net._ppc["bus"][:, 8] = (va + 180.0) % 360.0 - 180.0
        except FloatingPointError:
            self._tables_without_power_flow()

    def _tables_without_power_flow(self):
        """Build ``net._ppc`` and the lookups without solving anything.

        Used when a zero-reactance branch makes every pandapower power flow
        divide by zero. ``_pd2ppc`` leaves the flat start (``VM = 1``,
        ``VA = 0``) in the bus table and does not fill the reference-generator
        index the power flows set, so that is derived from the external-grid
        rows, which pandapower places first in the ppc generator table.
        """
        from pandapower.pd2ppc import _pd2ppc

        logger.warning(
            "No power flow could be run while building the model (a branch "
            "has zero reactance); using pandapower's network tables with a "
            "flat start instead."
        )
        # `_pd2ppc` reads `net._options`, which the failed `runpp` /
        # `rundcpp` call in `_run_base_power_flow` set (including
        # `trafo_model` from `TRAFO_MODEL_KEY`) before it raised.
        ppc, _ = _pd2ppc(self.net)
        first, last = self.net._gen_order["ext_grid"]
        ppc["internal"]["ref_gens"] = np.arange(int(first), int(last))
        self.net._ppc = ppc

    def create_model(self):
        """Build `self.model` from the network, replacing any previous one.

        Called by `__init__`. It assigns a **new** `ConcreteModel` to
        `self.model`, so anything added to an earlier model is lost --
        call it again only to rebuild from scratch.

        Adds the sets (`B`, `Bpd`, `b0`, `bPV`, `L`, `TRANSF`, `D`,
        `G`, `sG`, `SHUNT`, `STOR`, ...), their parameters, the
        active-power variables (`pG`, `psG`, `pD`, `pLfrom`/`pLto`,
        `pThv`/`pTlv`, `delta`, `Tap`, `Tap_lv`) and the base-case
        fixings that make the system square: `psG`, `pG`, `pD` at their
        set points, `Tap` at its position, `Tap_lv` at 1, and `delta` at
        the reference bus.

        `Tap` and `Tap_lv` are the HV-side and LV-side ratios of the
        two-sided transformer model (see `potpourri.models.oltc`). Both
        stay fixed unless `enable_oltc` frees one of them, so by default
        the transformer equations reduce to the MATPOWER form with the
        pandapower ratio on the HV side.

        Returns:
            None. The model is reachable as `self.model`.
        """
        self.model = pyo.ConcreteModel()

        # Always declare STOR/STOR_bus; KCL sums are 0 when empty
        stor_idx = self.storage_set.tolist()
        self.model.STOR = pyo.Set(initialize=stor_idx)
        if stor_idx:
            stor_bus_ppc = self.bus_lookup[
                self.net.storage.bus[self.storage_set].values
            ]
            stor_bus_dict = dict(zip(stor_idx, stor_bus_ppc))
        else:
            stor_bus_dict = {}
        self.model.STOR_bus = pyo.Param(
            self.model.STOR, initialize=stor_bus_dict, within=pyo.Any
        )
        if not self.storage_set.empty:
            self.add_storage()

        # --- pyo.SetS ---
        self.model.B = pyo.Set(initialize=self.bus_data.index)  # buses
        # Buses that a pandapower bus maps onto, i.e. everything in B except
        # the auxiliary nodes pandapower inserts for node-node switches.
        # Per-bus user data (voltage limits) exists only for these, so
        # constraints derived from net.bus are indexed over Bpd rather than B.
        # On grids without auxiliary nodes Bpd == B and nothing changes.
        self.model.Bpd = pyo.Set(
            within=self.model.B, initialize=self.ppc_buses_with_pd
        )
        self.model.b0 = pyo.Set(
            initialize=self.bus_data.index[self.bus_data.type == 3],
            within=self.model.B,
        )  # reference buses
        self.model.bPV = pyo.Set(
            initialize=self.bus_data.index[self.bus_data.type == 2],
            within=self.model.B,
        )  # PV buses
        self.model.sG = pyo.Set(
            initialize=self.static_generation_data.index[
                self.static_generation_data.in_service
            ]
        )  # static generators
        self.model.G = pyo.Set(
            initialize=self.generation_data.index[
                self.generation_data.in_service
            ]
        )  # external grids and generators
        self.model.eG = pyo.Set(
            initialize=self.generation_data.index[self.generation_data.ref],
            within=self.model.G,
        )  # external grids and slack generators
        self.model.gG = pyo.Set(
            initialize=self.generation_data.index[~self.generation_data.ref],
            within=self.model.G,
        )  # generators (not static) not slack
        self.model.D = pyo.Set(initialize=self.demand_set)
        self.model.L = pyo.Set(
            initialize=self.line_data.index[self.line_data.in_service]
        )
        self.model.SHUNT = pyo.Set(initialize=self.shunt_set)
        self.model.LE = pyo.Set(initialize=[1, 2])
        self.model.TRANSF = pyo.Set(
            initialize=self.trafo_data.index[self.trafo_data.in_service]
        )

        # generators, buses, loads linked to each bus b
        self.model.Dbs = pyo.Set(
            within=self.model.B * self.model.D, initialize=self.bus_demand_set
        )  # pyo.Set of demand-bus mapping
        self.model.SHUNTbs = pyo.Set(
            within=self.model.B * self.model.SHUNT,
            initialize=self.bus_shunt_set,
        )  # pyo.Set of shunt-bus mapping
        self.model.Gbs = pyo.Set(
            within=self.model.G * self.model.B,
            initialize=self.generation_data["gen_bus"][self.model.G],
        )
        self.model.sGbs = pyo.Set(
            within=self.model.sG * self.model.B,
            initialize=self.static_generation_data["gen_bus"][self.model.sG],
        )

        # --- pyo.Parameters ---
        # line and trafo matrix
        self.model.A = pyo.Param(
            self.model.L * self.model.LE, initialize=self.bus_line_dict
        )  # bus-line matrix
        self.model.AT = pyo.Param(
            self.model.TRANSF * self.model.LE, initialize=self.bus_trafo_dict
        )  # bus-transformer matrix

        # generation
        self.model.PsG = pyo.Param(
            self.model.sG,
            initialize=self.static_generation_data.p[self.model.sG],
        )
        self.model.PG = pyo.Param(
            self.model.G, initialize=self.generation_data.pg[self.model.G]
        )

        # demand
        self.model.PD = pyo.Param(
            self.model.D, initialize=self.PD_data[self.model.D]
        )

        # shunt
        self.model.GB = pyo.Param(
            self.model.SHUNT,
            within=pyo.Reals,
            initialize=self.GB_data[self.model.SHUNT],
        )  # shunt conductance

        # trafo
        self.model.shift = pyo.Param(
            self.model.TRANSF,
            within=pyo.Reals,
            initialize=self.trafo_data.shift_rad[self.model.TRANSF],
        )  # transformer phase shift in rad

        # external grid voltage angle
        self.model.delta_b0 = pyo.Param(
            self.model.b0,
            within=pyo.Reals,
            initialize=self.bus_data.v_a_rad[self.model.b0],
        )

        # baseMVA of the net
        self.model.baseMVA = pyo.Param(
            within=pyo.NonNegativeReals, initialize=self.baseMVA
        )

        # --- Variables ---
        delta_init = self.bus_data.v_a_rad.fillna(0.0).to_dict()
        self.model.delta = pyo.Var(
            self.model.B,
            domain=pyo.Reals,
            initialize=delta_init,
            bounds=(-pi, pi),
        )  # voltage phase angle at bus b, rad
        self.model.pD = pyo.Var(
            self.model.D, domain=pyo.Reals
        )  # real power demand delivered
        self.model.psG = pyo.Var(
            self.model.sG, domain=pyo.Reals
        )  # real static generator power; the lower bound comes from
        # net.sgen.min_p_mw (OPF) or from the fixed setpoint, and may be
        # negative for a unit that can consume
        self.model.pG = pyo.Var(
            self.model.G, domain=pyo.Reals, initialize=self.model.PG
        )  # real power injection from static generators
        self.model.pLfrom = pyo.Var(
            self.model.L, domain=pyo.Reals
        )  # real power injected at b onto line
        self.model.pLto = pyo.Var(
            self.model.L, domain=pyo.Reals
        )  # real power injected at b' onto line
        self.model.pThv = pyo.Var(
            self.model.TRANSF, domain=pyo.Reals
        )  # real power injected at b onto transformer
        self.model.pTlv = pyo.Var(
            self.model.TRANSF, domain=pyo.Reals
        )  # real power injected at b' onto transformer
        self.model.Tap = pyo.Var(
            self.model.TRANSF,
            domain=pyo.Reals,
            initialize=self.trafo_data.tap[self.model.TRANSF],
        )  # transformer tap ratio on the HV (from) side, pandapower's TAP
        self.model.Tap_lv = pyo.Var(
            self.model.TRANSF, domain=pyo.Reals, initialize=1.0
        )  # transformer ratio on the LV (to) side; 1 unless an LV-side
        # on-load tap changer is made controllable (models/oltc.py)

        # transformer tap ratios: fixed, i.e. constants to the solver
        for t in self.model.TRANSF:
            self.model.Tap[t].fix()
            self.model.Tap_lv[t].fix()

        # --- generator power ---
        for g in self.model.sG:
            self.model.psG[g].fix(self.model.PsG[g])
        for g in self.model.gG:
            self.model.pG[g].fix(self.model.PG[g])

        # --- demand ---
        for d in self.model.D:
            self.model.pD[d].fix(self.model.PD[d])

        # --- reference bus constraint ---
        for b in self.model.b0:
            self.model.delta[b].fix(self.model.delta_b0[b])

    def diagnose(self, level: str = "standard", **options):
        """Work out why this OPF failed, or why its answer looks odd.

        Runs the diagnostic suite over the network, the Pyomo model, the
        solver's verdict and the solution, and reports what it finds in
        terms of the pandapower objects the network is made of rather
        than in terms of Pyomo component names. Both are kept: every
        finding carries the pandapower element *and* the Pyomo component
        behind it.

        Safe to call at any point — before `add_OPF()`, after a failed
        solve, or after a successful one. Checks that cannot run in the
        current state say so in `report.skipped` instead of raising, and
        nothing here modifies the model.

        Args:
            level: `"basic"` runs no solver and no power flow;
                `"standard"` (the default) adds plausibility checks and a
                power-flow cross-check; `"deep"` adds structural and
                conditioning analysis and, for an infeasible model, a
                relaxation that quantifies what would have to give.
            **options: Forwarded to
                `potpourri.diagnostics.runner.diagnose`, e.g.
                `print_report=True` or `tol=1e-8`.

        Returns:
            A `DiagnosticReport`. Print it for the terminal view, or use
            `report.issues`, `report.to_dict()` and
            `report.to_dataframe()` to work with the findings
            programmatically.

        Examples:
            >>> import pandapower as pp
            >>> from potpourri.models.ACOPF_base import ACOPF
            >>> net = pp.networks.simple_four_bus_system()
            >>> opf = ACOPF(net)  # doctest: +SKIP
            >>> report = opf.diagnose(level="basic")  # doctest: +SKIP
            >>> report.ok  # doctest: +SKIP
            True
        """
        # Imported here, not at module scope: the diagnostics package
        # imports from this module, so a top-level import would be a cycle.
        from potpourri.diagnostics.runner import diagnose as _diagnose

        return _diagnose(self, level=level, **options)

    def solve(
        self,
        to_net: bool = True,
        print_solver_output: bool = False,
        solver="ipopt",
        load_solutions: bool = True,
        mip_solver="gurobi",
        max_iter=None,
        time_limit=None,
        init_strategy="rNLP",
        neos_opt="ipopt",
        nlp_solver_args=None,
        relax_integrality: bool = False,
        limits_as_bounds: bool = True,
    ):
        """Solves the optimization model using the specified solver.

        Args:
            to_net (bool): Whether to map results back to the pandapower
                network.
            limits_as_bounds (bool): For IPOPT, hand every active constraint
                of the form `lo <= x <= hi` (voltage and generator limits,
                `v_pyo`, `PG_Constraint`, `QG_pyo`) to the solver as bounds
                of `x` for the duration of the solve, and restore the
                constraints afterwards. The solution is the same; IPOPT
                needs fewer iterations of work per step (about 20 % less
                time on PGLib case9241_pegase). Constraints stay in the
                model with their `active` flags, so `model.v_pyo.deactivate()`
                still works. Ignored for other solvers.
            relax_integrality (bool): A model with free integer variables
                (discrete tap positions, shunt steps, hosting-capacity
                binaries) handed to a continuous-only solver such as IPOPT
                raises `ValueError`, because the solver would silently
                return the continuous relaxation. Pass `True` to request
                that relaxation knowingly; the relaxed variables are
                logged.
            print_solver_output (bool): Whether to print solver output.
            solver (str): The solver to use ('ipopt', 'mindtpy', 'neos',
                'gurobi_direct_minlp', etc.). Use 'gurobi_direct_minlp' to
                send the model — including the polar-form sin/cos power flow
                and any integer variables — straight to Gurobi's global
                spatial branch-and-bound. Requires Pyomo >= 6.10 and
                gurobipy >= 12.
            load_solutions (bool): Whether to load solutions into the model
                after solving.
            mip_solver (str): The mixed-integer programming solver for
                'mindtpy'.
            max_iter (int, optional): Maximum iterations for the solver.
                Mapped to Gurobi's 'IterationLimit' for 'gurobi*' solvers.
            time_limit (float, optional): Wall-clock limit for the solver in
                seconds. IPOPT receives it as ``max_wall_time`` (IPOPT 3.14
                or newer), 'gurobi*' as ``TimeLimit`` and 'mindtpy' as its
                ``time_limit``. ``None`` (the default) sets no limit for
                IPOPT; 'gurobi*' and 'mindtpy' then keep their previous
                default of 600 s. Other solvers ignore it.
            init_strategy (str): Initialization strategy for 'mindtpy'.
            neos_opt (str): Solver to use with NEOS.
            nlp_solver_args (dict, optional): Extra keyword arguments forwarded
                to the NLP sub-solver when using 'mindtpy' (e.g.
                ``{"max_iter": 10000}`` to raise IPOPT's iteration cap).

        Raises:
            ValueError: If solver settings are invalid or the solver fails,
                or if an energised island (a bus with in-service elements)
                has no reference bus.

        Note:
            If the solver does not end with an optimal termination
            (infeasible, iteration or time limit), `solve()` still returns
            the solver results and raises nothing, but it emits a
            `UserWarning` and, for `to_net=True`, sets every numeric value
            of `net.res_*` to NaN, so results of the base case or of an
            earlier solve cannot be mistaken for the new dispatch. The
            variable values on `self.model` are the solver's last iterate
            and are **not** a valid dispatch. `validate_solution()` reports
            the state as FAIL or INCOMPLETE.
        """
        # Withdraw the evidence of the previous solve before anything can
        # raise, so a failing attempt cannot inherit an earlier success.
        begin_solve_attempt(
            self, solver, load_solutions, relax_integrality, to_net
        )
        check_ipopt_environment_before_first_solve(solver)
        logger.info(
            "Solving model '{}' with solver '{}'", self.model.name, solver
        )
        check_energised_islands_have_reference(self)
        check_integrality_support(
            self.model, solver, relax_integrality, neos_opt=neos_opt
        )

        if solver == "mindtpy":
            optimizer = pyo.SolverFactory(solver)
            if not max_iter:
                max_iter = 50

            if mip_solver == "gurobi":
                mip_solver = "gurobi_persistent"

            logger.debug(
                "mindtpy: mip_solver={}, nlp_solver=ipopt, "
                "max_iter={}, init_strategy={}",
                mip_solver,
                max_iter,
                init_strategy,
            )
            try:
                self.results = optimizer.solve(
                    self.model,
                    mip_solver=mip_solver,
                    nlp_solver="ipopt",
                    nlp_solver_args=nlp_solver_args or {},
                    tee=print_solver_output,
                    iteration_limit=max_iter,
                    time_limit=600 if time_limit is None else time_limit,
                    init_strategy=init_strategy,
                )
            except ValueError as err:
                logger.error("mindtpy solver error: {}", err)

        elif solver == "neos":
            logger.info("Submitting model to NEOS server (opt={})", neos_opt)
            solver_manager = pyo.SolverManagerFactory("neos")
            self.results = solver_manager.solve(
                self.model, opt=neos_opt, tee=True
            )
        else:
            optimizer = pyo.SolverFactory(solver)

            if solver.startswith("gurobi"):
                # Gurobi uses its own option names; 'max_iter' is IPOPT's and
                # raises GurobiError("Unknown parameter"). A time limit matters
                # here because 'gurobi_direct_minlp' runs a global spatial
                # branch-and-bound that is otherwise unbounded on a nonconvex
                # AC OPF.
                if max_iter:
                    optimizer.options["IterationLimit"] = max_iter
                    logger.debug("Gurobi IterationLimit set to {}", max_iter)
                gurobi_time_limit = 600 if time_limit is None else time_limit
                if gurobi_time_limit:
                    optimizer.options["TimeLimit"] = gurobi_time_limit
                    logger.debug(
                        "Gurobi TimeLimit set to {} s", gurobi_time_limit
                    )
            else:
                if max_iter:
                    optimizer.options["max_iter"] = max_iter
                    logger.debug("Solver max_iter set to {}", max_iter)
                if time_limit is not None and solver.startswith("ipopt"):
                    # IPOPT's wall-clock cap (3.14+). Its CPU-time cap would
                    # let a solve that shares the host with others run far
                    # beyond the requested wall time.
                    optimizer.options["max_wall_time"] = float(time_limit)
                    logger.debug("IPOPT max_wall_time set to {} s", time_limit)

            with (
                limits_as_bounds_for_solve(self.model)
                if limits_as_bounds and solver.startswith("ipopt")
                else nullcontext()
            ):
                self.results = optimizer.solve(
                    self.model,
                    load_solutions=load_solutions,
                    tee=print_solver_output,
                )

        finish_solve_attempt(self, getattr(self, "results", None))

        # Only the termination check is guarded: a result object without a
        # solver status is a solver-interface problem, not a modelling one.
        # The mapping call below must NOT be inside the guard — an
        # AttributeError raised while writing net.res_* would otherwise be
        # logged and swallowed, leaving the base-case power flow in place and
        # reporting success.
        try:
            optimal = pyo.check_optimal_termination(self.results)
        except AttributeError as err:
            logger.error("Could not check termination condition: {}", err)
            return self.results

        if optimal:
            logger.info(
                "Optimal solution found for model '{}'", self.model.name
            )
            if to_net:
                pyo_sol_to_net_res(self.net, self.model)
                record_export(self, None)
                logger.debug("Solution mapped to net.res_*")
        else:
            handle_non_optimal_termination(
                self.net, self.results, to_net, self.model.name
            )

        return self.results

    def validate_solution(
        self,
        *,
        level="physical",
        reference_steps=None,
        tolerances=None,
        max_issues=100,
    ):
        """Validate the current solution of this model object.

        Explicit and free of side effects: no solve, no `map_to_net`, no
        change of any value; a power flow runs only for
        `level="reference"`. A PASS is not an optimality certificate. See
        [`validate_solution`][potpourri.validation.core.validate_solution]
        for the levels and the status rules.

        Args:
            level: `"model"`, `"physical"` (default) or `"reference"`.
            reference_steps: Must be None for a single-period model.
            tolerances: A `ValidationTolerances`; None for the defaults.
            max_issues: Number of detailed findings to keep.

        Returns:
            A `ValidationReport`.
        """
        return validate_solution(
            self,
            level=level,
            reference_steps=reference_steps,
            tolerances=tolerances,
            max_issues=max_issues,
        )

    def change_vals(self, key, value):
        """Set all indices of a named Pyomo component to value."""
        component = self.model.component(key)
        if not component:
            logger.warning(
                "Model '{}' has no component '{}'", self.model.name, key
            )
            return
        try:
            for index in component:
                component[index] = value
        except TypeError as err:
            logger.error("change_vals failed for component '{}': {}", key, err)

    def fix_vars(self, key, value=None):
        """Fix every index of a named variable, optionally to a value.

        A fixed Pyomo variable is removed from the optimization: it
        becomes a constant at its current (or given) value. Missing
        components are logged and ignored rather than raising, so a
        caller can fix a variable that only some formulations define.

        Args:
            key: Component name on `self.model`, e.g. `"qsG"`.
            value: Value to fix every index to. `None` (the default)
                freezes each index at whatever it currently holds.

        Returns:
            None. Mutates `self.model` in place.
        """
        component = self.model.component(key)
        if not component:
            logger.warning(
                "Model '{}' has no component '{}'", self.model.name, key
            )
            return
        try:
            for index in component:
                if value is not None:
                    component[index].fix(value)
                else:
                    component[index].fix()
            logger.debug(
                "Fixed variable '{}' in model '{}'", key, self.model.name
            )
        except AttributeError as err:
            logger.error("fix_vars failed for component '{}': {}", key, err)

    def unfix_vars(self, key, value=None):
        """Free every index of a named variable, optionally reseating it.

        The inverse of `fix_vars`. When `value` is given it is assigned
        *after* unfixing, so it acts as a fresh starting point for the
        solver rather than as a bound. Missing components are logged
        and ignored.

        Args:
            key: Component name on `self.model`, e.g. `"qsG"`.
            value: Starting value to assign after unfixing. `None`
                (the default) leaves the current value in place.

        Returns:
            None. Mutates `self.model` in place.
        """
        component = self.model.component(key)
        if not component:
            logger.warning(
                "Model '{}' has no component '{}'", self.model.name, key
            )
            return
        try:
            for index in component:
                component[index].unfix()
                if value is not None:
                    component[index] = value
            logger.debug(
                "Unfixed variable '{}' in model '{}'", key, self.model.name
            )
        except AttributeError as err:
            logger.error("unfix_vars failed for component '{}': {}", key, err)

    def add_storage(self):
        """Add storage parameters, variables, and constraints.

        STOR set and STOR_bus param are already initialised in
        :meth:`create_model`. Assumes ``net.storage`` has: ``sn_mva``,
        ``p_mw``, ``scaling``, ``max_e_mwh``, ``efficiency_percent`` (0–100),
        ``soc_percent`` (0–100).

        Modelling notes (D12 in the formulation audit):

        * **Symmetric round-trip efficiency**: charge gain and discharge loss
          share the same parameter, modelled as ``η·Pchg − Pdis/η``. This
          corresponds to ``η_chg = η_dis = √η_roundtrip``. PowerModels.jl
          supports independent charge/discharge efficiencies; this model
          does not.
        * **Convex relaxation of complementarity**: the true
          no-simultaneous-charge-discharge constraint ``Pchg·Pdis = 0`` is
          relaxed to ``Pchg + Pdis ≤ Pmax``. This is *stricter* than
          independent ``Pchg, Pdis ∈ [0, Pmax]`` bounds (no double-use of
          the inverter), but *looser* than complementarity (the optimiser
          can still split a small amount of power between both legs to skim
          the round-trip loss). For exact behaviour, use a MILP with a
          binary direction variable or set ``η = 1``.
        * **Single-period energy balance**: the SOC update uses the
          time-step ``STOR_dt`` (15 min by default) and the initial SOC
          ``SOC0``; this is a single-shot snapshot, not a multi-period
          balance.
        """
        if "soc_percent" not in self.net.storage.columns:
            self.net.storage["soc_percent"] = 50.0
        else:
            self.net.storage["soc_percent"] = self.net.storage[
                "soc_percent"
            ].fillna(50.0)

        self.storage_data = copy.deepcopy(
            self.net.storage.loc[self.net.storage.in_service]
        )
        stor_idx = self.storage_data.index.tolist()

        # --- Parameters ---
        self.model.STOR_Pmax = pyo.Param(
            self.model.STOR,
            initialize=(
                (self.storage_data.sn_mva * self.storage_data.scaling)
                / self.baseMVA
            ).to_dict(),
        )
        self.model.STOR_P0 = pyo.Param(
            self.model.STOR,
            initialize=(
                (self.storage_data.p_mw * self.storage_data.scaling)
                / self.baseMVA
            ).to_dict(),
        )
        self.model.STOR_Emax = pyo.Param(
            self.model.STOR,
            initialize=(self.storage_data.max_e_mwh / self.baseMVA).to_dict(),
        )
        # efficiency as fraction (pandapower stores 0–100)
        self.model.STOR_eff = pyo.Param(
            self.model.STOR,
            initialize=(
                self.storage_data.efficiency_percent / 100.0
            ).to_dict(),
        )
        # initial SOC as fraction 0–1 (pandapower stores 0–100 in soc_percent)
        self.model.STOR_SOC0 = pyo.Param(
            self.model.STOR,
            initialize=(self.storage_data.soc_percent / 100.0).to_dict(),
        )
        self.model.STOR_dt = pyo.Param(
            within=pyo.NonNegativeReals, initialize=0.25
        )
        self.model.STOR_SOCmin = pyo.Param(
            self.model.STOR, initialize={s: 0.0 for s in stor_idx}
        )
        self.model.STOR_SOCmax = pyo.Param(
            self.model.STOR, initialize={s: 1.0 for s in stor_idx}
        )

        # --- Variables ---
        self.model.STOR_Pchg = pyo.Var(
            self.model.STOR, domain=pyo.NonNegativeReals
        )
        self.model.STOR_Pdis = pyo.Var(
            self.model.STOR, domain=pyo.NonNegativeReals
        )
        self.model.STOR_SOC = pyo.Var(
            self.model.STOR, domain=pyo.NonNegativeReals
        )
        self.model.qSTOR = pyo.Var(self.model.STOR, domain=pyo.Reals)

        # pSTOR = Pchg - Pdis; negative when discharging → KCL sign: -pSTOR > 0
        @self.model.Expression(self.model.STOR)
        def pSTOR(model, s):
            """Net active power drawn by storage `s`.

            $p^{stor} = P_{chg} - P_{dis}$, so the sign follows pandapower's
            **load** convention: positive while charging (consuming), negative
            while discharging. That is why the nodal balance subtracts `pSTOR`
            on the generation side.

            This is a Pyomo `Expression`, not a `Var`: it has no domain of its
            own and carries no constraint.

            Args:
                model: The Pyomo model being built.
                s: Storage index from `model.STOR`.

            Returns:
                A Pyomo expression in `STOR_Pchg` and `STOR_Pdis` (p.u.).
            """
            return model.STOR_Pchg[s] - model.STOR_Pdis[s]

        # --- Constraints ---
        @self.model.Constraint(self.model.STOR)
        def stor_chg_limit(model, s):
            r"""Cap the charging power of storage `s`.

            Args:
                model: The Pyomo model being built.
                s: Storage index from `model.STOR`.

            Returns:
                A Pyomo inequality, $P_{chg} \le P_{max}$ (p.u.).
            """
            return model.STOR_Pchg[s] <= model.STOR_Pmax[s]

        @self.model.Constraint(self.model.STOR)
        def stor_dis_limit(model, s):
            r"""Cap the discharging power of storage `s`.

            Args:
                model: The Pyomo model being built.
                s: Storage index from `model.STOR`.

            Returns:
                A Pyomo inequality, $P_{dis} \le P_{max}$ (p.u.).
            """
            return model.STOR_Pdis[s] <= model.STOR_Pmax[s]

        # SOC update: single-period energy balance; eff is a fraction (0–1)
        @self.model.Constraint(self.model.STOR)
        def stor_soc_update(model, s):
            r"""State-of-charge balance for storage `s` over one step.

            $$SOC = SOC_0 + \frac{\Delta t\,
            (\eta P_{chg} - P_{dis} / \eta)}{E_{max}}$$

            Points worth noting:

            * **One-way efficiency.** $\eta$ multiplies the charge and divides
            the discharge, so a full cycle returns $\eta^2$ -- the round-trip
            efficiency is the square of this parameter, not the parameter. *
            **Units.** $SOC$ is a fraction in $[0, 1]$ (pandapower stores
            percent, converted on the way in), powers are p.u. and $\Delta t$
            is in hours, so the quotient is dimensionless. * **Single period.**
            There is exactly one step here, from the fixed `STOR_SOC0`.
            Time-coupled storage across a horizon lives in
            `potpourri.technologies.battery` instead.

            Args:
                model: The Pyomo model being built.
                s: Storage index from `model.STOR`.

            Returns:
                A Pyomo equality expression.
            """
            return model.STOR_SOC[s] == (
                model.STOR_SOC0[s]
                + model.STOR_dt
                * (
                    model.STOR_eff[s] * model.STOR_Pchg[s]
                    - model.STOR_Pdis[s] / model.STOR_eff[s]
                )
                / model.STOR_Emax[s]
            )

        @self.model.Constraint(self.model.STOR)
        def stor_soc_bounds(model, s):
            """Keep the state of charge of storage `s` within its band.

            Args:
                model: The Pyomo model being built.
                s: Storage index from `model.STOR`.

            Returns:
                The Pyomo ranged 3-tuple `(SOCmin, SOC, SOCmax)`, both bounds
                being fractions in $[0, 1]$.
            """
            return (
                model.STOR_SOCmin[s],
                model.STOR_SOC[s],
                model.STOR_SOCmax[s],
            )

        # Convex relaxation of no-simultaneous-charge-discharge
        @self.model.Constraint(self.model.STOR)
        def stor_no_simul(model, s):
            r"""Discourage simultaneous charging and discharging of `s`.

            $P_{chg} + P_{dis} \le P_{max}$ is the convex relaxation of the
            disjunction "charge **or** discharge". It is not equivalent: a
            solver may still split the rating between both directions, which
            wastes energy through the efficiencies and can therefore look
            attractive if the objective rewards losses. Enforcing the real
            condition needs a binary and turns the problem into a MINLP, which
            this model deliberately avoids.

            Args:
                model: The Pyomo model being built.
                s: Storage index from `model.STOR`.

            Returns:
                A Pyomo inequality expression.
            """
            return (
                model.STOR_Pchg[s] + model.STOR_Pdis[s] <= model.STOR_Pmax[s]
            )

        # Inverter apparent power limit
        @self.model.Constraint(self.model.STOR)
        def stor_inverter_cap(model, s):
            r"""Converter apparent-power limit for storage `s`.

            $(P_{chg} - P_{dis})^2 + q^2 \le P_{max}^2$: active and reactive
            power share one rating, so reactive support costs active headroom.

            Args:
                model: The Pyomo model being built.
                s: Storage index from `model.STOR`.

            Returns:
                A Pyomo inequality expression.
            """
            return (
                model.pSTOR[s] ** 2 + model.qSTOR[s] ** 2
                <= model.STOR_Pmax[s] ** 2
            )


_BR_B = 4  # pandapower/MATPOWER idx_brch.BR_B
_BR_G = 23  # pandapower idx_brch.BR_G (no MATPOWER counterpart)


def shunt_rated_voltage_factor(net):
    """Return the rated-voltage factor of every shunt, `(V_bus,n / vn_kv)**2`.

    A pandapower shunt is defined by the power `p_mw` / `q_mvar` it takes
    per step at its own rated voltage `vn_kv`. Connected to a bus with a
    different nominal voltage `V_bus,n` it takes
    `step * (p + j q) * (V_bus,n / vn_kv)**2 * v**2` at the per-unit bus
    voltage `v`. This function returns the constant factor in front of
    `v**2`, which the model multiplies into the shunt conductance and
    susceptance data.

    Args:
        net: pandapower network with `shunt` and `bus` tables.

    Returns:
        `pandas.Series` of dimensionless factors indexed like `net.shunt`.
        A shunt without a `vn_kv` (missing column, NaN or non-positive)
        gets 1.0, i.e. it is taken to be rated at its bus voltage.
    """
    factors = []
    has_rated_voltage = "vn_kv" in net.shunt.columns
    for shunt_label in net.shunt.index:
        factor = 1.0
        if has_rated_voltage:
            rated_voltage_kv = net.shunt.at[shunt_label, "vn_kv"]
            if not pd.isna(rated_voltage_kv) and rated_voltage_kv > 0.0:
                bus_label = net.shunt.at[shunt_label, "bus"]
                bus_voltage_kv = float(net.bus.at[bus_label, "vn_kv"])
                factor = (bus_voltage_kv / float(rated_voltage_kv)) ** 2
        factors.append(factor)
    return pd.Series(factors, index=net.shunt.index, dtype=float)


#: Optional boolean column of ``net.trafo``. ``True`` marks a transformer
#: whose magnetising branch is *capacitive* (MATPOWER ``BR_B > 0``).
#: pandapower cannot represent that: it derives the magnetising
#: susceptance from the absolute
#: value of ``i0_percent`` and always makes it inductive. The PGLib loader
#: sets the flag and `branch_charging_admittance` flips the sign again.
CAPACITIVE_MAGNETISING_COLUMN = "capacitive_magnetising"


def branch_charging_admittance(branch, net=None):
    """Complex charging admittance ``g_c + j·b_c`` of every ppc branch.

    pandapower stores the susceptance in column ``BR_B`` and, unlike
    MATPOWER, the conductance (transformer iron losses) in ``BR_G``. A ppc
    array without that column yields a purely imaginary result.

    Args:
        branch: ``net._ppc["branch"]`` array.
        net: Optional pandapower network the array belongs to. When given
            and ``net.trafo`` carries the boolean column
            `CAPACITIVE_MAGNETISING_COLUMN`, the susceptance of every
            flagged transformer is made capacitive (positive), which is the
            sign MATPOWER's ``BR_B`` had in the source file. Without the
            column the result is unchanged.

    Returns:
        Complex numpy array of length ``n_branch``; per-unit on the system
        base, positive imaginary part = capacitive.
    """
    b_c = branch[:, _BR_B].real.astype(float)
    if branch.shape[1] > _BR_G:
        g_c = np.nan_to_num(branch[:, _BR_G].real.astype(float))
    else:
        g_c = np.zeros_like(b_c)
    if net is not None:
        _make_flagged_transformer_charging_capacitive(net, b_c)
    return g_c + 1j * b_c


def _make_flagged_transformer_charging_capacitive(net, susceptance_pu):
    """Set the sign of the flagged transformers' susceptance to capacitive.

    Args:
        net: pandapower network whose ``_ppc`` the susceptance belongs to.
        susceptance_pu: Per-ppc-branch susceptance in p.u.; modified in
            place. A flagged transformer's entry becomes ``+abs(value)``.
    """
    trafo_table = net.trafo
    if trafo_table.empty:
        return
    if CAPACITIVE_MAGNETISING_COLUMN not in trafo_table.columns:
        return
    flags = trafo_table[CAPACITIVE_MAGNETISING_COLUMN].fillna(False)
    branch_lookup = net._pd2ppc_lookups.get("branch", {})
    trafo_start = len(net.line)
    trafo_end = trafo_start + len(trafo_table)
    first_row, last_row = branch_lookup.get("trafo", (trafo_start, trafo_end))
    for position in range(len(trafo_table)):
        if not bool(flags.iloc[position]):
            continue
        row = int(first_row) + position
        susceptance_pu[row] = abs(susceptance_pu[row])


_ELEMENT_BUS_COLUMNS = {
    "line": ("from_bus", "to_bus"),
    "trafo": ("hv_bus", "lv_bus"),
    "trafo3w": ("hv_bus", "mv_bus", "lv_bus"),
    "impedance": ("from_bus", "to_bus"),
    "dcline": ("from_bus", "to_bus"),
    "load": ("bus",),
    "sgen": ("bus",),
    "gen": ("bus",),
    "ext_grid": ("bus",),
    "shunt": ("bus",),
    "storage": ("bus",),
    "ward": ("bus",),
    "xward": ("bus",),
    "motor": ("bus",),
    "asymmetric_load": ("bus",),
    "asymmetric_sgen": ("bus",),
}


def preprocess_grid(grid):
    """Merge zero-impedance bus-bus switches; drop fully orphan buses.

    Updates every element table that carries a bus reference (lines, trafos,
    trafo3w, impedance, dcline, load, sgen, gen, ext_grid, shunt, storage,
    ward/xward, motor, asymmetric loads/sgens) when remapping bus ids, so
    shunt-only / storage-only / trafo-only buses stay consistent after the
    merge. The "referenced buses" computation also includes those tables, so
    a bus that is only connected via, e.g., a shunt or a transformer terminal
    is no longer silently dropped before ``create_continuous_bus_index``.
    """
    grid = copy.deepcopy(grid)
    original_buses = list(grid.bus.index)

    def _present(name):
        """Whether `grid` has a non-empty table of this name.

        Args:
            name: pandapower table name, e.g. `"switch"`.

        Returns:
            True if the table exists and holds at least one row.
        """
        return name in grid and hasattr(grid[name], "loc") and len(grid[name])

    # Merge the buses joined by closed zero-impedance bus-bus switches across
    # every bus-referencing table.  Chains (A–B, B–C) are resolved through
    # ``alias`` so a bus that was already merged away is never used as the
    # surviving bus.  A missing / NaN ``z_ohm`` counts as zero, matching
    # pandapower's own treatment of such switches.
    alias: dict[int, int] = {}

    def _resolve(bus):
        """Follow a bus through the fusion map to its surviving bus.

        Bus-bus switches are merged by rewriting every reference to point at
        one representative bus. The map can chain (a fused to b, b fused to c),
        so this walks it to the end rather than taking one step.

        Args:
            bus: Original pandapower bus index.

        Returns:
            The index of the bus that survives the merge.
        """
        while bus in alias:
            bus = alias[bus]
        return bus

    if _present("switch"):
        z_ohm = (
            grid.switch["z_ohm"]
            if "z_ohm" in grid.switch.columns
            else pd.Series(0.0, index=grid.switch.index)
        )
        merge_rows = grid.switch.index[
            grid.switch["closed"].astype(bool)
            & (grid.switch["et"] == "b")
            & (z_ohm.fillna(0.0).astype(float) == 0.0)
        ]
    else:
        merge_rows = []
    for sw_idx in list(merge_rows):
        sw = grid.switch.loc[sw_idx]
        keep_bus = _resolve(int(sw["bus"]))
        remove_bus = _resolve(int(sw["element"]))
        grid.switch.drop(sw_idx, inplace=True)
        if keep_bus == remove_bus:
            continue
        for name, cols in _ELEMENT_BUS_COLUMNS.items():
            if not _present(name):
                continue
            table = grid[name]
            for col in cols:
                if col in table.columns:
                    mask = table[col] == remove_bus
                    if mask.any():
                        table.loc[mask, col] = keep_bus
        # Switches sitting on the removed bus (line / trafo switches, and
        # the bus side of any other bus-bus switch) must follow the merge;
        # otherwise a normally-open tie switch no longer refers to an
        # endpoint of its branch.  Bus measurements likewise.
        if _present("switch"):
            sw_tbl = grid.switch
            sw_tbl.loc[sw_tbl["bus"] == remove_bus, "bus"] = keep_bus
            bb_el = (sw_tbl["et"] == "b") & (sw_tbl["element"] == remove_bus)
            sw_tbl.loc[bb_el, "element"] = keep_bus
        if _present("measurement") and "element_type" in grid.measurement:
            meas = grid.measurement
            m_mask = (meas["element_type"] == "bus") & (
                meas["element"] == remove_bus
            )
            meas.loc[m_mask, "element"] = keep_bus
        # The surviving node inherits the tightest voltage band of the pair.
        for col, agg in (("max_vm_pu", min), ("min_vm_pu", max)):
            if col in grid.bus.columns and remove_bus in grid.bus.index:
                vals = grid.bus.loc[[keep_bus, remove_bus], col].dropna()
                if len(vals):
                    grid.bus.at[keep_bus, col] = agg(vals)
        # Drop the merged-away bus: pandapower moves orphan buses to the end
        # of its internal numbering, which is how a bus left behind here
        # once shifted the ppc numbering of every later bus.
        if remove_bus in grid.bus.index:
            grid.bus.drop(remove_bus, inplace=True)
        alias[remove_bus] = keep_bus

    # Remove self-loop branches/transformers created by the merge.
    if _present("line"):
        self_loop = grid.line.index[
            grid.line["from_bus"] == grid.line["to_bus"]
        ]
        grid.line.drop(self_loop, inplace=True)
    if _present("trafo"):
        self_loop_t = grid.trafo.index[
            grid.trafo["hv_bus"] == grid.trafo["lv_bus"]
        ]
        grid.trafo.drop(self_loop_t, inplace=True)

    for key in list(grid.keys()):
        if key.startswith("res_") and hasattr(grid[key], "drop"):
            grid[key].drop(grid[key].index, inplace=True)
    if "bus_geodata" in grid and len(grid["bus_geodata"]):
        grid["bus_geodata"] = grid["bus_geodata"].loc[
            grid["bus_geodata"].index.intersection(grid.bus.index)
        ]
    # Drop remaining bus-bus switches before reindexing — open bus-bus switches
    # can reference buses that no longer exist in the topology after merging
    # closed ones, causing a KeyError in create_continuous_bus_index.
    if _present("switch"):
        bb = grid.switch.index[grid.switch["et"] == "b"]
        grid.switch.drop(bb, inplace=True)
    renumber = create_continuous_bus_index(grid, start=0)

    # Record where every bus of the *caller's* network ended up. Both steps
    # above move bus indices -- merging drops the fused-away bus, and the
    # reindex renumbers what is left to 0..n-1 -- so `grid.bus.index` no
    # longer means what the caller's `net.bus.index` means. Diagnostics have
    # to name the network the user handed in, not this internal copy, and
    # without this map that is guesswork. Stored on the grid so it survives
    # the deep copies the models take.
    grid[BUS_ORIGIN_KEY] = {
        int(original): int(renumber[_resolve(original)])
        for original in original_buses
        if _resolve(original) in renumber
    }

    return grid
