# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Hosting-capacity AC OPF for siting wind generation.

Hosting Capacity AC OPF model for sizing wind generation in distribution
grids.
"""

import copy

import numpy as np
import pandas as pd
import pyomo.environ as pyo
from potpourri.models.ACOPF_base import ACOPF
from potpourri.technologies.q_control import (
    DEFAULT_GRID_CODE,
    hosting_capacity_q_bounds,
    hosting_capacity_qu_lines,
)
import pandapower as pp

# Default Q/P shelves of the simplified hosting-capacity check: the widest
# capacitive and inductive value of the default grid code (VDE-AR-N 4120),
# +0.484322 / -0.410775. The Q(U) lines come from the same code, see
# potpourri.technologies.q_control.hosting_capacity_qu_lines.
_DEFAULT_HC_Q_MAX, _DEFAULT_HC_Q_MIN = hosting_capacity_q_bounds(
    DEFAULT_GRID_CODE
)


class HC_ACOPF(ACOPF):
    """Hosting Capacity AC OPF for wind generation integration studies.

    Extends ACOPF with binary variables y[w] ∈ {0, 1} indicating whether each
    wind generator is active. The default objective maximises total wind
    generation minus network losses.

    If net.sgen has no 'wind_hc' column, candidate wind generators are
    automatically placed at every bus that is not an external grid bus.

    Args:
        net: A pandapower network. Wind candidates identified via sgen.wind_hc.
    """

    def __init__(self, net):
        net = copy.deepcopy(net)
        if "wind_hc" not in net.sgen:
            buses_excl_extGrids = net.bus.loc[
                ~net.bus.index.isin(net.ext_grid.bus)
            ].index
            pp.create_sgens(net, buses_excl_extGrids, p_mw=0, wind_hc=True)
        wh = net.sgen["wind_hc"]
        net.sgen["wind_hc"] = wh.where(wh.notna(), False).astype(bool)

        super().__init__(net)

    def _calc_opf_parameters(
        self,
        SWmax: float = 10_000.0,
        SWmin: float = 0.0,
        qp_max: float = _DEFAULT_HC_Q_MAX,
        qp_min: float = _DEFAULT_HC_Q_MIN,
    ):
        """Compute HC-OPF limit data from the network.

        Extends ACOPF._calc_opf_parameters() with apparent-power bounds and
        Q-curve slopes for HC wind generators (VDE-AR-N 4120 grid code).

        Args:
            SWmax: Maximum apparent power per wind generator (MVA).
            SWmin: Minimum apparent power per active wind generator (MVA).
            qp_max: Maximum Q/P ratio (capacitive) for the simplified HC
                Q-P constraint.  Default: 0.484322, the widest capacitive
                variant of VDE-AR-N 4120.
            qp_min: Minimum Q/P ratio (inductive) for the simplified HC
                Q-P constraint.  Default: -0.410775, the widest inductive
                variant of VDE-AR-N 4120.
        """
        super()._calc_opf_parameters()

        if "windpot_p_mw" in self.net.bus:
            self.static_generation_data["windpot"] = self.net.bus.windpot_p_mw[
                self.net.sgen.bus.values
            ].values

        wind_hc_set = np.arange(len(self.net.sgen))[
            self.net.sgen.wind_hc & self.net.sgen.in_service
        ]
        self.SWmax_data = pd.Series(SWmax / self.baseMVA, wind_hc_set)
        self.SWmin_data = pd.Series(SWmin / self.baseMVA, wind_hc_set)

        self.qp_max = qp_max
        self.qp_min = qp_min

        # Q(U) lines through the ramps of the widest grid-code variants
        # (see hosting_capacity_qu_lines for the derivation).
        lines = hosting_capacity_qu_lines(DEFAULT_GRID_CODE)
        self.m_qu_max = lines.upper_slope_per_pu
        self.qu_max = lines.upper_intercept
        self.m_qu_min = lines.lower_slope_per_pu
        self.qu_min = lines.lower_intercept

    def add_OPF(self, **kwargs):
        """Attach HC-OPF variables and constraints to self.model.

        Extends ACOPF.add_OPF() with binary variable y[w], apparent power
        envelope (SWmin·y ≤ S² ≤ SWmax·y), Q-P bounds (variant 1), Q-U bounds
        from the grid-code voltage characteristic, an optional real power cap
        from net.bus.windpot_p_mw, and a default objective maximising wind
        generation minus network losses.

        Args:
            **kwargs: Forwarded to ACOPF.add_OPF().
        """
        super().add_OPF(**kwargs)

        self.model.name = "HC_ACOPF"

        self.model.SWmax = pyo.Param(
            self.model.WIND_HC,
            initialize=self.SWmax_data[self.model.WIND_HC],
            mutable=True,
        )
        self.model.SWmin = pyo.Param(
            self.model.WIND_HC,
            initialize=self.SWmin_data[self.model.WIND_HC],
            mutable=True,
        )

        if "windpot_p_mw" in self.net.bus:
            self.model.pWmax = pyo.Param(
                self.model.WIND_HC,
                initialize=self.static_generation_data["windpot"][
                    self.model.WIND_HC
                ],
                mutable=True,
            )

        self.model.y = pyo.Var(
            self.model.WIND_HC, domain=pyo.Binary, initialize=1.0
        )

        @self.model.Objective(sense=pyo.maximize)
        def obj(model):
            r"""Wind infeed minus network losses.

            $\sum_w p_w - \sum_l (p^{from}_l + p^{to}_l) - \sum_t (p^{hv}_t +
            p^{lv}_t)$. Each branch's two end injections sum to that branch's
            loss, so subtracting them from the infeed leaves the power that
            actually reaches the rest of the system. Maximised, so the
            objective rewards hosting capacity and penalises the losses needed
            to carry it.

            Args:
                model: The Pyomo model being built.

            Returns:
                A Pyomo expression to maximise.
            """
            return (
                sum(model.psG[w] for w in model.WIND_HC)
                - sum(model.pLfrom[l] + model.pLto[l] for l in model.L)
                - sum(model.pThv[t] + model.pTlv[t] for t in model.TRANSF)
            )

        @self.model.Constraint(self.model.WIND_HC)
        def SW_max_constraint(model, w):
            r"""Upper apparent-power limit of candidate wind unit `w`.

            $p^2 + q^2 \le S_{max}^2 y_w$ with $y_w$ binary: when the unit is
            not selected ($y_w = 0$) the right-hand side collapses to zero and
            forces both powers to zero. This is what makes the hosting-capacity
            model a **MINLP** rather than an NLP.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return (
                model.psG[w] ** 2 + model.qsG[w] ** 2
                <= model.SWmax[w] ** 2 * model.y[w]
            )

        @self.model.Constraint(self.model.WIND_HC)
        def SW_p_gate_max(model, w):
            r"""Linear active-power gate $p \le S_{max} y_w$ of candidate `w`.

            Implied by `SW_max_constraint`, but the quadratic form is
            degenerate at $y_w = 0$ (its gradient vanishes), so an
            interior-point solver may leave about $10^{-4}$ p.u. of "ghost"
            power at a deselected site, which the objective then counts as
            hosted. The linear gate forces exactly zero.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return model.psG[w] <= model.SWmax[w] * model.y[w]

        @self.model.Constraint(self.model.WIND_HC)
        def SW_p_gate_min(model, w):
            r"""Linear gate $p \ge -S_{max} y_w$, see `SW_p_gate_max`.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return model.psG[w] >= -model.SWmax[w] * model.y[w]

        @self.model.Constraint(self.model.WIND_HC)
        def SW_q_gate_max(model, w):
            r"""Linear gate $q \le S_{max} y_w$, see `SW_p_gate_max`.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return model.qsG[w] <= model.SWmax[w] * model.y[w]

        @self.model.Constraint(self.model.WIND_HC)
        def SW_q_gate_min(model, w):
            r"""Linear gate $q \ge -S_{max} y_w$, see `SW_p_gate_max`.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return model.qsG[w] >= -model.SWmax[w] * model.y[w]

        @self.model.Constraint(self.model.WIND_HC)
        def SW_min_constraint(model, w):
            r"""Lower apparent-power limit of candidate wind unit `w`.

            $p^2 + q^2 \ge S_{min}^2 y_w$: a selected unit must run at or above
            a minimum size, while $y_w = 0$ makes the bound vacuous. Together
            with `SW_max_constraint` this is a semi-continuous sizing.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return (
                model.psG[w] ** 2 + model.qsG[w] ** 2
                >= model.SWmin[w] ** 2 * model.y[w]
            )

        # --- generator power ---
        for w in self.model.WIND_HC:
            self.model.psG[w].unfix()
            self.model.qsG[w].unfix()

        # HC Q-P bounds (VDE-AR-N 4120; configurable via qp_min / qp_max)
        @self.model.Constraint(self.model.WIND_HC)
        def QW_min_constraint(model, w):
            r"""Lower Q(P) bound for candidate `w`.

            $q \ge \underline{m} \, p$, the simplified straight-line form of
            the grid-code Q(P) envelope used for hosting capacity (slope from
            `qp_min`).

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return model.qsG[w] >= self.qp_min * model.psG[w]

        @self.model.Constraint(self.model.WIND_HC)
        def QW_max_constraint(model, w):
            r"""Upper Q(P) bound for candidate `w`.

            $q \le \overline{m} \, p$, the mirror of `QW_min_constraint`.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression.
            """
            return model.qsG[w] <= self.qp_max * model.psG[w]

        hc_sGbs_lookup = {g: b for (g, b) in self.model.sGbs}

        @self.model.Constraint(self.model.WIND_HC)
        def QU_min_hc_constraint(model, w):
            r"""Lower Q(U) bound for candidate `w`.

            $q \ge (m \, v_b + c) \, p$ at the candidate's own bus: the
            reactive floor follows the terminal voltage and scales with the
            active output. Bilinear in $v_b$ and $p$, hence nonconvex.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression, or `Constraint.Skip` if the
                candidate has no bus entry in `model.sGbs`.
            """
            if w not in hc_sGbs_lookup:
                return pyo.Constraint.Skip
            b = hc_sGbs_lookup[w]
            return (
                model.qsG[w]
                >= (self.m_qu_min * model.v[b] + self.qu_min) * model.psG[w]
            )

        @self.model.Constraint(self.model.WIND_HC)
        def QU_max_hc_constraint(model, w):
            r"""Upper Q(U) bound for candidate `w`.

            The mirror of `QU_min_hc_constraint`: $q \le (m \, v_b + c) \, p$.

            Args:
                model: The Pyomo model being built.
                w: Candidate index from `model.WIND_HC`.

            Returns:
                A Pyomo inequality expression, or `Constraint.Skip` if the
                candidate has no bus entry.
            """
            if w not in hc_sGbs_lookup:
                return pyo.Constraint.Skip
            b = hc_sGbs_lookup[w]
            return (
                model.qsG[w]
                <= (self.m_qu_max * model.v[b] + self.qu_max) * model.psG[w]
            )

        if "windpot_p_mw" in self.net.bus:

            @self.model.Constraint(self.model.WIND_HC)
            def PW_max_constraint(model, w):
                """Cap candidate `w` at the bus's wind potential.

                Added only when `net.bus` carries a `windpot_p_mw` column,
                which records how much wind the site could physically host.

                Args:
                    model: The Pyomo model being built.
                    w: Candidate index from `model.WIND_HC`.

                Returns:
                    A Pyomo inequality expression.
                """
                return model.psG[w] <= model.pWmax[w]

    def add_loss_obj(self):
        """Replace default objective with a weighted wind-vs-loss objective.

        Maximises: ε · Σ psG[w]  +  (1 - ε) · (- Σ losses)

        The losses are those of the default objective: line losses
        (`pLfrom + pLto`) and transformer losses (`pThv + pTlv`). ε = 1 asks
        for wind infeed only, ε = 0 for minimal losses only; the default
        objective (infeed minus losses at full weight) is not a point of
        this family.

        The mutable parameter eps (default 1.0) can be updated for sensitivity
        analysis without rebuilding the model: model.eps.set_value(0.5).
        """
        self.model.eps = pyo.Param(
            domain=pyo.Reals, initialize=1.0, mutable=True
        )

        self.model.obj.deactivate()

        @self.model.Objective(sense=pyo.maximize)
        def OBJ_with_loss(model):
            """Weighted trade-off between wind infeed and network losses.

            Args:
                model: The Pyomo model being built.

            Returns:
                A Pyomo expression; see `add_loss_obj` for the weighting.
            """
            infeed = sum(model.psG[w] for w in model.WIND_HC)
            line_losses = sum(model.pLfrom[l] + model.pLto[l] for l in model.L)
            transformer_losses = sum(
                model.pThv[t] + model.pTlv[t] for t in model.TRANSF
            )
            losses = line_losses + transformer_losses
            return model.eps * infeed + (1 - model.eps) * (-losses)
