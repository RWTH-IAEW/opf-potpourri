# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""A deselected hosting-capacity site carries no power (CTL-F05).

The quadratic apparent-power limit `p**2 + q**2 <= S**2 * y` is degenerate at
`y = 0`; IPOPT left about 1e-4 p.u. of "ghost" power at deselected sites and
the objective counted it as hosted. Linear gates `|p|, |q| <= S * y` remove
that.
"""

import pandapower as pp
import pyomo.environ as pyo
import simbench as sb

from potpourri.models.HC_ACOPF import HC_ACOPF
from potpourri.models_multi_period.HC_ACOPF_multi_period import (
    HC_ACOPF_multi_period,
)

GHOST_POWER_ATOL_PU = 1e-7


def single_period_hc_model():
    net = pp.create_empty_network(sn_mva=10.0)
    buses = []
    for _ in range(4):
        buses.append(pp.create_bus(net, 20.0, min_vm_pu=0.95, max_vm_pu=1.02))
    pp.create_ext_grid(net, buses[0], vm_pu=1.0)
    for from_bus, to_bus in [(0, 1), (1, 2), (2, 3)]:
        pp.create_line_from_parameters(
            net,
            buses[from_bus],
            buses[to_bus],
            4.0,
            r_ohm_per_km=0.4,
            x_ohm_per_km=0.2,
            c_nf_per_km=0,
            max_i_ka=0.3,
        )
    for bus in (1, 2, 3):
        pp.create_load(net, buses[bus], 0.5, 0.1)
    pp.create_sgen(net, buses[2], p_mw=0.0, wind_hc=True)
    pp.create_sgen(net, buses[3], p_mw=0.0, wind_hc=True)
    hosting_model = HC_ACOPF(net)
    hosting_model.add_OPF(SWmax=3.0, SWmin=0.0)
    return hosting_model


def multi_period_hc_model():
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    net.sgen["wind_hc"] = False
    load_buses = list(net.load.bus.unique())
    pp.create_sgen(net, load_buses[2], p_mw=0.0, wind_hc=True)
    pp.create_sgen(net, load_buses[-1], p_mw=0.0, wind_hc=True)
    net.bus["min_vm_pu"] = 0.95
    net.bus["max_vm_pu"] = 1.03
    model = HC_ACOPF_multi_period(net, toT=3)
    model.add_OPF(SWmax=0.2, SWmin=0.0)
    return model


def test_single_period_deselected_site_power_vanishes():
    hosting_model = single_period_hc_model()
    for site in hosting_model.model.WIND_HC:
        hosting_model.model.y[site].fix(0)
    results = hosting_model.solve(solver="ipopt", print_solver_output=False)
    assert pyo.check_optimal_termination(results)
    for site in hosting_model.model.WIND_HC:
        assert abs(pyo.value(hosting_model.model.psG[site])) <= (
            GHOST_POWER_ATOL_PU
        )
        assert abs(pyo.value(hosting_model.model.qsG[site])) <= (
            GHOST_POWER_ATOL_PU
        )


def test_multi_period_deselected_site_power_vanishes():
    hosting_model = multi_period_hc_model()
    for site in hosting_model.model.WIND_HC:
        hosting_model.model.y[site].fix(0)
    results = hosting_model.solve(solver="ipopt", print_solver_output=False)
    assert pyo.check_optimal_termination(results)
    for site in hosting_model.model.WIND_HC:
        for time_step in hosting_model.model.T:
            power_pu = pyo.value(hosting_model.model.psG[site, time_step])
            assert abs(power_pu) <= GHOST_POWER_ATOL_PU
