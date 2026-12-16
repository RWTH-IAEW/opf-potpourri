# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""A `controllable` load's active power is a free variable (audit F-LOAD-01).

`OPF.add_OPF` documents the demand constraint as "bound a controllable load's
active power, freeing it first", but never unfixed `pD`, so a load marked
controllable stayed at its base value and the optimiser could not move it.

Hand reference (DC, one line): base load 3 MW, bounds 0 to 6 MW, generator
(external grid) 0 to 20 MW at 10 EUR/MWh. Maximising the served load gives
6 MW, minimising it gives 0 MW. A load that is not controllable stays at 3 MW.
Sign convention: load-positive.
"""

import copy

import pandapower as pp
import pyomo.environ as pyo
import pytest

from potpourri.models.DCOPF import DCOPF

BASE_MVA = 100.0
NOMINAL_KV = 110.0
BASE_LOAD_MW = 3.0
LOAD_UPPER_BOUND_MW = 6.0
POWER_TOLERANCE_MW = 1e-6


def _build_net(controllable):
    net = pp.create_empty_network(sn_mva=BASE_MVA, f_hz=50.0)
    slack_bus = pp.create_bus(net, NOMINAL_KV, min_vm_pu=0.9, max_vm_pu=1.1)
    load_bus = pp.create_bus(net, NOMINAL_KV, min_vm_pu=0.9, max_vm_pu=1.1)
    pp.create_ext_grid(
        net,
        slack_bus,
        vm_pu=1.0,
        max_p_mw=20.0,
        min_p_mw=0.0,
        max_q_mvar=1e3,
        min_q_mvar=-1e3,
    )
    pp.create_line_from_parameters(
        net,
        slack_bus,
        load_bus,
        1.0,
        r_ohm_per_km=0.0,
        x_ohm_per_km=12.1,
        c_nf_per_km=0.0,
        max_i_ka=10.0,
    )
    pp.create_load(
        net,
        load_bus,
        p_mw=BASE_LOAD_MW,
        q_mvar=0.0,
        controllable=controllable,
        min_p_mw=0.0,
        max_p_mw=LOAD_UPPER_BOUND_MW,
        min_q_mvar=0.0,
        max_q_mvar=0.0,
    )
    pp.create_poly_cost(net, 0, "ext_grid", cp1_eur_per_mw=10.0)
    return net


def _solve_with_objective(controllable, sense):
    opf = DCOPF(copy.deepcopy(_build_net(controllable)))
    opf.add_OPF()
    model = opf.model
    load_index = list(model.D)[0]
    model.served_load_objective = pyo.Objective(
        expr=model.pD[load_index], sense=sense
    )
    results = pyo.SolverFactory("glpk").solve(model)
    assert pyo.check_optimal_termination(results)
    return model, load_index


def test_controllable_load_can_be_raised_to_its_upper_bound():
    model, load_index = _solve_with_objective(True, pyo.maximize)
    served_mw = pyo.value(model.pD[load_index]) * BASE_MVA
    assert not model.pD[load_index].fixed
    assert served_mw == pytest.approx(
        LOAD_UPPER_BOUND_MW, abs=POWER_TOLERANCE_MW
    )


def test_controllable_load_can_be_lowered_to_its_lower_bound():
    model, load_index = _solve_with_objective(True, pyo.minimize)
    served_mw = pyo.value(model.pD[load_index]) * BASE_MVA
    assert served_mw == pytest.approx(0.0, abs=POWER_TOLERANCE_MW)


def test_non_controllable_load_stays_at_its_base_value():
    opf = DCOPF(copy.deepcopy(_build_net(False)))
    opf.add_OPF()
    load_index = list(opf.model.D)[0]
    assert opf.model.pD[load_index].fixed
    served_mw = pyo.value(opf.model.pD[load_index]) * BASE_MVA
    assert served_mw == pytest.approx(BASE_LOAD_MW, abs=1e-9)
