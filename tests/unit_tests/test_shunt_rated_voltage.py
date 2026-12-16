# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Fixed shunts honour their rated voltage `vn_kv` (audit finding F-CTL-01).

pandapower defines a shunt by the power it takes per step at its own rated
voltage: `S = step * (p + j q) * (V_bus_kV / vn_kv)**2`. A shunt rated at
22 kV on a 20 kV bus therefore takes less than its nameplate power at 1 pu.
The expected slack reactive power comes from `pp.runpp`, never from the
model code.
"""

import copy

import pandapower as pp
import pyomo.environ as pyo
import pytest
import simbench as sb

from potpourri.models.ACOPF_base import ACOPF
from potpourri.models.basemodel import shunt_rated_voltage_factor
from potpourri.models_multi_period.ACOPF_multi_period import (
    ACOPF_multi_period,
)

TOLERANCE_MVAR = 1e-4
BUS_VOLTAGE_KV = 20.0


def build_net(shunt_vn_kv):
    """Slack 20 kV, line, load 1 MW + j0.3 MVAr, shunt 3 MVAr/step (step 2)."""
    net = pp.create_empty_network(sn_mva=10.0, f_hz=50.0)
    slack_bus = pp.create_bus(
        net, BUS_VOLTAGE_KV, min_vm_pu=0.9, max_vm_pu=1.1
    )
    load_bus = pp.create_bus(net, BUS_VOLTAGE_KV, min_vm_pu=0.9, max_vm_pu=1.1)
    pp.create_ext_grid(
        net,
        slack_bus,
        vm_pu=1.0,
        max_p_mw=100.0,
        min_p_mw=-100.0,
        max_q_mvar=100.0,
        min_q_mvar=-100.0,
    )
    pp.create_line_from_parameters(
        net,
        slack_bus,
        load_bus,
        1.0,
        r_ohm_per_km=0.8,
        x_ohm_per_km=1.6,
        c_nf_per_km=0.0,
        max_i_ka=1.0,
    )
    pp.create_load(net, load_bus, p_mw=1.0, q_mvar=0.3)
    pp.create_shunt(
        net,
        load_bus,
        q_mvar=3.0,
        p_mw=0.0,
        vn_kv=shunt_vn_kv,
        step=2,
        max_step=6,
    )
    return net


def model_slack_q_mvar(net, *, controllable):
    """Slack reactive power of an ACOPF with fixed dispatch, in MVAr."""
    opf = ACOPF(copy.deepcopy(net))
    opf.add_OPF(free_slack_vm=False)
    if controllable:
        opf.enable_shunt_control(mode="continuous", initial_step="net")
        opf.model.shunt_step[0].fix(2.0)
    opf.model.constant_objective = pyo.Objective(
        expr=0.0 * opf.model.v[1], sense=pyo.minimize
    )
    results = opf.solve(solver="ipopt", to_net=False)
    assert pyo.check_optimal_termination(results)
    return pyo.value(opf.model.qG[0]) * float(net.sn_mva)


def pandapower_slack_q_mvar(net):
    """Slack reactive power from `pp.runpp`, in MVAr."""
    work = copy.deepcopy(net)
    pp.runpp(work, calculate_voltage_angles=True, tolerance_mva=1e-12)
    return float(work.res_ext_grid.at[0, "q_mvar"])


@pytest.mark.parametrize("shunt_vn_kv", [20.0, 22.0, 18.0])
def test_fixed_shunt_follows_pandapower_rated_voltage(shunt_vn_kv):
    net = build_net(shunt_vn_kv)
    expected = pandapower_slack_q_mvar(net)
    actual = model_slack_q_mvar(net, controllable=False)
    assert actual == pytest.approx(expected, abs=TOLERANCE_MVAR)


@pytest.mark.parametrize("shunt_vn_kv", [22.0, 18.0])
def test_fixed_and_controllable_shunt_agree(shunt_vn_kv):
    net = build_net(shunt_vn_kv)
    fixed = model_slack_q_mvar(net, controllable=False)
    controllable = model_slack_q_mvar(net, controllable=True)
    assert fixed == pytest.approx(controllable, abs=TOLERANCE_MVAR)


def test_missing_rated_voltage_means_rated_at_bus():
    net = build_net(20.0)
    net.shunt["vn_kv"] = float("nan")
    factor = shunt_rated_voltage_factor(net)
    assert factor.iloc[0] == pytest.approx(1.0)


def test_validate_solution_accepts_shunt_with_other_rated_voltage():
    net = build_net(22.0)
    opf = ACOPF(copy.deepcopy(net))
    opf.add_OPF(free_slack_vm=False)
    opf.model.constant_objective = pyo.Objective(
        expr=0.0 * opf.model.v[1], sense=pyo.minimize
    )
    opf.solve(solver="ipopt", to_net=True)
    report = opf.validate_solution(level="physical")
    balance_status = {}
    for check in report.checks:
        balance_status[check.name] = check.status
    assert balance_status["physical_bus_balance_p"] == "PASS"
    assert balance_status["physical_bus_balance_q"] == "PASS"
    assert report.issues == []


def test_multi_period_shunt_data_carries_rated_voltage_factor():
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    bus = int(net.load.bus.iloc[-1])
    bus_voltage_kv = float(net.bus.at[bus, "vn_kv"])
    pp.create_shunt(
        net,
        bus,
        q_mvar=-0.02,
        p_mw=0.005,
        vn_kv=bus_voltage_kv * 1.1,
        step=1,
        max_step=3,
    )
    factor = (1.0 / 1.1) ** 2
    mpopf = ACOPF_multi_period(net, toT=2)
    mpopf.add_OPF()
    base_mva = float(net.sn_mva)
    shunt_label = int(net.shunt.index[0])
    expected_susceptance_pu = 0.02 * factor / base_mva
    expected_conductance_pu = 0.005 * factor / base_mva
    assert pyo.value(mpopf.model.BB[shunt_label, 0]) == pytest.approx(
        expected_susceptance_pu, rel=1e-9
    )
    assert pyo.value(mpopf.model.GB[shunt_label, 0]) == pytest.approx(
        expected_conductance_pu, rel=1e-9
    )
