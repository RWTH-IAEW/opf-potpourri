# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Regression tests for audit findings MAT-F03, F04, F06, F07, F13, F14, F16, F19.

Each test states the behaviour a user is entitled to expect: a documented
promise, or "refuse or warn loudly rather than ignore silently".
"""

import copy
import warnings

import pandapower as pp
import pyomo.environ as pyo
import pytest
import simbench as sb
from pyomo.core.expr.visitor import identify_variables

from potpourri.models.ACOPF_base import ACOPF
from potpourri.models.DCOPF import DCOPF
from potpourri.models.HC_ACOPF import HC_ACOPF
from potpourri.models_multi_period.ACOPF_multi_period import ACOPF_multi_period
from potpourri.technologies.battery import Battery_multi_period


@pytest.fixture(scope="module")
def limited_net():
    """SimBench LV-rural1 with the limits an OPF needs."""
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    net.bus["max_vm_pu"] = 1.05
    net.bus["min_vm_pu"] = 0.95
    net.line["max_loading_percent"] = 100.0
    net.sgen["controllable"] = True
    net.sgen["max_p_mw"] = net.sgen["p_mw"]
    net.sgen["min_p_mw"] = 0.0
    net.ext_grid["max_p_mw"] = 1000.0
    net.ext_grid["min_p_mw"] = -1000.0
    net.ext_grid["max_q_mvar"] = 1000.0
    net.ext_grid["min_q_mvar"] = -1000.0
    return net


def _variable_family_names(expression):
    names = set()
    for variable in identify_variables(expression, include_fixed=True):
        names.add(variable.parent_component().name)
    return names


# --- MAT-F03 ----------------------------------------------------------------


def test_single_period_dcopf_rejects_unknown_options(limited_net):
    opf = DCOPF(copy.deepcopy(limited_net))
    with pytest.raises(TypeError, match="bogus_option"):
        opf.add_OPF(bogus_option=1)


def test_single_period_dcopf_rejects_thermal_limit(limited_net):
    opf = DCOPF(copy.deepcopy(limited_net))
    with pytest.raises(TypeError, match="thermal_limit"):
        opf.add_OPF(thermal_limit="mva")


# --- MAT-F04 ----------------------------------------------------------------


def _storage_net(limited_net):
    net = copy.deepcopy(limited_net)
    net.bus["min_vm_pu"] = 0.5
    net.bus["max_vm_pu"] = 1.5
    pp.create_storage(
        net,
        bus=int(net.load.bus.iloc[0]),
        p_mw=0.0,
        max_e_mwh=1.0,
        soc_percent=50.0,
        sn_mva=0.5,
        efficiency_percent=90.0,
    )
    return net


def test_single_period_storage_reaches_the_result_tables(limited_net):
    opf = ACOPF(_storage_net(limited_net))
    opf.add_OPF(free_slack_vm=False)
    opf.model.obj = pyo.Objective(expr=opf.model.pG[0], sense=pyo.minimize)
    opf.solve(solver="ipopt")
    charge_mw = pyo.value(opf.model.STOR_Pchg[0]) * opf.baseMVA
    discharge_mw = pyo.value(opf.model.STOR_Pdis[0]) * opf.baseMVA
    assert discharge_mw > 0.1, "premise: the optimum must use the storage"
    assert len(opf.net.res_storage) == 1
    # load-positive: charging minus discharging, so discharging is negative
    assert opf.net.res_storage.p_mw.iloc[0] == pytest.approx(
        charge_mw - discharge_mw, abs=1e-6
    )
    line_losses_mw = float(
        (opf.net.res_line.p_from_mw + opf.net.res_line.p_to_mw).sum()
    )
    trafo_losses_mw = float(
        (opf.net.res_trafo.p_hv_mw + opf.net.res_trafo.p_lv_mw).sum()
    )
    # res_bus.p_mw is load-positive, so generation exceeds consumption by the
    # losses and the bus column sums to minus the branch losses.
    bus_balance_mw = float(opf.net.res_bus.p_mw.sum())
    assert bus_balance_mw == pytest.approx(
        -(line_losses_mw + trafo_losses_mw), abs=1e-4
    )


def test_multi_period_battery_reaches_the_result_tables(limited_net):
    net = copy.deepcopy(limited_net)
    net.bus["min_vm_pu"] = 0.5
    net.bus["max_vm_pu"] = 1.5
    opf = ACOPF_multi_period(net, toT=43, fromT=40)
    battery = Battery_multi_period(
        opf.net,
        T=3,
        scenario=1,
        power_pu=0.05,
        capacity_pu_h=0.2,
        s_inv_pu=0.06,
        terminal_soc=None,
    )
    battery.get_all(opf.model)
    opf.add_OPF(free_slack_vm=False)
    opf.add_generation_objective()
    opf.model.BAT_Pdis[0, 41].fix(0.03)
    opf.model.BAT_Pchg[0, 41].fix(0.0)
    results = opf.solve(solver="ipopt", to_net=False)
    assert pyo.check_optimal_termination(results)
    opf.map_to_net(41)
    injected_mw = pyo.value(opf.model.BAT_Pdis[0, 41]) * opf.baseMVA
    assert injected_mw > 0.02, "premise: the battery must discharge"
    assert len(opf.net.res_storage) >= 1
    assert opf.net.res_storage.p_mw.iloc[0] == pytest.approx(
        -injected_mw, abs=1e-6
    )
    branch_losses_mw = float(
        (opf.net.res_line.p_from_mw + opf.net.res_line.p_to_mw).sum()
    )
    branch_losses_mw += float(
        (opf.net.res_trafo.p_hv_mw + opf.net.res_trafo.p_lv_mw).sum()
    )
    bus_balance_mw = float(opf.net.res_bus.p_mw.sum())
    # load-positive: the bus column sums to minus the branch losses
    assert bus_balance_mw == pytest.approx(-branch_losses_mw, abs=1e-4)


# --- MAT-F07 ----------------------------------------------------------------


def test_hc_loss_objective_counts_transformer_losses(limited_net):
    opf = HC_ACOPF(copy.deepcopy(limited_net))
    opf.add_OPF()
    default_names = _variable_family_names(opf.model.obj.expr)
    assert "pThv" in default_names, (
        "premise: default objective has trafo losses"
    )
    opf.add_loss_obj()
    weighted_names = _variable_family_names(opf.model.OBJ_with_loss.expr)
    assert "pThv" in weighted_names
    assert "pTlv" in weighted_names


def test_hc_loss_objective_with_eps_zero_is_the_loss_part_of_the_default(
    limited_net,
):
    """At eps = 0 only the losses count, the same losses as in `obj`.

    The test network has no wind candidates, so the infeed part of the
    default objective is empty and the two objectives must coincide.
    """
    opf = HC_ACOPF(copy.deepcopy(limited_net))
    opf.add_OPF()
    for variable in opf.model.component_data_objects(pyo.Var):
        if variable.value is None:
            variable.set_value(0.1)
        if variable.is_integer() or variable.is_binary():
            variable.set_value(1.0)
    default_value = pyo.value(opf.model.obj)
    opf.add_loss_obj()
    opf.model.eps.set_value(0.0)
    weighted_value = pyo.value(opf.model.OBJ_with_loss)
    assert weighted_value == pytest.approx(default_value, rel=1e-9, abs=1e-9)


# --- MAT-F14 ----------------------------------------------------------------


def _net_with_grid_code(limited_net, with_var_q):
    net = copy.deepcopy(limited_net)
    net["sgen"]["var_q"] = None
    if with_var_q:
        photovoltaic = net.sgen["type"] == "PV"
        net.sgen.loc[photovoltaic, "var_q"] = 0
    net.sgen["p_inst_mw"] = net.sgen["p_mw"].abs()
    return net


def test_dcopf_warns_that_the_grid_code_is_ignored(limited_net):
    opf = DCOPF(_net_with_grid_code(limited_net, True))
    with pytest.warns(UserWarning, match="ignores net.sgen.var_q"):
        opf.add_OPF()


# --- MAT-F16 ----------------------------------------------------------------


def test_voltage_dependent_loads_are_reported_as_ignored(limited_net):
    net = copy.deepcopy(limited_net)
    net.load.loc[net.load.index[0], "const_z_p_percent"] = 50.0
    with pytest.warns(UserWarning, match="constant power"):
        DCOPF(net)


def test_constant_power_loads_do_not_warn(limited_net):
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        DCOPF(copy.deepcopy(limited_net))


# --- MAT-F19 ----------------------------------------------------------------


def test_second_objective_replaces_the_first(limited_net):
    opf = ACOPF_multi_period(copy.deepcopy(limited_net), toT=42, fromT=40)
    opf.add_OPF()
    opf.add_voltage_deviation_objective()
    opf.add_generation_objective()
    active_objectives = list(
        opf.model.component_objects(pyo.Objective, active=True)
    )
    assert len(active_objectives) == 1
    assert active_objectives[0].local_name == "obj"


def test_repeating_the_same_objective_keeps_a_single_one(limited_net):
    opf = ACOPF_multi_period(copy.deepcopy(limited_net), toT=42, fromT=40)
    opf.add_OPF()
    opf.add_generation_objective()
    opf.add_weighted_generation_objective()
    active_objectives = list(
        opf.model.component_objects(pyo.Objective, active=True)
    )
    assert len(active_objectives) == 1


# --- MAT-F13 ----------------------------------------------------------------


def test_pglib_case_by_name_without_data_directory_explains_itself(
    monkeypatch, tmp_path
):
    import potpourri.benchmarks.pglib as pglib

    monkeypatch.setattr(pglib, "PGLIB_ROOT", tmp_path / "missing")
    with pytest.raises(FileNotFoundError, match="not shipped"):
        pglib.load_pglib_case("case14_ieee")
