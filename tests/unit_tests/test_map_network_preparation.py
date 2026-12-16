# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Network preparation, element mapping and result export (audit lane MAP).

Each test pins one audited behaviour:

* MAP-F03: `res_bus` of a single-period model carries the caller's bus labels.
* MAP-F04 / MAT-F15: elements the models cannot represent are refused loudly.
* MAP-F05 / MAP-F11: out-of-service ext_grid, lines and transformers do not
  break the result export.
* MAP-F12: the multi-period model honours `net.load.scaling`.
* MAP-F13: a collapsed reactive-power range is reported.
* MAP-F08 / MAP-F09: `prepare_net` helpers recognise SimBench type names.

The five-bus test network has deliberately unordered, non-contiguous labels:
buses 40, 10, 30, 20, 50 (bus 10 is the 110 kV slack bus), loads 3 and 7,
sgens 0 and 1.
"""

import copy
import warnings

import numpy as np
import pandapower as pp
import pandas as pd
import pyomo.environ as pyo
import pytest
import simbench as sb

from potpourri.models.ACOPF_base import ACOPF
from potpourri.models_multi_period.ACOPF_multi_period import (
    ACOPF_multi_period,
)
from potpourri.net_augmentation import prepare_net

NUMBER_OF_STEPS = 3
LOAD_7_ACTIVE_POWER_MW = 1.7
LOAD_3_ACTIVE_POWER_MW = 2.9
SGEN_AT_BUS_50_MW = 0.8


def build_five_bus_net():
    """Return the five-bus network with caller labels that are not 0..n-1."""
    net = pp.create_empty_network(sn_mva=1.0, f_hz=50.0)
    for label, voltage_kv in [
        (40, 20.0),
        (10, 110.0),
        (30, 20.0),
        (20, 20.0),
        (50, 20.0),
    ]:
        pp.create_bus(
            net,
            voltage_kv,
            index=label,
            min_vm_pu=0.95,
            max_vm_pu=1.07,
        )
    pp.create_ext_grid(net, 10, vm_pu=1.01, va_degree=0.0, index=4)
    pp.create_transformer_from_parameters(
        net,
        hv_bus=10,
        lv_bus=20,
        sn_mva=25.0,
        vn_hv_kv=110.0,
        vn_lv_kv=20.0,
        vkr_percent=0.4,
        vk_percent=10.0,
        pfe_kw=10.0,
        i0_percent=0.05,
        index=5,
        max_loading_percent=100.0,
    )
    for label, from_bus, to_bus, length_km in [
        (8, 20, 30, 2.0),
        (2, 30, 40, 3.5),
        (6, 20, 40, 5.0),
        (4, 40, 50, 1.25),
    ]:
        pp.create_line(
            net,
            from_bus,
            to_bus,
            length_km,
            "NAYY 4x150 SE",
            index=label,
            max_loading_percent=100.0,
        )
    pp.create_load(net, 30, LOAD_7_ACTIVE_POWER_MW, 0.35, index=7)
    pp.create_load(net, 50, LOAD_3_ACTIVE_POWER_MW, 0.61, index=3)
    pp.create_sgen(
        net,
        40,
        1.3,
        0.0,
        index=0,
        sn_mva=2.0,
        controllable=True,
        min_p_mw=0.0,
        max_p_mw=1.3,
        min_q_mvar=-0.6,
        max_q_mvar=0.6,
    )
    pp.create_sgen(
        net,
        50,
        SGEN_AT_BUS_50_MW,
        0.0,
        index=1,
        sn_mva=1.5,
        controllable=True,
        min_p_mw=0.0,
        max_p_mw=SGEN_AT_BUS_50_MW,
        min_q_mvar=-0.4,
        max_q_mvar=0.4,
    )
    pp.runpp(net)
    return net


def add_profiles(net):
    """Attach SimBench-style relative profiles (value rises with the step)."""
    times = ["01.01.2016 %02d:00" % step for step in range(NUMBER_OF_STEPS)]
    load_columns = {"time": times}
    for label in net.load.index:
        values = []
        for step in range(NUMBER_OF_STEPS):
            values.append(0.5 + 0.07 * step + 0.01 * (label % 10))
        load_columns["LP%d_pload" % label] = values
        load_columns["LP%d_qload" % label] = values
    renewable_columns = {"time": times}
    for label in net.sgen.index:
        values = []
        for step in range(NUMBER_OF_STEPS):
            values.append(0.3 + 0.12 * step + 0.02 * (label % 10))
        renewable_columns["PVX%d" % label] = values
    net.profiles = {
        "load": pd.DataFrame(load_columns),
        "powerplants": pd.DataFrame({"time": times}),
        "renewables": pd.DataFrame(renewable_columns),
        "storage": pd.DataFrame({"time": times}),
    }
    net.load["profile"] = ["LP%d" % label for label in net.load.index]
    net.sgen["profile"] = ["PVX%d" % label for label in net.sgen.index]
    return net


def solve_single_period(net):
    """Build, solve (IPOPT) and return a single-period ACOPF."""
    model = ACOPF(net)
    model.add_OPF()
    model.add_voltage_deviation_objective()
    results = model.solve(solver="ipopt")
    assert pyo.check_optimal_termination(results)
    return model


def solve_multi_period(net):
    """Build, solve (IPOPT) and return a multi-period ACOPF."""
    model = ACOPF_multi_period(net, toT=NUMBER_OF_STEPS)
    model.add_OPF()
    model.add_voltage_deviation_objective()
    results = model.solve(solver="ipopt", print_solver_output=False)
    assert pyo.check_optimal_termination(results)
    return model


# --- MAP-F03 ----------------------------------------------------------------


def test_res_bus_index_equals_caller_bus_labels():
    net = build_five_bus_net()
    model = solve_single_period(net)
    assert sorted(model.net.res_bus.index.tolist()) == sorted(
        net.bus.index.tolist()
    )
    # the transformer's high-voltage terminal sits at caller bus 10
    terminal_voltage_pu = model.net.res_trafo.at[5, "vm_hv_pu"]
    assert abs(model.net.res_bus.at[10, "vm_pu"] - terminal_voltage_pu) < 1e-9


def test_one_based_bus_labels_read_the_right_bus():
    net = build_five_bus_net()
    pp.toolbox.reindex_buses(net, {40: 4, 10: 1, 30: 3, 20: 2, 50: 5})
    pp.runpp(net)
    model = solve_single_period(net)
    terminal_voltage_pu = model.net.res_trafo.at[5, "vm_hv_pu"]
    assert abs(model.net.res_bus.at[1, "vm_pu"] - terminal_voltage_pu) < 1e-9
    net_power_at_bus_5_mw = model.net.res_bus.at[5, "p_mw"]
    expected_mw = LOAD_3_ACTIVE_POWER_MW - SGEN_AT_BUS_50_MW
    assert abs(net_power_at_bus_5_mw - expected_mw) < 1e-2


def test_res_bus_keeps_zero_based_labels_unchanged():
    net = build_five_bus_net()
    pp.toolbox.reindex_buses(net, {10: 0, 20: 1, 30: 2, 40: 3, 50: 4})
    pp.runpp(net)
    model = solve_single_period(net)
    assert model.net.res_bus.index.tolist() == [0, 1, 2, 3, 4]
    terminal_voltage_pu = model.net.res_trafo.at[5, "vm_hv_pu"]
    assert abs(model.net.res_bus.at[0, "vm_pu"] - terminal_voltage_pu) < 1e-9


def test_fused_buses_are_reported_under_the_lowest_caller_label():
    net = build_five_bus_net()
    pp.create_bus(net, 20.0, index=60, min_vm_pu=0.95, max_vm_pu=1.07)
    pp.create_switch(net, 50, 60, et="b", closed=True, z_ohm=0.0)
    pp.create_load(net, 60, 0.2, 0.05, index=20)
    pp.runpp(net)
    model = solve_single_period(net)
    assert 50 in model.net.res_bus.index
    assert 60 not in model.net.res_bus.index
    assert len(model.net.res_bus) == 5


def test_validation_and_diagnostics_work_with_caller_bus_labels():
    net = build_five_bus_net()
    model = solve_single_period(net)
    report = model.validate_solution(level="physical")
    assert report.status == "PASS"
    model.diagnose()


# --- MAP-F04 and MAT-F15: refusals ---------------------------------------------


def _add_closed_switch_with_impedance(net):
    pp.create_bus(net, 20.0, index=60, min_vm_pu=0.95, max_vm_pu=1.07)
    pp.create_switch(net, 50, 60, et="b", closed=True, z_ohm=0.5)


def _add_ward(net):
    pp.create_ward(net, 30, ps_mw=0.2, qs_mvar=0.05, pz_mw=0.1, qz_mvar=0.02)


def _add_xward(net):
    pp.create_xward(
        net,
        30,
        ps_mw=0.2,
        qs_mvar=0.05,
        pz_mw=0.1,
        qz_mvar=0.02,
        r_ohm=0.5,
        x_ohm=1.0,
        vm_pu=1.0,
    )


@pytest.mark.parametrize(
    "add_element,message_part",
    [
        (_add_closed_switch_with_impedance, "z_ohm > 0"),
        (_add_ward, "ward"),
        (_add_xward, "xward"),
    ],
)
def test_single_period_refuses_unmodelled_elements(add_element, message_part):
    net = build_five_bus_net()
    add_element(net)
    with pytest.raises(ValueError, match=message_part):
        ACOPF(net)


@pytest.mark.parametrize(
    "add_element,message_part",
    [
        (_add_closed_switch_with_impedance, "z_ohm > 0"),
        (_add_ward, "ward"),
        (_add_xward, "xward"),
    ],
)
def test_multi_period_refuses_unmodelled_elements(add_element, message_part):
    net = add_profiles(build_five_bus_net())
    add_element(net)
    with pytest.raises(ValueError, match=message_part):
        ACOPF_multi_period(net, toT=NUMBER_OF_STEPS)


def test_out_of_service_ward_and_zero_impedance_switch_are_accepted():
    net = build_five_bus_net()
    _add_ward(net)
    net.ward["in_service"] = False
    pp.create_bus(net, 20.0, index=60, min_vm_pu=0.95, max_vm_pu=1.07)
    pp.create_switch(net, 50, 60, et="b", closed=True, z_ohm=0.0)
    pp.runpp(net)
    ACOPF(net)


# --- MAP-F05 / MAP-F11 ----------------------------------------------------------


def test_single_period_out_of_service_ext_grid_can_be_exported():
    net = build_five_bus_net()
    pp.create_ext_grid(net, 50, vm_pu=1.0, index=11, in_service=False)
    pp.runpp(net)
    model = solve_single_period(net)
    assert not np.isnan(model.net.res_ext_grid.at[4, "p_mw"])
    assert model.net.res_ext_grid.at[4, "p_mw"] > 1.0
    assert model.net.res_ext_grid.at[11, "p_mw"] == 0.0


def test_multi_period_out_of_service_ext_grid_can_be_exported():
    net = add_profiles(build_five_bus_net())
    pp.create_ext_grid(net, 50, vm_pu=1.0, index=11, in_service=False)
    model = solve_multi_period(net)
    assert model.net.res_ext_grid.at[4, "p_mw"] > 1.0
    assert model.net.res_ext_grid.at[11, "p_mw"] == 0.0


def test_multi_period_out_of_service_line_can_be_exported():
    net = add_profiles(build_five_bus_net())
    net.line.at[6, "in_service"] = False
    model = solve_multi_period(net)
    assert model.net.res_line.at[6, "p_from_mw"] == 0.0
    assert abs(model.net.res_line.at[8, "p_from_mw"]) > 0.0


def test_multi_period_out_of_service_trafo_of_parallel_pair_can_be_exported():
    net = add_profiles(build_five_bus_net())
    pp.create_transformer_from_parameters(
        net,
        hv_bus=10,
        lv_bus=20,
        sn_mva=40.0,
        vn_hv_kv=110.0,
        vn_lv_kv=20.0,
        vkr_percent=0.5,
        vk_percent=12.0,
        pfe_kw=11.0,
        i0_percent=0.06,
        index=9,
        max_loading_percent=100.0,
    )
    net.trafo.at[5, "in_service"] = False
    model = solve_multi_period(net)
    assert model.net.res_trafo.at[5, "p_hv_mw"] == 0.0
    assert model.net.res_trafo.at[9, "p_hv_mw"] > 0.0


# --- MAP-F12 ---------------------------------------------------------------------


def test_multi_period_honours_load_scaling():
    net = add_profiles(build_five_bus_net())
    net.load["scaling"] = 0.5
    model = solve_multi_period(net)
    last_step = NUMBER_OF_STEPS - 1
    relative_profile = 0.5 + 0.07 * last_step + 0.01 * 7
    expected_mw = LOAD_7_ACTIVE_POWER_MW * relative_profile * 0.5
    assert abs(model.net.res_load.at[7, "p_mw"] - expected_mw) < 1e-9
    model_value_mw = (
        model.model.pD[7, last_step].value * model.model.baseMVA.value
    )
    assert abs(model_value_mw - expected_mw) < 1e-9


# --- MAP-F13 ---------------------------------------------------------------------


def test_collapsed_reactive_range_is_reported():
    net = build_five_bus_net()
    net.sgen["min_q_mvar"] = np.nan
    net.sgen["max_q_mvar"] = np.nan
    model = ACOPF(net)
    with pytest.warns(UserWarning, match=r"range of exactly \[0, 0\]"):
        model.add_OPF()


def test_explicit_reactive_range_gives_no_warning():
    net = build_five_bus_net()
    model = ACOPF(net)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        model.add_OPF()


# --- MAP-F08 / MAP-F09 -------------------------------------------------------------


@pytest.fixture(scope="module")
def medium_voltage_net():
    return sb.get_simbench_net("1-MV-rural--0-sw")


def test_loadcase_scales_sgens_by_their_technology_factor(medium_voltage_net):
    net = copy.deepcopy(medium_voltage_net)
    prepare_net.apply_loadcase_to_sb_net(net, "hPV")
    factors = net.loadcases.loc["hPV"]
    pv_scaling = net.sgen.loc[net.sgen.type == "PV_MV", "scaling"].unique()
    wind_scaling = net.sgen.loc[net.sgen.type == "Wind_MV", "scaling"].unique()
    assert pv_scaling.tolist() == [factors["PV_p"]]
    assert wind_scaling.tolist() == [factors["Wind_p"]]


def test_regulatory_q_control_marks_simbench_wind_sgens(medium_voltage_net):
    net = copy.deepcopy(medium_voltage_net)
    prepare_net.add_regulatory_q_control_to_wind(net, "cosphi")
    wind_rows = net.sgen.type == "Wind_MV"
    assert wind_rows.sum() > 0
    assert bool(net.sgen.loc[wind_rows, "controllable"].all())
    assert (net.sgen.loc[wind_rows, "var_q"] == "cosphi").all()
    assert not net.sgen.loc[~wind_rows, "controllable"].any()
