# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""`for_setpoint_based_with_directions` survives its refinement (CTL-F07).

The refinement passes indexed a per-ext-grid list with the ppc bus number
(`for b in opf.model.b0`), which raised `IndexError` as soon as the bus
number exceeded the number of ext grids, i.e. whenever `stepsize` was small
enough to trigger refinement at all. The voltage samples must also belong to
the bus of the ext grid, not to the bus whose number equals the ext grid
label.
"""

import copy
import importlib.util
import pathlib

import pandapower as pp
import pytest
import pyomo.environ as pyo
import simbench as sb

from potpourri.models.ACOPF_base import ACOPF

SCRIPT_PATH = (
    pathlib.Path(__file__).resolve().parents[2]
    / "scripts"
    / "compute_feasible_operation_region.py"
)
REFINING_STEPSIZE = 0.05
TOLERANCE_PU = 1e-9


def load_region_script():
    spec = importlib.util.spec_from_file_location(
        "compute_feasible_operation_region", SCRIPT_PATH
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def prepared_lv_net():
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    factors = net.loadcases.loc["lW"]
    net.load.p_mw *= factors["pload"]
    net.load.q_mvar *= factors["qload"]
    net.sgen.loc[net.sgen.type == "PV", "scaling"] = factors["PV_p"]
    net.ext_grid.vm_pu = factors["Slack_vm"]
    prepared = copy.deepcopy(net)
    prepared.sgen["controllable"] = True
    prepared.sgen["p_inst_mw"] = prepared.sgen["p_mw"]
    prepared.load["controllable"] = True
    prepared.trafo["tap_changer_type"] = "Ratio"
    return prepared


def test_refinement_runs_and_voltages_belong_to_the_ext_grid_bus():
    region_script = load_region_script()
    opf = ACOPF(copy.deepcopy(prepared_lv_net()))
    opf.add_OPF()
    opf.enable_oltc(mode="continuous")

    result = region_script.for_setpoint_based_with_directions(
        opf, stepsize=REFINING_STEPSIZE, solver="ipopt"
    )
    boundary_p, boundary_q, boundary_v, nets = result

    assert len(boundary_p[0]) == 3
    refined_samples = len(boundary_p[0][1]) + len(boundary_p[0][2])
    assert refined_samples > 0
    assert len(boundary_v[0][1]) == len(boundary_p[0][1])
    assert len(boundary_v[0][2]) == len(boundary_p[0][2])
    assert len(boundary_v[0][0]) == len(boundary_p[0][0])


def test_voltage_lookup_uses_the_bus_of_the_ext_grid():
    region_script = load_region_script()
    net = pp.create_empty_network(sn_mva=10.0)
    first_bus = pp.create_bus(net, 20.0)
    second_bus = pp.create_bus(net, 20.0)
    pp.create_ext_grid(net, second_bus, vm_pu=1.03)
    pp.create_line_from_parameters(
        net,
        first_bus,
        second_bus,
        1.0,
        r_ohm_per_km=0.4,
        x_ohm_per_km=0.2,
        c_nf_per_km=0,
        max_i_ka=1.0,
    )
    pp.create_load(net, first_bus, 1.0, 0.1)
    opf = ACOPF(net)
    opf.add_OPF(free_slack_vm=False)
    opf.model.constant_objective = pyo.Objective(
        expr=opf.model.pG[0], sense=pyo.minimize
    )
    opf.solve(solver="ipopt")
    slack_bus_number = opf.bus_lookup[second_bus]
    expected = pyo.value(opf.model.v[slack_bus_number])
    actual = region_script.ext_grid_bus_voltage_pu(opf, 0)
    assert actual == pytest.approx(expected, abs=TOLERANCE_PU)
    assert expected == pytest.approx(1.03, abs=1e-6)
    first_bus_number = opf.bus_lookup[first_bus]
    other = pyo.value(opf.model.v[first_bus_number])
    assert abs(other - expected) > 1e-4
