# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Hosting-capacity Q(U) lines follow the documented 4120 envelope (CTL-F06, CTL-F08).

The documented capability area is `q_control.VDE_AR_N_4120.qv_area`. The
simplified hosting-capacity check bounds `Q/P` by the minimum of a flat
shelf and one straight line (upper) and by the maximum of a flat shelf and
one line (lower). The effective bounds must reproduce the documented ones
between V1 and V4 and never be looser than them anywhere. The single- and
multi-period models must use identical constants.
"""

import pandapower as pp
import pytest
import simbench as sb

from potpourri.models.HC_ACOPF import HC_ACOPF
from potpourri.models_multi_period.HC_ACOPF_multi_period import (
    HC_ACOPF_multi_period,
)
from potpourri.technologies import q_control

TOLERANCE_RATIO = 1e-6
VOLTAGES_PU = [96 / 110, 100 / 110, 103 / 110, 105 / 110, 110 / 110]
VOLTAGES_PU += [115 / 110, 120 / 110, 123 / 110, 127 / 110]
LOWER_RAMP_START_PU = 96 / 110
UPPER_RAMP_END_PU = 127 / 110
UPPER_RAMP_VOLTAGES_PU = [120 / 110, 123 / 110, 127 / 110]
WIDEST_CAPACITIVE_VARIANT = 0
WIDEST_INDUCTIVE_VARIANT = 2


def documented_bounds(voltage_pu, variant):
    envelope = q_control.VDE_AR_N_4120.qv_area
    lower, upper = envelope.q_flexibility(voltage_pu, variant)
    return float(lower), float(upper)


def single_period_hc_model():
    net = pp.create_empty_network(sn_mva=10.0)
    buses = []
    for _ in range(3):
        buses.append(pp.create_bus(net, 20.0))
    pp.create_ext_grid(net, buses[0], vm_pu=1.0)
    pp.create_line_from_parameters(
        net,
        buses[0],
        buses[1],
        4.0,
        r_ohm_per_km=0.4,
        x_ohm_per_km=0.2,
        c_nf_per_km=0,
        max_i_ka=0.3,
    )
    pp.create_line_from_parameters(
        net,
        buses[1],
        buses[2],
        4.0,
        r_ohm_per_km=0.4,
        x_ohm_per_km=0.2,
        c_nf_per_km=0,
        max_i_ka=0.3,
    )
    pp.create_load(net, buses[2], 0.5, 0.1)
    pp.create_sgen(net, buses[2], p_mw=0.0, wind_hc=True)
    hosting_model = HC_ACOPF(net)
    hosting_model.add_OPF(SWmax=3.0, SWmin=0.0)
    return hosting_model


def multi_period_wind_device():
    net = sb.get_simbench_net("1-LV-rural1--0-sw")
    net.sgen["wind_hc"] = False
    load_buses = list(net.load.bus.unique())
    pp.create_sgen(net, load_buses[2], p_mw=0.0, wind_hc=True)
    model = HC_ACOPF_multi_period(net, toT=2)
    model.add_OPF(SWmax=0.2, SWmin=0.0)
    return model._windpower()


def effective_bounds(model, voltage_pu):
    upper_line = model.m_qu_max * voltage_pu + model.qu_max
    lower_line = model.m_qu_min * voltage_pu + model.qu_min
    effective_upper = min(upper_line, model.qp_max)
    effective_lower = max(lower_line, model.qp_min)
    return effective_lower, effective_upper


def test_upper_bound_equals_documented_upper_ramp():
    model = single_period_hc_model()
    for voltage_pu in VOLTAGES_PU:
        _, effective_upper = effective_bounds(model, voltage_pu)
        _, documented_upper = documented_bounds(
            voltage_pu, WIDEST_CAPACITIVE_VARIANT
        )
        assert effective_upper == pytest.approx(
            documented_upper, abs=TOLERANCE_RATIO
        )


def test_lower_bound_equals_documented_lower_ramp():
    model = single_period_hc_model()
    for voltage_pu in VOLTAGES_PU:
        effective_lower, _ = effective_bounds(model, voltage_pu)
        documented_lower, _ = documented_bounds(
            voltage_pu, WIDEST_INDUCTIVE_VARIANT
        )
        assert effective_lower == pytest.approx(
            documented_lower, abs=TOLERANCE_RATIO
        )


def test_bounds_are_never_looser_than_the_documented_envelope():
    model = single_period_hc_model()
    voltages_pu = [0.8 + 0.01 * step for step in range(0, 61)]
    for voltage_pu in voltages_pu:
        effective_lower, effective_upper = effective_bounds(model, voltage_pu)
        _, documented_upper = documented_bounds(
            voltage_pu, WIDEST_CAPACITIVE_VARIANT
        )
        documented_lower, _ = documented_bounds(
            voltage_pu, WIDEST_INDUCTIVE_VARIANT
        )
        assert effective_upper <= documented_upper + TOLERANCE_RATIO
        assert effective_lower >= documented_lower - TOLERANCE_RATIO


def test_single_and_multi_period_models_use_identical_constants():
    single = single_period_hc_model()
    device = multi_period_wind_device()
    assert device.qu_max == pytest.approx(single.qu_max, abs=1e-12)
    assert device.m_qu_max == pytest.approx(single.m_qu_max, abs=1e-12)
    assert device.qu_min == pytest.approx(single.qu_min, abs=1e-12)
    assert device.m_qu_min == pytest.approx(single.m_qu_min, abs=1e-12)
    assert device.qp_max == pytest.approx(single.qp_max, abs=1e-12)
    assert device.qp_min == pytest.approx(single.qp_min, abs=1e-12)
