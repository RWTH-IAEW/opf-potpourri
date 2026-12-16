# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""The independent branch physics of `validate_solution`, without a solver.

The module `potpourri.validation.physics_ac` recomputes line and
transformer flows from raw element data and given bus voltages. It is trusted
only because it is checked here against two things the model cannot
influence: a hand-derived analytic case and `pandapower.runpp`.

Analytic case (base 10 MVA, 20 kV, series impedance 0.02 + j0.04 p.u., no
shunt, slack 1 + j0, load 5.92 MW and 1.84 MVAr):

    V1 = 0.98 - j0.02         I01 = (V0 - V1) / z = 0.6 - j0.2
    S01 = V0 * conj(I01)  = 0.6 + j0.2 p.u. = 6 MW + 2 MVAr
    S10 = -V1 * conj(I01) = -(0.592 + j0.184) p.u. = -5.92 MW - 1.84 MVAr
    loss = 0.08 MW + 0.16 MVAr
"""

import math

import pandapower as pp
import pytest

from potpourri.validation.physics_ac import (
    compute_bus_residuals,
    compute_line_flows,
    compute_shunt_consumption,
    compute_trafo_flows,
    complex_voltage,
)
from potpourri.validation.physics_dc import (
    compute_dc_bus_residuals,
    compute_dc_line_flows,
    compute_dc_trafo_flows,
)

BASE_MVA = 10.0
NOMINAL_KV = 20.0
FREQUENCY_HZ = 50.0


def _tables(net):
    tables = {}
    for name in ("bus", "line", "trafo", "shunt", "switch"):
        tables[name] = net[name].copy()
    return tables


def _two_bus_net():
    net = pp.create_empty_network(sn_mva=BASE_MVA)
    base_ohm = NOMINAL_KV**2 / BASE_MVA
    first = pp.create_bus(net, NOMINAL_KV)
    second = pp.create_bus(net, NOMINAL_KV)
    pp.create_ext_grid(net, first, vm_pu=1.0, va_degree=0.0)
    pp.create_line_from_parameters(
        net,
        first,
        second,
        length_km=1.0,
        r_ohm_per_km=0.02 * base_ohm,
        x_ohm_per_km=0.04 * base_ohm,
        c_nf_per_km=0.0,
        max_i_ka=1.0,
    )
    pp.create_load(net, second, p_mw=5.92, q_mvar=1.84)
    return net


def test_analytic_two_bus_flows_at_both_ends():
    net = _two_bus_net()
    voltage_second = 0.98 - 0.02j
    magnitudes = {0: 1.0, 1: abs(voltage_second)}
    angles = {0: 0.0, 1: math.atan2(voltage_second.imag, voltage_second.real)}
    flows = compute_line_flows(_tables(net), FREQUENCY_HZ, magnitudes, angles)
    flow = flows[0]
    assert flow.from_mw == pytest.approx(6.0, abs=1e-9)
    assert flow.from_mvar == pytest.approx(2.0, abs=1e-9)
    assert flow.to_mw == pytest.approx(-5.92, abs=1e-9)
    assert flow.to_mvar == pytest.approx(-1.84, abs=1e-9)
    assert flow.from_mw + flow.to_mw == pytest.approx(0.08, abs=1e-9)
    assert flow.from_mvar + flow.to_mvar == pytest.approx(0.16, abs=1e-9)
    # 0.6 - j0.2 p.u. on the 10 MVA base: I = |I_pu| * S_base / (sqrt(3) U)
    current_pu = abs(0.6 - 0.2j)
    expected_current_ka = current_pu * BASE_MVA / (math.sqrt(3.0) * NOMINAL_KV)
    assert flow.from_current_ka == pytest.approx(
        expected_current_ka, rel=1e-12
    )
    assert flow.to_current_ka == pytest.approx(expected_current_ka, rel=1e-12)


def test_analytic_two_bus_balance_closes_with_the_load():
    net = _two_bus_net()
    voltage_second = 0.98 - 0.02j
    magnitudes = {0: 1.0, 1: abs(voltage_second)}
    angles = {0: 0.0, 1: math.atan2(voltage_second.imag, voltage_second.real)}
    tables = _tables(net)
    flows = compute_line_flows(tables, FREQUENCY_HZ, magnitudes, angles)
    residual = compute_bus_residuals(
        [0, 1],
        list(flows.values()),
        injection_mw={0: 6.0, 1: -5.92},
        injection_mvar={0: 2.0, 1: -1.84},
        shunt_consumption=compute_shunt_consumption(tables, magnitudes),
    )
    for bus in (0, 1):
        assert residual[bus][0] == pytest.approx(0.0, abs=1e-9)
        assert residual[bus][1] == pytest.approx(0.0, abs=1e-9)


def _feeder_with_transformer(tap_side, tap_position, shift_degree):
    net = pp.create_empty_network(sn_mva=BASE_MVA)
    high = pp.create_bus(net, 110.0)
    medium = pp.create_bus(net, 20.0)
    end = pp.create_bus(net, 20.0)
    pp.create_ext_grid(net, high, vm_pu=1.01, va_degree=0.0)
    pp.create_transformer_from_parameters(
        net,
        high,
        medium,
        sn_mva=25.0,
        vn_hv_kv=110.0,
        vn_lv_kv=21.0,
        vk_percent=12.0,
        vkr_percent=0.4,
        pfe_kw=20.0,
        i0_percent=0.1,
        shift_degree=shift_degree,
        tap_side=tap_side,
        tap_neutral=0,
        tap_min=-5,
        tap_max=5,
        tap_step_percent=1.5,
        tap_pos=tap_position,
        tap_changer_type="Ratio",
    )
    pp.create_line_from_parameters(
        net,
        medium,
        end,
        length_km=8.0,
        r_ohm_per_km=0.2,
        x_ohm_per_km=0.35,
        c_nf_per_km=220.0,
        max_i_ka=0.4,
        parallel=2,
    )
    pp.create_load(net, end, p_mw=12.0, q_mvar=4.0)
    pp.create_shunt(net, medium, q_mvar=-1.5, p_mw=0.05)
    return net


@pytest.mark.parametrize(
    "tap_side,tap_position,shift_degree",
    [
        ("hv", 0, 0.0),
        ("hv", 2, 30.0),
        ("lv", -3, 0.0),
        ("lv", 2, 150.0),
    ],
)
def test_branch_flows_match_pandapower_at_every_end(
    tap_side, tap_position, shift_degree
):
    net = _feeder_with_transformer(tap_side, tap_position, shift_degree)
    pp.runpp(
        net,
        calculate_voltage_angles=True,
        trafo_model="t",
        tolerance_mva=1e-10,
    )
    magnitudes = {}
    angles = {}
    for bus in net.bus.index:
        magnitudes[int(bus)] = float(net.res_bus.at[bus, "vm_pu"])
        angles[int(bus)] = math.radians(
            float(net.res_bus.at[bus, "va_degree"])
        )
    tables = _tables(net)
    line_flows = compute_line_flows(tables, FREQUENCY_HZ, magnitudes, angles)
    trafo_flows = compute_trafo_flows(tables, magnitudes, angles)
    line = line_flows[0]
    expected_line = net.res_line.loc[0]
    assert line.from_mw == pytest.approx(expected_line.p_from_mw, abs=1e-6)
    assert line.from_mvar == pytest.approx(expected_line.q_from_mvar, abs=1e-6)
    assert line.to_mw == pytest.approx(expected_line.p_to_mw, abs=1e-6)
    assert line.to_mvar == pytest.approx(expected_line.q_to_mvar, abs=1e-6)
    assert line.from_current_ka == pytest.approx(
        expected_line.i_from_ka, rel=1e-6
    )
    assert line.to_current_ka == pytest.approx(expected_line.i_to_ka, rel=1e-6)
    trafo = trafo_flows[0]
    expected_trafo = net.res_trafo.loc[0]
    assert trafo.from_mw == pytest.approx(expected_trafo.p_hv_mw, abs=1e-6)
    assert trafo.from_mvar == pytest.approx(expected_trafo.q_hv_mvar, abs=1e-6)
    assert trafo.to_mw == pytest.approx(expected_trafo.p_lv_mw, abs=1e-6)
    assert trafo.to_mvar == pytest.approx(expected_trafo.q_lv_mvar, abs=1e-6)
    assert trafo.from_current_ka == pytest.approx(
        expected_trafo.i_hv_ka, rel=1e-5
    )
    shunts = compute_shunt_consumption(tables, magnitudes)
    expected_shunt = net.res_shunt.loc[0]
    assert shunts[1][0] == pytest.approx(expected_shunt.p_mw, abs=1e-6)
    assert shunts[1][1] == pytest.approx(expected_shunt.q_mvar, abs=1e-6)


def test_a_changed_tap_position_changes_the_independent_flows():
    net = _feeder_with_transformer("hv", 0, 0.0)
    pp.runpp(net, calculate_voltage_angles=True, trafo_model="t")
    magnitudes = {
        int(bus): float(net.res_bus.at[bus, "vm_pu"]) for bus in net.bus.index
    }
    angles = {
        int(bus): math.radians(float(net.res_bus.at[bus, "va_degree"]))
        for bus in net.bus.index
    }
    tables = _tables(net)
    neutral = compute_trafo_flows(tables, magnitudes, angles)[0]
    tapped = compute_trafo_flows(tables, magnitudes, angles, {0: 4})[0]
    assert abs(tapped.to_mvar - neutral.to_mvar) > 0.1


def test_a_line_with_one_open_end_draws_only_its_own_charging_power():
    """The open end carries nothing; the closed end feeds the whole line.

    Seen from the closed (to) end the line is its half shunt in parallel with
    the series impedance followed by the other half shunt:
    `Y = y_half + 1 / (z + 1 / y_half)`, `S = U^2 * conj(Y)` (U in kV, Y in
    S, S in MVA). The small active power is the loss of the charging current
    in the series resistance.
    """
    net = _feeder_with_transformer("hv", 0, 0.0)
    pp.create_switch(net, 1, 0, et="l", closed=False)
    tables = _tables(net)
    magnitudes = {0: 1.0, 1: 1.0, 2: 1.0}
    angles = {0: 0.0, 1: 0.0, 2: 0.0}
    flow = compute_line_flows(tables, FREQUENCY_HZ, magnitudes, angles)[0]
    assert flow.from_mw == 0.0
    assert flow.from_mvar == 0.0
    assert flow.from_current_ka == 0.0
    series_impedance_ohm = complex(0.2, 0.35) * 8.0 / 2.0
    capacitance_f = 220e-9 * 8.0 * 2.0
    half_shunt_s = 1j * 2.0 * math.pi * FREQUENCY_HZ * capacitance_f / 2.0
    input_admittance_s = half_shunt_s + 1.0 / (
        series_impedance_ohm + 1.0 / half_shunt_s
    )
    expected = NOMINAL_KV**2 * input_admittance_s.conjugate()
    assert flow.to_mw == pytest.approx(expected.real, rel=1e-9)
    assert flow.to_mvar == pytest.approx(expected.imag, rel=1e-9)
    assert flow.to_mw > 0.0
    assert flow.to_mvar < 0.0


def test_dc_angle_difference_for_fifty_megawatt_on_a_hundred_mva_base():
    net = pp.create_empty_network(sn_mva=100.0)
    first = pp.create_bus(net, 110.0)
    second = pp.create_bus(net, 110.0)
    base_ohm = 110.0**2 / 100.0
    pp.create_line_from_parameters(
        net,
        first,
        second,
        length_km=1.0,
        r_ohm_per_km=0.0,
        x_ohm_per_km=0.1 * base_ohm,
        c_nf_per_km=0.0,
        max_i_ka=1.0,
    )
    angles = {int(first): 0.05, int(second): 0.0}
    flows = compute_dc_line_flows(_tables(net), angles, "matpower")
    assert flows[0].from_mw == pytest.approx(50.0, rel=1e-12)
    assert flows[0].to_mw == pytest.approx(-50.0, rel=1e-12)
    residual = compute_dc_bus_residuals(
        [0, 1], list(flows.values()), {0: 50.0, 1: -50.0}, {}
    )
    assert residual[0] == pytest.approx(0.0, abs=1e-9)
    assert residual[1] == pytest.approx(0.0, abs=1e-9)


def test_dc_conventions_differ_with_a_resistive_branch():
    net = pp.create_empty_network(sn_mva=100.0)
    first = pp.create_bus(net, 110.0)
    second = pp.create_bus(net, 110.0)
    base_ohm = 110.0**2 / 100.0
    pp.create_line_from_parameters(
        net,
        first,
        second,
        length_km=1.0,
        r_ohm_per_km=0.05 * base_ohm,
        x_ohm_per_km=0.1 * base_ohm,
        c_nf_per_km=0.0,
        max_i_ka=1.0,
    )
    angles = {int(first): 0.05, int(second): 0.0}
    matpower = compute_dc_line_flows(_tables(net), angles, "matpower")[0]
    powermodels = compute_dc_line_flows(_tables(net), angles, "powermodels")[0]
    assert matpower.from_mw == pytest.approx(50.0, rel=1e-12)
    assert powermodels.from_mw == pytest.approx(
        0.05 * 0.1 / (0.05**2 + 0.1**2) * 100.0, rel=1e-12
    )
    with pytest.raises(ValueError):
        compute_dc_line_flows(_tables(net), angles, "unknown")


def test_dc_phase_shifter_enters_the_matpower_flow_only():
    net = pp.create_empty_network(sn_mva=100.0)
    high = pp.create_bus(net, 110.0)
    low = pp.create_bus(net, 20.0)
    pp.create_transformer_from_parameters(
        net,
        high,
        low,
        sn_mva=100.0,
        vn_hv_kv=110.0,
        vn_lv_kv=20.0,
        vk_percent=10.0,
        vkr_percent=0.0,
        pfe_kw=0.0,
        i0_percent=0.0,
        shift_degree=30.0,
    )
    angles = {int(high): 0.0, int(low): 0.0}
    matpower = compute_dc_trafo_flows(_tables(net), angles, "matpower")[0]
    powermodels = compute_dc_trafo_flows(_tables(net), angles, "powermodels")[
        0
    ]
    assert matpower.from_mw == pytest.approx(
        -math.radians(30.0) / 0.1 * 100.0, rel=1e-9
    )
    assert powermodels.from_mw == pytest.approx(0.0, abs=1e-12)


def test_complex_voltage_is_magnitude_times_unit_phasor():
    voltage = complex_voltage(0.98, math.radians(-30.0))
    assert abs(voltage) == pytest.approx(0.98)
    assert math.degrees(math.atan2(voltage.imag, voltage.real)) == (
        pytest.approx(-30.0)
    )
