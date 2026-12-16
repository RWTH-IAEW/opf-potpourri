# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Sgen labels versus model positions: costs, results and profiles.

pandapower names a static generator by its label (the row index of
`net.sgen`); the Pyomo models name it by position `0..n-1`. The two differ
whenever the sgen table is not in label order or the labels are not
contiguous. These tests pin that the result does not depend on row order or
label values.

Single-period case (hand-solved): two buses, a 2 MW load at the second bus,
two controllable sgens at the load bus, a slack import that is allowed but
expensive (50 EUR/MWh) and no export. The sgen with the cheap cost
(1 EUR/MWh) is limited to 1.5 MW, the dear one (5 EUR/MWh) to 2.0 MW. The
optimum is 1.5 MW cheap plus 0.5 MW dear and no import, costing
1.5 * 1 + 0.5 * 5 = 4.0 EUR. The limits are asymmetric on purpose: with equal
limits two mapping mistakes cancel and the error stays invisible.

Multi-period case: on a SimBench LV network every sgen must receive its own
absolute profile, compared against `simbench.get_absolute_values`.
"""

import copy

import pandapower as pp
import pyomo.environ as pyo
import pytest
import simbench as sb

from potpourri.models.cost_objective import add_poly_cost_objective
from potpourri.models.DCOPF import DCOPF
from potpourri.models_multi_period.ACOPF_multi_period import (
    ACOPF_multi_period,
)

CHEAP_SGEN_LIMIT_MW = 1.5
CHEAP_SGEN_COST_EUR_PER_MWH = 1.0
DEAR_SGEN_LIMIT_MW = 2.0
DEAR_SGEN_COST_EUR_PER_MWH = 5.0
EXPECTED_TOTAL_COST_EUR = 4.0
EXPECTED_CHEAP_DISPATCH_MW = 1.5
EXPECTED_DEAR_DISPATCH_MW = 0.5
POWER_TOLERANCE_MW = 1e-6
COST_TOLERANCE_EUR = 1e-6

SIMBENCH_CODE = "1-LV-rural1--0-sw"
# Summer peak of the PV profile; the first day of the data has no PV at all,
# so a profile mix-up there could not be seen.
FIRST_TIME_STEP = 14060
NUMBER_OF_TIME_STEPS = 8
MINIMUM_NUMBER_OF_DISTINGUISHABLE_PROFILES = 2
PROFILE_TOLERANCE_MW = 1e-9


def _build_two_sgen_network(cheap_label, dear_label, labels_in_row_order):
    """Build the hand-solved two-sgen network.

    Args:
        cheap_label: Label of the sgen with the cheap cost and 1.5 MW limit.
        dear_label: Label of the sgen with the dear cost and 2.0 MW limit.
        labels_in_row_order: Both labels, in the order the sgen rows are
            created in `net.sgen`.

    Returns:
        A pandapower network with poly costs that name the sgens by label.
    """
    net = pp.create_empty_network(sn_mva=100.0, f_hz=50.0)
    slack_bus = pp.create_bus(net, 110.0, min_vm_pu=0.9, max_vm_pu=1.1)
    load_bus = pp.create_bus(net, 110.0, min_vm_pu=0.9, max_vm_pu=1.1)
    pp.create_ext_grid(
        net,
        slack_bus,
        vm_pu=1.0,
        max_p_mw=100.0,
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
    pp.create_load(net, load_bus, p_mw=2.0, q_mvar=0.0)

    limit_mw_of_label = {
        cheap_label: CHEAP_SGEN_LIMIT_MW,
        dear_label: DEAR_SGEN_LIMIT_MW,
    }
    cost_of_label = {
        cheap_label: CHEAP_SGEN_COST_EUR_PER_MWH,
        dear_label: DEAR_SGEN_COST_EUR_PER_MWH,
    }
    for label in labels_in_row_order:
        pp.create_sgen(
            net,
            load_bus,
            p_mw=limit_mw_of_label[label],
            q_mvar=0.0,
            index=label,
            controllable=True,
            min_p_mw=0.0,
            max_p_mw=limit_mw_of_label[label],
            min_q_mvar=-1.0,
            max_q_mvar=1.0,
            sn_mva=4.0,
        )
    for label in labels_in_row_order:
        pp.create_poly_cost(
            net, label, "sgen", cp1_eur_per_mw=cost_of_label[label]
        )
    pp.create_poly_cost(net, 0, "ext_grid", cp1_eur_per_mw=50.0)
    return net


def _solve_single_period(net):
    """Solve the DC OPF with the polynomial cost objective on GLPK.

    Args:
        net: Network from `_build_two_sgen_network`.

    Returns:
        The solved `DCOPF` object. Its `net` carries the results.
    """
    optimiser = DCOPF(copy.deepcopy(net))
    optimiser.add_OPF()
    add_poly_cost_objective(optimiser, allow_quadratic=False)
    results = optimiser.solve(solver="glpk", to_net=True)
    assert pyo.check_optimal_termination(results)
    return optimiser


def _assert_hand_solved_optimum(optimiser, cheap_label, dear_label):
    """Check cost and per-label dispatch against the hand solution.

    Args:
        optimiser: Solved `DCOPF` object.
        cheap_label: Label of the cheap sgen.
        dear_label: Label of the dear sgen.
    """
    total_cost_eur = pyo.value(optimiser.model.obj_poly_cost)
    assert total_cost_eur == pytest.approx(
        EXPECTED_TOTAL_COST_EUR, abs=COST_TOLERANCE_EUR
    )
    cheap_dispatch_mw = float(optimiser.net.res_sgen.at[cheap_label, "p_mw"])
    dear_dispatch_mw = float(optimiser.net.res_sgen.at[dear_label, "p_mw"])
    assert cheap_dispatch_mw == pytest.approx(
        EXPECTED_CHEAP_DISPATCH_MW, abs=POWER_TOLERANCE_MW
    )
    assert dear_dispatch_mw == pytest.approx(
        EXPECTED_DEAR_DISPATCH_MW, abs=POWER_TOLERANCE_MW
    )
    assert cheap_dispatch_mw <= CHEAP_SGEN_LIMIT_MW + POWER_TOLERANCE_MW


def test_rows_in_label_order_give_the_hand_solved_optimum():
    optimiser = _solve_single_period(_build_two_sgen_network(0, 1, [0, 1]))
    _assert_hand_solved_optimum(optimiser, cheap_label=0, dear_label=1)


def test_reversed_sgen_rows_give_the_same_optimum():
    optimiser = _solve_single_period(_build_two_sgen_network(0, 1, [1, 0]))
    _assert_hand_solved_optimum(optimiser, cheap_label=0, dear_label=1)


def test_non_contiguous_sgen_labels_keep_their_costs_and_results():
    optimiser = _solve_single_period(_build_two_sgen_network(3, 9, [3, 9]))
    _assert_hand_solved_optimum(optimiser, cheap_label=3, dear_label=9)


def test_non_contiguous_labels_in_reversed_order():
    optimiser = _solve_single_period(_build_two_sgen_network(9, 3, [9, 3]))
    _assert_hand_solved_optimum(optimiser, cheap_label=9, dear_label=3)


def test_caller_labels_are_restored_on_the_result_tables():
    net = _build_two_sgen_network(9, 3, [9, 3])
    optimiser = _solve_single_period(net)
    assert list(optimiser.net.sgen.index) == [9, 3]
    assert list(optimiser.net.res_sgen.index) == [9, 3]


def test_caller_network_is_not_modified():
    net = _build_two_sgen_network(9, 3, [9, 3])
    sgen_before = net.sgen.copy()
    poly_cost_before = net.poly_cost.copy()
    _solve_single_period(net)
    assert net.sgen.equals(sgen_before)
    assert net.poly_cost.equals(poly_cost_before)


def test_poly_cost_row_for_an_unknown_sgen_label_is_refused():
    net = _build_two_sgen_network(0, 1, [0, 1])
    pp.create_poly_cost(net, 42, "sgen", cp1_eur_per_mw=1.0)
    optimiser = DCOPF(copy.deepcopy(net))
    optimiser.add_OPF()
    with pytest.raises(ValueError, match="42"):
        add_poly_cost_objective(optimiser, allow_quadratic=False)


def _build_simbench_network_with_reversed_rows(reverse_rows):
    """Load the SimBench LV network with controllable sgens.

    Args:
        reverse_rows: If True, reverse the order of the `net.sgen` rows. The
            data and the labels stay the same; only the row order changes.

    Returns:
        The pandapower network, without switches.
    """
    net = sb.get_simbench_net(SIMBENCH_CODE)
    net.sgen["sn_mva"] = net.sgen["sn_mva"].fillna(net.sgen["p_mw"] * 1.1)
    net.sgen["controllable"] = True
    net.sgen["min_p_mw"] = 0.0
    net.sgen["max_p_mw"] = net.sgen["p_mw"]
    net.sgen["max_q_mvar"] = 0.4 * net.sgen["sn_mva"]
    net.sgen["min_q_mvar"] = -0.4 * net.sgen["sn_mva"]
    net.switch.drop(net.switch.index, inplace=True)
    if reverse_rows:
        net.sgen = net.sgen.iloc[::-1]
    return net


def _largest_profile_deviation_mw(reverse_rows):
    """Compare the model's sgen availability with the SimBench profiles.

    Args:
        reverse_rows: Whether the sgen rows are reversed (see
            `_build_simbench_network_with_reversed_rows`).

    Returns:
        The largest absolute deviation in MW between the model's `PsG` of
        each sgen row and the absolute profile of that row's label.
    """
    net = _build_simbench_network_with_reversed_rows(reverse_rows)
    absolute_profiles = sb.get_absolute_values(
        copy.deepcopy(net), profiles_instead_of_study_cases=True
    )
    reference_profiles_mw = absolute_profiles[("sgen", "p_mw")]

    last_time_step = FIRST_TIME_STEP + NUMBER_OF_TIME_STEPS
    optimiser = ACOPF_multi_period(
        copy.deepcopy(net), toT=last_time_step, fromT=FIRST_TIME_STEP
    )
    base_mva = optimiser.model.baseMVA.value

    window = reference_profiles_mw.iloc[FIRST_TIME_STEP:last_time_step]
    number_of_distinguishable_profiles = window.T.drop_duplicates().shape[0]
    assert (
        number_of_distinguishable_profiles
        >= MINIMUM_NUMBER_OF_DISTINGUISHABLE_PROFILES
    ), "identical profiles in the window: a mix-up could not be detected"

    largest_deviation_mw = 0.0
    number_of_comparisons = 0
    for position, label in enumerate(net.sgen.index):
        for time_step in range(FIRST_TIME_STEP, last_time_step):
            expected_mw = float(reference_profiles_mw.at[time_step, label])
            observed_mw = (
                float(optimiser.model.PsG[position, time_step]) * base_mva
            )
            deviation_mw = abs(observed_mw - expected_mw)
            if deviation_mw > largest_deviation_mw:
                largest_deviation_mw = deviation_mw
            number_of_comparisons += 1
    assert number_of_comparisons == len(net.sgen) * NUMBER_OF_TIME_STEPS
    assert number_of_comparisons > 0
    return largest_deviation_mw


def test_multi_period_sgens_receive_their_own_profile_in_original_order():
    assert (
        _largest_profile_deviation_mw(reverse_rows=False)
        < PROFILE_TOLERANCE_MW
    )


def test_multi_period_sgens_receive_their_own_profile_in_reversed_order():
    largest_deviation_mw = _largest_profile_deviation_mw(reverse_rows=True)
    assert largest_deviation_mw < PROFILE_TOLERANCE_MW, (
        f"largest deviation from the label's own profile: "
        f"{largest_deviation_mw:.6f} MW"
    )
