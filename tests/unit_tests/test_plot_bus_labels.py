# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Plot helpers read `res_bus` with the right bus labels.

After a single-period solve `opf.net.res_bus` is indexed by the caller's bus
labels, while `opf.net.sgen.bus` keeps the model's `0..n-1` numbers. The
plot helpers must translate between the two; the five-bus network of
`test_map_network_preparation` has labels 40, 10, 30, 20, 50.
"""

import copy

from potpourri.plotting.plot_functions import (
    _copy_with_model_numbered_res_bus,
    caller_bus_labels_of_model_buses,
    hosting_capacity_qu_envelope,
)
from potpourri.technologies.q_control import (
    hosting_capacity_q_bounds,
    hosting_capacity_qu_lines,
)
from tests.unit_tests.test_map_network_preparation import (
    build_five_bus_net,
    solve_single_period,
)

SGEN_CALLER_BUS_LABEL = 50
VOLTAGE_TOLERANCE_PU = 1e-12


def test_sgen_bus_is_translated_to_the_caller_label_of_res_bus():
    model = solve_single_period(build_five_bus_net())
    net = model.net
    model_buses = list(net.sgen.bus)
    caller_labels = caller_bus_labels_of_model_buses(net, model_buses)
    # the model numbers are 0..n-1, the caller labels are not
    assert max(caller_labels) > len(net.bus) - 1
    assert SGEN_CALLER_BUS_LABEL in caller_labels
    for caller_label in caller_labels:
        assert caller_label in net.res_bus.index


def test_labels_are_unchanged_without_a_bus_origin():
    model = solve_single_period(build_five_bus_net())
    net = copy.deepcopy(model.net)
    del net["_potpourri_bus_origin"]
    assert caller_bus_labels_of_model_buses(net, [0, 3]) == [0, 3]


def test_model_numbered_copy_matches_the_element_tables():
    model = solve_single_period(build_five_bus_net())
    net = model.net
    caller_index_before = list(net.res_bus.index)
    net_copy = _copy_with_model_numbered_res_bus(net)
    assert list(net_copy.res_bus.index) == list(net.bus.index)
    assert list(net.res_bus.index) == caller_index_before
    for sgen_bus in net_copy.sgen.bus:
        assert sgen_bus in net_copy.res_bus.index


def test_qu_envelope_uses_the_hosting_capacity_lines():
    lines = hosting_capacity_qu_lines()
    q_max, q_min = hosting_capacity_q_bounds()
    envelope = hosting_capacity_qu_envelope()
    assert envelope.q_max == q_max
    assert envelope.q_min == q_min
    upper_at_corner = (
        lines.upper_slope_per_pu * envelope.upper_shelf_left_at_pu
        + lines.upper_intercept
    )
    lower_at_corner = (
        lines.lower_slope_per_pu * envelope.lower_shelf_reached_at_pu
        + lines.lower_intercept
    )
    assert abs(upper_at_corner - q_max) < VOLTAGE_TOLERANCE_PU
    assert abs(lower_at_corner - q_min) < VOLTAGE_TOLERANCE_PU
