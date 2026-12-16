# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Branch handling of the PGLib loader and the limits of a PGLib solve.

Each test writes a tiny MATPOWER case to ``tmp_path`` (no submodule needed)
and checks the loader or the model against what the raw file says. The
expected values are derived from the raw branch rows (MATPOWER pi model),
never from the code under test.

* PGL-F01: a positive ``BR_B`` on a transformer (capacitive charging) was
  turned into an inductive magnetising branch by pandapower;
* PGL-F02: an untapped branch in parallel with a transformer used up the
  transformer's match, so its tap stayed on the wrong side;
* PGL-F03: ``BR_STATUS = 0`` was lost on branches that pandapower stores as
  ``net.impedance`` (phantom branch in the model);
* PGL-F04: angle limits of impedance branches never reached the model when
  ``net.line`` is empty;
* PGL-H01: angle limits of a transformer pandapower stores backwards must be
  mirrored;
* PGL-F05: ``add_OPF`` defaults ignore the angle limits of a PGLib network;
  the documented options honour them and the defaults now warn.
"""

import warnings

import pyomo.environ as pyo
import pytest

from potpourri.benchmarks import PGLIB_OPF_OPTIONS, load_pglib_case
from potpourri.models.ACOPF_base import ACOPF
from potpourri.models.cost_objective import add_poly_cost_objective

CASE_HEADER = """function mpc = {name}
mpc.version = '2';
mpc.baseMVA = 100;
"""

GENERATORS_AND_COSTS = """mpc.gen = [
\t1\t0\t0\t300\t-300\t1\t100\t1\t300\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0;
\t2\t0\t0\t100\t-100\t1\t100\t1\t100\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0;
];
mpc.gencost = [
\t2\t0\t0\t3\t0.0\t20\t0;
\t2\t0\t0\t3\t0.0\t30\t0;
];
"""


def write_case(path, name, bus_rows, branch_rows):
    """Write a two-generator MATPOWER case to ``path`` and return the path."""
    text = CASE_HEADER.format(name=name)
    text += "mpc.bus = [\n" + "\n".join(bus_rows) + "\n];\n"
    text += GENERATORS_AND_COSTS
    text += "mpc.branch = [\n" + "\n".join(branch_rows) + "\n];\n"
    path.write_text(text)
    return path


# bus 1: slack, 110 kV; bus 2: 80 MW + 20 MVAr load, 20 kV
HIGH_AND_LOW_BUSES = [
    "\t1\t3\t0\t0\t0\t0\t1\t1\t0\t110\t1\t1.1\t0.9;",
    "\t2\t2\t80\t20\t0\t0\t1\t1\t0\t20\t1\t1.1\t0.9;",
]
# bus 1: slack, 20 kV; bus 2: load, 110 kV (the from bus is the LV side)
LOW_AND_HIGH_BUSES = [
    "\t1\t3\t0\t0\t0\t0\t1\t1\t0\t20\t1\t1.1\t0.9;",
    "\t2\t2\t120\t30\t0\t0\t1\t1\t0\t110\t1\t1.1\t0.9;",
]


def build_acopf(net, **add_opf_options):
    """Wrap a loaded net in an AC model with the cost objective."""
    model = ACOPF(net)
    model.add_OPF(**add_opf_options)
    add_poly_cost_objective(model, allow_quadratic=True)
    return model


def test_pgl_f01_capacitive_transformer_charging_keeps_its_sign(tmp_path):
    """The model's transformer self susceptance is -x/(r^2+x^2) + b/2 from the raw row."""
    branch_rows = [
        "\t1\t2\t0.002\t0.04\t0.02\t300\t300\t300\t1.05\t0\t1\t-30\t30;"
    ]
    path = write_case(
        tmp_path / "pglib_opf_f01.m", "f01", HIGH_AND_LOW_BUSES, branch_rows
    )
    net = load_pglib_case(path)
    assert bool(net.trafo["capacitive_magnetising"].iloc[0])

    model = build_acopf(net)
    resistance_pu = 0.002
    reactance_pu = 0.04
    charging_pu = 0.02
    series_susceptance_pu = -reactance_pu / (
        resistance_pu**2 + reactance_pu**2
    )
    expected_self_susceptance_pu = series_susceptance_pu + charging_pu / 2
    actual_self_susceptance_pu = pyo.value(model.model.BiiT[0])
    assert actual_self_susceptance_pu == pytest.approx(
        expected_self_susceptance_pu, rel=1e-6
    )


def test_pgl_f01_inductive_transformer_is_not_flagged(tmp_path):
    """Control: b = 0 and b < 0 transformers keep pandapower's inductive branch."""
    branch_rows = [
        "\t1\t2\t0.002\t0.04\t-0.02\t300\t300\t300\t1.05\t0\t1\t-30\t30;"
    ]
    path = write_case(
        tmp_path / "pglib_opf_f01c.m", "f01c", HIGH_AND_LOW_BUSES, branch_rows
    )
    net = load_pglib_case(path)
    assert not bool(net.trafo["capacitive_magnetising"].iloc[0])
    model = build_acopf(net)
    series_susceptance_pu = -0.04 / (0.002**2 + 0.04**2)
    assert pyo.value(model.model.BiiT[0]) == pytest.approx(
        series_susceptance_pu - 0.02 / 2, rel=1e-6
    )


def test_pgl_f02_parallel_untapped_branch_does_not_block_tap_alignment(
    tmp_path,
):
    """Branch A (untapped, impedance) must not use up the transformer branch B."""
    branch_rows = [
        "\t1\t2\t0.002\t0.05\t0\t300\t300\t300\t0\t0\t1\t-30\t30;",
        "\t1\t2\t0.002\t0.04\t0\t300\t300\t300\t1.05\t0\t1\t-30\t30;",
    ]
    path = write_case(
        tmp_path / "pglib_opf_f02.m", "f02", LOW_AND_HIGH_BUSES, branch_rows
    )
    net = load_pglib_case(path)
    assert len(net.trafo) == 1
    assert len(net.impedance) == 1
    # MATPOWER's from bus (bus 1, 20 kV) is the low-voltage side, so the
    # tap acts on the lv side
    assert net.trafo.tap_side.iloc[0] == "lv"


def test_pgl_f02_phase_shift_of_parallel_trafo_is_mirrored(tmp_path):
    """The shift sign flips for the transformer even with an untapped parallel branch."""
    branch_rows = [
        "\t1\t2\t0.002\t0.05\t0\t300\t300\t300\t0\t0\t1\t-30\t30;",
        "\t1\t2\t0.002\t0.04\t0\t300\t300\t300\t1.0\t5\t1\t-30\t30;",
    ]
    path = write_case(
        tmp_path / "pglib_opf_f02s.m", "f02s", LOW_AND_HIGH_BUSES, branch_rows
    )
    net = load_pglib_case(path)
    assert net.trafo.shift_degree.iloc[0] == pytest.approx(-5.0)


def test_pgl_f03_out_of_service_impedance_branch_stays_out(tmp_path):
    """Raw status 0 on a branch stored as net.impedance must not carry power."""
    branch_rows = [
        "\t1\t2\t0.002\t0.04\t0\t300\t300\t300\t0\t0\t1\t-30\t30;",
        "\t1\t2\t0.002\t0.04\t0\t300\t300\t300\t0\t0\t0\t-30\t30;",
    ]
    path = write_case(
        tmp_path / "pglib_opf_f03.m", "f03", HIGH_AND_LOW_BUSES, branch_rows
    )
    net = load_pglib_case(path)
    assert list(net.impedance.in_service) == [True, False]

    model = ACOPF(net)
    in_service_branches = len(list(model.model.L))
    assert in_service_branches == 1


def test_pgl_f04_angle_limits_of_impedance_branches_reach_the_model(tmp_path):
    """net.line is empty: the angle limit still has to become a constraint."""
    branch_rows = ["\t1\t2\t0.002\t0.04\t0\t300\t300\t300\t0\t0\t1\t-5\t5;"]
    path = write_case(
        tmp_path / "pglib_opf_f04.m", "f04", HIGH_AND_LOW_BUSES, branch_rows
    )
    net = load_pglib_case(path)
    assert net.line.empty
    model = build_acopf(net, **PGLIB_OPF_OPTIONS)
    assert len(model.model.line_angle_diff) == 1


def test_pgl_h01_angle_limits_follow_the_direction_pandapower_chose(tmp_path):
    """MATPOWER limits angle(from)-angle(to); pandapower's trafo runs hv to lv."""
    # from bus 1 is the 20 kV side, so pandapower's hv bus is MATPOWER's to bus
    branch_rows = [
        "\t1\t2\t0.002\t0.04\t0\t300\t300\t300\t1.05\t0\t1\t-5\t10;"
    ]
    path = write_case(
        tmp_path / "pglib_opf_h01.m", "h01", LOW_AND_HIGH_BUSES, branch_rows
    )
    net = load_pglib_case(path)
    # angle(hv) - angle(lv) = -(angle(from) - angle(to)) lies in [-10, 5]
    assert net.trafo.angmin_degree.iloc[0] == pytest.approx(-10.0)
    assert net.trafo.angmax_degree.iloc[0] == pytest.approx(5.0)


def test_angle_limits_of_untapped_line_keep_their_direction(tmp_path):
    """Control: a line keeps the MATPOWER limits unchanged."""
    buses = [
        "\t1\t3\t0\t0\t0\t0\t1\t1\t0\t110\t1\t1.1\t0.9;",
        "\t2\t2\t80\t20\t0\t0\t1\t1\t0\t110\t1\t1.1\t0.9;",
    ]
    branch_rows = ["\t1\t2\t0.002\t0.04\t0\t300\t300\t300\t0\t0\t1\t-5\t10;"]
    path = write_case(
        tmp_path / "pglib_opf_h01c.m", "h01c", buses, branch_rows
    )
    net = load_pglib_case(path)
    assert net.line.angmin_degree.iloc[0] == pytest.approx(-5.0)
    assert net.line.angmax_degree.iloc[0] == pytest.approx(10.0)


def _solved_angle_difference_degree(model):
    """Angle difference bus 1 minus bus 2 of the solved two-bus model, in degrees."""
    pyomo_model = model.model
    first = pyo.value(pyomo_model.delta[0])
    second = pyo.value(pyomo_model.delta[1])
    return (first - second) * 180.0 / 3.141592653589793


def _two_bus_case_with_binding_angle_limit(tmp_path):
    """80 MW load at bus 2, cheap generator at bus 1, angle limit 1 degree.

    The limit allows about sin(1 deg) / x * 100 = 43 MW over the branch, so
    the dearer generator at bus 2 must cover the rest.
    """
    buses = [
        "\t1\t3\t0\t0\t0\t0\t1\t1\t0\t110\t1\t1.1\t0.9;",
        "\t2\t2\t80\t0\t0\t0\t1\t1\t0\t110\t1\t1.1\t0.9;",
    ]
    branch_rows = ["\t1\t2\t0.0\t0.04\t0\t300\t300\t300\t0\t0\t1\t-1\t1;"]
    return write_case(tmp_path / "pglib_opf_f05.m", "f05", buses, branch_rows)


def test_pgl_f05_documented_options_honour_the_angle_limit(tmp_path):
    """With PGLIB_OPF_OPTIONS the solved angle difference stays within 1 degree."""
    path = _two_bus_case_with_binding_angle_limit(tmp_path)
    model = build_acopf(load_pglib_case(path), **PGLIB_OPF_OPTIONS)
    results = model.solve(solver="ipopt", to_net=False)
    assert pyo.check_optimal_termination(results)
    assert abs(_solved_angle_difference_degree(model)) <= 1.0 + 1e-6


def test_pgl_f05_defaults_ignore_the_angle_limit_and_warn(tmp_path):
    """The add_OPF defaults solve the relaxed problem; the user is told so."""
    path = _two_bus_case_with_binding_angle_limit(tmp_path)
    net = load_pglib_case(path)
    with pytest.warns(UserWarning, match="not enforced"):
        model = build_acopf(net)
    results = model.solve(solver="ipopt", to_net=False)
    assert pyo.check_optimal_termination(results)
    assert abs(_solved_angle_difference_degree(model)) > 1.5


def test_pgl_f05_documented_options_do_not_warn(tmp_path):
    """No warning when the limits are honoured, and none for non-PGLib networks."""
    path = _two_bus_case_with_binding_angle_limit(tmp_path)
    net = load_pglib_case(path)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        build_acopf(net, **PGLIB_OPF_OPTIONS)


def test_pgl_f05_option_values_are_the_documented_ones():
    assert PGLIB_OPF_OPTIONS == {
        "thermal_limit": "mva",
        "angle_limits": True,
        "free_slack_vm": True,
    }
