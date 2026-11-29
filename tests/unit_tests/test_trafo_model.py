# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""The base power flow honours `TRAFO_MODEL_KEY` (pi vs pandapower's T model)."""

import numpy as np
import pandapower as pp

from potpourri.models.basemodel import TRAFO_MODEL_KEY, Basemodel


def _net():
    net = pp.create_empty_network()
    hv = pp.create_bus(net, 110.0)
    lv = pp.create_bus(net, 20.0)
    pp.create_ext_grid(net, hv)
    pp.create_transformer_from_parameters(
        net, hv, lv, sn_mva=40.0, vn_hv_kv=110.0, vn_lv_kv=20.0,
        vk_percent=12.0, vkr_percent=0.4, pfe_kw=0.0, i0_percent=8.0,
    )  # fmt: skip
    pp.create_load(net, lv, p_mw=10.0)
    return net


def _trafo_xb(net):
    br = net._ppc["branch"][0]
    return br[3].real, br[4].real


def test_default_is_pandapower_t_model():
    x_t, b_t = _trafo_xb(Basemodel(_net()).net)
    net = _net()
    net[TRAFO_MODEL_KEY] = "pi"
    x_pi, b_pi = _trafo_xb(Basemodel(net).net)
    assert x_pi != x_t  # the magnetising branch changes the series term
    assert b_pi != b_t


def test_pi_model_reproduces_the_nameplate_impedance():
    net = _net()
    net[TRAFO_MODEL_KEY] = "pi"
    model_net = Basemodel(net).net
    x_pi, _ = _trafo_xb(model_net)
    # series reactance in p.u. on the ppc base: z = vk, x = sqrt(z^2 - r^2)
    base = model_net._ppc["baseMVA"]
    z = 0.12 * base / 40
    r = 0.004 * base / 40
    assert np.isclose(x_pi, np.sqrt(z**2 - r**2), rtol=1e-3)


def test_fallback_without_power_flow_keeps_the_trafo_model(monkeypatch):
    """The zero-reactance fallback builds its `ppc` with the requested model.

    `runpp` sets `net._options` before it raises; the fallback relies on that.
    """
    real_runpp = pp.runpp

    def runpp_then_fail(net, **kwargs):
        real_runpp(net, **kwargs)  # sets net._options like the failing call
        raise FloatingPointError("divide by zero")

    def dcpp_fails(net, **kwargs):
        raise FloatingPointError("divide by zero")

    monkeypatch.setattr(pp, "runpp", runpp_then_fail)
    monkeypatch.setattr(pp, "rundcpp", dcpp_fails)
    net = _net()
    net[TRAFO_MODEL_KEY] = "pi"
    x_fallback, _ = _trafo_xb(Basemodel(net).net)
    monkeypatch.undo()
    net = _net()
    net[TRAFO_MODEL_KEY] = "pi"
    x_pi, _ = _trafo_xb(Basemodel(net).net)
    assert np.isclose(x_fallback, x_pi, rtol=1e-12)
