# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Transformer results are written for every transformer, also without a base flow.

When no base power flow can run (a zero-reactance branch), `net.res_trafo` is
empty. Writing the solution then created rows for the in-service
transformers only, and the positional assignments that follow raised a
`ValueError` after a successful solve whenever a transformer was out of
service (PGLib case2737sop_k and others).
"""

import pandapower as pp
import pyomo.environ as pyo
import pytest

from potpourri.models.DCOPF import DCOPF


def _net_with_an_out_of_service_trafo():
    net = pp.create_empty_network()
    hv = pp.create_bus(net, 110.0, min_vm_pu=0.9, max_vm_pu=1.1)
    lv = pp.create_bus(net, 20.0, min_vm_pu=0.9, max_vm_pu=1.1)
    pp.create_ext_grid(net, hv)
    for in_service in (True, False, True):
        pp.create_transformer_from_parameters(
            net, hv, lv, sn_mva=40.0, vn_hv_kv=110.0, vn_lv_kv=20.0,
            vk_percent=12.0, vkr_percent=0.4, pfe_kw=0.0, i0_percent=0.0,
            in_service=in_service,
        )  # fmt: skip
    pp.create_load(net, lv, p_mw=10.0, q_mvar=2.0)
    return net


@pytest.fixture()
def no_base_power_flow(monkeypatch):
    """Leave the network as a failed base power flow does.

    `runpp` sets `net._options` (which the fallback needs) and fills the
    result tables before it fails; here the tables are emptied again, like
    the zero-reactance case where nothing was ever solved.
    """
    real_runpp = pp.runpp

    def runpp_then_fail(net, **kwargs):
        real_runpp(net, **kwargs)
        for key in list(net.keys()):
            if key.startswith("res_") and hasattr(net[key], "iloc"):
                net[key] = net[key].iloc[0:0]
        raise FloatingPointError("divide by zero")

    def dcpp_fails(net, **kwargs):
        raise FloatingPointError("divide by zero")

    monkeypatch.setattr(pp, "runpp", runpp_then_fail)
    monkeypatch.setattr(pp, "rundcpp", dcpp_fails)


@pytest.mark.integration
def test_every_transformer_gets_a_result_row(no_base_power_flow):
    dcopf = DCOPF(_net_with_an_out_of_service_trafo())
    dcopf.add_OPF()
    dcopf.model.obj = pyo.Objective(
        expr=sum(dcopf.model.pG[g] for g in dcopf.model.G), sense=pyo.minimize
    )
    dcopf.solve(solver="glpk")  # raised a ValueError before the fix

    res = dcopf.net.res_trafo
    assert list(res.index) == list(dcopf.net.trafo.index)
    assert (
        res.loc[1, "p_hv_mw"] == 0.0
    )  # out of service: the DC writer fills 0
    assert res.loc[[0, 2], "p_hv_mw"].notna().all()
    # lossless DC flow: the two transformers in service carry the 10 MW load
    assert res.loc[[0, 2], "p_hv_mw"].sum() == pytest.approx(10.0, abs=1e-6)
