# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Shared pytest fixtures for the potpourri test suite."""

import os
import signal
import socket
import xmlrpc.client

import pytest
import pandapower as pp
import simbench as sb
from pyomo.opt.parallel.manager import ActionManagerError

#: Seconds to wait for the NEOS server to answer a ping before the NEOS
#: tests are skipped as unreachable.
NEOS_PING_TIMEOUT_S = 15

#: Seconds a NEOS solve may take before the test is skipped. The public queue
#: can hold a job for far longer than any local solve (12 minutes per test
#: were seen in CI), and a test that waits for it holds up the whole pipeline.
NEOS_SOLVE_TIMEOUT_S = 300


class NeosTimeout(Exception):
    """A NEOS solve did not answer within the time allowed."""


def call_with_timeout(call, timeout_s):
    """Run ``call()`` and raise `NeosTimeout` if it takes longer than allowed.

    Uses an interval timer and a signal handler, so it works on Unix and in the
    main thread, which is where pytest runs tests. Without ``SIGALRM``
    (Windows) the call runs without a limit.

    Args:
        call: A function without arguments.
        timeout_s: Seconds to allow; fractions are fine.

    Returns:
        Whatever ``call()`` returns.

    Raises:
        NeosTimeout: If ``call()`` did not return in time.
    """
    if not hasattr(signal, "SIGALRM"):
        return call()

    def on_alarm(signum, frame):
        raise NeosTimeout(f"no answer within {timeout_s} s")

    previous = signal.signal(signal.SIGALRM, on_alarm)
    signal.setitimer(signal.ITIMER_REAL, timeout_s)
    try:
        return call()
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def _neos_reachable() -> bool:
    """Whether the public NEOS server answers a ping within the timeout.

    Returns:
        True when `kestrelAMPL().neos.ping()` reports the server alive;
        False on any failure (no network, DNS, timeout, XML-RPC fault).
    """
    previous = socket.getdefaulttimeout()
    socket.setdefaulttimeout(NEOS_PING_TIMEOUT_S)
    try:
        from pyomo.neos.kestrel import kestrelAMPL

        kestrel = kestrelAMPL()
        return kestrel.neos is not None and "alive" in str(kestrel.neos.ping())
    except Exception:  # noqa: BLE001 - any failure means "not reachable"
        return False
    finally:
        socket.setdefaulttimeout(previous)


@pytest.fixture(scope="session")
def neos():
    """Solve a model on NEOS, skipping the test when the service fails us.

    The NEOS tests check the transport to the public NEOS server, not the
    models -- every model they submit is solved locally elsewhere in the
    suite. A server that is unreachable, or that accepts the job and then
    returns no solution (its reply is then ``ERROR: An error occured with
    your submission`` with an empty ``.sol`` file, which Pyomo surfaces as
    an `ActionManagerError`), is a service problem, not a defect in this
    package, so the test is skipped with the reason instead of failing the
    suite. Seen on 2026-10-01, when NEOS's CPLEX queue rejected every
    submission while its IPOPT and CBC queues kept working. A job that the
    queue holds for longer than `NEOS_SOLVE_TIMEOUT_S` is skipped as well.

    Returns:
        A callable ``run(model_obj, **solve_kwargs)`` that calls
        ``model_obj.solve(solver="neos", **solve_kwargs)`` and returns the
        results, or skips the test.
    """
    os.environ.setdefault("NEOS_EMAIL", "test@example.com")
    if not _neos_reachable():
        pytest.skip("NEOS server not reachable")

    def run(model_obj, **solve_kwargs):
        """Submit to NEOS; skip the calling test on a service-side failure.

        Args:
            model_obj: A potpourri model object with a `solve` method.
            **solve_kwargs: Forwarded to `solve` (e.g. `neos_opt`).

        Returns:
            The solver results.
        """
        try:
            return call_with_timeout(
                lambda: model_obj.solve(solver="neos", **solve_kwargs),
                NEOS_SOLVE_TIMEOUT_S,
            )
        except NeosTimeout:
            pytest.skip(f"NEOS did not answer within {NEOS_SOLVE_TIMEOUT_S} s")
        except (ActionManagerError, xmlrpc.client.Error, OSError) as err:
            pytest.skip(f"NEOS did not return a solution: {err}")

    return run


@pytest.fixture(scope="session")
def four_bus_net():
    """Minimal pandapower four-bus network for fast model-construction tests."""
    return pp.networks.simple_four_bus_system()


@pytest.fixture(scope="session")
def lv_rural_net():
    """SimBench 1-LV-rural1--0-sw network (15 buses, 4 PV sgens)."""
    return sb.get_simbench_net("1-LV-rural1--0-sw")
