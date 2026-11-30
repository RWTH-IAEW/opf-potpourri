# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""The `neos` fixture turns a NEOS service failure into a skip, not a fail.

On 2026-10-01 NEOS's CPLEX queue accepted every job and returned an empty
solution file, which Pyomo surfaces as an `ActionManagerError`; the one test
that used it turned `test_unit` red on unrelated merge requests. The fixture
in `tests/conftest.py` exists so that an outage of the public server reads
as "skipped: NEOS did not return a solution" and the suite stays green. This
module checks that behaviour without needing the outage: a stand-in model
raises the error the kestrel plugin raises, and the fixture must skip.
"""

import signal
import time

import pytest
from pyomo.opt.parallel.manager import ActionManagerError

from tests.conftest import NeosTimeout, call_with_timeout


class _FailingSubmission:
    """Stand-in for a model object whose NEOS submission returns nothing."""

    def solve(self, **kwargs):
        raise ActionManagerError(
            "Problem executing an event.  No results are available."
        )


class _Solved:
    """Stand-in for a model object whose NEOS submission succeeds."""

    def solve(self, **kwargs):
        return {"solver": kwargs.get("solver"), "opt": kwargs.get("neos_opt")}


@pytest.mark.integration
def test_neos_fixture_skips_when_the_server_returns_no_solution(neos):
    with pytest.raises(pytest.skip.Exception, match="did not return"):
        neos(_FailingSubmission(), neos_opt="cplex")


@pytest.mark.integration
def test_neos_fixture_passes_results_through(neos):
    results = neos(_Solved(), neos_opt="cbc")
    assert results == {"solver": "neos", "opt": "cbc"}


needs_sigalrm = pytest.mark.skipif(
    not hasattr(signal, "SIGALRM"), reason="the time limit needs SIGALRM"
)


@needs_sigalrm
def test_a_call_that_takes_too_long_is_stopped():
    started = time.perf_counter()
    with pytest.raises(NeosTimeout):
        call_with_timeout(lambda: time.sleep(10), 0.2)
    assert time.perf_counter() - started < 5


@needs_sigalrm
def test_a_call_in_time_returns_its_result_and_leaves_no_timer():
    assert call_with_timeout(lambda: 42, 5) == 42
    assert signal.getitimer(signal.ITIMER_REAL) == (0.0, 0.0)
