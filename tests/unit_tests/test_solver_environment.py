# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""IPOPT environment check: which executable Pyomo starts, and is it old.

Pins down F-ENV-01 of the 2026-12 audit: a stale `~/.pyomo/bin/ipopt`
(3.14.6) shadowed the environment's 3.14.20 without any hint. The tests use
fake executables, so they need no real IPOPT.
"""

import os
import stat
import subprocess
import sys
import warnings

import pytest

from potpourri import solver_environment
from potpourri.solver_environment import (
    DOCUMENTED_IPOPT_VERSION,
    check_ipopt_environment,
    inspect_ipopt_environment,
    parse_ipopt_version,
)


def _write_fake_ipopt(directory, version_line):
    """Write an executable shell script that prints `version_line`."""
    script_path = directory / "ipopt"
    script_path.write_text(f"#!/bin/sh\necho '{version_line}'\n")
    script_path.chmod(script_path.stat().st_mode | stat.S_IXUSR)
    return script_path


def _use_fake_executable(monkeypatch, script_path):
    monkeypatch.setattr(
        solver_environment,
        "_resolve_pyomo_ipopt_executable",
        lambda: str(script_path),
    )


def test_parse_ipopt_version_reads_version_line():
    text = "Ipopt 3.14.20 (Linux x86_64), ASL(20231111)"
    assert parse_ipopt_version(text) == (3, 14, 20)


def test_parse_ipopt_version_returns_none_for_other_text():
    assert parse_ipopt_version("something else") is None


def test_old_ipopt_is_reported_and_warns(tmp_path, monkeypatch):
    script_path = _write_fake_ipopt(tmp_path, "Ipopt 3.14.6 (Linux x86_64)")
    _use_fake_executable(monkeypatch, script_path)

    environment = inspect_ipopt_environment()
    assert environment.version == (3, 14, 6)
    assert environment.is_older_than_documented

    with pytest.warns(UserWarning, match="PYOMO_CONFIG_DIR"):
        check_ipopt_environment()


def test_documented_ipopt_does_not_warn(tmp_path, monkeypatch):
    version_text = "Ipopt " + ".".join(
        str(part) for part in DOCUMENTED_IPOPT_VERSION
    )
    script_path = _write_fake_ipopt(tmp_path, version_text)
    _use_fake_executable(monkeypatch, script_path)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        environment = check_ipopt_environment()
    assert not environment.is_older_than_documented


def test_missing_ipopt_is_reported_without_error(monkeypatch):
    monkeypatch.setattr(
        solver_environment, "_resolve_pyomo_ipopt_executable", lambda: None
    )
    environment = check_ipopt_environment()
    assert environment.executable_path is None
    assert environment.version is None


def _count_calls(monkeypatch):
    calls = []

    def record_call(emit_warning=True):
        calls.append(1)

    monkeypatch.setattr(
        solver_environment, "check_ipopt_environment", record_call
    )
    monkeypatch.setattr(solver_environment, "_checked_in_this_process", False)
    monkeypatch.delenv(
        solver_environment.SKIP_CHECK_ENVIRONMENT_VARIABLE, raising=False
    )
    return calls


def test_check_runs_once_before_the_first_ipopt_solve(monkeypatch):
    calls = _count_calls(monkeypatch)
    solver_environment.check_ipopt_environment_before_first_solve("ipopt")
    solver_environment.check_ipopt_environment_before_first_solve("ipopt")
    assert len(calls) == 1


def test_check_ignores_other_solvers(monkeypatch):
    calls = _count_calls(monkeypatch)
    solver_environment.check_ipopt_environment_before_first_solve("glpk")
    solver_environment.check_ipopt_environment_before_first_solve(None)
    assert calls == []
    solver_environment.check_ipopt_environment_before_first_solve("ipopt")
    assert len(calls) == 1


def test_check_can_be_switched_off(monkeypatch):
    calls = _count_calls(monkeypatch)
    monkeypatch.setenv(solver_environment.SKIP_CHECK_ENVIRONMENT_VARIABLE, "1")
    solver_environment.check_ipopt_environment_before_first_solve("ipopt")
    assert calls == []


def test_importing_the_package_does_not_start_ipopt():
    """`import potpourri` must not run the check (no subprocess at import)."""
    import subprocess
    import sys

    code = (
        "import potpourri.solver_environment as env\n"
        "calls = []\n"
        "env.inspect_ipopt_environment = lambda: calls.append(1)\n"
        "import potpourri\n"
        "print(len(calls), env._checked_in_this_process)\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert completed.stdout.split() == ["0", "False"], completed.stderr


def test_missing_solver_is_skipped_not_passed_or_failed(tmp_path):
    """The conftest hook converts only the missing-executable error."""
    conftest_path = os.path.join(
        os.path.dirname(__file__), "..", "conftest.py"
    )
    with open(conftest_path) as conftest_file:
        (tmp_path / "conftest.py").write_text(conftest_file.read())
    (tmp_path / "test_inner.py").write_text(
        "from pyomo.common.errors import ApplicationError\n"
        "def test_missing():\n"
        "    raise ApplicationError(\"No executable found for solver 'nosuch'\")\n"
        "def test_other_error_still_fails():\n"
        "    raise ApplicationError('solver crashed')\n"
    )
    child_code = (
        "import pytest,sys; sys.exit(pytest.main(['-q','-rs','-p','no:cacheprovider','--rootdir',"
        + repr(str(tmp_path))
        + ",'--confcutdir',"
        + repr(str(tmp_path))
        + ","
        + repr(str(tmp_path))
        + "]))"
    )
    completed = subprocess.run(
        [sys.executable, "-c", child_code],
        capture_output=True,
        text=True,
        cwd=tmp_path,
        check=False,
    )
    assert "1 failed, 1 skipped" in completed.stdout, completed.stdout
    assert "solver executable not installed" in completed.stdout
