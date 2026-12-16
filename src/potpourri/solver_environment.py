# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Report which IPOPT executable Pyomo will start, and warn if it is old.

Pyomo looks for a solver executable in its own configuration directory
(`~/.pyomo/bin`, or `$PYOMO_CONFIG_DIR/bin`) *before* it looks on `PATH`.
A stale `~/.pyomo/bin/ipopt` from an earlier installation therefore
silently wins over the IPOPT of the active conda environment. This module
resolves the executable the same way Pyomo does, asks it for its version
and warns when that version is older than the one the documentation names
(`DOCUMENTED_IPOPT_VERSION`).

The check never changes which executable is used and never touches model
solver options; it only reports. See "Which IPOPT is used?" in the solver
guide for how to point Pyomo at the environment's IPOPT.
"""

import os
import re
import subprocess
import warnings
from dataclasses import dataclass

from loguru import logger

#: IPOPT version named in the documentation, `environment.yaml` and the
#: Dockerfile, as (major, minor, patch). Older executables trigger a warning.
DOCUMENTED_IPOPT_VERSION = (3, 14, 20)

#: Set this environment variable to any non-empty value to skip the check
#: that runs when `potpourri` is imported.
SKIP_CHECK_ENVIRONMENT_VARIABLE = "POTPOURRI_SKIP_SOLVER_CHECK"

#: Seconds to wait for `ipopt --version` before giving up.
VERSION_QUERY_TIMEOUT_S = 10


@dataclass
class IpoptEnvironment:
    """What Pyomo would run when asked for the solver `ipopt`.

    Attributes:
        executable_path: Absolute path Pyomo resolves, or None if Pyomo
            finds no `ipopt` at all.
        version: Parsed (major, minor, patch), or None if the version could
            not be determined.
        version_text: The first line printed by `ipopt --version`, or an
            empty string.
        is_older_than_documented: True only when the version is known and
            lower than `DOCUMENTED_IPOPT_VERSION`.
    """

    executable_path: object
    version: object
    version_text: str
    is_older_than_documented: bool


def parse_ipopt_version(version_text):
    """Extract (major, minor, patch) from the output of `ipopt --version`.

    Args:
        version_text: Text such as `"Ipopt 3.14.20 (Linux x86_64), ASL(...)"`.

    Returns:
        A tuple of three integers, or None if no `x.y.z` number follows the
        word "Ipopt".
    """
    match = re.search(r"Ipopt\s+(\d+)\.(\d+)\.(\d+)", version_text)
    if match is None:
        return None
    major = int(match.group(1))
    minor = int(match.group(2))
    patch = int(match.group(3))
    return (major, minor, patch)


def _resolve_pyomo_ipopt_executable():
    """Return the path Pyomo would start for `ipopt`, or None.

    Returns:
        The executable path as a string, or None when Pyomo finds none.
    """
    import pyomo.environ as pyo

    executable_path = pyo.SolverFactory("ipopt").executable()
    if executable_path is None:
        return None
    return str(executable_path)


def inspect_ipopt_environment():
    """Resolve Pyomo's IPOPT executable and query its version.

    Returns:
        An `IpoptEnvironment`. Never raises for a missing or broken
        executable; those cases give None fields instead.
    """
    executable_path = _resolve_pyomo_ipopt_executable()
    if executable_path is None:
        return IpoptEnvironment(None, None, "", False)

    version_text = ""
    try:
        completed = subprocess.run(
            [executable_path, "--version"],
            capture_output=True,
            text=True,
            timeout=VERSION_QUERY_TIMEOUT_S,
            check=False,
        )
        output_lines = completed.stdout.strip().splitlines()
        if len(output_lines) > 0:
            version_text = output_lines[0]
    except (OSError, subprocess.SubprocessError):
        version_text = ""

    version = parse_ipopt_version(version_text)
    is_older = False
    if version is not None:
        is_older = version < DOCUMENTED_IPOPT_VERSION
    return IpoptEnvironment(executable_path, version, version_text, is_older)


def check_ipopt_environment(emit_warning=True):
    """Log the resolved IPOPT and warn when it is older than documented.

    Logs through loguru (enable with `logger.enable("potpourri")`) and, when
    the executable is older than `DOCUMENTED_IPOPT_VERSION`, also raises a
    `UserWarning` so the problem is visible without any logging set-up.
    Nothing is changed: Pyomo keeps using the executable it resolved.

    Args:
        emit_warning: If False, only log; do not call `warnings.warn`.

    Returns:
        The `IpoptEnvironment` that was inspected.
    """
    environment = inspect_ipopt_environment()
    if environment.executable_path is None:
        logger.info("Pyomo finds no 'ipopt' executable.")
        return environment

    logger.info(
        "Pyomo resolves IPOPT to {} ({})",
        environment.executable_path,
        environment.version_text,
    )
    if emit_warning and environment.is_older_than_documented:
        documented_text = ".".join(
            str(part) for part in DOCUMENTED_IPOPT_VERSION
        )
        warnings.warn(
            f"Pyomo starts IPOPT {environment.version_text!r} from "
            f"{environment.executable_path}, which is older than the "
            f"documented {documented_text}. Pyomo prefers "
            "$PYOMO_CONFIG_DIR/bin (default ~/.pyomo/bin) over PATH; set "
            "PYOMO_CONFIG_DIR to an empty directory to use the IPOPT of the "
            "active environment. Set "
            f"{SKIP_CHECK_ENVIRONMENT_VARIABLE}=1 to silence this check.",
            UserWarning,
            stacklevel=2,
        )
    return environment


# Set after the first check so that later solves do not start the
# `ipopt --version` subprocess again.
_checked_in_this_process = False


def check_ipopt_environment_before_first_solve(solver_name):
    """Run the IPOPT check once per process, before the first IPOPT solve.

    Called by `solve()`. Does nothing for other solvers, after the first
    check, or when `POTPOURRI_SKIP_SOLVER_CHECK` is set to a non-empty value.
    Any failure inside the check is swallowed: reporting must never stop a
    solve.

    Args:
        solver_name: The `solver` argument of `solve()`, e.g. `"ipopt"`.
    """
    global _checked_in_this_process
    if _checked_in_this_process:
        return
    if solver_name is None:
        return
    if not str(solver_name).lower().startswith("ipopt"):
        return
    _checked_in_this_process = True
    skip_value = os.environ.get(SKIP_CHECK_ENVIRONMENT_VARIABLE, "")
    if skip_value != "":
        return
    try:
        check_ipopt_environment()
    except Exception as error:  # noqa: BLE001 - reporting only
        logger.debug("IPOPT environment check failed: {}", error)
