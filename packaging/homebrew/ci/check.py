# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Check the core-only Homebrew build and its external MPI consumers."""

from __future__ import annotations

import errno
import json
import math
from pathlib import Path
import re
import socket
import subprocess
import sys
import xml.etree.ElementTree as ET


def check_sandbox() -> None:
    """Fail before configuration if the builder can connect over IP or run Git."""
    with socket.socket() as sock:
        if sock.connect_ex(("127.0.0.1", 9)) not in (errno.EPERM, errno.EACCES):
            raise RuntimeError("The offline build can open IP connections")
    try:
        subprocess.run(["git", "--version"], check=True)
    except PermissionError:
        return
    raise RuntimeError("Git is executable during the offline build")


def check_profile() -> None:
    """Reject extra components and serial HDF5 after a second configuration."""
    cache = Path("obj/CMakeCache.txt").read_text().splitlines()
    required = {
        "CMAKE_BUILD_TYPE:STRING=Release",
        "FEELPP_COMPONENT:STRING=feelpp",
        "FETCHCONTENT_FULLY_DISCONNECTED:BOOL=ON",
        "CMAKE_DISABLE_FIND_PACKAGE_Git:BOOL=ON",
    }
    excluded = ("TESTS", "QUICKSTART", "TOOLBOXES", "MOR", "PYBIND11", "PYTHON", "FEELPP_PYTHON")
    for feature in excluded:
        required.add(f"FEELPP_ENABLE_{feature}:BOOL=OFF")
    if missing := required.difference(cache):
        raise ValueError(f"Incorrect core profile, expected {sorted(missing)}")
    output = Path("logs/reconfigure.log").read_text()
    if "HDF5 compiled with parallel support" not in output or not re.search(
        r"Options \| enabled=.*;MPI(?:;|$)", output, re.MULTILINE
    ):
        raise ValueError("Both MPI and parallel HDF5 are required")


def check_manifest() -> None:
    """Require every installed path, including symlink targets, inside the prefix."""
    prefix = Path("stage").resolve(strict=True)
    entries = Path("logs/install_manifest.txt").read_text().splitlines()
    if not entries:
        raise ValueError("Empty install manifest")
    for entry in entries:
        path = Path(entry)
        path.relative_to(prefix)
        path.resolve(strict=True).relative_to(prefix)
    print(f"Checked {len(entries)} installed paths in {prefix}")


def _output(root: ET.Element, test: str) -> str:
    """Return the output of one successful CTest case, rejecting skips and duplicates."""
    cases = root.findall(f"./testcase[@name='{test}']")
    if len(cases) != 1 or cases[0].get("status") != "run" or cases[0].find("failure") is not None:
        raise ValueError(f"Expected one successful run of {test}")
    return cases[0].findtext("system-out") or ""


def check_clients(report: Path, prefix: Path) -> None:
    """Verify both installed clients by test name, independent of CTest ordering."""
    root = ET.parse(report).getroot()
    for ranks in (1, 2):
        if f'prefix: "{prefix}"' not in _output(root, f"installed_info_{ranks}"):
            raise ValueError(f"Incorrect external info prefix on {ranks} ranks")
        output = _output(root, f"area_{ranks}")
        samples = re.findall(r"^area=(\S+) ranks=(\d+)$", output, re.MULTILINE)
        if len(samples) != 1 or int(samples[0][1]) != ranks:
            raise ValueError(f"Expected one area measurement on {ranks} ranks")
        area = samples[0][0]
        error = abs(float(area) - 1.0)
        if not math.isfinite(error) or error > 1e-12:
            raise ValueError(f"Unexpected area {area} on {ranks} ranks")
        print(f"ranks={ranks} area={area} expected=1 error={error} tolerance=1e-12")


def check_results() -> None:
    """Validate the prefix, mesh ownership, loaded MPI library and integral."""
    logs = Path("logs")
    prefix = Path("stage").resolve(strict=True)
    marker = f'prefix: "{prefix}"'
    if marker not in (logs / "info.log").read_text():
        raise ValueError("The installed info tool reported another prefix")
    check_clients(logs / "ctest.xml", prefix)
    mesh = json.loads((logs / "square_p2.json").read_text())["mesh"]
    if mesh["partition"]["n"] != 2 or mesh["h5"] != "square_p2.h5":
        raise ValueError("Expected two mesh partitions in square_p2.h5")
    rows = re.findall(r"\((\d+),0\): ([^\n]+)", (logs / "stats.txt").read_text())
    if len(rows) != 2:
        raise ValueError("Expected two HDF5 statistics rows")
    for index, (row, entries) in enumerate(rows):
        counts = [int(value) for value in entries.rstrip(", ").split(",")]
        # Partition ID, local triangle count including ghosts, and local ghost count.
        if int(row) != index or counts[0] != index or counts[5] != 2 or counts[8] != 1:
            raise ValueError(f"Unexpected triangle counts for partition {row}")
    trace = (logs / "loader.log").read_text()
    providers = [line.split()[-1] for line in trace.splitlines()
                 if line.startswith("dyld[") and "/libmpi." in line]
    mpi = Path("/opt/homebrew/opt/open-mpi/lib/libmpi.dylib")
    if len(providers) != 1 or not mpi.samefile(providers[0]):
        raise ValueError(f"Unexpected MPI providers {providers}")
    core = f"{prefix}/lib/libfeelpp."
    if core not in trace or "/hdf5-mpi/" not in trace or "/libpython" in trace:
        raise ValueError("Expected the installed core with parallel HDF5 and no Python runtime")


if __name__ == "__main__":
    checks = {
        "sandbox": check_sandbox,
        "profile": check_profile,
        "manifest": check_manifest,
        "results": check_results,
    }
    checks[sys.argv[1]]()
