# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Exercise the checks used by the macOS job without requiring a Mac or MPI."""

from pathlib import Path
import runpy

import pytest


ROOT = Path(__file__).resolve().parents[3]
CHECKS = runpy.run_path(str(ROOT / "packaging/homebrew/ci/check.py"))


@pytest.fixture
def build(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Isolate files using the same relative paths as the offline build."""
    monkeypatch.chdir(tmp_path)
    for name in ("logs", "stage", "obj"):
        (tmp_path / name).mkdir()
    return tmp_path


def test_core_profile_requires_every_exclusion_and_parallel_hdf5(build: Path) -> None:
    """A missing or enabled feature must fail even when other settings are correct."""
    lines = [
        "CMAKE_BUILD_TYPE:STRING=Release",
        "FEELPP_COMPONENT:STRING=feelpp",
        "FETCHCONTENT_FULLY_DISCONNECTED:BOOL=ON",
        "CMAKE_DISABLE_FIND_PACKAGE_Git:BOOL=ON",
        "FEELPP_ENABLE_TESTS:BOOL=OFF",
        "FEELPP_ENABLE_QUICKSTART:BOOL=OFF",
        "FEELPP_ENABLE_FEELPP_PYTHON:BOOL=OFF",
        "FEELPP_ENABLE_PYTHON:BOOL=OFF",
        "FEELPP_ENABLE_PYBIND11:BOOL=OFF",
        "FEELPP_ENABLE_MOR:BOOL=OFF",
        "FEELPP_ENABLE_TOOLBOXES:BOOL=OFF",
    ]
    cache = build / "obj/CMakeCache.txt"
    output = build / "logs/reconfigure.log"
    output.write_text("HDF5 compiled with parallel support\nOptions | enabled=HDF5;MPI;MPIIO\n")
    cache.write_text("\n".join(lines))
    CHECKS["check_profile"]()

    for invalid in [lines[:-1], [*lines[:-1], "FEELPP_ENABLE_TOOLBOXES:BOOL=ON"]]:
        cache.write_text("\n".join(invalid))
        with pytest.raises(ValueError, match="TOOLBOXES"):
            CHECKS["check_profile"]()

    cache.write_text("\n".join(lines))
    output.write_text("Options | enabled=HDF5;MPI;MPIIO\n")
    with pytest.raises(ValueError, match="parallel HDF5"):
        CHECKS["check_profile"]()


def test_install_manifest_rejects_escape_by_symlink(build: Path) -> None:
    """A manifest entry inside the prefix must also resolve inside the prefix."""
    installed = build / "stage/library"
    installed.touch()
    manifest = build / "logs/install_manifest.txt"
    manifest.write_text(str(installed))
    CHECKS["check_manifest"]()

    installed.unlink()
    installed.symlink_to(manifest)
    with pytest.raises(ValueError):
        CHECKS["check_manifest"]()


def test_truncated_info_output_does_not_count_as_verification(build: Path) -> None:
    """A passing CTest exit status alone cannot verify the installed prefix."""
    report = build / "logs/ctest.xml"
    report.write_text(
        '<testsuite><testcase name="installed_info_1" status="run">'
        "<system-out>version 0.112.0\n...\n[Output truncated]</system-out>"
        "</testcase></testsuite>"
    )
    with pytest.raises(ValueError, match="Incorrect external info prefix"):
        CHECKS["check_clients"](report, build / "stage")


@pytest.mark.parametrize(
    ("measurement", "error"),
    [
        ("area=1 ranks=2", None),
        ("area=1 ranks=1", "on 2 ranks"),
        ("area=nan ranks=2", "Unexpected area"),
        ("area=1.000000000002 ranks=2", "Unexpected area"),
        ("area=1 ranks=2\narea=1 ranks=2", "one area measurement"),
    ],
)
def test_mpi_area_is_checked_by_case_name(
    build: Path, measurement: str, error: str | None
) -> None:
    """Match the measurement to its requested MPI size even when CTest reorders cases."""
    report = build / "logs/ctest.xml"
    prefix = build / "stage"
    cases = {
        "area_2": measurement,
        "installed_info_1": f'prefix: "{prefix}"',
        "area_1": "area=1.0000000000000002 ranks=1",
        "installed_info_2": f'prefix: "{prefix}"',
    }
    report.write_text(
        "<testsuite>"
        + "".join(
            f'<testcase name="{name}" status="run"><system-out>{output}</system-out></testcase>'
            for name, output in cases.items()
        )
        + "</testsuite>"
    )
    if error is None:
        CHECKS["check_clients"](report, prefix)
    else:
        with pytest.raises(ValueError, match=error):
            CHECKS["check_clients"](report, prefix)
