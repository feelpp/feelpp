# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Exercise the checks used by the macOS job without requiring a Mac or MPI."""

import runpy
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
CHECKS = runpy.run_path(str(ROOT / "packaging/homebrew/ci/check.py"))


@pytest.mark.parametrize(
    ("version", "build_id"),
    [("0.112.1", "0"), ("0.112.10", "0"), ("0.112.1-rc.2+gitabc", "abc")],
)
def test_installed_version_matches_archive(version: str, build_id: str) -> None:
    """Keep the build ID separate and compare the entire version, including suffixes."""
    archive = Path(f"feelpp-{version}.tar.gz")
    build_line = f"       buildid: {build_id}\n"
    CHECKS["check_version"](archive, f"version string: {version}\n{build_line}")

    with pytest.raises(ValueError, match="version"):
        CHECKS["check_version"](archive, f"version string: {version}{build_id}\n{build_line}")


@pytest.mark.parametrize(
    "build_lines",
    ["", "  buildid:  \n", "buildid: 0\nbuildid: 1\n", "buildid:\n  buildid: 0\n"],
)
def test_installed_version_requires_one_build_id(build_lines: str) -> None:
    """Reject missing, empty or repeated build IDs even when the version matches."""
    archive = Path("feelpp-0.112.1.tar.gz")
    with pytest.raises(ValueError, match="build ID"):
        CHECKS["check_version"](archive, f"version string: 0.112.1\n{build_lines}")


@pytest.fixture
def build(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Isolate files using the same relative paths as the offline build."""
    monkeypatch.chdir(tmp_path)
    for name in ("logs", "stage", "src", "obj"):
        (tmp_path / name).mkdir()
    return tmp_path


@pytest.fixture
def core_profile(build: Path) -> Path:
    """Write a valid core cache and the matching parallel HDF5 configuration log."""
    lines = [
        "CMAKE_BUILD_TYPE:STRING=Release",
        "FEELPP_COMPONENT:STRING=feelpp",
        "FEELPP_INSTALL_ONLY:BOOL=ON",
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
    return build


@pytest.mark.parametrize(
    ("required", "replacement"),
    [
        ("FEELPP_INSTALL_ONLY:BOOL=ON", ""),
        ("FEELPP_INSTALL_ONLY:BOOL=ON", "FEELPP_INSTALL_ONLY:BOOL=OFF"),
        ("FEELPP_ENABLE_TOOLBOXES:BOOL=OFF", ""),
        ("FEELPP_ENABLE_TOOLBOXES:BOOL=OFF", "FEELPP_ENABLE_TOOLBOXES:BOOL=ON"),
    ],
)
def test_core_profile_rejects_missing_or_inverted_settings(
    core_profile: Path, required: str, replacement: str
) -> None:
    """Require installed paths and exclude Toolboxes after reconfiguration."""
    cache = core_profile / "obj/CMakeCache.txt"
    cache.write_text(cache.read_text().replace(required, replacement))

    with pytest.raises(ValueError, match=required):
        CHECKS["check_profile"]()


def test_core_profile_requires_parallel_hdf5(core_profile: Path) -> None:
    """Require explicit parallel HDF5 support even when MPI is enabled."""
    CHECKS["check_profile"]()

    (core_profile / "logs/reconfigure.log").write_text("Options | enabled=HDF5;MPI;MPIIO\n")
    with pytest.raises(ValueError, match="parallel HDF5"):
        CHECKS["check_profile"]()


def test_install_manifest_rejects_escape_by_symlink(build: Path) -> None:
    """A manifest entry inside the prefix must also resolve inside the prefix."""
    installed = build / "stage/library"
    installed.touch()
    manifest = build / "logs/install_manifest.txt"
    manifest.write_text(str(installed))
    CHECKS["check_manifest"](build / "src", build / "obj")

    installed.unlink()
    installed.symlink_to(manifest)
    with pytest.raises(ValueError):
        CHECKS["check_manifest"](build / "src", build / "obj")


@pytest.mark.parametrize("root", ["src", "obj"])
@pytest.mark.parametrize("prefix", [b"#define PATH ", b"\x00\xff"])
def test_install_rejects_embedded_build_paths(build: Path, root: str, prefix: bytes) -> None:
    """Scan both generated text and native files, including bytes after a NUL."""
    installed = build / "stage/library"
    (build / "logs/install_manifest.txt").write_text(str(installed))
    installed.write_bytes(prefix + bytes(build / "stage/bin/feelpp_excompiler"))
    CHECKS["check_manifest"](build / "src", build / "obj")
    installed.write_bytes(prefix + bytes(build / root / "file.cpp"))
    with pytest.raises(ValueError, match="contains temporary path"):
        CHECKS["check_manifest"](build / "src", build / "obj")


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
        ("area=1 moment=1.5 ranks=2", None),
        ("Starting Feel++\narea=1 moment=1.5 ranks=2\nStopping Feel++", None),
        ("area=1 moment=1.5 ranks=1", "on 2 ranks"),
        ("area=nan moment=1.5 ranks=2", "Unexpected area"),
        ("area=1.000000000002 moment=1.5 ranks=2", "Unexpected area"),
        ("Stopping Feel++", "one area and moment"),
        ("area=1 ranks=2", "Invalid area and moment"),
        ("area=1 moment=nan ranks=2", "Unexpected moment"),
        ("area=1 moment=1.500000000002 ranks=2", "Unexpected moment"),
        ("area=1 moment=1.5 ranks=2\narea=1 moment=1.5 ranks=2", "one area and moment"),
        ("area=1 moment=1.5 ranks=2\narea=999 ranks=2", "one area and moment"),
        ("area=invalid\narea=1 moment=1.5 ranks=2", "one area and moment"),
        ("area=1 moment=1.5 ranks=2\n  moment=0 ranks=2", "one area and moment"),
    ],
)
def test_mpi_area_is_checked_by_case_name(
    build: Path, measurement: str, error: str | None
) -> None:
    """Require one complete measurement per MPI size, ignoring unrelated log lines."""
    report = build / "logs/ctest.xml"
    prefix = build / "stage"
    cases = {
        "area_2": measurement,
        "installed_info_1": f'prefix: "{prefix}"',
        "area_1": "area=1.0000000000000002 moment=1.5000000000000002 ranks=1",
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
