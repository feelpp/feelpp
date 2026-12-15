# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Check dependency discovery in the installed FeelppContrib CMake package."""

import shutil
import subprocess
from pathlib import Path

import pytest

MODULES = Path(__file__).resolve().parents[3] / "feelpp/cmake/modules"


@pytest.mark.parametrize(
    ("features", "fmt_link", "expected"),
    [
        ("", "Feelpp::fmt", ()),
        ("", "fmt::fmt", ("fmt",)),
        ("FEELPP_HAS_PYBIND11", "Feelpp::fmt", ("pybind11",)),
        ("FEELPP_HAS_NLOPT", "Feelpp::fmt", ("NLopt",)),
        (
            "FEELPP_HAS_PYBIND11;FEELPP_HAS_NLOPT",
            "fmt::fmt",
            ("pybind11", "NLopt", "fmt"),
        ),
    ],
    ids=["bundled-fmt", "external-fmt", "pybind11", "nlopt", "all-external"],
)
def test_installed_dependencies_follow_export(
    tmp_path: Path, features: str, fmt_link: str, expected: tuple[str, ...]
) -> None:
    """Resolve exactly the optional packages required by the exported target."""
    if not shutil.which("cmake"):
        pytest.skip("Package discovery requires CMake")

    # Use the real package config with a minimal export, without compiling Feel++.
    shutil.copy(MODULES / "FeelppContribConfig.cmake", tmp_path)
    (tmp_path / "feelpp-contrib-export-targets.cmake").write_text(
        "add_library(Feelpp::feelpp_contrib INTERFACE IMPORTED)\n"
        "set_target_properties(Feelpp::feelpp_contrib PROPERTIES\n"
        f'  INTERFACE_COMPILE_DEFINITIONS "{features}"\n'
        f'  INTERFACE_LINK_LIBRARIES "{fmt_link}")\n'
    )
    for package in ("Boost", "tabulate", "indicators", "range-v3", "CURL"):
        (tmp_path / f"Find{package}.cmake").write_text(f"set({package}_FOUND TRUE)\n")
    (tmp_path / "Eigen3Config.cmake").write_text(
        "add_library(Eigen3::Eigen INTERFACE IMPORTED)\n"
    )
    (tmp_path / "FindPkgConfig.cmake").write_text(
        "set(PkgConfig_FOUND TRUE)\nfunction(pkg_search_module)\nendfunction()\n"
    )

    # Each local config records its own discovery, independent of host packages.
    for package in ("pybind11", "NLopt", "fmt"):
        (tmp_path / f"{package}Config.cmake").write_text(
            f'file(APPEND "${{CMAKE_BINARY_DIR}}/found.txt" "{package}\\n")\n'
        )
    (tmp_path / "CMakeLists.txt").write_text(
        """cmake_minimum_required(VERSION 3.21)
project(Consumer LANGUAGES NONE)
set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}")
set(CMAKE_PREFIX_PATH "${CMAKE_CURRENT_SOURCE_DIR}")
file(WRITE "${CMAKE_BINARY_DIR}/found.txt" "")
find_package(FeelppContrib CONFIG REQUIRED)
"""
    )
    build = tmp_path / "build"
    subprocess.run(["cmake", "-S", tmp_path, "-B", build], check=True)

    assert sorted((build / "found.txt").read_text().splitlines()) == sorted(expected)
