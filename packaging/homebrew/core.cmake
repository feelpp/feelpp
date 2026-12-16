# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

# CMake reads -C only on the initial invocation. Reload the profile before
# project(Feel++) on regeneration so the mesh install rules see the same environment.
set("CMAKE_PROJECT_Feel++_INCLUDE_BEFORE" "${CMAKE_CURRENT_LIST_FILE}" CACHE FILEPATH
    "Apply the core packaging profile on each Feel++ configuration")

set(FEELPP_COMPONENT feelpp CACHE STRING "Feel++ library and command-line tools")
set(FEELPP_INSTALL_ONLY ON CACHE BOOL "Use installed paths after the build tree is removed")
set(FETCHCONTENT_FULLY_DISCONNECTED ON CACHE BOOL "Use only local sources")
set(CMAKE_DISABLE_FIND_PACKAGE_Git ON CACHE BOOL "Build without a Git checkout")
set(CMAKE_FIND_APPBUNDLE NEVER CACHE STRING "Use command-line tools from dependency prefixes")
set(CMAKE_REQUIRE_FIND_PACKAGE_METIS ON CACHE BOOL "Require a working mesh partitioner")
set(CPACK_PACKAGE_CHECKSUM SHA256 CACHE STRING "Checksum for the source distribution")
# The pinned KWSys still declares CMake 3.1. CMake 4 requires at least 3.5.
set(CMAKE_POLICY_VERSION_MINIMUM 3.5 CACHE STRING "Compatibility floor for KWSys")
set(FEELPP_ENABLE_KWSYS ON CACHE BOOL "Use the bundled system information provider")
# GiNaC builds ginsh only if both Bison and Flex are available.
set(BISON_EXECUTABLE "" CACHE FILEPATH "Skip the standalone GiNaC shell")
set(CMAKE_EXPORT_NO_PACKAGE_REGISTRY ON CACHE BOOL "Keep nanoflann out of the user registry")
# data/CMakeLists.txt also installs meshes in these locations when present.
# Homebrew requires HOME to be set. Use an unused path in this build tree.
unset(ENV{FEELPP_WORKDIR})
set(ENV{HOME} "${CMAKE_BINARY_DIR}/package-home")
set(NANOFLANN_BUILD_EXAMPLES OFF CACHE BOOL "Omit nanoflann examples")
set(NANOFLANN_BUILD_TESTS OFF CACHE BOOL "Omit nanoflann tests")

foreach(feature IN ITEMS
    ASCIIDOCTOR BENCHMARKS DOCUMENTATION FEELPP_PYTHON GIT MOR PYBIND11 PYTHON QUICKSTART
    RESEARCH TESTS TOOLBOXES PYFEELPP_LIBFEELPP PYTHON_WRAPPING
    ACUSIM CLING_INTERPRETER GL2PS GSL OMC OPENGL PARPACK
    ANN EIGENRAND FMI4CPP FMILIB GLPK MATPLOT MMG MONGOCXX NLOPT
    OPENTURNS PRECICE SIMPLE_WEB_SERVER SPECX VTK)
  set(FEELPP_ENABLE_${feature} OFF CACHE BOOL "Omit ${feature} from the core package")
endforeach()

foreach(package IN ITEMS CLN EIGEN3 FMT)
  set(FEELPP_USE_EXTERNAL_${package} ON CACHE BOOL "Use installed ${package}")
endforeach()
set(FEELPP_USE_GMSH_PACKAGE ON CACHE BOOL "Use installed Gmsh")
