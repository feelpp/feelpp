<!--
SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
SPDX-FileCopyrightText: 2026 Université de Strasbourg
SPDX-License-Identifier: LGPL-3.0-or-later
-->

# Check the installed Feel++ core from a CMake project

This standalone project builds the [info tool](../../../feelpp/tools/info/info.cpp)
against an installed C++ core with MPI enabled and Python, pybind11 and NLopt disabled.
It uses the same public interface as a downstream application.

```cmake
find_package(Feel++ CONFIG REQUIRED)
add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE Feelpp::feelpp)
```

The installed `Feelpp::feelpp_contrib` target determines whether CMake looks up
pybind11 and NLopt. With external fmt, the package resolves `fmt::fmt` and uses
that target for spdlog as well. A bundled build uses the exported fmt library.
The consumer needs no extra fmt library search path.

## Run the installation test

Use the compiler and MPI implementation that built the library. Start from the
repository root in a clean shell with the public dependencies on the search path.
Set `prefix` to the absolute installation prefix. Use a fresh build directory so
that CMake cannot reuse cached dependencies from another installation.

```sh
prefix="$PWD/stage"
client=$(mktemp -d)
cmake -S packaging/homebrew/consumer -B "$client" \
  "-DFeel++_DIR=$prefix/share/feelpp/feel/cmake/modules" \
  -DCMAKE_FIND_USE_PACKAGE_REGISTRY=OFF
cmake --build "$client"
ctest --test-dir "$client" --output-on-failure -V
```

The project disables discovery of Python, pybind11 and NLopt even if the build
host has them installed. Compilation and linking must succeed with only
`Feelpp::feelpp`. Both tests must exit successfully and report the installed
version and prefix on one and two MPI ranks. Each run has its own temporary
home and work directory. The source checkout supplies only the test project
and the info tool's source file.

## Check dependency selection without installing Feel++

With the Ops test environment active and CMake 3.21 or newer available, run
the following from the repository root.

```sh
python -m pytest -q ops/tests/pkg/test_installed_cmake.py
```

These tests load the real package configuration with small local exports.
They check bundled and external fmt, pybind11 and NLopt separately and together.
The installation test above also exercises the generated link interface and
the runtime loader.
