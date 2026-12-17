<!--
SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
SPDX-FileCopyrightText: 2026 University of Strasbourg
SPDX-License-Identifier: LGPL-3.0-or-later
-->

# Verify the Feel++ core on Apple Silicon

The [Feel++ CI (Homebrew) workflow](../../../.github/workflows/ci-homebrew.yml) builds and tests
`feelpp` on one [GitHub-hosted macOS 26 runner](https://docs.github.com/en/actions/reference/runners/github-hosted-runners)
with Apple Silicon. It checks for `arm64` before installing dependencies.
The job publishes verification logs only.

## Select the native job

Put these plain lines in the latest commit message or the pull request body.
Keep each directive on its own line, without a bullet or a Markdown fence.

```text
mode=components
targets=macos:homebrew
only=feelpp
pkg=none
```

The shared `feelpp/ci-matrix-planner@v1` action selects the whole PR title and
body as soon as it finds a `key=value` line there. Repeat the complete block in
the PR to preserve the selection. Otherwise the planner reads the head commit.
The Homebrew workflow checks the selection when a PR opens, reopens, changes commits or is
edited. A feature branch push with an open PR defers to the PR run.

With this block, the native build runs even for changes outside the packaging
tree. The Linux image matrices stay empty and `pkg=none` disables the separate
package builds. Lightweight planning and relevant Ops tests can still run.
To include Linux explicitly, use `targets=macos:homebrew,ubuntu:noble`.
Only the core runs on macOS. A selection that excludes `feelpp`, including
`skip=feelpp`, or requests `mode=full` skips the native job.

Without directives, PRs to `develop` still get a native check when they change
the Homebrew files, source exporter, installed CMake configuration or Homebrew
workflow. CI Ops checks the tooling and packaging metadata independently.

## Build parallelism

The hosted job uses `JOBS=auto`. With at least two CPUs and 7 GiB of RAM,
it builds the `feelpp` library with two jobs. A single-slot Ninja pool keeps
large template instantiations from compiling together. The remaining tools
and external clients build serially. A local Apple Silicon Release build
used 5.5 GiB for one mesh partitioner compilation alone.

Smaller runners build serially. CMake versions before 4.2 also use a single
compile slot because they lack per-source pools. The job prints the runner
resources and build limits and saves them in `logs/versions.txt` and `logs/jobs.txt`.

## Run locally

Use an Apple Silicon Mac with Homebrew, Xcode command line tools and uv. See
[the native build job](../../../.github/workflows/ci-homebrew.yml) for the dependency list. Use
Open MPI 5, parallel HDF5, real PETSc and stable CLN. From the repository root,
initialize the core submodules listed in the workflow and run the following command.

```sh
JOBS=1 bash packaging/homebrew/ci/verify.sh
```

The local default is one job. Use `JOBS=auto` to reproduce the hosted policy.
A positive integer overrides both library and tool limits. Clients always build serially.

The check prints a fresh directory under `/private/tmp`. Inspect its `logs` directory
for the selected Git tree, source checksum, package versions, install manifest and MPI
results. When both prerequisites are absent, it combines PRs #2578 and #2582 with
the current `simplex.hpp` and `hypercube.hpp` headers and checks the archive SHA-256.
The two commits must be available locally. Both headers include the declaration
of `boost::mpl::at_c` directly for Boost 1.92. The check compares both archived
headers with HEAD. When only one prerequisite is missing, it combines that change with HEAD.
Once both are present the check exports HEAD directly. Two exports with different
creation masks must match byte for byte.

The build uses Homebrew Python for GiNaC code generation. Python bindings, Quickstart,
Toolboxes, MOR and the C++ test suite stay disabled. Configuration, compilation and
installation run without outbound IP connections, Git or access to the checkout.

Configure the core with `-DHDF5_NO_FIND_PACKAGE_CONFIG_FILE:BOOL=ON` so CMake's
`FindHDF5` exports the public `hdf5::hdf5` dependency. The parallel HDF5 2.3
configuration aliases it to `hdf5-shared`, which requires the C language in
the consuming project. The C++-only client uses normal dependency discovery.

The core profile sets `FEELPP_INSTALL_ONLY=ON`. The generated directory macros and
GiNaC helper use the install prefix. Compiler prefix maps keep absolute source and
build paths out of diagnostics. The manifest check scans installed files, including
native binaries, for both temporary roots. Normal development builds keep their
build-tree lookup paths.

After both directories move, CMake finds the installed package in a separate
consumer. Local MPI startup needs networking.

The check requires exactly one version line matching the full archive version
and one separate `buildid` line with a nonempty ID. A standalone build of
`feelpp-0.112.1.tar.gz` with the default build ID reports

```text
version string: 0.112.1
       buildid: 0
```

The check rejects a missing, blank or repeated build ID. It also rejects
`0.112.10` as the version of this archive, even if a separate ID is present.

## Unit-square check

The job compiles this example alongside the info client and links only
`Feelpp::feelpp`. The integral of one is the area of the unit square. Evaluating
`expr("x+2*y:x:y")` also requires GiNaC to find `bin/feelpp_excompiler`, compile
the expression against the installed header and load the result. Each MPI run uses
a fresh working directory with no `FEELPP_EXPRESSION_COMPILER_PATH` override.
The first moments of x and y are each 1/2, so the second integral is 3/2.
Quadrature integrates affine functions exactly on these triangles. The absolute
tolerance of `1e-12` allows for floating-point summation error. Both MPI runs
must report their actual rank counts and pass independently.

```cpp
#include <cmath>
#include <iomanip>
#include <iostream>

#include <feel/feel.hpp>
#include <feel/feelfilters/unitsquare.hpp>

//! @test Integrate a constant and a runtime-compiled expression with the installed core.
int main( int argc, char** argv )
{
    using namespace Feel;
    Environment env( _argc = argc, _argv = argv, _about = about( _name = "installed-area" ) );
    auto const mesh = unitSquare( 0.25 );
    auto const area = integrate( _range = elements( mesh ), _expr = cst( 1. ) )
                          .evaluate( true )( 0, 0 );
    auto const moment = integrate( _range = elements( mesh ), _expr = expr( "x+2*y:x:y" ) )
                            .evaluate( true )( 0, 0 );
    if ( Environment::isMasterRank() )
        std::cout << std::setprecision( 17 ) << "area=" << area
                  << " moment=" << moment
                  << " ranks=" << Environment::numberOfProcessors() << '\n';
    constexpr double tolerance = 1e-12;
    return std::isfinite( area ) && std::abs( area - 1. ) <= tolerance &&
           std::isfinite( moment ) && std::abs( moment - 1.5 ) <= tolerance ? 0 : 1;
}
```
