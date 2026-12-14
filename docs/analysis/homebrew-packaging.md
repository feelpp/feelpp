<!--
SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
SPDX-FileCopyrightText: 2026 Université de Strasbourg
SPDX-License-Identifier: LGPL-3.0-or-later
-->

# Shipping Feel++ through Homebrew

**Proposal · 14 December 2026**

Rename the [existing tap repository][tap] from `feelpp/homebrew-feelpp` to
`feelpp/homebrew-tap`. Homebrew drops the `homebrew-` prefix, so users will see
`feelpp/tap`. Start with a single formula, `feelpp`. After the rename and first release,
users should be able to run the following commands on Apple Silicon.

```sh
brew tap feelpp/tap
brew install feelpp
```

The first release is ready when a user can install the prebuilt package, compile a
separate CMake project and compute the area of a unit square. That project must work
without the Feel++ source tree, a Spack environment or a user-supplied Python installation.

Once the core package passes that test, pursue admission to [Homebrew/core][criteria] and
package downstream applications independently. Neither application package blocks submission
of the library.

| Proposed formula | CMake component today | What it installs | Depends on |
| --- | --- | --- | --- |
| `feelpp` | `feelpp` | Shared library, headers, CMake files and CLI tools | Homebrew libraries |
| `feelpp-examples` | `quickstart` | Example programs and their local cases | `feelpp` |
| `feelpp-toolboxes` | `toolboxes` | Model libraries, solvers and their cases | `feelpp` |

Keep `mor` and `testsuite` out of all three packages. Defer Python bindings. Use the public
name `feelpp-examples` from its first release. When the source component becomes `examples`,
change the component selection and paths in the recipe. Users keep the same install command.

## Establish a release that builds from an archive

**Owner — `feelpp/feelpp`.** Start the compatibility check with [v0.112.0][release].
The [old tap formula][old-formula] declares 0.110.0-rc.2 but downloads 0.104.0-beta.1.
The [v0.112.0 assets][assets] contain GitHub source snapshots only. Those snapshots omit
the contents of Git submodules. A successful build from a recursive checkout therefore
does not establish that the released sources are usable.

- Reuse the `dist` target in [feelpp.package.cmake](../../feelpp.package.cmake) and the
  [existing archive builder](../../ops/src/feelpp/pkg/build/archive.py). Run them in a clean,
  tagged checkout with the required submodules initialized. Keep distribution-specific
  compiler paths and Debian options out of the portable archive recipe.
- Inventory each dependency activated by the core build. Prefer maintained Homebrew
  formulae. For each required fork or missing package, record its upstream URL, pinned
  revision, licence and reason for inclusion. Check the actual contents of the tarball,
  including generated version sources and the required files from `feelpp/contrib`.
- Build the unpacked archive outside the checkout with Git integration disabled and
  network access disabled after fetching declared inputs. A missing file or an attempted
  download blocks release. Fix the source distribution upstream.
- Publish a versioned source tarball and SHA-256 digest with the next stable release
  containing the fixes. For testing an older tag in the tap, declare any missing sources
  as checksummed Homebrew resources at that tag's exact submodule revisions.

**Exit check.** A second clean builder can download the same inputs, verify the checksums,
configure, compile and install the core without Git metadata or access to the build host.
Keep the URL, digest, compiler, build options and dependency versions with the build log.

## Make the installed C++ library usable

**Owner — `feelpp/feelpp`.** The [component presets](../../CMakePresets.json) already separate
the three builds. The `feelpp` preset enables Python and the library enables Quickstart by
default. Set the intended options explicitly for this package, leaving other presets intact.

```text
-DFEELPP_COMPONENT=feelpp
-DFEELPP_ENABLE_QUICKSTART=OFF
-DFEELPP_ENABLE_TOOLBOXES=OFF
-DFEELPP_ENABLE_MOR=OFF
-DFEELPP_ENABLE_TESTS=OFF
-DFEELPP_ENABLE_BENCHMARKS=OFF
-DFEELPP_ENABLE_DOCUMENTATION=OFF
-DFEELPP_ENABLE_FEELPP_PYTHON=OFF
-DFEELPP_ENABLE_PYTHON=OFF
-DFEELPP_ENABLE_PYBIND11=OFF
```

Use one Open MPI installation for Boost.MPI, parallel HDF5, real-scalar PETSc and SLEPc.
Declare `boost-mpi` alongside `boost` and select `hdf5-mpi` explicitly. Use Homebrew Gmsh
for mesh generation. Prefer external Eigen, fmt and CLN. Check the libraries selected by
CMake and the installed binaries, especially when serial HDF5 is also present. Resolve
prefixes through Homebrew and CMake. Remove reliance on [the fixed brew path][machine]
and legacy PETSc directories.

Audit the public link interface exported by [Feel++Config.cmake][config] and
[FeelppContribConfig.cmake][contrib]. In particular, the latter looks up `pybind11`
unconditionally. Make optional lookups follow the features exported by the installed
library. Test both a C++-only installation and the existing Python-enabled configuration
when changing those lookups. Keep the public target `Feelpp::feelpp` unchanged.

**Exit check.** Configure a fresh consumer using the installed package. The project calls
`find_package(Feel++ CONFIG REQUIRED)` and links only `Feelpp::feelpp`. With the current
install layout, point `prefix` at the staged installation. Disable discovery of pybind11
in this consumer to catch accidental dependencies even on a developer machine. Repeat
with the Homebrew prefix once the tap formula is available. The project must work without
build-tree include paths, manual link flags or developer shell setup.

```sh
prefix="$PWD/stage"
cmake -S consumer -B consumer-build \
  -DCMAKE_DISABLE_FIND_PACKAGE_pybind11=ON \
  "-DFeel++_DIR=$prefix/share/feelpp/feel/cmake/modules"
cmake --build consumer-build
```

## Migrate the tap and test the core formula

**Owner — tap maintainers.** Track the rename separately in the existing repository.
Preserve its history and update the README, CI, bottle URLs and references in Feel++.
In `feelpp/homebrew-tap`, replace the root `feelpp.rb` with a single `Formula/feelpp.rb`.
Keep release URLs, checksums, dependencies and the Homebrew test there. Keep portable
CMake fixes in Feel++.

Test an upgrade from the old `feelpp/feelpp` tap as well as a fresh installation. List
installed legacy formulae and check for conflicting paths before changing taps. Verify
that the migrated installation resolves to `feelpp/tap/feelpp`, still runs and can be
upgraded. Document the tested migration procedure before retiring the old instructions.

Use the full formula name in CI to select the tap explicitly. On a clean runner with the
proposed tap revision checked out, run the following checks.

```sh
brew style feelpp/tap/feelpp
brew audit --strict feelpp/tap/feelpp
brew install --build-from-source feelpp/tap/feelpp
brew test feelpp/tap/feelpp
brew linkage --test feelpp/tap/feelpp
```

In `test do`, generate the consumer in Homebrew's test directory and use the formula's
`prefix` for discovery. Declare CMake for both build and test. Ensure `pkgconf` is available
when the consumer resolves PETSc and CLN. Run the program on one MPI rank. In tap CI,
also run it with two ranks, using the same MPI launcher as the library.

- Initialize `Feel::Environment`, create a coarse [unit square][square] with mesh size 0.25
  and integrate the constant one over all elements with the public variational API.
- The exact integral is the area, 1. Use the [global integral][integrator] once. A second
  sum would double the result on two ranks. Reject non-finite results and absolute error above
  `1e-12`. Constant quadrature is exact on affine triangles and this small double-precision
  mesh only needs a rounding allowance. A failed check must return a nonzero exit status.
- Record expected and measured values, absolute error, tolerance, MPI ranks and pass/fail
  for each run. Keep `feelpp_info` as a CLI check. The consumer tests headers, linkage,
  runtime loading, mesh generation and integration.

**Exit check.** The release passes from source on a clean Apple Silicon runner. Record
build time, peak memory and installed size before choosing bottle builders. Repeat on
Linux before publishing Linux bottles or proposing the formula to Homebrew/core.

## Publish and reinstall bottles

**Owner — tap maintainers.** Use the [Homebrew tap workflow][tap-guide] to build bottles
for the tested platforms. Publish only reviewed builds. On a fresh machine with no prior
Feel++ installation, run the following and confirm from the installation log that Homebrew
poured the bottle. A source rebuild would hide a missing or incompatible binary.

```sh
brew install feelpp/tap/feelpp
brew test feelpp/tap/feelpp
brew linkage --test feelpp/tap/feelpp
```

Repeat the external consumer check after installation. Reject references to temporary
build directories or unavailable dependency versions. Rebuild and retest after changes
to the MPI or solver ABI. If a bottle fails, stop promotion and restore the last verified
recipe and matching artifacts in the tap.

**Exit check.** Publish a platform as supported only after a fresh bottle installation
passes the same checks as the source build. Record the platform, architecture, formula
revision, bottle digest and test results. Repeat this process for each stable update.

## Submit the library to Homebrew/core

**Entry check.** Verify the current [acceptance policy][policy] and
[formula requirements][criteria]. Test the stable archive on the supported macOS and Linux
matrix, with no tap-only dependencies or downstream patches. Check that `brew livecheck`
finds stable releases. In a clean Homebrew/core checkout, validate the proposed
`Formula/f/feelpp.rb` with `brew audit --new --formula feelpp`, `brew style feelpp`,
a source install and `brew test feelpp`. Follow the [Homebrew contribution guide][pr-guide].

Submit only `feelpp`. Keep the tap usable during review. If accepted, verify that
`brew install feelpp` works without adding the tap. Test migration of existing installations
and point both add-ons at the official formula. Otherwise keep publishing tested tap
bottles and record the outstanding blockers.

## Add examples and toolboxes independently

Publish `feelpp/tap/feelpp-examples` and `feelpp/tap/feelpp-toolboxes` in the same tap.
Both [Quickstart](../../feelpp/quickstart/CMakeLists.txt) and
[Toolboxes](../../toolboxes/CMakeLists.txt) can use an installed Feel++. Build each with
its own CMake build directory and `FEELPP_DIR` set to the installed core prefix. Match the
source release to the core and rebuild both add-ons on ABI changes. Test each alone with
the core, then install all three together to catch duplicate paths.

**Examples.** Start with a small two-dimensional problem that runs without Python. The
[current Laplacian example][laplacian] calls [Checker::runScript()][checker], which throws
when Python is disabled. Provide an upstream C++ path for explicit coefficients or select
a compatible case before enabling that example. For a Poisson check, use a square with
unit diffusion, zero forcing and Dirichlet data `u = x + y` on every edge. The exact
solution belongs to the continuous piecewise linear space. Check its L2 error against a
documented bound derived from the solver tolerance and conditioning on the fixed mesh.

**Toolboxes.** Start with the heat solver and a local steady conduction case. Prescribe
`T = 0` at `x = 0` and `T = 1` at `x = 1`, insulated horizontal sides, unit conductivity and
no source on the unit square. The solution is `T = x`. Test the mean temperature against
0.5 and, separately, the net outward heat flux against zero. Scale the flux tolerance by
the unit through-flow. Record solver tolerances and measured errors. Expand the model
selection only after this installed case passes.

**Release decision.** Each add-on must run from its installed cases outside the checkout.
A failure delays that add-on alone. Track each implementation change in the repository
that owns it, with a linked issue, a dedicated branch and a pull request reporting the
checks run and any untested platforms.

[tap]: https://github.com/feelpp/homebrew-feelpp
[old-formula]: https://github.com/feelpp/homebrew-feelpp/blob/cfa08f5/feelpp.rb
[release]: https://github.com/feelpp/feelpp/releases/tag/v0.112.0
[assets]: https://github.com/feelpp/feelpp/releases/expanded_assets/v0.112.0
[machine]: ../../feelpp/cmake/machines/feelpp.machines.config.cmake
[config]: ../../feelpp/cmake/modules/Feel++Config.cmake.in
[contrib]: ../../feelpp/cmake/modules/FeelppContribConfig.cmake
[square]: ../../feelpp/feel/feelfilters/unitsquare.cpp
[integrator]: ../../feelpp/feel/feelvf/integrator.hpp
[laplacian]: ../../feelpp/quickstart/laplacian/qs_laplacian.cpp
[checker]: ../../feelpp/feel/feelcore/checker.cpp
[tap-guide]: https://docs.brew.sh/How-to-Create-and-Maintain-a-Tap
[policy]: https://docs.brew.sh/Package-Acceptance-Policy
[criteria]: https://docs.brew.sh/Acceptable-Formulae
[pr-guide]: https://docs.brew.sh/How-To-Open-a-Homebrew-Pull-Request
