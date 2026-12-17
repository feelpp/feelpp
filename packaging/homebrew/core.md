<!--
SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
SPDX-FileCopyrightText: 2026 Université de Strasbourg
SPDX-License-Identifier: LGPL-3.0-or-later
-->

# Preparing the Feel++ core source archive

Use this archive for the C++ library, headers, CMake files, command-line tools and data.
It omits Quickstart, Toolboxes, MOR, the Feel++ test suite and Python bindings.
The Homebrew formula belongs in [feelpp/homebrew-tap](https://github.com/feelpp/homebrew-tap).
The exporter preserves the C++ sources and headers of the selected revision.
It uses the pinned KWSys provider and the original Eigen include layout.

## Prepare the builder

Use CMake 3.22 or newer with CPack, Ninja, a C++23 compiler, C and Fortran compilers,
pkg-config and a consistent MPI stack. The macOS build uses Homebrew LLVM, GCC for
Fortran, Open MPI, Boost with Boost.MPI, parallel HDF5, real-scalar PETSc, METIS, FFTW, Gmsh,
CLN (at least 1.3.6), Eigen, fmt, curl and libzip. It also uses libxml2 from the SDK.
SLEPc is optional. Record whether PETSc provides MUMPS when checking solver support.
Use a fresh build directory to avoid inheriting cached paths from other installations.

For example, with these dependencies already installed on Apple Silicon, set up both the
packaging and build shells as follows. Keep parallel HDF5 ahead of serial HDF5.
The existing headers include `Eigen/CXX11/Tensor` from Eigen's `unsupported`
directory, and the spdlog interface links with `-lfmt`.

```sh
prefix="$(brew --prefix)"
export CC="$(brew --prefix llvm)/bin/clang"
export CXX="$(brew --prefix llvm)/bin/clang++"
export CXXFLAGS="-isystem $(brew --prefix eigen)/include/eigen3/unsupported"
export LDFLAGS="-L$(brew --prefix fmt)/lib"
export FC="$(brew --prefix gcc)/bin/gfortran"
export SDKROOT="$(xcrun --show-sdk-path)"
export PETSC_DIR="$(brew --prefix petsc)"
export HDF5_ROOT="$(brew --prefix hdf5-mpi)"
export GMSH_DIR="$(brew --prefix gmsh)"
export METIS_DIR="$(brew --prefix metis)"
export CMAKE_INCLUDE_PATH="$(brew --prefix llvm)/include/c++/v1"
export CMAKE_PREFIX_PATH="$HDF5_ROOT:$PETSC_DIR:$GMSH_DIR"
export CMAKE_PREFIX_PATH="$CMAKE_PREFIX_PATH:$prefix/opt/curl:$prefix/opt/boost:$prefix"
export PKG_CONFIG_PATH="$PETSC_DIR/lib/pkgconfig:$HDF5_ROOT/lib/pkgconfig"
export PKG_CONFIG_PATH="$PKG_CONFIG_PATH:$prefix/opt/curl/lib/pkgconfig:$prefix/lib/pkgconfig"
export CMAKE_GENERATOR=Ninja
```

## Export a local revision

Use a dedicated checkout of a revision containing [the profile](core.cmake) and the
source command. Install [feelpp-ops](../../ops/README.md) in a Python environment on the
packaging host. Initialize these submodules before disconnecting the builder.

```sh
git submodule update --init -- \
  feelpp/contrib/boost/hana feelpp/contrib/bvh feelpp/contrib/cpr \
  feelpp/contrib/indicators feelpp/contrib/kwsys feelpp/contrib/nanoflann \
  feelpp/contrib/napp feelpp/contrib/range-v3 feelpp/contrib/spdlog \
  feelpp/contrib/tabulate
fpp-pkg source --repo-root "$PWD" --ref HEAD --output-dir dist-core
```

To reproduce an existing release, replace `HEAD` with its tag. The output directory must be new.
The command reads local Git objects, including the profile and exact submodule revisions
from the selected tree. It ignores working directory edits and fails on missing inputs.
For each Git export, including submodules, the command sets `core.autocrlf=false`
and `core.eol=lf` for that invocation only. This keeps local Git preferences out of
the release checksum. Explicit line endings in `.gitattributes` still apply, and
binary files keep their original bytes.

It stages sources in a temporary directory, configures the Git metadata fallback, runs the
existing CPack `dist` target and verifies the archive and checksum. It removes macOS
resource forks, clears host ownership and timestamps, and normalizes permissions
while preserving executable bits. It publishes the tarball and final SHA-256 file
together. The [CPack rules](source.cmake) apply exclusions inside the export tree,
even when its parent is named `build`.

## Update the stable formula

Use the builder environment and local submodules described above. Select a separate
checkout of [feelpp/homebrew-tap](https://github.com/feelpp/homebrew-tap) with the
single-archive formula. The old preview with ten resources needs a one-time migration.
Set `FEELPP_HOMEBREW_TAP` once or pass `--tap PATH` to each command.

```sh
export FEELPP_HOMEBREW_TAP="$PWD/../homebrew-tap"
uv run --project ops --locked --python 3.11 fpp-version bump 0.112.1 --dry-run
uv run --project ops --locked --python 3.11 fpp-version bump 0.112.1
git diff
git -C "$FEELPP_HOMEBREW_TAP" diff -- Formula/feelpp.rb
```

The bump prepares private copies of the version files and the formula. It overlays
only the version files on `HEAD` in a temporary Git index. A dry run exports that
tree to temporary storage. The actual bump uses `build/releases/v<version>/<tree>/`
and reports the paths and SHA-256 under `homebrew` in the JSON result. Changelog
timestamps can change the tree, so use the checksum from the actual bump.

Both fresh and cached archives must pass the core exporter's layout checks.
The bump also checks the SHA-256, filename and root tree in `SOURCE_REVISIONS`.
If a cached pair fails validation, move its tree directory aside and rerun the bump.

A dry run or failed export leaves the version files and formula untouched.
Before applying the bump, the tool checks both checkouts for edits to its inputs.
If an input changed, review the edit and rerun the command. If a write fails,
the tool restores only files that still contain its changes. It never stages
or commits either checkout.

The environment setting applies to stable upstream versions only. Without a
configured tap, version commands keep their usual behavior. A Debian revision
bump leaves the formula unchanged.

Review the two changes separately. After merging the upstream version bump,
use a clean checkout of the pushed release commit with green checks. If its
tree differs, rerun the same bump there and repeat the archive checks below.

```sh
uv run --project ops --locked --python 3.11 fpp-version release 0.112.1 \
  --previous-tag v0.112.0 --dry-run --pretty
```

The release copies the archive and checksum to a private directory. It repeats
the archive checks on those copies against the final Git tree and compares the
URL and digest with the formula. If contributor metadata changes during
publication, the command stops before committing or tagging. Review that edit
and regenerate the sources from the updated tree.

Once approved, the release uploads the same two verified copies. Changes to
the original files during publication cannot affect the upload. The temporary
directory is removed on success or failure. Verify both downloads before
merging the tap change. Bottle publication is separate.

## Check the archive offline

Transfer just the two output files to an empty directory on a machine with the dependencies
installed. Block outbound network access for configuration, compilation and installation.
Run from that directory without a checkout or a Python environment for Feel++.

The initial `-C` invocation registers the profile with `project(Feel++)`. CMake
reloads it on regeneration so that `HOME` and `FEELPP_WORKDIR` in the build shell
cannot add user mesh repositories to the install destinations. The second
configuration below deliberately omits `-C` to check this behavior before installation.

```sh
set -eu
shasum -a 256 -c feelpp-*.tar.gz.sha256
set -- feelpp-*.tar.gz
test "$#" -eq 1
archive=$1
tar -xzf "$archive"
src="${archive%.tar.gz}"
cat "$src/SOURCE_REVISIONS"
cmake -C "$src/feelpp-core.cmake" -S "$src" -B build \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON \
  -DCMAKE_INSTALL_PREFIX="$PWD/stage"
cmake -S "$src" -B build
cmake --build build --parallel 4
cmake --install build
awk -v prefix="$PWD/stage/" 'index($0, prefix) != 1 { exit 1 } END { if (!NR) exit 1 }' \
  build/install_manifest.txt
mv build build-checked
mv "$src" source-checked
stage/bin/feelpp_info
stage/bin/feelpp_mesh_partitioner --dim 2 --part 2 \
  --ifile "$PWD/stage/share/feelpp/data/geo/one-elt-meshes-2d/two_elements_mesh.msh" \
  --odir "$PWD/partition" --ofile square
grep -Eq '"partition"[[:space:]]*:[[:space:]]*\{[[:space:]]*"n"[[:space:]]*:[[:space:]]*2[[:space:]]*\}' \
  partition/square_p2.json
"$HDF5_ROOT/bin/h5dump" -w 0 -d stats partition/square_p2.h5 > partition/stats.txt
# Each row starts with its coordinates, then the partition ID and mesh counts.
awk '/\([01],0\):/ {
       if ($2+0 != rows || $7+0 != 2 || $10+0 != 1) exit 1
       rows++
     }
     END { if (rows != 2) exit 1 }' partition/stats.txt
```

Check that CMake reports parallel HDF5, MPI enabled and Python disabled. Check the
major, minor and micro version fields and the installed prefix in `feelpp_info`.
The combined string also appends the build ID. Use the release version in the
archive URL so that Homebrew can infer it directly.
The mesh command exercises METIS and HDF5 on the two installed triangles. Each
partition should own one triangle and contain the other as a ghost. MPI startup
may require a local network interface.
Record the compiler, dependency versions, flags and digest. Publish the exact tested
archive and its SHA-256 file with the stable tag after independent verification.

## Sources included with the library

`SOURCE_REVISIONS` records the root Git tree and each full submodule commit. The following
paths are relative to `feelpp/contrib`. The Git tree selects the source even where a CMake
download declaration names a different revision. The profile disables FetchContent downloads.

| Source | Licence | Use in the core build |
| --- | --- | --- |
| [boost/hana](https://github.com/feelpp/hana) | BSL-1.0 | Exported Boost.Hana target and headers |
| [bvh](https://github.com/feelpp/bvh) | MIT | Bounding volume hierarchy for ray tracing |
| [cpr](https://github.com/feelpp/cpr) | MIT | HTTP client linked to system curl |
| [indicators](https://github.com/feelpp/indicators) | MIT | Terminal progress displays |
| [kwsys](https://github.com/feelpp/kwsys) | BSD-3-Clause | System information provider used by the library |
| [nanoflann](https://github.com/feelpp/nanoflann) | BSD-2-Clause | Nearest-neighbour searches |
| [napp](https://github.com/vincentchabannes/napp) | MIT | Named arguments in public C++ headers |
| [range-v3](https://github.com/feelpp/range-v3) | BSL-1.0 | Range adaptors and exported targets |
| [spdlog](https://github.com/feelpp/spdlog) | MIT | Header-only logging with external fmt |
| [tabulate](https://github.com/feelpp/tabulate) | MIT | Table formatting |

The source tree also carries Feel++'s GiNaC fork under `feelpp/contrib/ginac`
(GPL-2.0-or-later). It builds the symbolic library against external CLN with the
standalone shell disabled. Consult the bundled notices for CPR tests, termcolor,
optional-lite and variant-lite. The napp commit `8184b089` predates the
[upstream MIT notice](https://github.com/vincentchabannes/napp/blob/392d23177a6c811e32e2b1910fb6e2782f23d420/LICENSE).
Its headers match that revision. The builder includes [the notice](napp.LICENSE)
for this pin only.
