#!/bin/bash
# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

# Export the core, then run all build steps outside the checkout.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
checks=$(cd "$(dirname "$0")" && pwd -P)
prefix=$(brew --prefix)
if [[ "$(uname -sm)" != "Darwin arm64" || "$prefix" != /opt/homebrew ]]; then
    echo "Expected Apple Silicon macOS with Homebrew in /opt/homebrew" >&2
    exit 1
fi
work=$(mktemp -d /private/tmp/feelpp-homebrew.XXXXXXXX)
echo "Homebrew build directory $work"
mkdir "$work"/{home,tmp,logs,inputs}
if [[ -n ${GITHUB_OUTPUT:-} ]]; then echo "logs=$work/logs" >> "$GITHUB_OUTPUT"; fi

# Before both prerequisites land, exercise the reviewed sources from PRs #2578 and #2582.
archive_ref=3ec09620c55c6c2a4424ff3f121ac7adecfe084c
cmake_ref=cfcc15b1bf3711a75146e7b783f3f7b8bd63d5da
tree=$(git rev-parse 'HEAD^{tree}')
expected=
archive=$(git ls-tree --name-only HEAD -- packaging/homebrew/core.cmake)
consumer=$(git ls-tree --name-only HEAD -- packaging/homebrew/consumer/CMakeLists.txt)
mesh_headers=(feelpp/feel/feelmesh/{simplex,hypercube}.hpp)
for path in packaging/homebrew/core.cmake packaging/homebrew/consumer/CMakeLists.txt; do
    # A regression after integration must never fall back to a passing reference build.
    if [[ ! -f "$path" && -n "$(git log -1 --format=%H -- "$path")" ]]; then
        echo "Missing previously integrated input $path" >&2
        exit 1
    fi
done
if [[ -z "$archive" && -z "$consumer" ]]; then
    tree=$(git merge-tree --write-tree "$archive_ref" "$cmake_ref")
    [[ "$tree" == b843a4a434aa1ac2a654f062b4b008d08a769365 ]]
    # Both prerequisite commits predate the direct Boost.MPL includes.
    # Keep the reviewed inputs and take the two fixed headers from this revision.
    tree=$(
        export GIT_INDEX_FILE="$work/source.index"
        git read-tree "$tree" &&
            git restore --source=HEAD --staged -- "${mesh_headers[@]}" &&
            git write-tree
    )
    expected=1badbdc8c6f8d2485af327e03defc50e27f929d9335a2c1999f363895658a6af
elif [[ -z "$archive" ]]; then
    tree=$(git merge-tree --write-tree HEAD "$archive_ref")
elif [[ -z "$consumer" ]]; then
    tree=$(git merge-tree --write-tree HEAD "$cmake_ref")
fi
echo "Source tree $tree" | tee "$work/logs/tree.txt"
git archive "$tree" ops packaging/homebrew/consumer feelpp/tools/info/info.cpp | tar xf - -C "$work"
python="$prefix/opt/python@3.11/bin/python3.11"
uv sync --project "$work/ops" --locked --no-dev --python "$python"
cp "$checks"/{build.sh,check.py,parallelism.cmake,README.md} "$work/"
cd "$work"
{
    sw_vers
    sysctl hw.ncpu hw.memsize
    "$prefix/opt/llvm/bin/clang++" --version
    "$prefix/opt/gcc/bin/gfortran" --version
    "$python" --version
    cmake --version
    ninja --version
    mpirun --version
    brew list --versions
} > logs/versions.txt

# Use the same dependencies for both exports and the offline build.
export CC="$prefix/opt/llvm/bin/clang" CXX="$prefix/opt/llvm/bin/clang++"
export FC="$prefix/opt/gcc/bin/gfortran"
sdk=$(xcrun --show-sdk-path)
hdf5="$prefix/opt/hdf5-mpi"
petsc="$prefix/opt/petsc"
gmsh="$prefix/opt/gmsh"
pkgdirs="$petsc/lib/pkgconfig:$hdf5/lib/pkgconfig:$prefix/opt/curl/lib/pkgconfig"
clean=(/usr/bin/env -i HOME="$work/home" TMPDIR="$work/tmp/" USER="$(id -un)" LOGNAME="$(id -un)"
    LANG=en_US.UTF-8
    PATH="$prefix/opt/python@3.11/libexec/bin:$prefix/bin:/usr/bin:/bin:/usr/sbin:/sbin"
    CC="$CC" CXX="$CXX" FC="$FC" SDKROOT="$sdk" CMAKE_GENERATOR=Ninja
    GMSH_DIR="$gmsh" PETSC_DIR="$petsc" HDF5_ROOT="$hdf5" METIS_DIR="$prefix/opt/metis"
    CMAKE_INCLUDE_PATH="$prefix/opt/llvm/include/c++/v1"
    CMAKE_PREFIX_PATH="$hdf5:$petsc:$gmsh:$prefix/opt/curl:$prefix/opt/boost:$prefix"
    PKG_CONFIG_PATH="$pkgdirs:$prefix/lib/pkgconfig")
flags="-isystem $prefix/opt/eigen/include/eigen3/unsupported"
for mask in 022 077; do
    (umask "$mask"
     "${clean[@]}" CXXFLAGS="$flags" "$work/ops/.venv/bin/fpp-pkg" source \
        --repo-root "$repo" --ref "$tree" --output-dir "$work/export-$mask"
    ) > "logs/export-$mask.log" 2>&1
done
cmp export-022/*.tar.gz export-077/*.tar.gz
cp export-022/* inputs/
cp inputs/*.sha256 logs/
(cd inputs && shasum -a 256 -c *.sha256)
for header in "${mesh_headers[@]}"; do
    git -C "$repo" show "HEAD:$header" > "$work/expected-header"
    tar -xOzf inputs/*.tar.gz --include "*/$header" | cmp "$work/expected-header" -
done
if [[ -n "$expected" ]]; then
    if [[ "$(awk '{print $1}' inputs/*.sha256)" != "$expected" ]]; then
        echo "The reviewed source archive should have SHA-256 $expected" >&2
        exit 1
    fi
fi

# The client sees neither the original source paths nor the build flags.
profile='(version 1) (allow default)
    (deny network-outbound (remote ip "*:*"))
    (deny process-exec (regex #"/git$"))
    (deny file-read* (subpath (param "REPO")) (subpath "/usr/local"))'
offline=(/usr/bin/sandbox-exec -D "REPO=$repo" -p "$profile")
"${clean[@]}" CXXFLAGS="$flags" "${offline[@]}" /bin/bash build.sh core "$python" "${JOBS:-1}"
"${clean[@]}" "${offline[@]}" /bin/bash build.sh clients "$python"
"${clean[@]}" /bin/bash build.sh test "$python"
