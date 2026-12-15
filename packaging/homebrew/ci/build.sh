#!/bin/bash
# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

# Invoked by verify.sh in an isolated environment. Only MPI runs need networking.
set -euo pipefail
python=$2
case "$1" in
core)
    "$python" -I check.py sandbox
    set -- "$3" inputs/*.tar.gz
    [[ $# == 2 && $1 =~ ^[1-9][0-9]*$ ]]
    tar -xzf "$2"
    src="$PWD/$(basename "$2" .tar.gz)"
    cp "$src/SOURCE_REVISIONS" logs/
    cmake -C "$src/feelpp-core.cmake" -S "$src" -B obj \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON \
        -DCMAKE_FIND_USE_PACKAGE_REGISTRY=OFF -DCMAKE_INSTALL_PREFIX="$PWD/stage" \
        -DGINAC_PYTHON_EXECUTABLE:FILEPATH="$python" > logs/configure.log 2>&1
    cmake -S "$src" -B obj > logs/reconfigure.log 2>&1
    "$python" -I check.py profile
    /usr/bin/time -lp cmake --build obj --parallel "$1" 2>&1 | tee logs/build.log
    cmake --install obj > logs/install.log 2>&1
    cp obj/install_manifest.txt logs/
    "$python" -I check.py manifest
    mv "$src" source-checked
    mv obj build-checked
    ;;
clients)
    # Compile the documented example inside the standalone consumer project.
    consumer=packaging/homebrew/consumer
    awk '/^```cpp$/ {copy=1; next} /^```$/ {copy=0} copy' README.md > "$consumer/area.cpp"
    cat >> "$consumer/CMakeLists.txt" <<'CMAKE'

add_executable(area area.cpp)
target_link_libraries(area PRIVATE Feelpp::feelpp)
foreach(ranks IN ITEMS 1 2)
  set(dir "${CMAKE_CURRENT_BINARY_DIR}/area-${ranks}")
  file(MAKE_DIRECTORY "${dir}")
  add_test(NAME area_${ranks}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${ranks}"
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:area> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(area_${ranks} PROPERTIES WORKING_DIRECTORY "${dir}"
    ENVIRONMENT "HOME=${dir};FEELPP_WORKDIR=${dir}/work" TIMEOUT 90)
endforeach()
CMAKE
    cmake -S "$consumer" -B client -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_FIND_USE_PACKAGE_REGISTRY=OFF \
        "-DFeel++_DIR=$PWD/stage/share/feelpp/feel/cmake/modules" > logs/client-configure.log 2>&1
    cmake --build client --parallel 1 --verbose > logs/client-build.log 2>&1
    otool -L stage/lib/libfeelpp.dylib client/area > logs/linked.txt
    ;;
test)
    stage/bin/feelpp_info > logs/info.log
    stage/bin/feelpp_mesh_partitioner --dim 2 --part 2 \
        --ifile "$PWD/stage/share/feelpp/data/geo/one-elt-meshes-2d/two_elements_mesh.msh" \
        --odir "$PWD/logs" --ofile square > logs/partition.log 2>&1
    "$HDF5_ROOT/bin/h5dump" -w 0 -d stats logs/square_p2.h5 > logs/stats.txt
    # The info client prints its prefix after CTest's default 1024-byte cutoff.
    ctest --test-dir client --no-tests=error --output-junit "$PWD/logs/ctest.xml" \
        --test-output-size-passed 1048576 --output-on-failure -V 2>&1 | tee logs/ctest.log
    DYLD_PRINT_LIBRARIES=1 client/installed_info > logs/loader.log 2>&1
    "$python" -I check.py results | tee logs/results.txt
    ;;
*) exit 2 ;;
esac
