# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

cmake_minimum_required(VERSION 3.21)
project(FeelppInstalledCore LANGUAGES CXX)

# Only the installed core and its public dependencies may supply the client.
set(CMAKE_DISABLE_FIND_PACKAGE_Python ON)
set(CMAKE_DISABLE_FIND_PACKAGE_Python3 ON)
set(CMAKE_DISABLE_FIND_PACKAGE_pybind11 ON)
set(CMAKE_DISABLE_FIND_PACKAGE_NLopt ON)
find_package(Feel++ CONFIG REQUIRED)

# A system library directory could mask an erroneous -lfmt in the export.
if(TARGET Feelpp::feelpp_spdlog)
  get_target_property(spdlog_links Feelpp::feelpp_spdlog INTERFACE_LINK_LIBRARIES)
  if("fmt" IN_LIST spdlog_links)
    message(FATAL_ERROR "The installed spdlog interface links fmt by name")
  endif()
endif()

# Build the existing info tool as a downstream client, without its in-tree helpers.
add_executable(installed_info "${CMAKE_CURRENT_SOURCE_DIR}/../../../feelpp/tools/info/info.cpp")
target_link_libraries(installed_info PRIVATE Feelpp::feelpp)

enable_testing()
foreach(ranks IN ITEMS 1 2)
  set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/run-${ranks}")
  file(MAKE_DIRECTORY "${run_dir}")
  add_test(NAME installed_info_${ranks}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${ranks}"
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:installed_info> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(installed_info_${ranks} PROPERTIES
    WORKING_DIRECTORY "${run_dir}"
    ENVIRONMENT "HOME=${run_dir};FEELPP_WORKDIR=${run_dir}/work"
    PROCESSORS "${ranks}" TIMEOUT 90)
endforeach()
