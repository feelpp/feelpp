# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

# Do not compile two large template instantiations together on the hosted Mac.
set_property(GLOBAL APPEND PROPERTY JOB_POOLS feelpp_heavy=1)
if(CMAKE_VERSION VERSION_LESS 4.2)
  # Older CMake versions support target pools only.
  set(CMAKE_JOB_POOL_COMPILE feelpp_heavy)
else()
  function(limit_feelpp_compiles)
    get_target_property(directory feelpp SOURCE_DIR)
    get_target_property(sources feelpp SOURCES)
    list(FILTER sources INCLUDE REGEX "(^|/)(feeldiscr/|feelfilters/unit|feells/)")
    # Deferred calls resolve relative paths from the top-level directory.
    list(TRANSFORM sources PREPEND "${directory}/" REGEX "^[^/]")
    set_property(SOURCE ${sources} TARGET_DIRECTORY feelpp PROPERTY JOB_POOL_COMPILE feelpp_heavy)
  endfunction()
  cmake_language(DEFER CALL limit_feelpp_compiles)
endif()
