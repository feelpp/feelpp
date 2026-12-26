###  feelpp.directive.cmake; coding: utf-8 ---

#  Author(s): Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#       Date: 2013-02-21
#
#  Copyright (C) 2013-2020 Feel++ Consortium
#
# Distributed under the GPL(GNU Public License):
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program; if not, write to the Free Software
# Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
#
#

################################################################################
# set the version of feel++
################################################################################

if ( NOT FEELPP_VERSION_STRING )
OPTION(FEELPP_ENABLE_GIT "enable Feel++ looking up for git information" OFF)
SET(FEELPP_SCM "git")
FIND_PACKAGE(Git)
if(GIT_FOUND AND  EXISTS ${PROJECT_SOURCE_DIR}/.git )
  message(STATUS "Git found" )
  if ( NOT EXISTS ${PROJECT_SOURCE_DIR}/feelpp/contrib/nlopt/CMakeLists.txt )
    message(STATUS "initializing submodules...")
    execute_process(COMMAND git submodule init WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} )
    message(STATUS "updating submodules...")
    execute_process(COMMAND git submodule update WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} )
  endif()

  execute_process(
    COMMAND git rev-parse --verify -q --short HEAD
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE Project_WC_REVISION
    ERROR_VARIABLE GIT_COMMIT_error
    RESULT_VARIABLE GIT_COMMIT_result)
  if ( NOT ${GIT_COMMIT_result} EQUAL 0 )
    MESSAGE(SEND_ERROR "Command \"git rev-parse --verify -q --short git-svn\" failed with output:\n${GIT_COMMIT_error}")
  else()
    STRING(STRIP "${Project_WC_REVISION}" Project_WC_REVISION )
    MESSAGE(STATUS "Git commit: ${Project_WC_REVISION}")
  endif()
else()
  if(EXISTS ${PROJECT_SOURCE_DIR}/GITREVISION)
    file(READ ${PROJECT_SOURCE_DIR}/GITREVISION Project_WC_REVISION)
  endif()
endif()


set(FEELPP_VERSION_MAJOR "0")
set(FEELPP_VERSION_MINOR "112")
set(FEELPP_VERSION_MICRO "0")
set(FEELPP_REVISION "0" )
set(FEELPP_BUILDID "0" )
set(FEELPP_VERSION_PRERELEASE "" )
if (FEELPP_ENABLE_GIT AND GIT_FOUND AND  EXISTS ${PROJECT_SOURCE_DIR}/.git )
  set(FEELPP_VERSION_METADATA "+${FEELPP_SCM}${Project_WC_REVISION}")
  set(FEELPP_REVISION "${Project_WC_REVISION}")
  set(FEELPP_BUILDID "${Project_WC_REVISION}")
  file(WRITE "${CMAKE_SOURCE_DIR}/GITREVISION" "${Project_WC_REVISION}")
else()
  set(FEELPP_VERSION_METADATA "")
  if ( EXISTS "${CMAKE_SOURCE_DIR}/GITREVISION" )
    file(READ "${CMAKE_SOURCE_DIR}/GITREVISION" FEELPP_REVISION)
    file(READ "${CMAKE_SOURCE_DIR}/GITREVISION" FEELPP_BUILDID)
  endif()
endif()
# Keep the nine micro bits used by released 0.x libraries. Give the minor
# component eleven bits so it can reach 900 without overlapping the major.
set(FEELPP_VERSION_MINOR_SHIFT 9)
set(FEELPP_VERSION_MAJOR_SHIFT 20)
math(EXPR FEELPP_VERSION_MICRO_MAX "(1 << ${FEELPP_VERSION_MINOR_SHIFT}) - 1")
math(EXPR FEELPP_VERSION_MINOR_MAX "(1 << (${FEELPP_VERSION_MAJOR_SHIFT} - ${FEELPP_VERSION_MINOR_SHIFT})) - 1")
math(EXPR FEELPP_VERSION_MAJOR_MAX "(1 << (32 - ${FEELPP_VERSION_MAJOR_SHIFT})) - 1")
foreach(component IN ITEMS MAJOR MINOR MICRO)
  if(NOT "${FEELPP_VERSION_${component}}" MATCHES "^(0|[1-9][0-9]*)$"
      OR FEELPP_VERSION_${component} GREATER FEELPP_VERSION_${component}_MAX)
    message(FATAL_ERROR
      "FEELPP_VERSION_${component} must be an integer in [0, ${FEELPP_VERSION_${component}_MAX}]")
  endif()
endforeach()
math(EXPR FEELPP_VERSION
  "(${FEELPP_VERSION_MAJOR} << ${FEELPP_VERSION_MAJOR_SHIFT}) | (${FEELPP_VERSION_MINOR} << ${FEELPP_VERSION_MINOR_SHIFT}) | ${FEELPP_VERSION_MICRO}")
set(FEELPP_VERSION_STRING "${FEELPP_VERSION_MAJOR}.${FEELPP_VERSION_MINOR}.${FEELPP_VERSION_MICRO}${FEELPP_VERSION_PRERELEASE}${FEELPP_VERSION_METADATA}")
set(FEELPP_SHARED_VERSION "1.0.0" )
set(FEELPP_SHARED_SOVERSION "1" )

endif(NOT FEELPP_VERSION_STRING )
