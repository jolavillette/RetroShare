################################################################################
# retroshare-service/cmake/RsServiceVersionStamp.cmake                         #
# Copyright (C) 2026, Retroshare team <contact@retroshare.cc>                  #
#                                                                              #
# This program is free software: you can redistribute it and/or modify         #
# it under the terms of the GNU Affero General Public License as               #
# published by the Free Software Foundation, either version 3 of the           #
# License, or (at your option) any later version.                              #
#                                                                              #
# This program is distributed in the hope that it will be useful,              #
# but WITHOUT ANY WARRANTY; without even the implied warranty of               #
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                #
# GNU Affero General Public License for more details.                          #
#                                                                              #
# You should have received a copy of the GNU Affero General Public License     #
# along with this program.  If not, see <https://www.gnu.org/licenses/>.       #
################################################################################

# Build time version stamping, run with `cmake -P` at every build.
#
# Writes rsserviceversion_build.h, which holds RS_SERVICE_VERSION: the commit
# of the RetroShare super-project being built, as "<commits since the version
# tag>-g<commit>" (the `git describe` of the super-project without its tag),
# with "-dirty" when files of the super-project are modified. Only
# retroshare-service.cc includes that header, so a new commit rebuilds that one
# file, and the version always describes the commit that is being built.
#
# The file is written through configure_file(), which leaves it untouched when
# its content does not change: a build without a new commit rebuilds nothing.
#
# Expected variables:
#   RS_STAMP_SOURCE_DIR  retroshare-service source directory
#   RS_STAMP_TEMPLATE    rsserviceversion_build.h.in
#   RS_STAMP_OUTPUT      rsserviceversion_build.h to write
#   GIT_EXECUTABLE       git, may be empty

set(RS_SERVICE_VERSION_SET OFF)
set(RS_SERVICE_VERSION "")
if(GIT_EXECUTABLE)
	execute_process(
		COMMAND "${GIT_EXECUTABLE}" describe --tags --long --always
		        --match "v*.*.*"
		WORKING_DIRECTORY "${RS_STAMP_SOURCE_DIR}"
		OUTPUT_VARIABLE RS_SERVICE_VERSION
		OUTPUT_STRIP_TRAILING_WHITESPACE
		ERROR_QUIET
		RESULT_VARIABLE V_GIT_RESULT )
	if(NOT V_GIT_RESULT EQUAL 0)
		set(RS_SERVICE_VERSION "")
	endif()

	# `git describe --dirty` also counts the submodules that are not at the
	# commit recorded in the super-project, which says nothing about the
	# service sources and is the normal state of a development tree.
	# libretroshare reports its own version. So look at the files of the
	# super-project only.
	if(NOT RS_SERVICE_VERSION STREQUAL "")
		execute_process(
			COMMAND "${GIT_EXECUTABLE}" diff --quiet --ignore-submodules HEAD
			WORKING_DIRECTORY "${RS_STAMP_SOURCE_DIR}"
			OUTPUT_QUIET
			ERROR_QUIET
			RESULT_VARIABLE V_GIT_RESULT )
		if(V_GIT_RESULT EQUAL 1)
			string(APPEND RS_SERVICE_VERSION "-dirty")
		endif()
	endif()
endif()

if(NOT RS_SERVICE_VERSION STREQUAL "")
	# "v0.6.7.3-2190-g6b1b684d1" gives "2190-g6b1b684d1"; a commit without a
	# version tag before it keeps its abbreviated id
	string(
		REGEX REPLACE "^v?[0-9]+(\\.[0-9]+)*-([0-9]+-g)" "\\2"
		RS_SERVICE_VERSION "${RS_SERVICE_VERSION}" )
	set(RS_SERVICE_VERSION_SET ON)
endif()

configure_file("${RS_STAMP_TEMPLATE}" "${RS_STAMP_OUTPUT}" @ONLY)
