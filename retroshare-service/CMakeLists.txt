## ------------------------------------------------------------------------- ##
 # CMakeLists.txt
 # This file is part of RetroShare-GUI.
 #
 # Copyright (C) 2021-2022 Gioacchino Mazzurco <gio@retroshare.cc>
 # Copyright (C) 2026      David Bears <dbear4q@gmail.com>
 #
 # SPDX-License-Identifier: AGPL-3.0-or-later
 #
 # This program is free software: you can redistribute it and/or modify
 # it under the terms of the GNU Affero General Public License as
 # published by the Free Software Foundation, either version 3 of the
 # License, or (at your option) any later version.
 #
 # This program is distributed in the hope that it will be useful,
 # but WITHOUT ANY WARRANTY; without even the implied warranty of
 # MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 # GNU Affero General Public License for more details.
 #
 # You should have received a copy of the GNU Affero General Public License
 # along with this program.  If not, see <https://www.gnu.org/licenses/>.
## ------------------------------------------------------------------------- ##

# 3.7 : if(VERSION_GREATER_EQUAL)
# 3.10: string(PREPEND)
cmake_minimum_required(VERSION 3.10...4.4)

if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.24)
	list(PREPEND CMAKE_PROJECT_TOP_LEVEL_INCLUDES
		"${CMAKE_CURRENT_SOURCE_DIR}/mk/cmake/fetch_provider.cmake"
	)
else()
	include(mk/cmake/fetch_provider.cmake)
endif()

project(retroshare-service
	# the version of the RetroShare repository this program is part of,
	# like retroshare-gui
	VERSION 0.6.7.4
	LANGUAGES CXX
)

set(PROJECT_NAME_PRETTY "RetroShare-Service")
string(TOLOWER ${PROJECT_NAME} PROJECT_NAME_LOWER)


################################################################################
### options

include(CMakeDependentOption)

set(RS_VERSION_SUFFIX
	""
	CACHE STRING
	"Custom version suffix; useful for downstream packaging."
)

option(
	RS_RNPLIB
	"Enable use RNP lib for PGP"
	ON
)

option(
	RS_JSON_API
	"Use restbed to expose libretroshare as JSON API via HTTP"
	ON
)

option(
	RS_SERVICE_TERMINAL_LOGIN
	"Enable RetroShare login via terminal"
	ON
)

cmake_dependent_option(
	RS_SERVICE_TERMINAL_WEBUI_PASSWORD
	"Enable settin Web UI password via terminal in retroshare-service"
	OFF
	"RS_WEBUI"
	OFF
)

cmake_dependent_option(
	RS_WEBUI
	"Install RetroShare Web UI"
	OFF
	"RS_JSON_API"
	OFF
)

################################################################################
### dependencies

list(APPEND CMAKE_MODULE_PATH
	${PROJECT_SOURCE_DIR}/mk/cmake
	${PROJECT_SOURCE_DIR}/mk/cmake/fetch_provider_packages
)
set(CMAKE_FIND_PACKAGE_PREFER_CONFIG TRUE)

find_package(RetroShare REQUIRED)


################################################################################
### build configurations

get_property(BUILD_TYPES CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS)
list(APPEND BUILD_TYPES
	Release MinSizeRel RelWithDebInfo Debug BetaTest DebugO2 None
)
list(REMOVE_DUPLICATES BUILD_TYPES)
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS ${BUILD_TYPES})
string(TOUPPER "${BUILD_TYPES}" BUILD_TYPES_UPPER)
string(TOUPPER "${CMAKE_BUILD_TYPE}" BUILD_TYPE_UPPER)
if(NOT CMAKE_BUILD_TYPE)
	set(CMAKE_BUILD_TYPE RelWithDebInfo)
	message(STATUS "No build type specified; defaulting to ${CMAKE_BUILD_TYPE}.")
elseif(NOT BUILD_TYPE_UPPER IN_LIST BUILD_TYPES_UPPER)
	message(FATAL_ERROR "Unrecognized build type: ${CMAKE_BUILD_TYPE}.")
endif()
foreach(lang C CXX)
	string(APPEND CMAKE_${lang}_FLAGS_RELEASE        " -O3 -w -DNDEBUG")
	string(APPEND CMAKE_${lang}_FLAGS_MINSIZEREL     " -Os -w -DNDEBUG")
	string(APPEND CMAKE_${lang}_FLAGS_RELWITHDEBINFO " -O3 -g -DNDEBUG")
	string(APPEND CMAKE_${lang}_FLAGS_DEBUG          " -O0 -g -UNDEBUG")
	string(APPEND CMAKE_${lang}_FLAGS_BETATEST       " -O3 -g -UNDEBUG -w")
	string(APPEND CMAKE_${lang}_FLAGS_DEBUGO2        " -O2 -g -UNDEBUG")
	string(APPEND CMAKE_${lang}_FLAGS_NONE           "")
endforeach()
set(DEV_BUILD_TYPES RELWITHDEBINFO DEBUG DEBUGO2)
set(VERSION_RELEASE "")
set(VERSION_MINSIZEREL "")
set(VERSION_RELWITHDEBINFO "debinfo")
set(VERSION_BETATEST "beta")
set(VERSION_DEBUG "debug")
set(VERSION_DEBUGOPT "debug")
set(VERSION_NONE "")


################################################################################
### version

if(NOT PROJECT_VERSION)
	message(SEND_ERROR "${PROJECT_NAME_PRETTY} version seems to be missing!")
endif()
if(DEFINED RS_VERSION_SUFFIX AND NOT (RS_VERSION_SUFFIX STREQUAL ""))
	set(PROJECT_VERSION_FULL "${PROJECT_VERSION}-${RS_VERSION_SUFFIX}")
else()
	# A source tarball of the super-project (build_scripts/make-source-tarball.sh)
	# carries the output of git describe in ../Source_Version: read it first, the
	# tarball may be unpacked inside another git repository (git-buildpackage).
	if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../Source_Version")
		file(READ "${CMAKE_CURRENT_SOURCE_DIR}/../Source_Version" PROJECT_VERSION_FULL)
		string(STRIP "${PROJECT_VERSION_FULL}" PROJECT_VERSION_FULL)
	else()
		include(GetGitRevisionDescription)
		git_describe_working_tree(PROJECT_VERSION_FULL --tags --dirty --match "v*.*.*")
	endif()
	# no test for ${PROJECT_SOURCE_DIR}/.git: this directory is inside the
	# RetroShare repository, whose tags git describe reads from here
	if(PROJECT_VERSION_FULL)
		string(SUBSTRING ${PROJECT_VERSION_FULL} 1 -1 PROJECT_VERSION_FULL)
		# The version is the one of the tag: the one declared at the top is for a
		# source tree without git.
		if(PROJECT_VERSION_FULL MATCHES "^([0-9]+)\\.([0-9]+)\\.([0-9]+)(\\.([0-9]+))?(-|$)")
			set(PROJECT_VERSION_MAJOR "${CMAKE_MATCH_1}")
			set(PROJECT_VERSION_MINOR "${CMAKE_MATCH_2}")
			set(PROJECT_VERSION_PATCH "${CMAKE_MATCH_3}")
			set(PROJECT_VERSION_TWEAK "${CMAKE_MATCH_5}")
			set(PROJECT_VERSION "${CMAKE_MATCH_1}.${CMAKE_MATCH_2}.${CMAKE_MATCH_3}${CMAKE_MATCH_4}")
		endif()
		string(FIND ${PROJECT_VERSION_FULL}- ${PROJECT_VERSION}- pos)
		if(NOT pos EQUAL 0)
			message(WARNING "${PROJECT_NAME_PRETTY} version mismatch!"
				" Declared version is ${PROJECT_VERSION},"
				" but git describe returned ${PROJECT_VERSION_FULL}."
			)
			string(PREPEND PROJECT_VERSION *)
			string(PREPEND PROJECT_VERSION_FULL *)
		endif()
	else()
		set(PROJECT_VERSION_FULL "${PROJECT_VERSION}-unknown")
	endif()
	if(VERSION_${BUILD_TYPE_UPPER})
		string(APPEND PROJECT_VERSION_FULL "-${VERSION_${BUILD_TYPE_UPPER}}")
	endif()
endif()
message(STATUS "${PROJECT_NAME_PRETTY} version: ${PROJECT_VERSION_FULL}")

################################################################################
### global options

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

################################################################################
### target

add_executable(${PROJECT_NAME}
	src/retroshare-service.cc
	src/util/retroshare-service_path.cpp
)

target_link_libraries(${PROJECT_NAME} PRIVATE retroshare::retroshare)

# The version sent to friends (feature/shared-version-from-app-test): the
# commit of the super-project, written at build time into
# rsserviceversion_build.h by cmake/RsServiceVersionStamp.cmake, that only
# retroshare-service.cc includes. PROJECT_VERSION_FULL above is only refreshed
# when CMake runs again.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RsServiceVersionStamp.cmake")
	find_package(Git QUIET)
	set(RS_SERVICE_VERSION_BUILD_DIR
		"${CMAKE_CURRENT_BINARY_DIR}/rsserviceversion_build" )
	set(RS_SERVICE_VERSION_STAMP_COMMAND
		"${CMAKE_COMMAND}"
		"-DRS_STAMP_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
		"-DRS_STAMP_TEMPLATE=${CMAKE_CURRENT_SOURCE_DIR}/cmake/rsserviceversion_build.h.in"
		"-DRS_STAMP_OUTPUT=${RS_SERVICE_VERSION_BUILD_DIR}/rsserviceversion_build.h"
		"-DGIT_EXECUTABLE=${GIT_EXECUTABLE}"
		-P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RsServiceVersionStamp.cmake"
	)
	# Once now, so that the header exists whatever the generator does first
	execute_process(COMMAND ${RS_SERVICE_VERSION_STAMP_COMMAND})
	# Then at every build: a target without output is always out of date
	add_custom_target(${PROJECT_NAME}_version_stamp
		COMMAND ${RS_SERVICE_VERSION_STAMP_COMMAND}
		BYPRODUCTS "${RS_SERVICE_VERSION_BUILD_DIR}/rsserviceversion_build.h"
		COMMENT "Checking RetroShare service version"
		VERBATIM
	)
	add_dependencies(${PROJECT_NAME} ${PROJECT_NAME}_version_stamp)
	target_include_directories(${PROJECT_NAME}
		PRIVATE "${RS_SERVICE_VERSION_BUILD_DIR}"
	)
	set_property(SOURCE src/retroshare-service.cc
		APPEND PROPERTY COMPILE_DEFINITIONS RS_SERVICE_VERSION_BUILD_HEADER
	)
endif()

################################################################################
### target options

if(RS_JSON_API)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_JSONAPI)
endif(RS_JSON_API)

if(RS_SERVICE_TERMINAL_LOGIN)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_SERVICE_TERMINAL_LOGIN)
endif(RS_SERVICE_TERMINAL_LOGIN)

if(RS_SERVICE_TERMINAL_WEBUI_PASSWORD)
	target_compile_definitions(${PROJECT_NAME}
		PRIVATE RS_SERVICE_TERMINAL_WEBUI_PASSWORD
	)
endif(RS_SERVICE_TERMINAL_WEBUI_PASSWORD)

################################################################################
### platforms

if(WIN32)
	target_link_libraries(${PROJECT_NAME} PRIVATE ws2_32 winmm iphlpapi mswsock)
	# the program's icon in Explorer and the taskbar. The resource compiler
	# finds logo.ico through the include path.
	target_sources(${PROJECT_NAME} PRIVATE src/retroshare-service_win.rc)
	target_include_directories(${PROJECT_NAME}
		PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src"
	)
	# The version information of the program (its .rc): the numbers of the
	# project version, and as text the version the About page shows,
	# <commits>-g<commit> when git describe gave one. Written at configure
	# time; windres gives Ninja no header dependencies, hence OBJECT_DEPENDS.
	set(rs_rc_version "${PROJECT_VERSION_FULL}")
	if(rs_rc_version MATCHES "-([0-9]+-g[0-9a-f]+)")
		set(rs_rc_version "${CMAKE_MATCH_1}")
	endif()
	set(rs_rc_tweak "${PROJECT_VERSION_TWEAK}")
	if(NOT rs_rc_tweak)
		set(rs_rc_tweak 0)
	endif()
	configure_file(src/retroshare-service_rc_version.h.in
		"${CMAKE_CURRENT_BINARY_DIR}/retroshare-service_rc_version.h" @ONLY
	)
	target_include_directories(${PROJECT_NAME}
		PRIVATE "${CMAKE_CURRENT_BINARY_DIR}"
	)
	if(NOT CMAKE_VERSION VERSION_LESS 3.18)
		set_source_files_properties(src/retroshare-service_win.rc
			TARGET_DIRECTORY ${PROJECT_NAME}
			PROPERTIES OBJECT_DEPENDS
				"${CMAKE_CURRENT_BINARY_DIR}/retroshare-service_rc_version.h"
		)
	endif()
endif()

if(APPLE)
	target_include_directories(${PROJECT_NAME} PRIVATE "/usr/local/include")
	target_link_directories(${PROJECT_NAME} PRIVATE "/usr/local/lib")
endif()

################################################################################
### install

include(GNUInstallDirs)

# macOS, built with the GUI: the program is installed inside the application
# bundle, next to the GUI's executable. There it shares the bundle's libraries
# and finds the data where the engine looks for it on macOS, in the bundle's
# Contents/Resources.
set(rs_program_install_dir "${CMAKE_INSTALL_BINDIR}")
if(APPLE)
	get_property(rs_macos_bundle_dir GLOBAL PROPERTY RS_MACOS_BUNDLE_DIR)
	if(rs_macos_bundle_dir)
		set(rs_program_install_dir "${rs_macos_bundle_dir}/Contents/MacOS")
	endif()
endif()

# A shared libretroshare built in the same build is installed with this
# program: let the installed executable find it from where it is.
if(COMMAND retroshare_install_rpath)
	retroshare_install_rpath(${PROJECT_NAME} "${rs_program_install_dir}")
endif()

install(TARGETS ${PROJECT_NAME}
	DESTINATION ${rs_program_install_dir}
	COMPONENT retroshare-service
)

# menu entry and icons: freedesktop.org systems only
if(UNIX AND NOT APPLE)
	install(
		FILES data/retroshare-service.svg
		DESTINATION ${CMAKE_INSTALL_DATADIR}/icons/hicolor/scalable/apps/
		COMPONENT retroshare-service
	)

	foreach(size 48x48 128x128)
		install(
			FILES data/retroshare-service_${size}.png
			DESTINATION ${CMAKE_INSTALL_DATADIR}/icons/hicolor/${size}/apps/
			RENAME retroshare-service.png
			COMPONENT retroshare-service
		)
	endforeach()

	install(
		FILES data/retroshare-service.desktop
		DESTINATION ${CMAKE_INSTALL_DATADIR}/applications/
		COMPONENT retroshare-service
	)
endif()
