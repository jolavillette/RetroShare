# RetroShare decentralized communication platform
#
# Copyright (C) 2021-2022  Gioacchino Mazzurco <gio@retroshare.cc>
#
# SPDX-License-Identifier: CC0-1.0

cmake_minimum_required (VERSION 3.18.0)
project(retroshare-service)

include(CMakeDependentOption)



set(
	RS_BIN_INSTALL_DIR
	"${CMAKE_INSTALL_PREFIX}/bin"
	CACHE PATH
	"Path where to install retroshare-service compiled binary" )

option(
	RS_DEVELOPMENT_BUILD
	"Disable optimization to speed up build, enable verbose build log. \
	 just for development purposes, not suitable for library usage"
	OFF )

option(
	RS_RNPLIB
	"Enable use RNP lib for PGP"
	ON )

option(
	RS_JSON_API
	"Use restbed to expose libretroshare as JSON API via HTTP"
	ON )

option(
	RS_SERVICE_DESKTOP
	"Install icons and shortcuts for desktop environements"
	OFF )

option(
	RS_SERVICE_TERMINAL_LOGIN
	"Enable RetroShare login via terminal"
	ON )

cmake_dependent_option(
	RS_SERVICE_TERMINAL_WEBUI_PASSWORD
	"Enable settin Web UI password via terminal in retroshare-service"
	OFF
	"RS_WEBUI"
	OFF )

cmake_dependent_option(
	RS_WEBUI
	"Install RetroShare Web UI"
	OFF
	"RS_JSON_API"
	OFF )

################################################################################

################################################################################
## Offline build guard. Several dependencies fall back to FetchContent (network
## download at configure time) when their local sources are absent. For
## offline/distribution builds (e.g. a Debian source package) that fallback must
## be a hard error: it would silently build against an unpinned upstream tip.
option(
	RS_FETCH_MISSING_DEPS
	"Allow downloading missing dependencies at configure time via FetchContent. Turn OFF for offline/distribution builds: a missing dependency then stops the configure with an explicit error instead of a silent network download." ON )

macro(rs_fetch_fallback_guard RS_FFG_DEP_NAME)
	if(RS_FETCH_MISSING_DEPS)
		message(STATUS "${RS_FFG_DEP_NAME} not found locally, downloading it via FetchContent (pass -DRS_FETCH_MISSING_DEPS=OFF to make this an error)")
	else()
		message(FATAL_ERROR "${RS_FFG_DEP_NAME} not found locally and RS_FETCH_MISSING_DEPS is OFF: refusing to download it at configure time. Provide its sources (git submodule / complete source tarball) or the system library." )
	endif()
endmacro()
################################################################################

set(FETCHCONTENT_QUIET OFF)
include(FetchContent)

# Find required dependencies
# find_package for Botan and json-c failed to populate variables, remove them.
# find_package(Botan 3 REQUIRED)
# Git is optional: it is only used to stamp versions (git describe, with a
# Source_Version file fallback for source tarballs) and by the FetchContent
# network fallbacks, which are guarded by RS_FETCH_MISSING_DEPS.
find_package(Git)

################################################################################

if(RS_DEVELOPMENT_BUILD)
	set(CMAKE_VERBOSE_MAKEFILE ON)
	set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif(RS_DEVELOPMENT_BUILD)

################################################################################

list(
	APPEND RS_SERVICE_SOURCES
	src/retroshare-service.cc
	src/util/retroshare-service_path.cpp )

add_executable(${PROJECT_NAME} ${RS_SERVICE_SOURCES})

# The version sent to friends: the commit of the super-project. It changes at
# every commit, so it is not a compile definition (that would only be refreshed
# when CMake runs again): cmake/RsServiceVersionStamp.cmake writes it at build
# time into rsserviceversion_build.h, that only retroshare-service.cc includes.
set(RS_SERVICE_VERSION_BUILD_DIR
	"${CMAKE_CURRENT_BINARY_DIR}/rsserviceversion_build" )
set(
	RS_SERVICE_VERSION_STAMP_COMMAND
	"${CMAKE_COMMAND}"
	"-DRS_STAMP_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
	"-DRS_STAMP_TEMPLATE=${CMAKE_CURRENT_SOURCE_DIR}/cmake/rsserviceversion_build.h.in"
	"-DRS_STAMP_OUTPUT=${RS_SERVICE_VERSION_BUILD_DIR}/rsserviceversion_build.h"
	"-DGIT_EXECUTABLE=${GIT_EXECUTABLE}"
	-P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RsServiceVersionStamp.cmake" )

# Once now, so that the header exists whatever the generator does first
execute_process(COMMAND ${RS_SERVICE_VERSION_STAMP_COMMAND})

# Then at every build: a target without output is always out of date
add_custom_target(
	${PROJECT_NAME}_version_stamp
	COMMAND ${RS_SERVICE_VERSION_STAMP_COMMAND}
	BYPRODUCTS "${RS_SERVICE_VERSION_BUILD_DIR}/rsserviceversion_build.h"
	COMMENT "Checking RetroShare service version"
	VERBATIM )
add_dependencies(${PROJECT_NAME} ${PROJECT_NAME}_version_stamp)

target_include_directories(
	${PROJECT_NAME} PRIVATE "${RS_SERVICE_VERSION_BUILD_DIR}" )
set_property(
	SOURCE src/retroshare-service.cc
	APPEND PROPERTY COMPILE_DEFINITIONS RS_SERVICE_VERSION_BUILD_HEADER )

if(APPLE)
	target_include_directories(${PROJECT_NAME} PRIVATE "/usr/local/include")
	target_link_directories(${PROJECT_NAME} PRIVATE "/usr/local/lib")
endif()

set_property(TARGET ${PROJECT_NAME} PROPERTY CXX_STANDARD 17)

install(TARGETS ${PROJECT_NAME} DESTINATION ${RS_BIN_INSTALL_DIR})

################################################################################

if(RS_DEVELOPMENT_BUILD)
	target_compile_options(${PROJECT_NAME} PRIVATE "-O0")
endif(RS_DEVELOPMENT_BUILD)

################################################################################

if(NOT TARGET retroshare)
	set(LIBRETROSHARE_DEVEL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../libretroshare/")
	if(EXISTS "${LIBRETROSHARE_DEVEL_DIR}/CMakeLists.txt" )
		message(
			STATUS
			"libretroshare source found at ${LIBRETROSHARE_DEVEL_DIR} using it" )
		add_subdirectory(
			"${LIBRETROSHARE_DEVEL_DIR}" "${CMAKE_BINARY_DIR}/libretroshare" )
	else()
		rs_fetch_fallback_guard(libretroshare)
		FetchContent_Declare(
			libretroshare
			GIT_REPOSITORY "https://github.com/RetroShare/libretroshare.git"
			GIT_TAG "origin/master"
			GIT_SHALLOW TRUE
			GIT_PROGRESS TRUE
			TIMEOUT 10
		)
		FetchContent_MakeAvailable(libretroshare)
	endif()
endif()

# Link libraries
target_link_libraries(${PROJECT_NAME} PRIVATE retroshare)

if(WIN32)
	target_link_libraries(${PROJECT_NAME} PRIVATE ws2_32 winmm iphlpapi mswsock)
endif()

################################################################################

if(RS_SERVICE_DESKTOP)
	if(UNIX AND NOT APPLE)
		install(
			FILES data/retroshare-service.svg
			DESTINATION ${CMAKE_INSTALL_PREFIX}/share/icons/hicolor/scalable/apps )

		install(
			FILES data/retroshare-service_48x48.png
			DESTINATION ${CMAKE_INSTALL_PREFIX}/share/icons/hicolor/48x48/apps/
			RENAME retroshare-service.png)

		install(
			FILES data/retroshare-service_128x128.png
			DESTINATION ${CMAKE_INSTALL_PREFIX}/share/icons/hicolor/128x128/apps/
			RENAME retroshare-service.png )

		install(
			FILES data/retroshare-service.desktop
			DESTINATION ${CMAKE_INSTALL_PREFIX}/share/applications )
	endif(UNIX AND NOT APPLE)
endif(RS_SERVICE_DESKTOP)

################################################################################

if(RS_JSON_API)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_JSONAPI)
endif(RS_JSON_API)

if(RS_SERVICE_TERMINAL_LOGIN)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_SERVICE_TERMINAL_LOGIN)
endif(RS_SERVICE_TERMINAL_LOGIN)

if(RS_WEBUI AND NOT TARGET retroshare-webui)
	# Reached when retroshare-service is built standalone, or when the root
	# CMakeLists found no retroshare-webui checkout and created no target.
	set(RS_WEBUI_DEVEL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../retroshare-webui/")
	get_filename_component(RS_WEBUI_DEVEL_DIR "${RS_WEBUI_DEVEL_DIR}" ABSOLUTE)
	if(EXISTS "${RS_WEBUI_DEVEL_DIR}/CMakeLists.txt" )
		message(
			STATUS
			"RetroShare WebUI source found at ${RS_WEBUI_DEVEL_DIR} using it" )
		add_subdirectory(
			"${RS_WEBUI_DEVEL_DIR}" "${CMAKE_BINARY_DIR}/webui" )
	else()
		rs_fetch_fallback_guard(webui)
		FetchContent_Declare(
			webui
			GIT_REPOSITORY "https://github.com/RetroShare/RSNewWebUI.git"
			GIT_TAG "origin/master"
			GIT_SHALLOW TRUE
			GIT_PROGRESS TRUE
			TIMEOUT 10
		)
		FetchContent_MakeAvailable(webui)
		set(RS_WEBUI_DEVEL_DIR "${webui_SOURCE_DIR}")
	endif()

	# If the target is not defined (e.g. on Windows where the submodule CMakeLists skips it),
	# define it here to trigger the WebUI compilation via shell execution under MSYS2/MinGW.
	if(NOT TARGET retroshare-webui)
		add_custom_target(
			retroshare-webui ALL
			COMMAND sh ./build.sh
			WORKING_DIRECTORY "${RS_WEBUI_DEVEL_DIR}/webui-src/make-src"
			COMMENT "Compiling RetroShare WebUI (Windows)"
			SOURCES "${RS_WEBUI_DEVEL_DIR}/webui-src"
		)
	endif()
endif()

if(RS_WEBUI)
	add_dependencies(${PROJECT_NAME} retroshare-webui)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_WEBUI)
endif(RS_WEBUI)

if(RS_SERVICE_TERMINAL_WEBUI_PASSWORD)
	target_compile_definitions(
		${PROJECT_NAME} PUBLIC RS_SERVICE_TERMINAL_WEBUI_PASSWORD )
endif(RS_SERVICE_TERMINAL_WEBUI_PASSWORD)

################################################################################
