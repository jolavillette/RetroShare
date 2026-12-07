# CMakeLists.txt for the RetroShare super-project (root aggregate build)
#
# SPDX-License-Identifier: AGPL-3.0-or-later

cmake_minimum_required(VERSION 3.5.0)
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
project(retroshare-superproject)

# Default to Release build type if not specified
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build (Debug or Release)" FORCE)
endif()
# Force C++17 globally for all targets (including plugins)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(APPLE)
       # On macOS, allow undefined symbols in shared modules/libraries at link time
       # because they will be resolved at runtime by the host executable (retroshare-gui)
       set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -undefined dynamic_lookup")
       set(CMAKE_MODULE_LINKER_FLAGS "${CMAKE_MODULE_LINKER_FLAGS} -undefined dynamic_lookup")
endif()

# Global setting to allow executables to export symbols for plugin/module linking
set(CMAKE_ENABLE_EXPORTS ON)

# Configuration Options
option(RS_GUI "Build RetroShare GUI" ON)
option(RS_SERVICE "Build RetroShare Service" ON)
option(RS_FRIENDSERVER "Build RetroShare Friendserver" ON)
option(RS_PLUGINS "Build RetroShare Plugins" OFF)
option(RS_PLUGIN_RETROCHESS "Build the RetroChess plugin when it is checked out in plugins/RetroChess" ON)
option(RS_USE_I2P_SAM3 "Enable I2P SAMv3 support" ON)

# Experimental, off-by-default GXS features. These are declared here at the top
# level so the option propagates to both libretroshare (which compiles the
# p3wiki/p3wire services and defines RS_USE_WIKI/RS_USE_WIRE) and retroshare-gui
# (which builds the WikiPoos/TheWire dialogs). Enable both halves together, e.g.
# cmake -DRS_GXSTHEWIRE=ON -DRS_GXSWIKIPOS=ON ...
option(RS_GXSWIKIPOS "Build the experimental GXS Wiki (WikiPoos) feature" OFF)
option(RS_GXSTHEWIRE "Build the experimental GXS 'The Wire' feature" OFF)

# The "sam3" target is defined once here, at the top level, because it is linked
# by more than one subproject: libretroshare AND retroshare-gui (which uses libsam3
# directly in gui/settings/ServerPage.cpp). Defining it once avoids a duplicate
# target definition when the whole tree is configured together. If libretroshare is
# reworked to export sam3 as a target, this top-level definition could be dropped.
if(RS_USE_I2P_SAM3)
	add_definitions(-DRS_USE_I2P_SAM3 -DRS_USE_I2P_SAM3_LIBSAM3)

	set(SAM3_DEVEL_DIR "${CMAKE_SOURCE_DIR}/supportlibs/libsam3")
	if(EXISTS "${SAM3_DEVEL_DIR}")
		message(STATUS "libsam3 found at ${SAM3_DEVEL_DIR}, defining target sam3 globally")
		add_library(sam3 STATIC
			"${SAM3_DEVEL_DIR}/src/libsam3/libsam3.c"
			"${SAM3_DEVEL_DIR}/src/libsam3a/libsam3a.c"
		)
		target_include_directories(sam3 PUBLIC 
			"${SAM3_DEVEL_DIR}/src/libsam3"
			"${SAM3_DEVEL_DIR}/src/libsam3a"
		)
		if(WIN32)
			target_link_libraries(sam3 PUBLIC ws2_32)
		endif()
	endif()
endif()

# NOTE: Windows-specific workarounds that used to live here as global
# add_definitions()/add_compile_options() have been moved to the specific targets
# that need them (see the per-target block after the add_subdirectory() calls
# below), so they no longer leak into every target in the tree.

# The VOIP plugin is the desktop front end of the VOIP service of libretroshare:
# building the plugins turns that service on (FORCE, so that an existing build
# tree configured without it follows).
if(RS_GUI AND RS_PLUGINS)
	set(RS_VOIP ON CACHE BOOL "Build the VOIP service of libretroshare" FORCE)
endif()

# 1. First add the core library (libretroshare)
add_subdirectory(libretroshare)

# 2. The Web UI is data served by any front end, so it is built as soon as
# RS_WEBUI is enabled. It used to be built as a side effect of adding
# retroshare-service, which left a GUI only build (RS_SERVICE=OFF, the AppImage
# configuration) with no web files generated at all. retroshare-service keeps
# its own copy of this logic for standalone builds, guarded on the target not
# existing yet.
if(RS_WEBUI)
	set(RS_WEBUI_DEVEL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/retroshare-webui")

	if(EXISTS "${RS_WEBUI_DEVEL_DIR}/CMakeLists.txt")
		message(
			STATUS
			"RetroShare WebUI source found at ${RS_WEBUI_DEVEL_DIR} using it" )
		add_subdirectory("${RS_WEBUI_DEVEL_DIR}" "${CMAKE_BINARY_DIR}/webui")
	endif()

	# On Windows the WebUI CMakeLists defines no target, so drive the build
	# script through a shell (MSYS2/MinGW) here. Without a retroshare-webui
	# checkout there is nothing to build: say so instead of failing the build
	# on a missing directory.
	if(NOT TARGET retroshare-webui AND
	   NOT EXISTS "${RS_WEBUI_DEVEL_DIR}/webui-src/make-src/build.sh")
		message(
			WARNING
			"RS_WEBUI is ON but ${RS_WEBUI_DEVEL_DIR} holds no web UI sources "
			"(git submodule update --init retroshare-webui): it is not built "
			"here. retroshare-service, when enabled, downloads it on its own." )
	elseif(NOT TARGET retroshare-webui)
		add_custom_target(
			retroshare-webui ALL
			COMMAND sh ./build.sh
			WORKING_DIRECTORY "${RS_WEBUI_DEVEL_DIR}/webui-src/make-src"
			COMMENT "Compiling RetroShare WebUI"
			SOURCES "${RS_WEBUI_DEVEL_DIR}/webui-src" )
	endif()
endif(RS_WEBUI)

# 3. Then add the dependent executables
if(RS_GUI)
	add_subdirectory(retroshare-gui)
	if(RS_PLUGINS)
		add_subdirectory(plugins)
	endif()
	# RetroChess is an out-of-tree plugin (github.com/RetroShare/Retrochess) whose
	# README recommends cloning it into plugins/RetroChess; its CMakeLists.txt
	# resolves this tree from there. Built when that checkout exists. Independent
	# of RS_PLUGINS, which selects the in-tree plugins: RetroChess builds on Qt6
	# by itself, so a Qt6 build with RS_PLUGINS=OFF still gets it.
	if(RS_PLUGIN_RETROCHESS)
		if(EXISTS "${CMAKE_SOURCE_DIR}/plugins/RetroChess/CMakeLists.txt")
			add_subdirectory(plugins/RetroChess)
		else()
			message(STATUS "RetroChess plugin: no checkout in plugins/RetroChess, skipped")
		endif()
	endif()
endif()

if(RS_SERVICE)
	add_subdirectory(retroshare-service)
endif()

if(RS_FRIENDSERVER)
	add_subdirectory(retroshare-friendserver)
endif()

# A new account copies its DHT bootstrap list from the data directory
# (RS_DATA_DIR, compiled into libretroshare on Linux). Without it a fresh
# install starts the DHT with no known node.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND RS_BITDHT AND
   EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/libbitdht/src/bitdht/bdboot.txt")
	install(
		FILES "${CMAKE_CURRENT_SOURCE_DIR}/libbitdht/src/bitdht/bdboot.txt"
		DESTINATION "${RS_DATA_DIR}" )
endif()

# ---------------------------------------------------------------------------
# Per-target Windows fixups (applied to the specific targets that need them,
# rather than globally, per review feedback). These run after the subdirectories
# so the targets already exist.
# ---------------------------------------------------------------------------
if(WIN32)
	# libbitdht needs the wide-char Windows API (e.g. MoveFileExW). libretroshare
	# already sets UNICODE/_UNICODE PUBLIC for itself and its consumers, but
	# libbitdht is a dependency (not a consumer) so it needs its own definition.
	if(TARGET bitdht)
		target_compile_definitions(bitdht PRIVATE UNICODE _UNICODE)
	endif()

	# Legacy C submodules trip strict GCC >= 15 diagnostics that are now errors by
	# default; downgrade them to warnings only for those targets. Add other legacy
	# targets here if a future toolchain flags them.
	if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
		foreach(legacy_target sam3 bitdht miniupnpc udp-discovery)
			if(TARGET ${legacy_target})
				target_compile_options(${legacy_target} PRIVATE
					-Wno-error=incompatible-pointer-types
					-Wno-error=int-conversion
					-Wno-error=implicit-function-declaration )
			endif()
		endforeach()
	endif()
endif()

# plugins.sha1 next to the GUI executable (see cmake/RsPluginManifest.cmake).
# Last, once every plugin target exists.
include(cmake/RsPluginManifest.cmake)
