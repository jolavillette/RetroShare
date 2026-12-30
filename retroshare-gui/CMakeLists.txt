################################################################################
# retroshare-gui/CMakeLists.txt                                                #
# This file is part of Retroshare-GUI.                                         #
#                                                                              #
# Copyright (C) 2022      Retroshare team <retroshare.team@gmailcom>           #
# Copyright (C) 2026      David Bears <dbear4q@gmail.com>                      #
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

# 3.1 : configure_package_config_file(INSTALL_PREFIX)
# 3.4 : CPACK_VERBATIM_VARIABLES
# 3.7 : if(VERSION_GREATER_EQUAL)
# 3.10: CMP0070
# 3.10: string(PREPEND)
# 3.11: add_executable() ... target_sources()
# 3.11: configure_package_config_file(COMPATIBILITY SameMinorVersion)
cmake_minimum_required(VERSION 3.11...4.4)

if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.24)
	list(PREPEND CMAKE_PROJECT_TOP_LEVEL_INCLUDES
		"${CMAKE_CURRENT_SOURCE_DIR}/mk/cmake/fetch_provider.cmake"
	)
else()
	include(mk/cmake/fetch_provider.cmake)
endif()

project(retroshare-gui
	VERSION 0.6.7.4
	LANGUAGES CXX C
)

set(PROJECT_NAME_PRETTY "RetroShare-GUI")
string(TOLOWER ${PROJECT_NAME} PROJECT_NAME_LOWER)


################################################################################
### options

include(GNUInstallDirs)

# macOS: the program is an application bundle, and what it needs at run time is
# installed inside it. The engine looks for its data in Contents/Resources;
# libretroshare goes to Contents/Frameworks. Set before libretroshare is
# looked for, so that its own defaults (share/..., lib) do not apply.
if(APPLE)
	# The bundle is installed at the root of the install prefix, not in bin:
	# an application is a top-level item on macOS (/Applications/<name>.app
	# with the prefix /Applications), and the one item of a disk image.
	set(RS_MACOS_BUNDLE_DIR "${PROJECT_NAME}.app")
	# for the other programs of a super-project, installed inside the bundle
	set_property(GLOBAL PROPERTY RS_MACOS_BUNDLE_DIR "${RS_MACOS_BUNDLE_DIR}")
	set(RS_INSTALL_DATADIR "${RS_MACOS_BUNDLE_DIR}/Contents/Resources" CACHE PATH
		"Path where to install RetroShare system wide data"
	)
	set(RS_DATA_DIR "${RS_MACOS_BUNDLE_DIR}/Contents/Resources" CACHE PATH
		"Path where to install RetroShare system wide data"
	)
	set(RS_LIB_INSTALL_DIR "${RS_MACOS_BUNDLE_DIR}/Contents/Frameworks" CACHE PATH
		"Path where to install libretroshare"
	)
endif()

# Windows has no run-time search path: a program finds its DLLs in its own
# directory. Put the programs and the DLLs built here (a shared libretroshare)
# in one directory, so that what is built runs from the build tree.
if(WIN32 AND PROJECT_IS_TOP_LEVEL AND NOT CMAKE_RUNTIME_OUTPUT_DIRECTORY)
	set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin)
endif()
include(CMakeDependentOption)

set(RS_VERSION_SUFFIX
	""
	CACHE STRING
	"Custom version suffix; useful for downstream packaging."
)

set(
	RS_INSTALL_DATADIR
	"${CMAKE_INSTALL_DATADIR}/retroshare"
	CACHE PATH
	"Path where to install RetroShare system wide data"
)

option(
	RS_JSON_API
	"Enable GUI support for libretroshare JSON API"
	ON
)

# Mirrors the option of the same name in libretroshare/CMakeLists.txt.
option(
	RS_WARN_DEPRECATED
	"Print warnings about deprecated RetroShare components usage during build"
	OFF
)

option(
	RS_USE_NATIVE_DIALOGS
	"Use the operating system native file/font/directory dialogs. When OFF, Qt's \
		own (non-native) dialogs are used instead \
		(QFileDialog::DontUseNativeDialog)."
	OFF
)

option(
	RS_SERVICE_TERMINAL_LOGIN
	"Enable RetroShare login via terminal"
	ON
)

option(RS_GXSGUI      "Enable GXS services in GUI" ON )
option(RS_GXSCHANNELS "Enable GXS channels in GUI" ON )
option(RS_GXSFORUMS   "Enable GXS forums in GUI"   ON )
option(RS_GXSPOSTED   "Enable GXS posted in GUI"   ON )
option(RS_GXSCIRCLES  "Enable GXS circles in GUI"  ON )
option(RS_GXSTHEWIRE  "Enable GXS The Wire in GUI" OFF)
option(RS_GXSWIKIPOS  "Enable GXS Wiki in GUI"     OFF)
option(RS_GUI_CMARK    "Enable CommonMark support in GUI"  OFF )
option(RS_SIMPLE_FIRST_START "The simple interface, shown from the first start on" OFF )
option(RS_SIMPLE_TRIAL "The simple interface as a trial from the classic one, which changes no setting of the node" OFF )
set(RS_GXSIDENTITIES ON CACHE BOOL "Enable GXS identities in GUI" FORCE)
set(RS_IDLE ON CACHE BOOL "Enable Idle support" FORCE)

cmake_dependent_option(
	RS_WEBUI
	"Enable GUI support for RetroShare Web UI"
	OFF
	"RS_JSON_API"
	OFF
)

set(RS_PACKAGE_RUNTIME_DEPENDENCIES_DEFAULT FALSE)
if((WIN32 OR APPLE) AND CMAKE_VERSION VERSION_GREATER_EQUAL 3.16)
	set(RS_PACKAGE_RUNTIME_DEPENDENCIES_DEFAULT TRUE)
endif()
option(RS_PACKAGE_RUNTIME_DEPENDENCIES
	"Bundle runtime dependencies (DLLs) into packages"
	${RS_PACKAGE_RUNTIME_DEPENDENCIES_DEFAULT}
)

# A Tor node needs the tor program. RsTor looks for it beside the program first,
# then in the system: a package that ships it lets a Tor node be made on a
# computer where Tor is not installed. For the macOS bundle and the AppImage;
# a Windows package gets its tor.exe from its deploy script.
option(RS_BUNDLE_TOR
	"Install a tor executable beside the program, for a package (macOS, Linux)"
	OFF
)

set(RUNTIME_DEPENDENCY_PATH
	""
	CACHE STRING
	"Extra paths to search for the runtime dependencies (DLLs) of a package."
)

################################################################################
### dependencies

list(APPEND CMAKE_MODULE_PATH
	${PROJECT_SOURCE_DIR}/mk/cmake
	${PROJECT_SOURCE_DIR}/mk/cmake/fetch_provider_packages
)
set(CMAKE_FIND_PACKAGE_PREFER_CONFIG TRUE)

set(RetroShareComponents SAM3)
if(RS_JSON_API)
	list(APPEND RetroShareComponents JSON_API)
endif()
find_package(RetroShare REQUIRED COMPONENTS ${RetroShareComponents})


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
	if(PROJECT_VERSION_FULL) # AND EXISTS ${PROJECT_SOURCE_DIR}/.git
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
### general build options

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)
set(CMAKE_AUTOUIC ON)

################################################################################
### targets

add_executable(${PROJECT_NAME})

target_link_libraries(${PROJECT_NAME} PUBLIC retroshare::retroshare)

set_target_properties(${PROJECT_NAME} PROPERTIES
	RUNTIME_OUTPUT_NAME "retroshare-gui"
	ENABLE_EXPORTS TRUE
)

# NOTE: TARGET is NOT the executable name: it is the single-instance IPC socket
# name used in main.cpp / rshare.cpp (connectToServer(TARGET)). Kept as
# "retroshare" so the single-instance lock/socket name stays unchanged.
target_compile_definitions(${PROJECT_NAME}
	PUBLIC
	RSGUI_CMAKE
	PRIVATE
	RS_RELEASE_VERSION # just disables the plugin page
	TARGET=\"retroshare\"
	RS_DIRECT_CHAT
)

# The channel the application updates itself from (Preferences > Updates), a
# channel id; empty: the application does not update itself
# (feature/gui-self-update-from-channel).
set(RS_UPDATE_CHANNEL "" CACHE STRING "Channel id the application updates itself from (empty: no self-update)")
if(RS_UPDATE_CHANNEL)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_UPDATE_CHANNEL="${RS_UPDATE_CHANNEL}")
endif()

if(RS_USE_NATIVE_DIALOGS)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_NATIVEDIALOGS)
endif()

# Diagnostics only: every MimeTextEdit (the chat inputs) logs a TEXTCURSOR-PROBE
# line on stderr the moment its internal text cursor drops out of its document's
# cursor set, the state that ends in a crash in ~QTextCursorPrivate when the
# widget is destroyed. Reads Qt private headers, so Qt6 only.
option(RS_TEXTCURSOR_PROBE "Log when a text edit's cursor drops out of its document (diagnostics, Qt6 only)" OFF)
if(RS_TEXTCURSOR_PROBE)
	if(NOT QT_VERSION_MAJOR EQUAL 6)
		message(FATAL_ERROR "RS_TEXTCURSOR_PROBE needs Qt6")
	endif()
	if(NOT TARGET Qt6::GuiPrivate)
		find_package(Qt6 COMPONENTS GuiPrivate REQUIRED)
	endif()
	target_sources(${PROJECT_NAME} PRIVATE
		src/gui/common/TextCursorProbe.cpp src/gui/common/TextCursorProbe.h)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_TEXTCURSOR_PROBE)
	target_link_libraries(${PROJECT_NAME} PRIVATE Qt6::GuiPrivate)
endif()

if(RS_SANITIZE)
	target_link_libraries(${PROJECT_NAME} PRIVATE asan ubsan)
endif()

if(NOT RS_WARN_DEPRECATED)
	target_compile_options(${PROJECT_NAME}
		PRIVATE
		-Wno-deprecated
		-Wno-deprecated-declarations
	)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_NO_WARN_DEPRECATED)
endif()

################################################################################
### feature enablement

if(RS_JSON_API)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_JSONAPI)
endif()

if(RS_WEBUI)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_WEBUI)
endif()

if(RS_GXSCIRCLES)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_USE_CIRCLES )
endif(RS_GXSCIRCLES)

################################################################################
### QT

# Detect Qt6 first, fall back to Qt5. All Qt usage below is version-agnostic via
# the ${QT_VERSION_MAJOR} variable so the same tree builds against both.
#
# Do NOT use find_package(QT NAMES Qt6 Qt5 ...) here: on distros that ship Qt5
# and Qt6 side by side in the same prefix (Debian/Ubuntu multiarch,
# /usr/lib/<arch>/cmake), the NAMES order is NOT honoured. CMake globs the
# sibling Qt5*/Qt6* config dirs and stops at whichever <name>Config.cmake it
# reaches first; that order is filesystem-dependent and routinely picks Qt5 even
# though Qt6 is listed first. We therefore probe Qt6 explicitly and fall back to
# Qt5. Bonus: this makes -DCMAKE_DISABLE_FIND_PACKAGE_Qt6=ON work as a reliable
# way to force a Qt5 build (it didn't, with the versionless QT package name).
if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.22)
	find_package( Qt6 QUIET COMPONENTS Core )
endif()
if( Qt6_FOUND )
	set( QT_VERSION_MAJOR 6 )
else()
	find_package( Qt5 COMPONENTS Core REQUIRED )
	set( QT_VERSION_MAJOR 5 )
endif()
find_package( Qt${QT_VERSION_MAJOR} COMPONENTS
	Core Widgets Xml Network Multimedia PrintSupport REQUIRED)
if(QT_VERSION_MAJOR EQUAL 6)
	# Provides QRegExp and other Qt5-era APIs still used by the GUI.
	find_package( Qt6 COMPONENTS Core5Compat REQUIRED)
endif()
if(APPLE)
	find_package( Qt${QT_VERSION_MAJOR} COMPONENTS Svg REQUIRED)
endif()
if(UNIX AND NOT APPLE AND QT_VERSION_MAJOR EQUAL 5)
	# QtX11Extras does not exist in Qt6: idle_platform.cpp uses QNativeInterface
	# (QX11Application) there instead, and X11/Xss are linked directly below.
	find_package( Qt5 COMPONENTS X11Extras REQUIRED )
endif()

target_link_libraries(${PROJECT_NAME}
	PRIVATE
	Qt${QT_VERSION_MAJOR}::Multimedia
	Qt${QT_VERSION_MAJOR}::Network
	Qt${QT_VERSION_MAJOR}::PrintSupport
	Qt${QT_VERSION_MAJOR}::Widgets
	Qt${QT_VERSION_MAJOR}::Xml
)

# the GUI starts threads of its own: before glibc 2.34 they are in a library apart
find_package(Threads REQUIRED)
target_link_libraries(${PROJECT_NAME} PRIVATE Threads::Threads)

if(QT_VERSION_MAJOR EQUAL 6)
	target_link_libraries(${PROJECT_NAME} PRIVATE Qt6::Core5Compat)
endif()
if(APPLE)
	target_link_libraries(${PROJECT_NAME} PRIVATE Qt${QT_VERSION_MAJOR}::Svg)
endif()
if(UNIX AND NOT APPLE AND QT_VERSION_MAJOR EQUAL 5)
	target_link_libraries(${PROJECT_NAME} PRIVATE Qt5::X11Extras)
endif()

################################# CMark ########################################

if(RS_GUI_CMARK)
	find_package(cmark REQUIRED)
	target_compile_definitions(${PROJECT_NAME} PRIVATE USE_CMARK)
	target_link_libraries(${PROJECT_NAME} PRIVATE cmark::cmark)
endif(RS_GUI_CMARK)

################################################################################
### platforms

if(UNIX)
	# Large File Support for 32-bit builds (64-bit off_t). No-op on 64-bit
	# platforms; kept because the GUI does perform some direct file I/O and this
	# keeps it consistent with libretroshare.
	target_compile_definitions(${PROJECT_NAME} PRIVATE _FILE_OFFSET_BITS=64)
	target_link_options(${PROJECT_NAME} PRIVATE -rdynamic)
endif()


if(WIN32)
	set_target_properties(${PROJECT_NAME} PROPERTIES
		ARCHIVE_OUTPUT_NAME "retroshare-gui"
	)

	# ShellExecuteExW and CoInitializeEx (gui/common/RsUrlHandler.cpp)
	target_link_libraries(${PROJECT_NAME} PRIVATE shell32 ole32)

	if(NOT BUILD_TYPE_UPPER IN_LIST DEV_BUILD_TYPES)
		# Hide console window on Windows for release builds (Release)
		set_target_properties(${PROJECT_NAME} PROPERTIES WIN32_EXECUTABLE TRUE)
	endif()

	if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
		# Exclude static libs from the re-exported symbol set. This matters for the
		# Ninja generator on Windows: there the GUI otherwise re-exports the symbols
		# of these static libs, and plugins that also link the same lib (e.g.
		# libsam3.a in FeedReader) then fail with "multiple definition" at link time.
		# The MSYS Makefiles generator does not hit this, but excluding them keeps
		# Ninja builds working too.
		target_link_options(${PROJECT_NAME}
			PRIVATE
			"-Wl,--export-all-symbols"
			"-Wl,--exclude-libs,libbitdht.a:librnp.a:libsexpp.a:libsam3.a"
		)
	endif()
endif()


if(APPLE)
	set_target_properties(${PROJECT_NAME} PROPERTIES MACOSX_BUNDLE TRUE)
	# Used by the .mm sources. Qt 6 brings them in, Qt 5 does not.
	target_link_libraries(${PROJECT_NAME}
		PRIVATE
		"-framework AppKit"
		"-framework Foundation"
		"-framework CoreFoundation"
		objc
	)
endif()

################################################################################
### subdirectories

add_subdirectory(src)
add_subdirectory(data)

################################################################################
### install

set(BUILD_CONFIG_DIR "${PROJECT_BINARY_DIR}/cmake")
set(INSTALL_CONFIG_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}")
set(TARGET_NAMESPACE retroshare)
# Two install components, as in libretroshare: "retroshare-gui" is the program
# and its data; "retroshare-gui-dev" is what a plugin needs to build against it
# (headers, the import library on Windows, CMake package files).
set(INSTALL_COMPONENT COMPONENT retroshare-gui)
set(INSTALL_COMPONENT_DEV COMPONENT retroshare-gui-dev)

file(GLOB INSTALL_MODULES LIST_DIRECTORIES FALSE
	"${PROJECT_SOURCE_DIR}/mk/cmake/*"
	"${PROJECT_SOURCE_DIR}/mk/cmake/fetch_provider_packages/*"
)

if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.23)
	set(FILESET_HEADERS_INSTALL
		FILE_SET HEADERS DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/retroshare-gui
			${INSTALL_COMPONENT_DEV}
	)
else()
	set(FILESET_HEADERS_INSTALL
		INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/retroshare-gui
	)
	get_target_property(${PROJECT_NAME}_SOURCES ${PROJECT_NAME} SOURCES)
	foreach(source ${${PROJECT_NAME}_SOURCES})
		string(TOLOWER ${source} sourceLower)
		if(NOT sourceLower MATCHES "\\.(h|hh|h\\+\\+|hpp)\$")
			continue()
		endif()
		foreach(base_ ${PROJECT_SOURCE_DIR}/src ${PROJECT_BINARY_DIR}/src)
			string(FIND ${source} ${base_}/ basePos)
			if(basePos EQUAL 0)
				set(base ${base_})
				break()
			endif()
		endforeach()
		if(NOT basePos EQUAL 0)
			message(SEND_ERROR "couldn't find base for header ${source}")
			continue()
		endif()

		get_filename_component(dest ${source} DIRECTORY)
		file(RELATIVE_PATH dest ${base} ${dest})
		install(FILES ${source}
			DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/retroshare-gui/${dest}
			${INSTALL_COMPONENT_DEV}
		)
	endforeach()
endif()

# libretroshare built in this build, as opposed to one found installed
get_target_property(retroshare_imported retroshare::retroshare IMPORTED)
get_target_property(retroshare_type retroshare::retroshare TYPE)
if(NOT retroshare_imported AND retroshare_type STREQUAL "SHARED_LIBRARY")
	set(retroshare_bundled_shared TRUE)
else()
	set(retroshare_bundled_shared FALSE)
endif()

# A shared libretroshare built here is installed with this program: let the
# installed executable find it from where it is (libretroshare's
# retroshare_install_rpath(), shared with the other programs).
if(COMMAND retroshare_install_rpath)
	if(APPLE)
		retroshare_install_rpath(${PROJECT_NAME}
			"${RS_MACOS_BUNDLE_DIR}/Contents/MacOS"
		)
	else()
		retroshare_install_rpath(${PROJECT_NAME} "${CMAKE_INSTALL_BINDIR}")
	endif()
endif()

install(TARGETS ${PROJECT_NAME}
	EXPORT ${PROJECT_NAME}_export
	RUNTIME ${INSTALL_COMPONENT}
	BUNDLE DESTINATION . ${INSTALL_COMPONENT}
	ARCHIVE ${INSTALL_COMPONENT_DEV}
	${FILESET_HEADERS_INSTALL}
)

if(RS_BUNDLE_TOR AND NOT WIN32)
	find_program(RS_TOR_EXECUTABLE tor
		HINTS /opt/homebrew/opt/tor/bin /usr/local/opt/tor/bin
		DOC "the tor program a package ships (RS_BUNDLE_TOR)"
	)
	if(NOT RS_TOR_EXECUTABLE)
		message(FATAL_ERROR
			"RS_BUNDLE_TOR: no tor program found; install Tor or set "
			"RS_TOR_EXECUTABLE to its path"
		)
	endif()
	# the program itself, not a link to it (Homebrew's bin/tor is one)
	get_filename_component(rs_tor_program "${RS_TOR_EXECUTABLE}" REALPATH)
	if(APPLE)
		# the finish script then copies in the libraries it needs
		set(rs_tor_destination "${RS_MACOS_BUNDLE_DIR}/Contents/MacOS")
	else()
		set(rs_tor_destination "${CMAKE_INSTALL_BINDIR}")
	endif()
	install(PROGRAMS "${rs_tor_program}"
		DESTINATION "${rs_tor_destination}"
		RENAME tor
		${INSTALL_COMPONENT}
	)
	message(STATUS "tor shipped in ${rs_tor_destination}: ${rs_tor_program}")
endif()


# If dependencies are fetched via FetchContent, then their targets might not
# have export sets, and this prevents us from using our own export set.
if(NOT FETCH_DEPENDENCY_PROVIDER)

	if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.29)
		set(CMAKE_EXPERIMENTAL_EXPORT_PACKAGE_DEPENDENCIES
			1942b4fa-b2c5-4546-9385-83f254070067
			CACHE STRING ""
		)
		set(EXPORT_PACKAGE_DEPENDENCIES EXPORT_PACKAGE_DEPENDENCIES)
		set(PACKAGE_DEPENDENCIES "")
	else()
		set(PACKAGE_DEPENDENCIES
			"RetroShare" "cmark" "sam3" "Qt${QT_VERSION_MAJOR}"
		)
		list(TRANSFORM PACKAGE_DEPENDENCIES REPLACE ".+" "find_dependency(\\0)")
		if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.15)
			list(PREPEND PACKAGE_DEPENDENCIES "include(CMakeFindDependencyMacro)")
		else()
			list(APPEND PACKAGE_DEPENDENCIES "include(CMakeFindDependencyMacro)")
			list(REVERSE PACKAGE_DEPENDENCIES)
		endif()
		list(JOIN PACKAGE_DEPENDENCIES "\n" PACKAGE_DEPENDENCIES)
	endif()

	## config for install tree
	install(EXPORT ${PROJECT_NAME}_export
		DESTINATION "${INSTALL_CONFIG_DIR}"
		FILE ${PROJECT_NAME_LOWER}-targets.cmake
		NAMESPACE ${TARGET_NAMESPACE}::
		${INSTALL_COMPONENT_DEV}
		${EXPORT_PACKAGE_DEPENDENCIES}
	)
	include(CMakePackageConfigHelpers)
	configure_package_config_file(
		mk/cmake/retroshare-gui-config.cmake.in
		"${BUILD_CONFIG_DIR}/${PROJECT_NAME_LOWER}-config-install.cmake"
		INSTALL_DESTINATION "${INSTALL_CONFIG_DIR}"
	)
	write_basic_package_version_file(
		"${BUILD_CONFIG_DIR}/${PROJECT_NAME_LOWER}-config-version-install.cmake"
		COMPATIBILITY SameMinorVersion
	)
	foreach(config config config-version)
		install(FILES
			"${BUILD_CONFIG_DIR}/${PROJECT_NAME_LOWER}-${config}-install.cmake"
			DESTINATION "${INSTALL_CONFIG_DIR}"
			RENAME ${PROJECT_NAME_LOWER}-${config}.cmake
			${INSTALL_COMPONENT_DEV}
		)
	endforeach()
	install(FILES ${INSTALL_MODULES}
		DESTINATION ${INSTALL_CONFIG_DIR}/Modules
		${INSTALL_COMPONENT_DEV}
	)


	## config for build tree
	export(EXPORT ${PROJECT_NAME}_export
	  FILE "${BUILD_CONFIG_DIR}/${PROJECT_NAME_LOWER}-targets.cmake"
	  NAMESPACE ${TARGET_NAMESPACE}::
	  ${EXPORT_PACKAGE_DEPENDENCIES}
	)
	include(CMakePackageConfigHelpers)
	configure_package_config_file(
		mk/cmake/retroshare-gui-config.cmake.in
	  "${BUILD_CONFIG_DIR}/${PROJECT_NAME_LOWER}-config.cmake"
	  INSTALL_DESTINATION "${BUILD_CONFIG_DIR}"
		INSTALL_PREFIX "${PROJECT_BINARY_DIR}"
	)
	write_basic_package_version_file(
		"${BUILD_CONFIG_DIR}/${PROJECT_NAME_LOWER}-config-version.cmake"
	  COMPATIBILITY SameMinorVersion
	)
	file(COPY ${INSTALL_MODULES} DESTINATION ${BUILD_CONFIG_DIR}/Modules)

endif()


## Alias target for super-builds (brought in via add_subdirectory)
add_executable(${TARGET_NAMESPACE}::${PROJECT_NAME} ALIAS ${PROJECT_NAME})


# for the super-project's package
set(RS_GUI_VERSION_FULL ${PROJECT_VERSION_FULL} CACHE INTERNAL
	"full version of RetroShare-GUI"
)
set(RS_GUI_QT_VERSION "${Qt${QT_VERSION_MAJOR}_VERSION}" CACHE INTERNAL
	"version of the Qt RetroShare-GUI is built with"
)

################################################################################
### macOS: self-contained application bundle

# An install-time script makes the bundle self-contained (macdeployqt, then a
# new signature). Prepared here, outside the packaging section below, because
# the super-project needs it too.
if(RS_PACKAGE_RUNTIME_DEPENDENCIES AND APPLE)
	get_target_property(qmake_location Qt${QT_VERSION_MAJOR}::qmake IMPORTED_LOCATION)
	get_filename_component(qt_bin_dir "${qmake_location}" DIRECTORY)
	find_program(MACDEPLOYQT_EXECUTABLE macdeployqt HINTS "${qt_bin_dir}")
	if(NOT MACDEPLOYQT_EXECUTABLE)
		message(FATAL_ERROR
			"macdeployqt not found: it comes with Qt and is needed to bundle "
			"the runtime dependencies (RS_PACKAGE_RUNTIME_DEPENDENCIES)."
		)
	endif()
	# Qt's own catalogs (qtbase_<language>.qm), which macdeployqt does not copy:
	# the finish script takes them from there.
	execute_process(
		COMMAND "${qmake_location}" -query QT_INSTALL_TRANSLATIONS
		OUTPUT_VARIABLE RS_QT_TRANSLATIONS_DIR
		OUTPUT_STRIP_TRAILING_WHITESPACE
		ERROR_QUIET
	)
	set(RS_MACOS_CODESIGN_IDENTITY "-" CACHE STRING
		"identity to sign the application bundle with; - is an ad-hoc signature"
	)
	set(RS_MACOS_BUNDLE_EXECUTABLE ${PROJECT_NAME})
	set(RS_MACOS_BUNDLE_PLUGIN_SUBDIR "Contents/lib/retroshare/extensions6")
	configure_file(
		mk/cmake/FinishMacOSBundle.cmake.in
		${CMAKE_CURRENT_BINARY_DIR}/finish-macos-bundle.cmake
		@ONLY
	)
	# The script must run after everything is installed into the bundle. A
	# package of this project alone: one of CPack's install scripts (below).
	# Inside the super-project, which also installs the plugins: the
	# super-project runs it last.
	set(RS_MACOS_BUNDLE_FINISH_SCRIPT
		${CMAKE_CURRENT_BINARY_DIR}/finish-macos-bundle.cmake
		CACHE INTERNAL "install-time script that finishes the macOS bundle"
	)
endif()


################################################################################
### Windows, Linux: runtime dependencies of a package

# Install-time scripts that copy into a package the shared libraries (DLLs) the
# program needs and the Qt plugins, which go beside the program. Prepared here, outside the packaging section below, and
# registered in the global property RS_PACKAGE_INSTALL_SCRIPTS, because the
# super-project's package needs them too.
if(RS_PACKAGE_RUNTIME_DEPENDENCIES AND NOT APPLE)
	if(CMAKE_VERSION VERSION_LESS 3.16)
		message(WARNING
			"Packaging runtime dependencies with CMake version <3.16. "
			"This is unlikely to work."
		)
	endif()

	# Where the DLLs are looked for: the directories the user names, then, for
	# a native build, the compiler's (the DLLs of its runtime are beside it)
	# and Qt's. With MSYS2 that one directory holds every other dependency
	# too, so a package needs no option.
	set(rs_runtime_dependency_dirs ${RUNTIME_DEPENDENCY_PATH})
	if(WIN32 AND NOT CMAKE_CROSSCOMPILING)
		get_filename_component(rs_compiler_dir "${CMAKE_CXX_COMPILER}" DIRECTORY)
		list(APPEND rs_runtime_dependency_dirs "${rs_compiler_dir}")
		if(TARGET Qt${QT_VERSION_MAJOR}::qmake)
			get_target_property(rs_qmake_location
				Qt${QT_VERSION_MAJOR}::qmake IMPORTED_LOCATION
			)
			if(rs_qmake_location)
				get_filename_component(rs_qt_bin_dir "${rs_qmake_location}" DIRECTORY)
				list(APPEND rs_runtime_dependency_dirs "${rs_qt_bin_dir}")
			endif()
		endif()
		list(REMOVE_DUPLICATES rs_runtime_dependency_dirs)
	endif()
	# for the plugins
	set_property(GLOBAL PROPERTY RS_RUNTIME_DEPENDENCY_DIRS
		${rs_runtime_dependency_dirs}
	)

	# a shared libretroshare built here is in none of these
	set(retroshare_runtime_dir "")
	if(retroshare_bundled_shared)
		set(retroshare_runtime_dir "$<TARGET_FILE_DIR:retroshare::retroshare>")
	endif()

	include(RuntimeDependenciesInstallScript)
	runtime_dependencies_install_script(
		install-${PROJECT_NAME}-deps.cmake
		EXECUTABLES "$<TARGET_FILE:${PROJECT_NAME}>"
		DIRECTORIES ${rs_runtime_dependency_dirs} ${retroshare_runtime_dir}
	)
	set_property(GLOBAL APPEND PROPERTY RS_PACKAGE_INSTALL_SCRIPTS
		${CMAKE_CURRENT_BINARY_DIR}/install-${PROJECT_NAME}-deps.cmake
	)

	# QT plugins
	# QT doesn't offer a good way to precisely determine which plugins are needed,
	# so we just install all of them.
	get_property(qtplugins DIRECTORY PROPERTY IMPORTED_TARGETS)
	list(FILTER qtplugins INCLUDE REGEX "^Qt[0-9.]+::.*Plugin\$")
	string(CONCAT qtplugins.cmake
		"# 3.15: file(FOLLOW_SYMLINK_CHAIN)\n"
		"cmake_minimum_required(VERSION 3.15)\n\n"
	)
	foreach(plugin ${qtplugins})
		string(APPEND qtplugins.cmake
			"file(COPY $<TARGET_FILE:${plugin}>\n"
				"DESTINATION "
					"\${CMAKE_INSTALL_PREFIX}/"
					"${CMAKE_INSTALL_BINDIR}/"
					"$<TARGET_PROPERTY:${plugin},QT_PLUGIN_TYPE>/\n"
				"NO_SOURCE_PERMISSIONS\n"
				"FOLLOW_SYMLINK_CHAIN\n"
			")\n\n"
		)
	endforeach()
	file(GENERATE OUTPUT install-qtplugins.cmake CONTENT "${qtplugins.cmake}")

	# also install DLL dependencies of plugins
	list(TRANSFORM qtplugins
		REPLACE ".+" "$<TARGET_FILE:\\0>"
		OUTPUT_VARIABLE qtplugin_files
	)
	runtime_dependencies_install_script(
		install-qtplugins-deps.cmake
		MODULES ${qtplugin_files}
		DIRECTORIES ${rs_runtime_dependency_dirs}
	)

	set_property(GLOBAL APPEND PROPERTY RS_PACKAGE_INSTALL_SCRIPTS
		${CMAKE_CURRENT_BINARY_DIR}/install-qtplugins.cmake
		${CMAKE_CURRENT_BINARY_DIR}/install-qtplugins-deps.cmake
	)
endif()

################################################################################
### packaging

if(PROJECT_IS_TOP_LEVEL)

set(CPACK_VERBATIM_VARIABLES TRUE)
set(CPACK_INSTALL_CMAKE_PROJECTS
	${CMAKE_BINARY_DIR}
	${PROJECT_NAME}
	retroshare-gui
	/
)
if(NOT retroshare_imported)
	# libretroshare is built in this build: what it needs at run time (the
	# shared library when it is one, bdboot.txt) belongs in this package.
	list(APPEND CPACK_INSTALL_CMAKE_PROJECTS
		${CMAKE_BINARY_DIR}
		retroshare
		libretroshare
		/
	)
endif()

## generators
set(CPACK_GENERATOR TXZ)
set(CPACK_SOURCE_GENERATOR TXZ)
if(WIN32)
	set(CPACK_GENERATOR ZIP NSIS)
	set(CPACK_SOURCE_GENERATOR ZIP)
elseif(APPLE)
	# a disk image holding the application and a link to /Applications
	set(CPACK_GENERATOR DragNDrop)
	set(CPACK_DMG_VOLUME_NAME ${PROJECT_NAME_PRETTY})
endif()
set(CPACK_PACKAGE_CHECKSUM SHA256)

## package metadata
set(CPACK_PACKAGE_NAME ${PROJECT_NAME_PRETTY})
set(CPACK_PACKAGE_VENDOR "RetroShare")
set(CPACK_PACKAGE_ICON ${PROJECT_SOURCE_DIR}/data/logos/128x128.png)
# set(CPACK_RESOURCE_FILE_README "${PROJECT_SOURCE_DIR}/README.md")
# set(CPACK_RESOURCE_FILE_LICENSE "${PROJECT_SOURCE_DIR}/COPYING.txt")
set(CPACK_PACKAGE_VERSION ${PROJECT_VERSION_FULL})

## misc packaging options
if(BUILD_TYPE_UPPER IN_LIST DEV_BUILD_TYPES)
  set(CPACK_STRIP_FILES FALSE)
else()
  set(CPACK_STRIP_FILES TRUE)
endif()
set(CPACK_SOURCE_IGNORE_FILES
  "^${PROJECT_BINARY_DIR}/"
  "^${PROJECT_SOURCE_DIR}/\\.git(/|\$)"
  "^${PROJECT_SOURCE_DIR}/build/"
)

## AppImage generator
set(CPACK_APPIMAGE_NO_APPSTREAM TRUE)

## NSIS generator
# set(CPACK_NSIS_MUI_ICON ${PROJECT_SOURCE_DIR}/data/logos/${APPSTREAM_ID}.ico)
set(CPACK_NSIS_ENABLE_UNINSTALL_BEFORE_INSTALL TRUE)
set(CPACK_NSIS_MODIFY_PATH TRUE)
set(CPACK_NSIS_IGNORE_LICENSE_PAGE TRUE)
set(CPACK_NSIS_DISPLAY_NAME ${PROJECT_NAME_PRETTY})
# workaround https://gitlab.kitware.com/cmake/cmake/-/issues/19982
if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.12)
	string(JOIN "\n" workaround_19982 ""
		"; Component installation is disabled as a workaround for #19982."
		"; See https://gitlab.kitware.com/cmake/cmake/-/issues/19982."
	)
	set(CPACK_NSIS_INSTALLATION_TYPES ${workaround_19982})
	set(CPACK_NSIS_INSTALLER_MUI_COMPONENTS_DESC ${workaround_19982})
	set(CPACK_NSIS_PAGE_COMPONENTS ${workaround_19982})
	set(CPACK_NSIS_FULL_INSTALL ${workaround_19982})
	string(APPEND CPACK_NSIS_FULL_INSTALL "\n" [=[File /r "${INST_DIR}\*.*"]=])
	set(CPACK_NSIS_COMPONENT_SECTIONS ${workaround_19982})
	set(CPACK_NSIS_COMPONENT_SECTION_LIST ${workaround_19982})
	set(CPACK_NSIS_SECTION_SELECTED_VARS ${workaround_19982})
endif()

## runtime dependencies: the install-time scripts prepared above
get_property(CPACK_INSTALL_SCRIPTS GLOBAL PROPERTY RS_PACKAGE_INSTALL_SCRIPTS)
if(RS_PACKAGE_RUNTIME_DEPENDENCIES AND APPLE)
	# macOS: the bundle is finished at install time
	list(APPEND CPACK_INSTALL_SCRIPTS ${RS_MACOS_BUNDLE_FINISH_SCRIPT})
endif()

## config file
find_package(Git QUIET)
configure_file(mk/cmake/RSCPackConfig.cmake.in RSCPackConfig.cmake @ONLY)
set(CPACK_PROJECT_CONFIG_FILE ${CMAKE_CURRENT_BINARY_DIR}/RSCPackConfig.cmake)

# compress the package on every core (0 = as many threads as there are cores)
set(CPACK_THREADS 0)
include(CPack)

endif()
