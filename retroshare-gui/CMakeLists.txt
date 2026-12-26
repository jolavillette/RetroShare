################################################################################
# retroshare-gui/CMakeLists.txt                                                #
# Copyright (C) 2022, Retroshare team <retroshare.team@gmailcom>               #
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

cmake_minimum_required (VERSION 3.18.0)
project(retroshare-gui VERSION 0.6.7 LANGUAGES CXX C)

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
	 ON )

option(RS_JSON_API "Use restbed to expose libretroshare as JSON API via HTTP" ON)

# Mirrors the option of the same name in libretroshare/CMakeLists.txt.
option(
	RS_WARN_DEPRECATED
	"Print warnings about deprecated RetroShare components usage during build"
	OFF )

option(
	RS_USE_NATIVE_DIALOGS
	"Use the operating system native file/font/directory dialogs. When OFF, Qt's \
	 own (non-native) dialogs are used instead (QFileDialog::DontUseNativeDialog)."
	OFF )

option(
	RS_SERVICE_DESKTOP
	"Install icons and shortcuts for desktop environements"
	OFF )

option(
	RS_SERVICE_TERMINAL_LOGIN
	"Enable RetroShare login via terminal"
	ON )

option( RS_GXSGUI      "Enable GXS services in GUI" ON )
option( RS_GXSCHANNELS "Enable GXS channels in GUI" ON )
option( RS_GXSFORUMS   "Enable GXS forums in GUI"   ON )
option( RS_GXSPOSTED   "Enable GXS posted in GUI"   ON )
option( RS_GXSCIRCLES  "Enable GXS circles in GUI"  ON )
option( RS_GUI_CMARK    "Enable CommonMark support in GUI"  OFF )
option( RS_SIMPLE_FIRST_START "The simple interface, shown from the first start on" OFF )
option( RS_SIMPLE_TRIAL "The simple interface as a trial from the classic one, which changes no setting of the node" OFF )
set(RS_GXSIDENTITIES ON CACHE BOOL "Enable GXS identities in GUI" FORCE)
set(RS_IDLE ON CACHE BOOL "Enable Idle support" FORCE)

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

option(
	RS_PLUGINS
	"Build RetroShare Plugins"
	OFF )

################################ QT FILES #######################################

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)
# AUTOUIC is intentionally OFF: the .ui forms are collected in src/CMakeLists.txt
# (RS_GUI_FORMS) and processed explicitly below with qt_wrap_ui/qt5_wrap_ui, which
# generate the ui_*.h headers into the build directory (added to the include path).
# Enabling AUTOUIC as well would process the same forms a second time.
set(CMAKE_AUTOUIC OFF)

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
find_package( Qt6 QUIET COMPONENTS Core )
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

list( APPEND RS_LINK_LIBRARIES
	Qt${QT_VERSION_MAJOR}::Multimedia Qt${QT_VERSION_MAJOR}::Widgets
	Qt${QT_VERSION_MAJOR}::Xml Qt${QT_VERSION_MAJOR}::Network
	Qt${QT_VERSION_MAJOR}::PrintSupport)
if(QT_VERSION_MAJOR EQUAL 6)
	list( APPEND RS_LINK_LIBRARIES Qt6::Core5Compat )
endif()
if(APPLE)
	list( APPEND RS_LINK_LIBRARIES Qt${QT_VERSION_MAJOR}::Svg )
endif()
if(UNIX AND NOT APPLE AND QT_VERSION_MAJOR EQUAL 5)
	list( APPEND RS_LINK_LIBRARIES Qt5::X11Extras )
endif()

################################################################################

set(FETCHCONTENT_QUIET OFF)
include(FetchContent)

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

include(src/CMakeLists.txt)

# Versionless command, available for both Qt5 (>=5.15) and Qt6. Called once to
# avoid generating duplicate ui_*.h rules.
qt_wrap_ui(RS_UI_HEADERS ${RS_GUI_FORMS})

# Compatibility shim: src/gui/AboutWidget.cpp unconditionally does
# #include "include/qmake_info.h" and prints Rs_qmake_DEFINES / Rs_qmake_CONFIG in
# the About dialog. That header is normally produced by the qmake build (and is
# git-ignored), so a CMake build has nothing to include. We generate a minimal
# stand-in here to keep AboutWidget compiling.
# TODO: replace this by generating the file from the real CMake configuration via
# configure_file(), or make AboutWidget obtain the build info without a
# qmake-specific header.
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/include")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/include/qmake_info.h"
	"#ifndef INFO_H\n"
	"#define INFO_H\n\n"
	"#include <QString>\n\n"
	"static const QString Rs_qmake_DEFINES = QStringLiteral(\"CMake Build\");\n"
	"static const QString Rs_qmake_CONFIG = QStringLiteral(\"CMake Build\");\n\n"
	"#endif // INFO_H\n"
)

if(APPLE)
    list(APPEND RS_GUI_SOURCES src/util/MacUrlEvents.mm)
    set_source_files_properties(src/util/MacUrlEvents.mm PROPERTIES COMPILE_FLAGS "-x objective-c++")
endif()

if(WIN32)
    list(APPEND RS_GUI_SOURCES src/gui/images/retroshare_win.rc)
elseif(APPLE)
    list(APPEND RS_GUI_SOURCES src/gui/common/MacDockIconHandler.mm src/rsMacIcon.icns)
    set_source_files_properties(src/gui/common/MacDockIconHandler.mm PROPERTIES COMPILE_FLAGS "-x objective-c++")
    list(APPEND RS_GUI_SOURCES src/gui/settings/UrlSchemeHandler_mac.mm)
    set_source_files_properties(src/gui/settings/UrlSchemeHandler_mac.mm PROPERTIES COMPILE_FLAGS "-x objective-c++")
    set_source_files_properties(src/rsMacIcon.icns PROPERTIES MACOSX_PACKAGE_LOCATION "Resources")
    list(APPEND RS_GUI_SOURCES src/util/MacAppNap.mm)
    set_source_files_properties(src/util/MacAppNap.mm PROPERTIES COMPILE_FLAGS "-x objective-c++")
endif()

# Translations: compile the .ts files of the languages listed in src/lang/lang.qrc
# into .qm at build time and embed those, so the binary carries the current
# translations, and a language added to lang.qrc is compiled too. The .qm committed
# in src/lang/ are refreshed by hand and lag behind the .ts files (most of them
# date from 2019); they remain the fallback when Qt LinguistTools is missing.
find_package(Qt${QT_VERSION_MAJOR} QUIET COMPONENTS LinguistTools)
if(TARGET Qt${QT_VERSION_MAJOR}::lrelease)
	set(RS_LANG_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}/lang")
	file(MAKE_DIRECTORY "${RS_LANG_BINARY_DIR}")
	set(RS_QM_FILES "")
	set(RS_LANG_QRC "<RCC>\n  <qresource prefix=\"/lang\">\n")
	set(RS_LANG_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/lang")
	# lang.qrc is read here: a change to it configures again
	set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${RS_LANG_SOURCE_DIR}/lang.qrc")
	file(STRINGS "${RS_LANG_SOURCE_DIR}/lang.qrc" RS_LANG_QRC_LINES REGEX "<file>[^<]*\\.qm</file>")
	foreach(RS_LINE IN LISTS RS_LANG_QRC_LINES)
		string(REGEX REPLACE ".*<file>([^<]*)\\.qm</file>.*" "\\1" RS_TS_NAME "${RS_LINE}")
		set(RS_TS_FILE "${RS_LANG_SOURCE_DIR}/${RS_TS_NAME}.ts")
		set(RS_QM_FILE "${RS_LANG_BINARY_DIR}/${RS_TS_NAME}.qm")
		if(EXISTS "${RS_TS_FILE}")
			add_custom_command(
				OUTPUT "${RS_QM_FILE}"
				COMMAND Qt${QT_VERSION_MAJOR}::lrelease -silent "${RS_TS_FILE}" -qm "${RS_QM_FILE}"
				DEPENDS "${RS_TS_FILE}"
				VERBATIM)
		else()
			# no .ts for this one: the committed .qm is copied
			configure_file("${RS_LANG_SOURCE_DIR}/${RS_TS_NAME}.qm" "${RS_QM_FILE}" COPYONLY)
		endif()
		list(APPEND RS_QM_FILES "${RS_QM_FILE}")
		string(APPEND RS_LANG_QRC "    <file>${RS_TS_NAME}.qm</file>\n")
	endforeach()
	string(APPEND RS_LANG_QRC "  </qresource>\n</RCC>\n")
	# Only rewritten when its content changes, so rcc does not rerun for nothing.
	file(CONFIGURE OUTPUT "${RS_LANG_BINARY_DIR}/lang.qrc" CONTENT "${RS_LANG_QRC}")
	add_custom_target(retroshare-gui-translations DEPENDS ${RS_QM_FILES})
	list(REMOVE_ITEM RS_GUI_QTRESOURCES src/lang/lang.qrc)
	list(APPEND RS_GUI_QTRESOURCES "${RS_LANG_BINARY_DIR}/lang.qrc")
	list(LENGTH RS_QM_FILES RS_QM_COUNT)
	message(STATUS "retroshare-gui: ${RS_QM_COUNT} translations compiled from the .ts files with lrelease")
else()
	message(STATUS "retroshare-gui: Qt LinguistTools not found, embedding the committed .qm translations")
endif()

set(GUI_TYPE "")
if(WIN32)
	# Hide the console window on Windows for production builds (Release), 
	# but keep it visible for Debug and Development builds to view stdout/stderr logs.
	if(NOT RS_DEVELOPMENT_BUILD AND NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
		set(GUI_TYPE WIN32)
	endif()
elseif(APPLE)
	set(GUI_TYPE MACOSX_BUNDLE)
endif()

add_executable(${PROJECT_NAME} ${GUI_TYPE} ${RS_GUI_SOURCES} ${RS_IMPLEMENTATION_HEADERS} ${RS_UI_HEADERS} ${RS_GUI_QTRESOURCES})
if(TARGET retroshare-gui-translations)
	# rcc must find the .qm listed in the generated lang.qrc.
	add_dependencies(${PROJECT_NAME} retroshare-gui-translations)
endif()
# The GUI executable is named "retroshare-gui" on all platforms (it was
# historically just "retroshare"; renamed for clarity vs retroshare-service).
set_target_properties(${PROJECT_NAME} PROPERTIES RUNTIME_OUTPUT_NAME "retroshare-gui")
set_target_properties(${PROJECT_NAME} PROPERTIES ENABLE_EXPORTS TRUE)

if(APPLE)
	set_target_properties(${PROJECT_NAME} PROPERTIES
		MACOSX_BUNDLE_INFO_PLIST "${CMAKE_CURRENT_SOURCE_DIR}/src/Info.plist"
	)
endif()

if(WIN32)
	set_target_properties(${PROJECT_NAME} PROPERTIES
		ARCHIVE_OUTPUT_NAME "retroshare-gui"
	)
	if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
		# Exclude static libs from the re-exported symbol set. This matters for the
		# Ninja generator on Windows: there the GUI otherwise re-exports the symbols
		# of these static libs, and plugins that also link the same lib (e.g.
		# libsam3.a in FeedReader) then fail with "multiple definition" at link time.
		# The MSYS Makefiles generator does not hit this, but excluding them keeps
		# Ninja builds working too.
		target_link_options(${PROJECT_NAME} PRIVATE "-Wl,--export-all-symbols" "-Wl,--exclude-libs,libretroshare.a:libbitdht.a:librnp.a:libsexpp.a:libsam3.a")
	endif()
endif()
install(TARGETS ${PROJECT_NAME} DESTINATION ${RS_BIN_INSTALL_DIR})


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

target_include_directories(${PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
target_include_directories(${PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/)

################################################################################

if(RS_DEVELOPMENT_BUILD)
	target_compile_options(${PROJECT_NAME} PRIVATE "-O0")
endif(RS_DEVELOPMENT_BUILD)

################################################################################

if(NOT TARGET retroshare)
	get_filename_component(LIBRETROSHARE_DEVEL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../libretroshare/" ABSOLUTE)
	if(EXISTS "${LIBRETROSHARE_DEVEL_DIR}/CMakeLists.txt" )
		message(
			STATUS
			"libretroshare submodule found at ${LIBRETROSHARE_DEVEL_DIR} using it" )
		add_subdirectory(
			"${LIBRETROSHARE_DEVEL_DIR}" "${CMAKE_BINARY_DIR}/libretroshare" )
	else()
		rs_fetch_fallback_guard(libretroshare)
		FetchContent_Declare(
			libretroshare
			GIT_REPOSITORY "https://gitlab.com/RetroShare/libretroshare.git"
			GIT_TAG "origin/master"
			GIT_SHALLOW TRUE
			GIT_PROGRESS TRUE
			TIMEOUT 10
		)
		FetchContent_MakeAvailable(libretroshare)
		set(LIBRETROSHARE_DEVEL_DIR "${libretroshare_SOURCE_DIR}")
	endif()
else()
	get_target_property(LIBRETROSHARE_DEVEL_DIR retroshare SOURCE_DIR)
endif()

target_include_directories(${PROJECT_NAME} PRIVATE ${LIBRETROSHARE_DEVEL_DIR}/src/)

################################################################################

if(RS_SERVICE_DESKTOP)
	if(UNIX AND NOT APPLE)
		# freedesktop.org integration: menu entry, AppStream metadata and icons
		# (the files live in data/ at the top of the tree), plus the files the
		# GUI looks for in its data directory, RS_DATA_DIR on Linux: chat
		# styles in stylesheets/, sounds/ and extra stylesheets in qss/.
		set(RS_DESKTOP_DATA "${CMAKE_CURRENT_SOURCE_DIR}/../data")

		install(
			FILES "${RS_DESKTOP_DATA}/retroshare.desktop"
			DESTINATION "${CMAKE_INSTALL_PREFIX}/share/applications" )

		install(
			FILES "${RS_DESKTOP_DATA}/cc.retroshare.RetroShare.metainfo.xml"
			DESTINATION "${CMAKE_INSTALL_PREFIX}/share/metainfo" )

		install(
			FILES "${RS_DESKTOP_DATA}/retroshare.svg"
			DESTINATION "${CMAKE_INSTALL_PREFIX}/share/icons/hicolor/scalable/apps" )

		foreach(RS_ICON_SIZE 24x24 48x48 64x64 128x128)
			install(
				FILES "${RS_DESKTOP_DATA}/${RS_ICON_SIZE}/apps/retroshare.png"
				DESTINATION "${CMAKE_INSTALL_PREFIX}/share/icons/hicolor/${RS_ICON_SIZE}/apps" )
		endforeach()

		install(
			FILES "${RS_DESKTOP_DATA}/retroshare.xpm"
			DESTINATION "${CMAKE_INSTALL_PREFIX}/share/pixmaps" )

		# Bubble/src holds the SVG and the script that generate the images of
		# the style, not files the GUI reads.
		install(
			DIRECTORY src/gui/qss/chat/Bubble src/gui/qss/chat/Bubble_Compact
			DESTINATION "${RS_DATA_DIR}/stylesheets"
			PATTERN "src" EXCLUDE )

		install(
			DIRECTORY src/sounds src/qss
			DESTINATION "${RS_DATA_DIR}" )
	endif(UNIX AND NOT APPLE)
endif(RS_SERVICE_DESKTOP)

################################################################################

if(RS_JSON_API)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_JSONAPI)
endif(RS_JSON_API)

if(RS_WEBUI)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_WEBUI)

	# The GUI serves the web files too, so it must wait for them to be generated
	# (the target is created by the root CMakeLists, or by retroshare-service in
	# a standalone build).
	if(TARGET retroshare-webui)
		add_dependencies(${PROJECT_NAME} retroshare-webui)
	endif()
endif(RS_WEBUI)

################################# CMark ########################################

if(RS_GUI_CMARK)
	set(CMARK_DEVEL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../supportlibs/cmark/")
	if(EXISTS "${CMARK_DEVEL_DIR}/CMakeLists.txt" )
		message( STATUS "cmark submodule found at ${CMARK_DEVEL_DIR} using it" )
		add_subdirectory( "${CMARK_DEVEL_DIR}" "${CMAKE_BINARY_DIR}/cmark" )
		set(CMARK_INCLUDE_DIR "${CMARK_DEVEL_DIR}/src")
	else()
		rs_fetch_fallback_guard(cmark)
		FetchContent_Declare(
			cmark
			GIT_REPOSITORY "https://github.com/commonmark/cmark.git"
			GIT_TAG "origin/master"
			GIT_SHALLOW TRUE
			GIT_PROGRESS TRUE
			TIMEOUT 10
			)
		FetchContent_MakeAvailable(cmark)
		set(CMARK_INCLUDE_DIR "${cmark_SOURCE_DIR}/src")
	endif()

	target_compile_definitions(${PROJECT_NAME} PRIVATE USE_CMARK)
	target_link_libraries(${PROJECT_NAME} PRIVATE libcmark_static)
	target_include_directories(${PROJECT_NAME} PRIVATE "${CMARK_INCLUDE_DIR}")
endif(RS_GUI_CMARK)

############################# pegmarkdown (WikiPoos) ###########################

# The WikiPoos GUI (gui/WikiPoos/*) renders markdown via the bundled
# peg-markdown library. Build and link it only when the Wiki feature is on.
if(RS_GXSWIKIPOS)
	set(PEGMARKDOWN_DEVEL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../supportlibs/pegmarkdown/")
	if(EXISTS "${PEGMARKDOWN_DEVEL_DIR}/CMakeLists.txt")
		message(STATUS "pegmarkdown source found at ${PEGMARKDOWN_DEVEL_DIR} using it")
		if(NOT TARGET pegmarkdown)
			add_subdirectory("${PEGMARKDOWN_DEVEL_DIR}" "${CMAKE_BINARY_DIR}/pegmarkdown")
		endif()
		# PUBLIC include dir of the pegmarkdown target makes markdown_lib.h and
		# the dummy <glib.h> reachable from the GUI's Wiki sources.
		target_link_libraries(${PROJECT_NAME} PRIVATE pegmarkdown)
	else()
		message(FATAL_ERROR
			"RS_GXSWIKIPOS is ON but pegmarkdown was not found at "
			"${PEGMARKDOWN_DEVEL_DIR}")
	endif()
endif(RS_GXSWIKIPOS)

################################# LibSam v3 ####################################

# sam3 is used directly by the GUI (gui/settings/ServerPage.cpp includes
# <libsam3.h> and calls sam3CloseConnection()), so it is linked here too, not
# only inside libretroshare.
if(RS_USE_I2P_SAM3)
	target_link_libraries(${PROJECT_NAME} PRIVATE sam3)
endif()

################################################################################
#                                    TODO                                      #
################################################################################

#   # Auto detect installed version of cmark
#   rs_gui_cmark {
#   	DEFINES *= USE_CMARK
#   	no_rs_cross_compiling {
#   		message("Using compiled cmark")
#   		CMARK_SRC_PATH=$$clean_path($${RS_SRC_PATH}/supportlibs/cmark)
#   		CMARK_BUILD_PATH=$$clean_path($${RS_BUILD_PATH}/supportlibs/cmark/build)
#   		INCLUDEPATH *= $$clean_path($${CMARK_SRC_PATH}/src/)
#   		DEPENDPATH *= $$clean_path($${CMARK_SRC_PATH}/src/)
#   		QMAKE_LIBDIR *= $$clean_path($${CMARK_BUILD_PATH}/)
#   		# Using sLibs would fail as libcmark.a is generated at compile-time
#   		LIBS *= -L$$clean_path($${CMARK_BUILD_PATH}/src/) -lcmark
#   
#   		DUMMYCMARKINPUT = FORCE
#   		CMAKE_GENERATOR_OVERRIDE=""
#   		win32-g++|win32-clang-g++:CMAKE_GENERATOR_OVERRIDE="-G \"MSYS Makefiles\""
#   		gencmarklib.name = Generating libcmark.
#   		gencmarklib.input = DUMMYCMARKINPUT
#   		gencmarklib.output = $$clean_path($${CMARK_BUILD_PATH}/src/libcmark.a)
#   		gencmarklib.CONFIG += target_predeps combine
#   		gencmarklib.variable_out = PRE_TARGETDEPS
#   		gencmarklib.commands = \
#   		    cd $${RS_SRC_PATH} && ( \
#   		    git submodule update --init supportlibs/cmark ; \
#   		    cd $${CMARK_SRC_PATH} ; \
#   		    true ) && \
#   		    mkdir -p $${CMARK_BUILD_PATH} && cd $${CMARK_BUILD_PATH} && \
#   		    cmake \
#   		        -DCMAKE_CXX_COMPILER=$$QMAKE_CXX \
#                           \"-DCMAKE_CXX_FLAGS=$${QMAKE_CXXFLAGS}\" \
#   		        $${CMAKE_GENERATOR_OVERRIDE} \
#   		        -DCMAKE_INSTALL_PREFIX=. \
#   		        -B. \
#   		        -H$$shell_path($${CMARK_SRC_PATH}) && \
#   		    $(MAKE)
#   		QMAKE_EXTRA_COMPILERS += gencmarklib
#   	} else {
#   		message("Using systems cmark")
#   		sLibs *= libcmark
#   	}
#   }

################################# Linux ##########################################
# Put lib dir in QMAKE_LFLAGS so it appears before -L/usr/lib

if(UNIX)
	find_package(PkgConfig REQUIRED)

	if(NOT APPLE)
		# X11 + XScreenSaver are used directly by the GUI for idle detection
		# (src/idle/idle_platform.cpp, guarded by HAVE_XSS). NOTE: the XScreenSaver
		# extension only works under X11/XWayland, not native Wayland; modernising
		# idle detection for Wayland is a separate effort.
		pkg_check_modules(X11 REQUIRED x11)
		pkg_check_modules(XSCRNSAVER REQUIRED xscrnsaver)

		list( APPEND RS_LINK_LIBRARIES ${X11_LIBRARIES} )
		list( APPEND RS_LINK_LIBRARIES ${XSCRNSAVER_LIBRARIES} )

		target_include_directories(${PROJECT_NAME} PRIVATE ${X11_INCLUDE_DIRS})
		target_compile_options(${PROJECT_NAME} PRIVATE ${X11_CFLAGS_OTHER})

		target_include_directories(${PROJECT_NAME} PRIVATE ${XSCRNSAVER_INCLUDE_DIRS})
		target_compile_options(${PROJECT_NAME} PRIVATE ${XSCRNSAVER_CFLAGS_OTHER})

		target_compile_definitions(${PROJECT_NAME} PRIVATE HAVE_XSS)
	endif()

	# Large File Support for 32-bit builds (64-bit off_t). No-op on 64-bit
	# platforms; kept because the GUI does perform some direct file I/O and this
	# keeps it consistent with libretroshare.
	target_compile_definitions(${PROJECT_NAME} PRIVATE _FILE_OFFSET_BITS=64)
	target_link_options(${PROJECT_NAME} PRIVATE -rdynamic)
endif(UNIX)

if(RS_SANITIZE)
	list( APPEND RS_LINK_LIBRARIES asan )
	list( APPEND RS_LINK_LIBRARIES ubsan )
endif(RS_SANITIZE)

################################ GENERAL #######################################

target_link_libraries(${PROJECT_NAME} PRIVATE ${RS_LINK_LIBRARIES})

if(WIN32)
	# ShellExecuteExW and CoInitializeEx (gui/common/RsUrlHandler.cpp)
	target_link_libraries(${PROJECT_NAME} PRIVATE shell32 ole32)
endif()


# Controlled by an option, like in libretroshare/CMakeLists.txt: silence the
# deprecation warnings unless the developer explicitly asks to see them.
if(NOT RS_WARN_DEPRECATED)
	target_compile_options(${PROJECT_NAME} PRIVATE -Wno-deprecated -Wno-deprecated-declarations)
	target_compile_definitions(${PROJECT_NAME} PUBLIC RS_NO_WARN_DEPRECATED)
endif(NOT RS_WARN_DEPRECATED)
target_compile_definitions(${PROJECT_NAME} PRIVATE RS_RELEASE_VERSION )
# NOTE: TARGET is NOT the executable name: it is the single-instance IPC socket
# name used in main.cpp / rshare.cpp (connectToServer(TARGET)). Kept as
# "retroshare" so the single-instance lock/socket name stays unchanged.
target_compile_definitions(${PROJECT_NAME} PRIVATE TARGET=\"retroshare\")
target_compile_definitions(${PROJECT_NAME} PRIVATE RS_DIRECT_CHAT)

# RetroShare GUI own version (RS_GUI_VERSION), independent from libretroshare.
# retroshare-gui is a directory of the RetroShare super-project (not a submodule),
# so `git describe` here resolves to the super-project version, which is exactly
# what the GUI should report as its own version. rsguiversion.h provides a
# default, so a build without git metadata (or the qmake/Android build path)
# still compiles.
#
# The version changes at every commit, so it is not a compile definition: as
# such it would change the command line of every object at every commit, which
# rebuilds everything and defeats compiler caches, and it would only be
# refreshed when CMake runs again. cmake/RsGuiVersionStamp.cmake writes it at
# build time into rsguiversion_build.h, that only rshare.cpp (through
# rsguiversion.h) and the Windows resource file include.
set(RS_GUI_VERSION_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/rsguiversion_build")
set(
	RS_GUI_VERSION_STAMP_COMMAND
	"${CMAKE_COMMAND}"
	"-DRS_STAMP_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
	"-DRS_STAMP_TEMPLATE=${CMAKE_CURRENT_SOURCE_DIR}/cmake/rsguiversion_build.h.in"
	"-DRS_STAMP_OUTPUT=${RS_GUI_VERSION_BUILD_DIR}/rsguiversion_build.h"
	"-DGIT_EXECUTABLE=${GIT_EXECUTABLE}"
	-P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RsGuiVersionStamp.cmake" )

# Once now, so that the header exists whatever the generator does first
execute_process(COMMAND ${RS_GUI_VERSION_STAMP_COMMAND})

# Then at every build: a target without output is always out of date
add_custom_target(
	${PROJECT_NAME}_version_stamp
	COMMAND ${RS_GUI_VERSION_STAMP_COMMAND}
	BYPRODUCTS "${RS_GUI_VERSION_BUILD_DIR}/rsguiversion_build.h"
	COMMENT "Checking RetroShare GUI version"
	VERBATIM )
add_dependencies(${PROJECT_NAME} ${PROJECT_NAME}_version_stamp)

target_include_directories(
	${PROJECT_NAME} PRIVATE "${RS_GUI_VERSION_BUILD_DIR}" )
set_property(
	SOURCE src/rshare.cpp
	APPEND PROPERTY COMPILE_DEFINITIONS RS_GUI_VERSION_BUILD_HEADER )
if(WIN32)
	set_property(
		SOURCE src/gui/images/retroshare_win.rc
		APPEND PROPERTY COMPILE_DEFINITIONS RS_GUI_VERSION_BUILD_HEADER )
	# The resource compiler does not track the headers it includes
	set_property(
		SOURCE src/gui/images/retroshare_win.rc
		APPEND PROPERTY OBJECT_DEPENDS
		"${RS_GUI_VERSION_BUILD_DIR}/rsguiversion_build.h" )
endif()

# Match the actual option name RS_GXSCIRCLES (defined above). It was previously
# tested as RS_GXS_CIRCLES (extra underscore), so RS_USE_CIRCLES was never defined.
if(RS_GXSCIRCLES)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_USE_CIRCLES )
endif(RS_GXSCIRCLES)

# NOTE: the GUI does NOT use botan, json-c, z or bz2 directly (it uses rapidjson
# for JSON). They are transitive dependencies of librnp (PGP), pulled in here only
# because the statically-linked librnp does not propagate them. Ideally librnp
# (or libretroshare) should export these as link-interface deps so consumers don't
# have to repeat them; that belongs to libretroshare and is left as a follow-up.
# When RS_SYSTEM_LIBRNP is ON (distribution builds, e.g. Debian) the system
# librnp is a shared library that carries its own dependencies, so none of this
# is needed — and botan development files may legitimately be absent.
if(RS_SYSTEM_LIBRNP)
    target_link_libraries(${PROJECT_NAME} PRIVATE retroshare)
else()
    find_library(BOTAN_LIBRARY NAMES botan botan-3 botan-2 libbotan-3 libbotan-2 REQUIRED)

    if(WIN32)
        # Robust resolution including RNP and sexpp inside the link group for Windows MinGW
        target_link_libraries(${PROJECT_NAME} PRIVATE -Wl,--start-group retroshare librnp sexpp z bz2 json-c ${BOTAN_LIBRARY} -Wl,--end-group)
    elseif(APPLE)
        # macOS specific behavior: skip Linux-specific linker flags
        target_link_libraries(${PROJECT_NAME} PRIVATE retroshare z bz2 json-c ${BOTAN_LIBRARY})
    else()
        # Default behavior for Linux
        target_link_libraries(${PROJECT_NAME} PRIVATE retroshare)
        target_link_libraries(${PROJECT_NAME} PRIVATE -Wl,--no-as-needed z bz2 json-c ${BOTAN_LIBRARY} -Wl,--as-needed)
    endif()
endif()

if(RS_PLUGINS AND CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
	set(PLUGINS_DEVEL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../plugins/")
	if(EXISTS "${PLUGINS_DEVEL_DIR}/CMakeLists.txt")
		message(STATUS "plugins source found at ${PLUGINS_DEVEL_DIR} using it")
		add_subdirectory("${PLUGINS_DEVEL_DIR}" "${CMAKE_BINARY_DIR}/plugins")
	endif()
endif()
