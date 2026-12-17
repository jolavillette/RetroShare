## ------------------------------------------------------------------------- ##
 # src/lang/CMakeLists.txt
 # This file is part of RetroShare-GUI.
 #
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

# 3.1 : target_sources()
# 3.13: CMP0076
cmake_minimum_required(VERSION 3.13...4.4)

target_sources(${PROJECT_NAME}
	${PUBLIC_FILESET_HEADERS_FILES}

	${PRIVATE_FILESET_private_HEADERS_FILES}
	languagesupport.h

	${PRIVATE_FILESET_SOURCES_FILES}
	languagesupport.cpp

	${PRIVATE_FILESET_UI_FILES}

	${PRIVATE_FILESET_RESOURCES_FILES}
)

# Translations: compile the .ts files of the languages listed in lang.qrc into .qm
# at build time and embed those, so the binary carries the current translations.
# The .qm committed here are refreshed by hand and lag behind the .ts files (most
# of them date from 2019); they remain the fallback when Qt LinguistTools is missing.
find_package(Qt${QT_VERSION_MAJOR} QUIET COMPONENTS LinguistTools)
if(TARGET Qt${QT_VERSION_MAJOR}::lrelease)
	set(RS_LANG_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}")
	file(STRINGS lang.qrc rs_lang_qrc_files REGEX "<file>[^<]*\\.qm</file>")
	set(RS_QM_FILES "")
	set(RS_LANG_QRC "<RCC>\n  <qresource prefix=\"/lang\">\n")
	foreach(rs_line IN LISTS rs_lang_qrc_files)
		string(REGEX REPLACE ".*<file>([^<]*)\\.qm</file>.*" "\\1" rs_ts_name "${rs_line}")
		set(rs_ts_file "${CMAKE_CURRENT_SOURCE_DIR}/${rs_ts_name}.ts")
		set(rs_qm_file "${RS_LANG_BINARY_DIR}/${rs_ts_name}.qm")
		if(EXISTS "${rs_ts_file}")
			add_custom_command(
				OUTPUT "${rs_qm_file}"
				COMMAND Qt${QT_VERSION_MAJOR}::lrelease -silent "${rs_ts_file}" -qm "${rs_qm_file}"
				DEPENDS "${rs_ts_file}"
				VERBATIM)
		else()
			# no .ts for this one (a Qt translation): the committed .qm is copied
			configure_file("${CMAKE_CURRENT_SOURCE_DIR}/${rs_ts_name}.qm" "${rs_qm_file}" COPYONLY)
		endif()
		list(APPEND RS_QM_FILES "${rs_qm_file}")
		string(APPEND RS_LANG_QRC "    <file>${rs_ts_name}.qm</file>\n")
	endforeach()
	string(APPEND RS_LANG_QRC "  </qresource>\n</RCC>\n")
	# Only rewritten when its content changes, so rcc does not rerun for nothing.
	file(CONFIGURE OUTPUT "${RS_LANG_BINARY_DIR}/lang.qrc" CONTENT "${RS_LANG_QRC}")
	add_custom_target(retroshare-gui-translations DEPENDS ${RS_QM_FILES})
	# rcc must find the .qm listed in the generated lang.qrc.
	add_dependencies(${PROJECT_NAME} retroshare-gui-translations)
	target_sources(${PROJECT_NAME} PRIVATE "${RS_LANG_BINARY_DIR}/lang.qrc")
	list(LENGTH RS_QM_FILES rs_qm_count)
	message(STATUS "retroshare-gui: ${rs_qm_count} translations compiled from the .ts files with lrelease")
else()
	message(STATUS "retroshare-gui: Qt LinguistTools not found, embedding the committed .qm translations")
	target_sources(${PROJECT_NAME} ${PRIVATE_FILESET_RESOURCES_FILES} lang.qrc)
endif()
