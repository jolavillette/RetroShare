## ------------------------------------------------------------------------- ##
 # src/gui/simple/CMakeLists.txt
 # This file is part of RetroShare-GUI.
 #
 # Copyright (C) 2026      RetroShare Team <contact@retroshare.cc>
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
	${PRIVATE_FILESET_private_HEADERS_FILES}
	SimpleArchives.h
	SimpleMusic.h
	SimpleUi.h
	SimpleUnpack.h
	SimpleWelcome.h
	SimpleWindow.h

	${PRIVATE_FILESET_SOURCES_FILES}
	SimpleArchives.cpp
	SimpleUi.cpp
	SimpleWelcome.cpp
	SimpleWindow.cpp
)

target_compile_definitions(${PROJECT_NAME} PRIVATE RS_SIMPLE_UI)
if(RS_SIMPLE_FIRST_START)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_SIMPLE_FIRST_START)
endif(RS_SIMPLE_FIRST_START)

# The Movie Database key (v3) of the simple interface's poster lookup, kept out of the sources; empty:
# Wikipedia only.
set(RS_SIMPLE_TMDB_KEY "" CACHE STRING "TMDB API key (v3) for the posters of the simple interface")
if(RS_SIMPLE_TMDB_KEY)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_SIMPLE_TMDB_KEY="${RS_SIMPLE_TMDB_KEY}")
endif(RS_SIMPLE_TMDB_KEY)

# The downloaded archives (7z, zip, rar, tar) are unpacked by libarchive. Not in a trial: it writes files on its own.
if(RS_SIMPLE_FIRST_START)
	set(FETCH_PROVIDER_LibArchive_MODE FETCH_ONLY CACHE STRING
		"control how the Fetch dependency provider handles LibArchive"
	)
	find_package(LibArchive REQUIRED)
	target_compile_definitions(${PROJECT_NAME} PRIVATE RS_SIMPLE_ARCHIVES)
	target_link_libraries(${PROJECT_NAME} PRIVATE LibArchive::LibArchive)
endif(RS_SIMPLE_FIRST_START)
