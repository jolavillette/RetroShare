## ------------------------------------------------------------------------- ##
 # mk/cmake/fetch_provider_packages/FetchLibLZMA.cmake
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

# 3.14: FetchContent_MakeAvailable()
cmake_minimum_required(VERSION 3.14...4.4)

# Only the library, static, for libarchive (see FetchLibArchive.cmake).
foreach(liblzma_tool XZ XZDEC LZMADEC LZMAINFO SCRIPTS)
	set(XZ_TOOL_${liblzma_tool} OFF CACHE BOOL "" FORCE)
	mark_as_advanced(XZ_TOOL_${liblzma_tool})
endforeach()
set(XZ_NLS OFF CACHE BOOL "" FORCE)
set(XZ_DOC OFF CACHE BOOL "" FORCE)
set(XZ_DOXYGEN OFF CACHE BOOL "" FORCE)
mark_as_advanced(XZ_NLS XZ_DOC XZ_DOXYGEN)

include(FetchContent)
FetchContent_Declare(liblzma
	URL "https://github.com/tukaani-project/xz/releases/download/v5.8.5/xz-5.8.5.tar.xz"
	URL_HASH SHA256=753b33d20371fc0765e202763ef7771000b255fcb0b73951cf8c2baa86be47d2
	EXCLUDE_FROM_ALL
)
FetchContent_MakeAvailable(liblzma)

if(NOT TARGET LibLZMA::LibLZMA)
	target_include_directories(liblzma INTERFACE
		"$<BUILD_INTERFACE:${liblzma_SOURCE_DIR}/src/liblzma/api>"
	)
	target_compile_definitions(liblzma INTERFACE LZMA_API_STATIC)
	add_library(LibLZMA::LibLZMA ALIAS liblzma)
endif()

set(LibLZMA_FOUND TRUE)
