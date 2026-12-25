## ------------------------------------------------------------------------- ##
 # mk/cmake/fetch_provider_packages/FetchLibArchive.cmake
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

# To read 7z, zip, rar and tar only: no program, no test, nothing written, and
# none of the libraries that a system may have or not. The same formats are read
# everywhere, and the packages get no other shared library.
foreach(libarchive_option
	TEST TAR CPIO CAT UNZIP INSTALL OPENSSL MBEDTLS NETTLE LIBB2 LZ4 LZO ZSTD
	LIBXML2 BSDXML EXPAT WIN32_XMLLITE PCREPOSIX PCRE2POSIX LIBGCC CNG XATTR ACL
	ICONV WERROR
)
	set(ENABLE_${libarchive_option} OFF CACHE BOOL "" FORCE)
	mark_as_advanced(ENABLE_${libarchive_option})
endforeach()
foreach(libarchive_option LZMA ZLIB BZip2)
	set(ENABLE_${libarchive_option} ON CACHE BOOL "" FORCE)
	mark_as_advanced(ENABLE_${libarchive_option})
endforeach()

# libarchive looks for lzma with CMake's own FindLibLZMA, in a module path of its
# own: the answers are given here. The library is not built yet, its functions
# cannot be looked for.
include(${CMAKE_CURRENT_LIST_DIR}/FetchLibLZMA.cmake)
set(LIBLZMA_LIBRARY liblzma CACHE INTERNAL "")
set(LIBLZMA_INCLUDE_DIR "${liblzma_SOURCE_DIR}/src/liblzma/api" CACHE INTERNAL "")
foreach(liblzma_has AUTO_DECODER EASY_ENCODER LZMA_PRESET)
	set(LIBLZMA_HAS_${liblzma_has} TRUE CACHE INTERNAL "")
endforeach()

include(FetchContent)
FetchContent_Declare(libarchive
	URL "https://github.com/libarchive/libarchive/releases/download/v3.8.12/libarchive-3.8.12.tar.xz"
	URL_HASH SHA256=eee4c0cd98fd69ca77fa1d8aaca8fc5ecbb93551f3f577ab4fa81cee86faa950
	EXCLUDE_FROM_ALL
)
set(fetch_libarchive_shared_libs ${BUILD_SHARED_LIBS})
set(BUILD_SHARED_LIBS OFF)
FetchContent_MakeAvailable(libarchive)
set(BUILD_SHARED_LIBS ${fetch_libarchive_shared_libs})
unset(fetch_libarchive_shared_libs)

if(NOT TARGET LibArchive::LibArchive)
	target_compile_definitions(archive_static INTERFACE LIBARCHIVE_STATIC)
	add_library(LibArchive::LibArchive ALIAS archive_static)
endif()
set(LibArchive_FOUND TRUE)
