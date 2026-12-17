# RetroShare
#
# SPDX-License-Identifier: AGPL-3.0-or-later
#
# plugins.sha1 in a package: the SHA1 of every plugin as shipped (after strip,
# rpath changes and the rest of the packaging), in the format of sha1sum, next
# to the programs. libretroshare loads a plugin listed there without asking the
# user (RsPluginManager::loadPluginManifests()).
#
# Run by CPack once the package tree is complete and before the archive is
# made (CPACK_PRE_BUILD_SCRIPTS, CMake 3.19). The macOS bundle gets its list
# from FinishMacOSBundle.cmake.in, before it is signed, and the AppImage from
# build-appimage-cmake.sh.

# 3.3: if(IN_LIST)
cmake_minimum_required(VERSION 3.19)

if(NOT CPACK_TEMPORARY_DIRECTORY)
	message(FATAL_ERROR "RsPackagePluginManifest.cmake is a CPack pre-build script")
endif()

file(GLOB_RECURSE plugins LIST_DIRECTORIES false
	"${CPACK_TEMPORARY_DIRECTORY}/*/retroshare/extensions6/*.so"
	"${CPACK_TEMPORARY_DIRECTORY}/*/retroshare/extensions6/*.dll"
)
set(manifests "")
foreach(plugin IN LISTS plugins)
	# <root>/lib/retroshare/extensions6/<plugin>: the programs are in <root>/bin
	get_filename_component(directory "${plugin}" DIRECTORY)
	get_filename_component(root "${directory}/../../.." ABSOLUTE)
	if(NOT IS_DIRECTORY "${root}/bin")
		continue()
	endif()
	set(manifest "${root}/bin/plugins.sha1")
	if(NOT manifest IN_LIST manifests)
		list(APPEND manifests "${manifest}")
		file(WRITE "${manifest}" "")
	endif()
	file(SHA1 "${plugin}" hash)
	get_filename_component(name "${plugin}" NAME)
	file(APPEND "${manifest}" "${hash}  ${name}\n")
endforeach()
foreach(manifest IN LISTS manifests)
	message(STATUS "plugins.sha1 written: ${manifest}")
endforeach()
