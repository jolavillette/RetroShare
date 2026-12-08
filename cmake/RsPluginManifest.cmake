# RetroShare
#
# SPDX-License-Identifier: AGPL-3.0-or-later
#
# plugins.sha1: the SHA1 of every plugin built in this tree, in the format of
# sha1sum, written next to the GUI executable (in the bundle's Resources on
# macOS). libretroshare loads a plugin listed there without asking the user
# (RsPluginManager::loadPluginManifests()).
#
# Included by the top-level CMakeLists.txt after every add_subdirectory(): it
# defines the plugin-manifest target. That target runs this same file with
# `cmake -P` at every build, which hashes the plugins and writes the file.
#
# Packaging scripts that change the plugins after the build (strip, rpath,
# code signing) write the file again from the shipped plugins.

if(CMAKE_SCRIPT_MODE_FILE)
	# Expected variables:
	#   RS_MANIFEST_OUTPUT   file to write
	#   RS_MANIFEST_PLUGINS  plugin files, separated by "|"
	string(REPLACE "|" ";" plugins "${RS_MANIFEST_PLUGINS}")
	set(lines "")
	foreach(plugin IN LISTS plugins)
		if(EXISTS "${plugin}")
			file(SHA1 "${plugin}" hash)
			get_filename_component(name "${plugin}" NAME)
			list(APPEND lines "${hash}  ${name}")
		endif()
	endforeach()
	list(SORT lines)
	string(REPLACE ";" "\n" content "${lines}")
	if(content)
		string(APPEND content "\n")
	endif()

	# Leave the file untouched when nothing changed.
	set(old "")
	if(EXISTS "${RS_MANIFEST_OUTPUT}")
		file(READ "${RS_MANIFEST_OUTPUT}" old)
	endif()
	if(NOT old STREQUAL content)
		file(WRITE "${RS_MANIFEST_OUTPUT}" "${content}")
	endif()
	return()
endif()

# The plugin targets: MODULE libraries built into <build>/plugins, found by
# walking the source directories, so that a plugin added from anywhere in the
# tree is included without being named here.
function(rs_collect_plugin_targets dir out_var)
	set(found "")
	get_property(targets DIRECTORY "${dir}" PROPERTY BUILDSYSTEM_TARGETS)
	foreach(target IN LISTS targets)
		get_target_property(type ${target} TYPE)
		if(type STREQUAL "MODULE_LIBRARY")
			get_target_property(outdir ${target} LIBRARY_OUTPUT_DIRECTORY)
			if(outdir STREQUAL "${CMAKE_BINARY_DIR}/plugins"
			   OR (RS_PLUGIN_BINARY_DIR AND outdir STREQUAL "${RS_PLUGIN_BINARY_DIR}"))
				list(APPEND found ${target})
			endif()
		endif()
	endforeach()
	get_property(subdirs DIRECTORY "${dir}" PROPERTY SUBDIRECTORIES)
	foreach(subdir IN LISTS subdirs)
		rs_collect_plugin_targets("${subdir}" subdir_found)
		list(APPEND found ${subdir_found})
	endforeach()
	set(${out_var} ${found} PARENT_SCOPE)
endfunction()

if(TARGET retroshare-gui)
	rs_collect_plugin_targets("${CMAKE_SOURCE_DIR}" rs_plugin_targets)

	if(rs_plugin_targets)
		set(rs_plugin_files "")
		foreach(target IN LISTS rs_plugin_targets)
			list(APPEND rs_plugin_files "$<TARGET_FILE:${target}>")
		endforeach()
		string(REPLACE ";" "|" rs_plugin_files "${rs_plugin_files}")

		if(APPLE)
			set(rs_plugin_manifest "$<TARGET_BUNDLE_CONTENT_DIR:retroshare-gui>/Resources/plugins.sha1")
		else()
			set(rs_plugin_manifest "$<TARGET_FILE_DIR:retroshare-gui>/plugins.sha1")
		endif()

		add_custom_target(plugin-manifest ALL
			COMMAND "${CMAKE_COMMAND}"
			        "-DRS_MANIFEST_OUTPUT=${rs_plugin_manifest}"
			        "-DRS_MANIFEST_PLUGINS=${rs_plugin_files}"
			        -P "${CMAKE_CURRENT_LIST_FILE}"
			COMMENT "Writing plugins.sha1 next to the GUI executable"
			VERBATIM )
		add_dependencies(plugin-manifest ${rs_plugin_targets})
	endif()
endif()
