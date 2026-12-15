## ------------------------------------------------------------------------- ##
 # src/gui/images/CMakeLists.txt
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

# The resources of the Windows program: its icon and its version information
# (retroshare_win.rc includes retroshare_win.rc.h). Explorer, the desktop
# shortcut and the taskbar take the icon from there.
if(WIN32)
	target_sources(${PROJECT_NAME}
		${PRIVATE_FILESET_RESOURCES_FILES}
		retroshare_win.rc
	)
	# The version comes from rsguiversion.h, made at configure time. The
	# resource compiler gives Ninja no header dependencies: without this the
	# program kept the version of the build that first compiled the file.
	if(NOT CMAKE_VERSION VERSION_LESS 3.18)
		set_source_files_properties(retroshare_win.rc
			TARGET_DIRECTORY ${PROJECT_NAME}
			PROPERTIES OBJECT_DEPENDS "${PROJECT_BINARY_DIR}/src/rsguiversion.h"
		)
	endif()
endif()
