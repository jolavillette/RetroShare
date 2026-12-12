/*******************************************************************************
 * util/MacAppNap.mm                                                           *
 *                                                                             *
 * Copyright (C) 2026, Retroshare Team <retroshare.project@gmail.com>          *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify        *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,             *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of              *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the                *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/

#include "util/MacAppNap.h"

#import <Foundation/Foundation.h>

void macDisableAppNap()
{
	/* The activity lasts while its token is held: the token is kept until
	 * the process ends. CFBridgingRetain() keeps it with or without ARC. */
	static CFTypeRef activity = nullptr;
	if(activity) return;

	activity = CFBridgingRetain([[NSProcessInfo processInfo]
	        beginActivityWithOptions:NSActivityUserInitiatedAllowingIdleSystemSleep
	                          reason:@"Peer-to-peer node: keeps answering its peers while its window is hidden"]);
}
