/*******************************************************************************
 * util/QuitTimeLimit.h                                                        *
 *                                                                             *
 * Copyright (c) 2026 Retroshare Team <retroshare.project@gmail.com>           *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify        *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,             *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of              *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the               *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/

#pragma once

#include <chrono>
#include <thread>

#ifdef _WIN32
#	ifndef NOMINMAX
#		define NOMINMAX
#	endif
#	include <windows.h>
#else
#	include <unistd.h>
#endif

#include "util/rsdebug.h"

/**
 * To be called when the program starts to quit: ends the process if it is still
 * there after the given time, because a step of the shutdown is blocked. The
 * user has no window left by then, and the program could not be started again.
 *
 * The process ends at once, without destructors: they could block as well.
 */
inline void limitQuitTime(std::chrono::seconds limit)
{
	std::thread([limit]()
	{
		std::this_thread::sleep_for(limit);

		// In its own thread: the blocked step may hold the lock of the output.
		std::thread([limit]()
		{
			RsErr() << "shutdown: still not finished after " << limit.count()
			        << " s, ending the process";
		}).detach();
		std::this_thread::sleep_for(std::chrono::seconds(1));

#ifdef _WIN32
		TerminateProcess(GetCurrentProcess(), 1);
#else
		_exit(1);
#endif
	}).detach();
}
