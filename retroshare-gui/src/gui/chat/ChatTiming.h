/*******************************************************************************
 * retroshare-gui/src/gui/chat/ChatTiming.h                                    *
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

#pragma once

#include <QElapsedTimer>

#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "util/rsdebug.h"

/* Timings of the display of one chat message, logged as one "CHAT-TIMING" line
 * only when the whole call took MIN_MS or more: the time of each step since
 * the previous one. */
class ChatTiming
{
public:
	static constexpr qint64 MIN_MS = 100;

	ChatTiming(const char* where, int length) : mWhere(where), mLength(length)
	{
		mClock.start();
	}

	/// Ends the current step, timed from the previous lap
	void lap(const char* step)
	{
		const qint64 now = mClock.nsecsElapsed();
		mSteps.emplace_back(step, now - mLast);
		mLast = now;
	}

	/// Free text added to the line (counts, sizes)
	void note(const std::string& text) { mNote = text; }

	~ChatTiming()
	{
		const qint64 total = mClock.nsecsElapsed();
		if(total < MIN_MS * 1000000) return;
		lap("rest");

		std::ostringstream line;
		line.setf(std::ios::fixed);
		line.precision(2);
		line << "CHAT-TIMING " << mWhere << ": " << total / 1e6
		     << " ms, message of " << mLength << " characters";
		if(!mNote.empty()) line << ", " << mNote;
		for(const auto& step: mSteps)
			line << "; " << step.first << " " << step.second / 1e6 << " ms";
		RsWarn() << line.str();
	}

private:
	const char* mWhere;
	int mLength;
	QElapsedTimer mClock;
	qint64 mLast = 0;
	std::vector<std::pair<const char*, qint64>> mSteps;
	std::string mNote;
};
