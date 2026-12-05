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
#include <vector>

#include "util/rsdebug.h"

/* Timings of the display of one chat message, logged as one "CHAT-TIMING" line
 * only when the whole call took MIN_MS or more: the time of each step since
 * the previous one, and the CPU time the thread used in it. A step that took
 * much longer than its CPU time waited: for a lock, or for memory read back
 * from the disk (the page fault count of the whole call tells). */
class ChatTiming
{
public:
	static constexpr qint64 MIN_MS = 100;

	ChatTiming(const char* where, int length) :
	    mWhere(where), mLength(length), mCpuStart(threadCpuNs()),
	    mCpuLast(mCpuStart), mFaultsStart(pageFaults())
	{
		mClock.start();
	}

	/// Ends the current step, timed from the previous lap
	void lap(const char* step)
	{
		const qint64 now = mClock.nsecsElapsed();
		const qint64 cpu = threadCpuNs();
		mSteps.push_back(Step{step, now - mLast, cpu - mCpuLast});
		mLast = now;
		mCpuLast = cpu;
	}

	/// Free text added to the line (counts, sizes)
	void note(const std::string& text)
	{
		if(!mNote.empty()) mNote += ", ";
		mNote += text;
	}

	~ChatTiming()
	{
		const qint64 total = mClock.nsecsElapsed();
		if(total < MIN_MS * 1000000) return;
		lap("rest");

		std::ostringstream line;
		line.setf(std::ios::fixed);
		line.precision(2);
		line << "CHAT-TIMING " << mWhere << ": " << total / 1e6 << " ms, cpu "
		     << (mCpuLast - mCpuStart) / 1e6 << " ms, " << pageFaultsLabel() << " "
		     << pageFaults() - mFaultsStart << ", message of " << mLength << " characters";
		if(!mNote.empty()) line << ", " << mNote;
		for(const Step& step: mSteps)
			line << "; " << step.name << " " << step.ns / 1e6 << " ms (cpu " << step.cpuNs / 1e6 << ")";
		RsWarn() << line.str();
	}

	/** CPU time used by the calling thread, in ns. Windows counts it by clock
	 * ticks of about 15.6 ms. Defined in util/HandleRichText.cpp. */
	static qint64 threadCpuNs();

	/** Hard page faults of the thread (Linux) or of the process (macOS); on
	 * Windows all the page faults of the process, the soft ones included. */
	static qint64 pageFaults();
	static const char* pageFaultsLabel();

private:
	struct Step
	{
		const char* name;
		qint64 ns;
		qint64 cpuNs;
	};

	const char* mWhere;
	int mLength;
	QElapsedTimer mClock;
	qint64 mLast = 0;
	qint64 mCpuStart;
	qint64 mCpuLast;
	qint64 mFaultsStart;
	std::vector<Step> mSteps;
	std::string mNote;
};
