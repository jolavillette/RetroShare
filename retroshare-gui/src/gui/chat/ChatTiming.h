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
 * from the disk (the page fault count of the whole call tells).
 * On Windows each step also gives the idle share of all the processors of the
 * machine ("idle N%"): a step with little CPU time and idle processors waited
 * (a lock, the disk, a suspended thread); with busy processors, other threads
 * or programs had them.
 * On Linux each step of STALL_STEP_MS or more also tells why its time was not
 * CPU time: how many times the thread slept ("sleeps", voluntary context
 * switches: a lock, the disk, a memory wait), its minor page faults, and how
 * much the stall time of the whole system grew in it ("memory stall": some
 * task waited for memory reclaim, a page read back or a swap-in; "io stall":
 * some task waited for I/O; PSI "some" totals, so other tasks count too).
 * A timing made inside another one on the same thread (the chat widget inside
 * the room message, formatText inside the chat widget) is logged on its own
 * when it took MIN_MS or more; else it is logged after the line of the
 * enclosing timing, marked "inside <that timing>", if that one is logged. */
class ChatTiming
{
public:
	static constexpr qint64 MIN_MS = 100;
	/// Steps from this length on give their sleeps, minor faults and stalls (Linux)
	static constexpr qint64 STALL_STEP_MS = 10;

	/// length: of the message in characters, -1 for a timing that has no
	/// message; minMs: the line is logged alone from that time on (MIN_MS by default)
	ChatTiming(const char* where, int length, qint64 minMs = MIN_MS) :
	    mWhere(where), mLength(length), mMinMs(minMs), mStart(sample()),
	    mPrev(mStart), mFaultsStart(pageFaults()), mFaultsPrev(mFaultsStart), mOuter(current())
	{
		current() = this;
		mClock.start();
	}

	ChatTiming(const ChatTiming&) = delete;
	ChatTiming& operator=(const ChatTiming&) = delete;

	/// Ends the current step, timed from the previous lap
	void lap(const char* step)
	{
		const qint64 now = mClock.nsecsElapsed();
		const Sample s = sample();
		const qint64 faults = pageFaults();
		mSteps.push_back(Step{step, now - mLast, cpuNs(mPrev, s, now - mLast), idlePercent(mPrev, s), faults - mFaultsPrev,
		                      s.sleeps - mPrev.sleeps, s.minorFaults - mPrev.minorFaults,
		                      stallUs(mPrev.memoryStallUs, s.memoryStallUs), stallUs(mPrev.ioStallUs, s.ioStallUs)});
		mLast = now;
		mPrev = s;
		mFaultsPrev = faults;
	}

	/// Free text added to the line (counts, sizes)
	void note(const std::string& text)
	{
		if(!mNote.empty()) mNote += ", ";
		mNote += text;
	}

	~ChatTiming()
	{
		current() = mOuter;
		const qint64 total = mClock.nsecsElapsed();
		const bool logged = total >= mMinMs * 1000000;
		if(!logged && !mOuter) return;
		lap("rest");

		std::ostringstream line;
		line.setf(std::ios::fixed);
		line.precision(2);
		line << "CHAT-TIMING " << mWhere;
		if(!logged) line << " (inside " << mOuter->mWhere << ")";
		qint64 cpu = 0;
		for(const Step& step: mSteps) cpu += step.cpuNs;
		line << ": " << total / 1e6 << " ms, cpu " << cpu / 1e6 << " ms, ";
		const int idle = idlePercent(mStart, mPrev);
		if(idle >= 0) line << "idle " << idle << "%, ";
		line << pageFaultsLabel() << " " << pageFaults() - mFaultsStart;
		if(mLength >= 0) line << ", message of " << mLength << " characters";
		if(!mNote.empty()) line << ", " << mNote;
		for(const Step& step: mSteps)
		{
			line << "; " << step.name << " " << step.ns / 1e6 << " ms (cpu " << step.cpuNs / 1e6;
			if(step.idle >= 0) line << ", idle " << step.idle << "%";
			if(step.faults > 0) line << ", faults " << step.faults;
			if(step.ns >= STALL_STEP_MS * 1000000)
			{
				if(step.sleeps > 0) line << ", sleeps " << step.sleeps;
				if(step.minorFaults > 0) line << ", minor faults " << step.minorFaults;
				if(step.memoryStallUs > 0) line << ", memory stall " << step.memoryStallUs / 1e3 << " ms";
				if(step.ioStallUs > 0) line << ", io stall " << step.ioStallUs / 1e3 << " ms";
			}
			line << ")";
		}

		if(logged)
		{
			RsWarn() << line.str();
			for(const std::string& inner: mInner) RsWarn() << inner;
		}
		else
		{
			mOuter->mInner.push_back(line.str());
			mOuter->mInner.insert(mOuter->mInner.end(), mInner.begin(), mInner.end());
		}
	}

	/** CPU time used by the calling thread, in ns. Windows counts it by clock
	 * ticks of about 15.6 ms. Defined in util/HandleRichText.cpp. */
	static qint64 threadCpuNs();

	/** One reading of the counters. cpu: CPU time of the thread in ns, except on
	 * Windows x86, where it is the CPU cycles of the thread, tsc the time stamp
	 * counter and idle the cycles of the idle threads of the cpus processors
	 * (tsc is 0 elsewhere). On Linux also the voluntary context switches and
	 * minor page faults of the thread, and the PSI "some" totals of memory and
	 * I/O of the system in microseconds (-1 where unknown). Defined in util/HandleRichText.cpp. */
	struct Sample
	{
		qint64 cpu;
		qint64 tsc;
		qint64 idle;
		int cpus;
		qint64 sleeps = 0;
		qint64 minorFaults = 0;
		qint64 memoryStallUs = -1;
		qint64 ioStallUs = -1;
	};
	static Sample sample();

	/** Hard page faults of the thread (Linux) or of the process (macOS); on
	 * Windows all the page faults of the process, the soft ones included. */
	static qint64 pageFaults();
	static const char* pageFaultsLabel();

private:
	/// The innermost timing alive on the calling thread
	static ChatTiming*& current()
	{
		thread_local ChatTiming* timing = nullptr;
		return timing;
	}

	/// CPU time of the thread between two samples taken wallNs apart, in ns
	static qint64 cpuNs(const Sample& from, const Sample& to, qint64 wallNs)
	{
		if(!from.tsc && !to.tsc) return to.cpu - from.cpu;
		const qint64 ticks = to.tsc - from.tsc;
		if(!from.tsc || !to.tsc || ticks <= 0) return 0;
		return static_cast<qint64>(static_cast<double>(to.cpu - from.cpu) * wallNs / ticks);
	}

	/// Growth of a PSI total between two samples, -1 if unknown
	static qint64 stallUs(qint64 from, qint64 to)
	{
		return from < 0 || to < 0 ? -1 : to - from;
	}

	/// Idle share of all the processors between two samples, or -1 if unknown
	static int idlePercent(const Sample& from, const Sample& to)
	{
		const qint64 ticks = to.tsc - from.tsc;
		if(!from.tsc || !to.tsc || ticks <= 0 || to.cpus <= 0 || to.cpus != from.cpus) return -1;
		return static_cast<int>(100.0 * (to.idle - from.idle) / (static_cast<double>(ticks) * to.cpus) + 0.5);
	}

	struct Step
	{
		const char* name;
		qint64 ns;
		qint64 cpuNs;
		int idle; ///< idle share of the processors, -1 if unknown
		qint64 faults; ///< page faults counted as in pageFaults()
		qint64 sleeps; ///< voluntary context switches of the thread (Linux)
		qint64 minorFaults; ///< minor page faults of the thread (Linux)
		qint64 memoryStallUs; ///< growth of the system's memory PSI "some" total, -1 if unknown
		qint64 ioStallUs; ///< growth of the system's I/O PSI "some" total, -1 if unknown
	};

	const char* mWhere;
	int mLength;
	qint64 mMinMs;
	QElapsedTimer mClock;
	qint64 mLast = 0;
	Sample mStart;
	Sample mPrev;
	qint64 mFaultsStart;
	qint64 mFaultsPrev;
	std::vector<Step> mSteps;
	std::string mNote;
	ChatTiming* mOuter;              ///< the timing this one was made in, if any
	std::vector<std::string> mInner; ///< lines of inner timings too short to be logged alone
};
