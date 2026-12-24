/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleArchives.cpp                              *
 *                                                                             *
 * Copyright (C) 2026 RetroShare Team <contact@retroshare.cc>                  *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify       *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,            *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of              *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the                *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/

#include "SimpleArchives.h"
#include "SimpleMusic.h"
#include "SimpleUnpack.h"

#include <QCoreApplication>
#include <algorithm>
#include "util/qtthreadsutils.h"

SimpleArchives::SimpleArchives(): QObject(qApp), mPercent(0), mStop(false)
{
	connect(qApp, &QCoreApplication::aboutToQuit, this, [this]() { stop(); });
}

SimpleArchives *SimpleArchives::instance()
{
	static SimpleArchives *archives = new SimpleArchives;
	return archives;
}

bool SimpleArchives::available()
{
#ifdef RS_SIMPLE_ARCHIVES
	return true;
#else
	return false;
#endif
}

SimpleArchives::State SimpleArchives::stateOf(const QString& path) const
{
	for(size_t i = 0; i < mWaiting.size(); ++i)
		if(mWaiting[i].first == path)
			return i? WAITING : UNPACKING;
	if(mFailed.count(path))
		return FAILED;
	return QFileInfo(SimpleUnpack::folderOf(path)).isDir()? UNPACKED : PACKED;
}

QString SimpleArchives::inWords(const QString& path) const
{
	switch(stateOf(path))
	{
	case WAITING: return tr("Waiting to be extracted");
	case UNPACKING: return tr("Extracting, %1 %").arg(int(mPercent));
	case UNPACKED: return tr("Extracted");
	case FAILED: return mFailed.at(path);
	case PACKED: break;
	}
	return QString();
}

void SimpleArchives::unpack(const QString& path) { add(path, false); }
void SimpleArchives::unpackIfMedia(const QString& path) { add(path, true); }

void SimpleArchives::add(const QString& path, bool only_media)
{
	const State state = stateOf(path);
	if(!available() || mStop || state == WAITING || state == UNPACKING || state == UNPACKED)
		return;
	mFailed.erase(path);
	mWaiting.push_back({ path, only_media });
	if(mWaiting.size() == 1)
		startNext();
	emit changed();
}

#ifdef RS_SIMPLE_ARCHIVES
static QString whyNot(SimpleUnpack::Result result)
{
	switch(result)
	{
	case SimpleUnpack::Result::PASSWORD: return SimpleArchives::tr("Not extracted: it needs a password");
	case SimpleUnpack::Result::DAMAGED: return SimpleArchives::tr("Not extracted: damaged or incomplete");
	case SimpleUnpack::Result::UNSUPPORTED: return SimpleArchives::tr("Not extracted: unknown kind of archive");
	case SimpleUnpack::Result::NO_SPACE: return SimpleArchives::tr("Not extracted: not enough free space");
	case SimpleUnpack::Result::NOT_WRITTEN: return SimpleArchives::tr("Not extracted: cannot write in the folder");
	default: return QString();
	}
}
#endif

void SimpleArchives::startNext()
{
	if(mThread.joinable())
		mThread.join();	// it has posted its result: it is over
	if(mWaiting.empty() || mStop)
		return;
	mPercent = 0;
#ifdef RS_SIMPLE_ARCHIVES
	const QString path = mWaiting.front().first;
	const bool only_media = mWaiting.front().second;
	mThread = std::thread([this,path,only_media]()
	{
		const SimpleUnpack::Result result = SimpleUnpack::unpack(path, [only_media](const QStringList& names)
		{
			auto is_media = [](const QString& n) { return SimpleMusic::isAudio(n) || SimpleMusic::isVideo(n); };
			return !only_media || (std::any_of(names.begin(), names.end(), is_media) && std::none_of(names.begin(), names.end(), SimpleUnpack::isProgram));
		}, mPercent, mStop);
		RsQThreadUtils::postToObject([this,path,result]()
		{
			mWaiting.pop_front();
			const QString why = whyNot(result);
			if(!why.isEmpty())
				mFailed[path] = why;
			startNext();
			emit changed();
		}, this);
	});
#endif
}

void SimpleArchives::stop()
{
	mStop = true;
	if(mThread.joinable())
		mThread.join();
}
