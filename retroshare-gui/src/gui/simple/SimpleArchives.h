/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleArchives.h                              *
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

#pragma once

#include <QObject>
#include <QString>
#include <atomic>
#include <deque>
#include <map>
#include <thread>

/// Unpacks the downloaded archives, one after the other, in a thread of its own. To be used from the GUI thread.
class SimpleArchives: public QObject
{
	Q_OBJECT
public:
	static SimpleArchives *instance();
	static bool available();	// false when the program is built without libarchive

	enum State { PACKED, WAITING, UNPACKING, UNPACKED, FAILED };
	State stateOf(const QString& path) const;
	QString inWords(const QString& path) const;	// that state for the user, empty when packed

	void unpack(const QString& path);
	void unpackIfMedia(const QString& path);	// only with music or videos in it, and no program

signals:
	void changed();	// an archive starts or ends

private:
	SimpleArchives();
	void add(const QString& path, bool only_media);
	void startNext();
	void stop();

	std::deque<std::pair<QString,bool>> mWaiting;	// the first one is being unpacked
	std::map<QString,QString> mFailed;	// path, why
	std::thread mThread;
	std::atomic<int> mPercent;
	std::atomic<bool> mStop;
};
