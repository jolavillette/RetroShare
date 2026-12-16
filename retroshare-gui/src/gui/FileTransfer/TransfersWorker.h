/*******************************************************************************
 * gui/FileTransfer/TransfersWorker.h                                          *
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

#include <QCoreApplication>
#include <QElapsedTimer>
#include <QThread>

#include "util/rsdebug.h"

/**
 * The thread the transfers page reads the core on, one for all its reads:
 * they come every second while the page is shown, and creating a thread for
 * each, from the GUI thread, costs a thread creation per second (on Windows it
 * ends by yielding the processor, which a busy machine may not give back for
 * seconds). Started at the first read; stopped when the application quits,
 * before the core is. Call it from the GUI thread.
 */
inline QObject* transfersWorker()
{
	static QObject* worker = nullptr;
	if(!worker)
	{
		QThread* thread = new QThread;
		thread->setObjectName("transfers page");
		worker = new QObject;
		worker->moveToThread(thread);
		QObject::connect(qApp, &QCoreApplication::aboutToQuit, [thread]()
		{
			RsInfo() << "shutdown: stopping the transfers page worker";
			QElapsedTimer clock;
			clock.start();
			thread->quit();
			thread->wait();
			RsInfo() << "shutdown: transfers page worker stopped in " << clock.elapsed() << " ms";
		});
		thread->start();
	}
	return worker;
}

/// Runs @p job on transfersWorker(), after the jobs given before it
template<class Job> void runOnTransfersWorker(Job job)
{
	QMetaObject::invokeMethod(transfersWorker(), job, Qt::QueuedConnection);
}
