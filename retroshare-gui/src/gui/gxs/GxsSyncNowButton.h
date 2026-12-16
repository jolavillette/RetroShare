/*******************************************************************************
 * retroshare-gui/src/gui/gxs/GxsSyncNowButton.h                               *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify       *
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

#include <QBoxLayout>
#include <QCoreApplication>
#include <QCursor>
#include <QFrame>
#include <QIcon>
#include <QToolButton>
#include <QToolTip>

#include "retroshare/rsgxschannels.h"
#include "retroshare/rsgxsforums.h"
#include "retroshare/rsposted.h"
#include "util/rsthreads.h"

/**
 * Adds "Synchronize now" to the title bar of the page of the forums, of the
 * channels or of the boards, before its help button. It asks the friends
 * online for their new forums, channels, boards and posts at once, for the
 * three services: RetroShare synchronizes a whole service, not a single
 * forum. The answers come later with the usual events. The channels and the
 * boards are asked only with a library that has their call.
 */
inline void addGxsSyncNowButton(QWidget *page)
{
	QFrame *titleBar = page->findChild<QFrame *>("titleBarFrame");
	QBoxLayout *layout = titleBar ? qobject_cast<QBoxLayout *>(titleBar->layout()) : nullptr;
	if (!layout) return;

	QToolButton *button = new QToolButton(titleBar);
	button->setIcon(QIcon(":/icons/svg/refresh.svg"));
	button->setAutoRaise(true);
	button->setFocusPolicy(Qt::NoFocus);
	button->setToolTip(QCoreApplication::translate("GxsSyncNowButton",
	        "Synchronize now: ask the friends online for their new forum, channel and board posts"));

	QToolButton *help = titleBar->findChild<QToolButton *>("helpButton");
	const int index = help ? layout->indexOf(help) : -1;
	layout->insertWidget(index < 0 ? layout->count() : index, button);

	QObject::connect(button, &QToolButton::clicked, button, [button]()
	{
		RsThread::async([]()
		{
			if (rsGxsForums) rsGxsForums->requestSynchronization();
#ifdef RS_GXS_CHANNELS_REQUEST_SYNCHRONIZATION
			if (rsGxsChannels) rsGxsChannels->requestSynchronization();
#endif
#ifdef RS_POSTED_REQUEST_SYNCHRONIZATION
			if (rsPosted) rsPosted->requestSynchronization();
#endif
		});
		QToolTip::showText(QCursor::pos(), QCoreApplication::translate("GxsSyncNowButton",
		        "The friends online were asked for new forum, channel and board posts."), button);
	});
}
