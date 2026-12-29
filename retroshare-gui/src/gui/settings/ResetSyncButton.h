/*******************************************************************************
 * retroshare-gui/src/gui/settings/ResetSyncButton.h                           *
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

#include <functional>

#include <QBoxLayout>
#include <QCoreApplication>
#include <QGridLayout>
#include <QMessageBox>
#include <QPushButton>

#include "retroshare/rsgxschannels.h"
#include "retroshare/rsgxsforums.h"
#include "retroshare/rsposted.h"
#include "util/rsthreads.h"

/**
 * Adds "Reset sync with friends" at the bottom of a Preferences page of the
 * forums, channels or boards. After a confirmation, the node forgets when
 * each friend last sent news of that service and asks the friends online
 * again: they send their whole lists, and what the node lacks comes. The
 * reset runs off the GUI thread. "what" names the service in the texts.
 */
inline void addResetSyncButton(QWidget *page, const QString &what, std::function<void()> reset)
{
	QPushButton *button = new QPushButton(
	        QCoreApplication::translate("ResetSyncButton", "Reset sync with friends"), page);
	button->setToolTip(QCoreApplication::translate("ResetSyncButton",
	        "Ask the friends online again for all their %1 and posts").arg(what));

	// Low in the page's grid, below its spacer and below any button another
	// change puts at the bottom.
	if (QGridLayout *grid = qobject_cast<QGridLayout *>(page->layout()))
		grid->addWidget(button, qMax(grid->rowCount(), 10), 0, Qt::AlignLeft);
	else if (QBoxLayout *box = qobject_cast<QBoxLayout *>(page->layout()))
		box->addWidget(button, 0, Qt::AlignLeft);
	else
	{
		delete button;
		return;
	}

	QObject::connect(button, &QPushButton::clicked, page, [page, what, reset]()
	{
		const QString title = QCoreApplication::translate("ResetSyncButton", "Reset sync with friends");
		if (QMessageBox::question(page, title, QCoreApplication::translate("ResetSyncButton",
		        "Reset the sync of the %1 with your friends?\n\n"
		        "Your friends online will send their whole lists of %1 and posts again, "
		        "and your node will get what it is missing. This uses more traffic than usual.").arg(what))
		        != QMessageBox::Yes)
			return;
		RsThread::async(reset);
		QMessageBox::information(page, title, QCoreApplication::translate("ResetSyncButton",
		        "The friends online were asked for all their %1.").arg(what));
	});
}
