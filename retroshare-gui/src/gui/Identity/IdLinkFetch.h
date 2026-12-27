/*******************************************************************************
 * retroshare-gui/src/gui/Identity/IdLinkFetch.h                               *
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

#include <QCoreApplication>
#include <QMessageBox>
#include <QPointer>
#include <QPushButton>
#include <QTimer>
#include <QTreeView>

#include <list>
#include <string>

#include "gui/Identity/IdDialog.h"
#include "gui/MainWindow.h"
#include "util/qtthreadsutils.h"
#include "util/rsthreads.h"

#include <retroshare/rsidentity.h>
#include <retroshare/rspeers.h>

/**
 * Opens the identity of a RetroShare link in People.
 *
 * A link may carry the identity itself (its group data): this node adds it,
 * pending until its signature is checked. A link without the data names the
 * identity only: when this node does not have it, the friends online are asked
 * for it. In both cases the node looks again every second until it has it. A
 * box tells the user what is going on; once it is closed nothing more is shown,
 * and an identity that still comes is simply added to the list. The window
 * never changes page by itself when the identity comes: the box then has a
 * button for that.
 */
namespace IdLinkFetch
{
constexpr int LOOK_EVERY_MS = 1000;
constexpr int LOOKS = 30;

inline QString label(const RsGxsId& id, const QString& name)
{
	return name.isEmpty() ? QString::fromStdString(id.toStdString()) : name;
}

inline void inform(const QString& text)
{
	QMessageBox *box = new QMessageBox(QMessageBox::Information,
	                                   QCoreApplication::translate("IdLinkFetch", "Identity link"), text,
	                                   QMessageBox::Close, MainWindow::getInstance());
	box->setTextFormat(Qt::PlainText);
	box->setAttribute(Qt::WA_DeleteOnClose);
	box->setModal(false);
	box->show();
}

/// Selects the identity in People. The list of People fills a moment after the
/// page is first shown, and after an identity comes: select it again a little
/// later, unless the user picked another line meanwhile.
inline void showInPeople(const RsGxsId& id)
{
	MainWindow::showWindow(MainWindow::People);
	IdDialog *dialog = dynamic_cast<IdDialog*>(MainWindow::getPage(MainWindow::People));
	if (!dialog)
		return;

	dialog->navigate(id);

	QTreeView *list = dialog->findChild<QTreeView*>("idTreeWidget");
	const QVariant selected = list ? list->currentIndex().data() : QVariant();
	for (int ms : {1500, 4000})
		QTimer::singleShot(ms, dialog, [dialog, list, selected, id]()
		{
			if (list && list->currentIndex().isValid() && list->currentIndex().data() != selected)
				return; // the user moved on
			dialog->navigate(id);
		});
}

/// The identity came: selects it if the user is in People, else offers to go there.
inline void arrived(const RsGxsId& id, const QString& name, QMessageBox *box)
{
	QWidget *people = MainWindow::getPage(MainWindow::People);
	if (people && people->isVisible())
	{
		box->close();
		showInPeople(id);
		return;
	}

	box->setText(QCoreApplication::translate("IdLinkFetch", "The identity \"%1\" is now in People.").arg(name));
	box->setStandardButtons(QMessageBox::Close);
	box->setDefaultButton(QMessageBox::Close);
	QPushButton *show = box->addButton(QCoreApplication::translate("IdLinkFetch", "Show in People"), QMessageBox::ActionRole);
	QObject::connect(show, &QPushButton::clicked, MainWindow::getInstance(), [id]() { showInPeople(id); });
}

/// GUI thread: tells the user once this node has the identity, or gives up.
inline void look(const RsGxsId& id, const QString& name, bool imported, QPointer<QMessageBox> box, int n)
{
	if (box.isNull() || box->property("IdLinkFetchFailed").toBool())
		return; // the user closed the box, or the import or the request failed: stop

	RsIdentityDetails details;
	if (rsIdentity->getIdDetails(id, details))
	{
		arrived(id, label(id, QString::fromUtf8(details.mNickname.c_str())), box);
		return;
	}

	if (n >= LOOKS)
	{
		box->setText((imported ? QCoreApplication::translate("IdLinkFetch",
		                             "The identity \"%1\" could not be added: its link may be damaged.")
		                       : QCoreApplication::translate("IdLinkFetch",
		                             "No friend online has sent the identity \"%1\" yet."))
		             .arg(label(id, name)));
		box->setStandardButtons(QMessageBox::Close);
		return;
	}

	QTimer::singleShot(LOOK_EVERY_MS, box.data(), [id, name, imported, box, n]()
	{
		look(id, name, imported, box, n + 1);
	});
}

/// Opens the identity [id] of a link, with its [groupData] when the link has it.
inline void open(const RsGxsId& id, const QString& name, const QString& groupData)
{
	RsIdentityDetails details;
	if (rsIdentity->getIdDetails(id, details))
	{
		showInPeople(id);
		return;
	}

	// One box per identity: the new one replaces that of a former click.
	const QString box_name = "IdLinkFetch_" + QString::fromStdString(id.toStdString());
	for (QMessageBox *former : MainWindow::getInstance()->findChildren<QMessageBox*>(box_name))
		former->close();

	const bool imported = !groupData.isEmpty();
	QString text;
	if (imported)
		text = QCoreApplication::translate("IdLinkFetch", "Adding the identity \"%1\" to People...");
	else
	{
		std::list<RsPeerId> online;
		if (!rsPeers->getOnlineList(online) || online.empty())
		{
			inform(QCoreApplication::translate("IdLinkFetch",
			        "The identity \"%1\" is not on this computer, and no friend is online to send it.")
			       .arg(label(id, name)));
			return;
		}
		text = QCoreApplication::translate("IdLinkFetch",
		        "The identity \"%1\" is not on this computer yet. The friends online were asked for it: "
		        "it shows in People as soon as one of them sends it.");
	}

	QPointer<QMessageBox> box = new QMessageBox(QMessageBox::Information,
	                                            QCoreApplication::translate("IdLinkFetch", "Identity link"),
	                                            text.arg(label(id, name)), QMessageBox::Close,
	                                            MainWindow::getInstance());
	box->setObjectName(box_name);
	box->setTextFormat(Qt::PlainText);
	box->setAttribute(Qt::WA_DeleteOnClose);
	box->setModal(false);
	box->show();

	// Both calls take the locks of the identity service: off the GUI thread.
	const std::string radix = groupData.toStdString();
	RsThread::async([id, name, imported, radix, box]()
	{
		const bool done = imported ? rsIdentity->deserialiseIdentityFromMemory(radix)
		                           : rsIdentity->requestIdentity(id);
		if (done)
			return;

		RsQThreadUtils::postToObject([id, name, imported, box]()
		{
			if (box.isNull())
				return;
			box->setText((imported ? QCoreApplication::translate("IdLinkFetch",
			                             "The identity \"%1\" could not be added: its link may be damaged.")
			                       : QCoreApplication::translate("IdLinkFetch",
			                             "The identity \"%1\" could not be asked for: no friend is online."))
			             .arg(label(id, name)));
			box->setStandardButtons(QMessageBox::Close);
			box->setProperty("IdLinkFetchFailed", true);
		});
	});

	look(id, name, imported, box, 0);
}

} // namespace IdLinkFetch
