/*******************************************************************************
 * retroshare-gui/src/gui/chat/DistantRoomsPane.cpp                            *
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

#include "gui/chat/DistantRoomsPane.h"

#include <set>

#include <QHBoxLayout>
#include <QLabel>
#include <QMenu>
#include <QPushButton>
#include <QStackedWidget>
#include <QTimer>
#include <QTreeWidget>
#include <QVBoxLayout>

#include "gui/chat/DistantRoomDialogs.h"
#include "gui/chat/DistantRoomWidget.h"
#include "gui/RetroShareLink.h"
#include "gui/common/FilesDefs.h"
#include "gui/common/RSTreeWidgetItem.h"

namespace
{
const int COLUMN_NAME  = 0;
const int ROLE_SORT    = Qt::UserRole;		// the sort role of the chat lobby tree
const int ROLE_ROOM_ID = Qt::UserRole + 20;	// clear of the lobby roles
const int ROLE_FOLDER_ORDER = Qt::UserRole + 21;	// the fixed order of the chat lobby tree's folders
const qint64 SHOWN_REFRESH_MS = 60000;	// nicknames found later in the identity cache
}

DistantRoomsPane::DistantRoomsPane(
        QTreeWidget* tree, QStackedWidget* pages,
        RSTreeWidgetItemCompareRole* compareRole, QWidget* parent )
    : QObject(parent), mTree(tree), mPages(pages), mCompareRole(compareRole),
      mFolder(nullptr), mEndedFolder(nullptr), mFolderPage(nullptr), mTimer(nullptr), mRefreshing(false), mRevision(0)
{
	if(!rsDistantRooms) return;

	/* Two folders, whatever the sort: the rooms we are in after the private subscribed chat rooms, the rooms that
	 * ended for us (closed by their owner, or that expelled us: their history stays until we leave them) after
	 * the private ones. */
	RSTreeWidgetItem* folder = new RSTreeWidgetItem(mCompareRole, TYPE_ROOM_FOLDER);
	folder->setText(COLUMN_NAME, tr("Distant Subscribed"));
	folder->setData(COLUMN_NAME, ROLE_SORT, "5");	// after the four lobby folders
	folder->setData(COLUMN_NAME, ROLE_FOLDER_ORDER, 20);
	folder->setNoOrder(true, ROLE_FOLDER_ORDER);
	folder->setToolTip(COLUMN_NAME, tr("Group conversations that only their members read"));
	mFolder = folder;

	folder = new RSTreeWidgetItem(mCompareRole, TYPE_ROOM_FOLDER);
	folder->setText(COLUMN_NAME, tr("Distant"));
	folder->setData(COLUMN_NAME, ROLE_SORT, "6");
	folder->setData(COLUMN_NAME, ROLE_FOLDER_ORDER, 50);
	folder->setNoOrder(true, ROLE_FOLDER_ORDER);
	folder->setToolTip(COLUMN_NAME, tr("Rooms closed by their owner or that expelled you: their history stays until you leave them"));
	mEndedFolder = folder;

	mTree->addTopLevelItem(mFolder);
	mTree->addTopLevelItem(mEndedFolder);
	mTree->expandItem(mFolder);

	mTimer = new QTimer(this);
	mTimer->setInterval(2000);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(tick()));
	mTimer->start();
	refresh();
}

QWidget* DistantRoomsPane::folderPage()
{
	/* Built when first shown: the page stack asks the size of every page,
	 * shown or not, at each layout of the Chats page, and the rich text
	 * label of this one is laid out again each time. */
	if(mFolderPage) return mFolderPage;

	mFolderPage = new QWidget;
	QLabel* text = new QLabel(tr(
	        "<h3>Distant chat rooms</h3>"
	        "<p>Public rooms between people who need not be friends. The messages travel through encrypted "
	        "tunnels, so the friends who are not members only relay what they cannot read. Every message is "
	        "signed by its author: nobody can forge or change it.</p>"
	        "<p>A room lives among its members: each one links to a few others, they pass "
	        "the messages on and bring them to those who were away. It lives as long as one member is online.</p>"
	        "<p>Nobody owns a room. Every member can invite others with the link of the room: whoever has the "
	        "link can join. Send it to someone, or publish it in a forum or a channel.</p>"), mFolderPage);
	text->setWordWrap(true);

	QPushButton* create = new QPushButton(tr("Create distant chat room"), mFolderPage);
	QPushButton* join = new QPushButton(tr("Join distant chat room"), mFolderPage);
	connect(create, SIGNAL(clicked()), this, SLOT(createRoom()));
	connect(join, SIGNAL(clicked()), this, SLOT(joinRoom()));

	QHBoxLayout* buttons = new QHBoxLayout;
	buttons->addWidget(create);
	buttons->addWidget(join);
	buttons->addStretch();

	QVBoxLayout* layout = new QVBoxLayout(mFolderPage);
	layout->addWidget(text);
	layout->addLayout(buttons);
	layout->addStretch();
	mPages->addWidget(mFolderPage);
	return mFolderPage;
}

RsDistantRoomId DistantRoomsPane::idOf(QTreeWidgetItem* item)
{
	return RsDistantRoomId(item->data(COLUMN_NAME, ROLE_ROOM_ID).toString().toStdString());
}

bool DistantRoomsPane::isShown(const Entry& e) const
{
	return e.page && mPages->currentWidget() == e.page && e.page->isVisible();
}

void DistantRoomsPane::tick()
{
	if(mRefreshing) return;

	// The rooms revision is a counter read without waiting: the rooms are read
	// again only when it moved.
	uint64_t revision = 0;
	rsDistantRooms->getRoomsRevision(revision);
	if( revision != mRevision || !mSinceRefresh.isValid()
	        || (mTree->isVisible() && mSinceRefresh.elapsed() > SHOWN_REFRESH_MS) )
		refresh();
}

void DistantRoomsPane::refresh()
{
	if(!mFolder || mRefreshing) return;
	mRefreshing = true;
	mSinceRefresh.start();
	rsDistantRooms->getRoomsRevision(mRevision);	// before the read: a change during it is seen next tick

	distantRoomsAsync(this, []()
	{
		std::vector<RsDistantRoomInfo> rooms;
		std::vector<RsDistantRoomId> ids;
		rsDistantRooms->getRooms(ids);
		for(const RsDistantRoomId& id : ids)
		{
			RsDistantRoomInfo info;
			if(rsDistantRooms->getRoomInfo(id, info)) rooms.push_back(info);
		}
		return rooms;
	},
	[](DistantRoomsPane* p, const std::vector<RsDistantRoomInfo>& rooms)
	{
		p->mRefreshing = false;
		p->applyRooms(rooms);
	});
}

void DistantRoomsPane::applyRooms(const std::vector<RsDistantRoomInfo>& rooms)
{
	std::set<RsDistantRoomId> listed;
	for(const RsDistantRoomInfo& info : rooms)
	{
		listed.insert(info.mRoomId);
		Entry& e = mRooms[info.mRoomId];
		if(!e.item)
		{
			e.item = new RSTreeWidgetItem(mCompareRole, TYPE_ROOM);
			e.item->setData(COLUMN_NAME, ROLE_ROOM_ID, QString::fromStdString(info.mRoomId.toStdString()));
			e.seenMessages = info.mMessageCount;	// history held before is not news
		}
		e.info = info;
		if(e.page) e.page->setInfo(info);

		QTreeWidgetItem* folder = (info.mClosed || info.mRemoved) ? mEndedFolder : mFolder;
		if(e.item->parent() != folder)
		{
			const bool current = mTree->currentItem() == e.item;
			if(e.item->parent()) e.item->parent()->removeChild(e.item);
			folder->addChild(e.item);
			if(current) mTree->setCurrentItem(e.item);
		}
		if(isShown(e) || e.seenMessages > info.mMessageCount) e.seenMessages = info.mMessageCount;
	}

	// Rooms left or closed: take them out of the map first, as deleting a
	// selected item makes the tree select another one at once.
	std::vector<Entry> gone;
	for(auto it = mRooms.begin(); it != mRooms.end(); )
		if(listed.count(it->first)) ++it;
		else
		{
			gone.push_back(it->second);
			it = mRooms.erase(it);
		}
	for(Entry& e : gone)
	{
		if(e.page)
		{
			if(mPages->currentWidget() == e.page) mPages->setCurrentWidget(folderPage());
			mPages->removeWidget(e.page);
			e.page->deleteLater();
		}
		delete e.item;
	}

	updateTexts();

	if(!mSelectWhenListed.isNull())
	{
		auto it = mRooms.find(mSelectWhenListed);
		if(it != mRooms.end())
		{
			mSelectWhenListed.clear();
			mTree->expandItem(it->second.item->parent());
			mTree->setCurrentItem(it->second.item);
		}
	}
}

void DistantRoomsPane::updateTexts()
{
	uint32_t total = 0, endedTotal = 0;
	for(auto& r : mRooms)
	{
		Entry& e = r.second;
		const uint32_t unread = e.info.mMessageCount > e.seenMessages ? e.info.mMessageCount - e.seenMessages : 0;
		(e.item->parent() == mEndedFolder ? endedTotal : total) += unread;

		const QString name = QString::fromUtf8(e.info.mName.c_str());
		e.item->setText(COLUMN_NAME, unread ? QString("%1 [%2]").arg(name).arg(unread) : name);
		e.item->setData(COLUMN_NAME, ROLE_SORT, name.toLower());
		QFont font = e.item->font(COLUMN_NAME);
		font.setBold(unread > 0);
		e.item->setFont(COLUMN_NAME, font);

		// The icons of the other chat rooms: greyed in the folder of the rooms that ended.
		const QIcon icon = FilesDefs::getIconFromQtResourcePath(
		                       unread ? ":/images/chat.png" : e.info.mPolicy.mPublic ? ":/icons/png/chats.png"
		                                                          : ":/icons/png/chats-private.png");
		e.item->setIcon(COLUMN_NAME, e.item->parent() == mEndedFolder
		                             ? QIcon(icon.pixmap(mTree->iconSize(), QIcon::Disabled)) : icon);

		// Nobody has a role in a public room.
		QStringList tip;
		if(!e.info.mPolicy.mPublic) tip << distantRoomRoleName(e.info.mOwnRole);
		const bool mesh = e.info.mPolicy.mRouting == RsDistantRoomRouting::MESH;
		if(e.info.mIsConductor) tip << tr("hosted here");
		else if(e.info.mRemoved) tip = QStringList(tr("Expelled"));
		else if(e.info.mClosed) tip = QStringList(tr("Closed by its owner"));
		else if(mesh && !e.info.mConductorReachable) tip << tr("no member connected");
		else if(mesh && e.info.mPresent) tip << tr("%1 of %2 members online").arg(e.info.mPresent).arg(e.info.mMemberCount);
		else if(!e.info.mConductorReachable) tip << tr("host not connected");
		e.item->setToolTip(COLUMN_NAME, tip.join(" - "));
	}

	const std::pair<QTreeWidgetItem*, std::pair<QString, uint32_t>> folders[] = {
	    { mFolder, { tr("Distant Subscribed"), total } }, { mEndedFolder, { tr("Distant"), endedTotal } } };
	for(const auto& f : folders)
	{
		const QString& name = f.second.first;
		const uint32_t unread = f.second.second;
		f.first->setText(COLUMN_NAME, unread ? QString("%1 [%2]").arg(name).arg(unread) : name);
		QFont font = f.first->font(COLUMN_NAME);
		font.setBold(unread > 0);
		f.first->setFont(COLUMN_NAME, font);
	}

	if(mUnread != total + endedTotal)
	{
		mUnread = total + endedTotal;
		emit unreadChanged(mUnread);
	}
}

DistantRoomWidget* DistantRoomsPane::pageOf(const RsDistantRoomId& id)
{
	auto it = mRooms.find(id);
	if(it == mRooms.end()) return nullptr;

	Entry& e = it->second;
	if(!e.page)
	{
		e.page = new DistantRoomWidget(id);
		mPages->addWidget(e.page);
		connect(e.page, SIGNAL(roomChanged()), this, SLOT(refresh()));
		e.page->setInfo(e.info);
	}
	return e.page;
}

bool DistantRoomsPane::showItem(QTreeWidgetItem* item)
{
	if(!mFolder || !item) return false;

	if(item->type() == TYPE_ROOM_FOLDER)
	{
		mPages->setCurrentWidget(folderPage());
		return true;
	}
	if(item->type() != TYPE_ROOM) return false;

	const RsDistantRoomId id = idOf(item);
	DistantRoomWidget* page = pageOf(id);
	if(!page)
	{
		mPages->setCurrentWidget(folderPage());
		return true;
	}
	mPages->setCurrentWidget(page);

	Entry& e = mRooms[id];
	e.seenMessages = e.info.mMessageCount;
	updateTexts();
	return true;
}

bool DistantRoomsPane::fillContextMenu(QTreeWidgetItem* item, QMenu& menu)
{
	if(!mFolder || !item) return false;
	if(item->type() != TYPE_ROOM_FOLDER && item->type() != TYPE_ROOM) return false;

	addCreateActions(menu);

	if(item->type() == TYPE_ROOM)
	{
		const RsDistantRoomId id = idOf(item);
		DistantRoomWidget* page = pageOf(id);
		if(page)
		{
			menu.addSeparator();
			if(distantRoomMayInvite(mRooms[id].info))
				menu.addAction(tr("Invite..."), page, SLOT(invite()));
			menu.addAction(tr("Leave this room"), page, SLOT(leave()));
		}
	}
	return true;
}

void DistantRoomsPane::addCreateActions(QMenu& menu)
{
	menu.addAction(tr("Create distant chat room"), this, SLOT(createRoom()));
	menu.addAction(tr("Join distant chat room"), this, SLOT(joinRoom()));
}

void DistantRoomsPane::selectWhenListed(const RsDistantRoomId& id)
{
	mSelectWhenListed = id;
	refresh();
}

void DistantRoomsPane::createRoom()
{
	CreateDistantRoomDialog dialog(qobject_cast<QWidget*>(parent()));
	if(dialog.exec() == QDialog::Accepted) selectWhenListed(dialog.roomId());
}

bool DistantRoomsPane::openLink(const RetroShareLink& link)
{
	if(!isActive()) return false;

	const RsDistantRoomId id(link.hash().toStdString());
	if(!id.isNull() && mRooms.count(id))
	{
		selectWhenListed(id);
		return true;
	}
	JoinDistantRoomDialog dialog(qobject_cast<QWidget*>(parent()), &link);
	if(dialog.exec() == QDialog::Accepted) selectWhenListed(dialog.roomId());
	return true;
}

void DistantRoomsPane::joinRoom()
{
	JoinDistantRoomDialog dialog(qobject_cast<QWidget*>(parent()));
	if(dialog.exec() == QDialog::Accepted) selectWhenListed(dialog.roomId());
}
