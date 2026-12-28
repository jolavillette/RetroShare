/*******************************************************************************
 * retroshare-gui/src/gui/chat/DistantRoomsPane.h                              *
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

#include <map>
#include <vector>

#include <QElapsedTimer>
#include <QObject>

#include "retroshare/rsdistantrooms.h"

class QMenu;
class QStackedWidget;
class QTimer;
class QTreeWidget;
class QTreeWidgetItem;
class QWidget;
class RSTreeWidgetItemCompareRole;
class DistantRoomWidget;
class RetroShareLink;

/**
 * The distant rooms in the Chats page: a folder of the room tree, one page per
 * room in the page stack, and the create, join and invite actions. Every 2 s
 * the rooms revision is checked without waiting; the rooms are read again off
 * the GUI thread when it moved, and every minute while the tree is shown.
 */
class DistantRoomsPane : public QObject
{
	Q_OBJECT

public:
	/// Tree item types; the chat lobby items use 0 and 1.
	enum { TYPE_ROOM_FOLDER = 1000, TYPE_ROOM = 1001 };

	DistantRoomsPane( QTreeWidget* tree, QStackedWidget* pages,
	                  RSTreeWidgetItemCompareRole* compareRole, QWidget* parent );

	/// Shows the page of item; false if item is not one of ours.
	bool showItem(QTreeWidgetItem* item);
	/// Shows the room of a public room link, or asks to join it.
	bool openLink(const RetroShareLink& link);
	/// Adds the actions of item to menu, nothing if item is not one of ours.
	void fillContextMenu(QTreeWidgetItem* item, QMenu& menu);
	/// Adds the create and join actions to menu.
	void addCreateActions(QMenu& menu);
	/// False when the core has no distant rooms service: the pane shows nothing.
	bool isActive() const { return mFolder != nullptr; }
	/// Unread lines of every room, as the folders show them.
	unsigned int unreadCount() const { return mUnread; }

signals:
	void unreadChanged(unsigned int count);

public slots:
	void createRoom();
	void joinRoom();
	void refresh();

private slots:
	void tick();

private:
	struct Entry
	{
		QTreeWidgetItem* item = nullptr;
		DistantRoomWidget* page = nullptr;
		RsDistantRoomInfo info;
		uint32_t seenMessages = 0;	/// message count when the page was last shown
	};

	void applyRooms(const std::vector<RsDistantRoomInfo>& rooms);
	void updateTexts();
	DistantRoomWidget* pageOf(const RsDistantRoomId& id);
	QWidget* folderPage();
	bool isShown(const Entry& e) const;
	void selectWhenListed(const RsDistantRoomId& id);
	static RsDistantRoomId idOf(QTreeWidgetItem* item);

	QTreeWidget* mTree;
	QStackedWidget* mPages;
	RSTreeWidgetItemCompareRole* mCompareRole;
	QTreeWidgetItem* mFolder;	/// the rooms we are in
	QTreeWidgetItem* mEndedFolder;	/// rooms closed by their owner or that expelled us
	QWidget* mFolderPage;
	QTimer* mTimer;
	QElapsedTimer mSinceRefresh;
	bool mRefreshing;
	uint64_t mRevision;	/// rooms revision read before the last refresh
	std::map<RsDistantRoomId, Entry> mRooms;
	RsDistantRoomId mSelectWhenListed;
	unsigned int mUnread = 0;
};
