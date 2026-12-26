/*******************************************************************************
 * retroshare-gui/src/gui/chat/DistantRoomWidget.h                             *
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
#include <set>
#include <utility>
#include <vector>

#include <QList>
#include <QWidget>

#include "retroshare/rsdistantrooms.h"
#include "util/FontSizeHandler.h"

class LineEditClear;
class QAction;
class QLabel;
class QLineEdit;
class QMenu;
class QPushButton;
class QSplitter;
class QTextBrowser;
class QTimer;
class QTreeWidgetItem;
class RSTreeWidget;
class RSTreeWidgetItemCompareRole;

/**
 * One distant room in the Chats page: its messages, the member list and the
 * room actions. While the page is shown, the rooms revision is checked once a
 * second and the messages are read when it moved; the room details come from
 * the pane (setInfo()).
 */
class DistantRoomWidget : public QWidget
{
	Q_OBJECT

public:
	explicit DistantRoomWidget(const RsDistantRoomId& roomId, QWidget* parent = nullptr);
	~DistantRoomWidget() override;

	const RsDistantRoomId& roomId() const { return mRoomId; }
	void setInfo(const RsDistantRoomInfo& info);

signals:
	/// we left the room, or erased its history: the pane reads the rooms again
	void roomChanged();

public slots:
	void invite();
	void leave();
	void editSettings();
	void eraseHistory();

protected:
	void showEvent(QShowEvent* event) override;

private slots:
	void sendMessage();
	void fetchMessages();
	void memberContextMenu(const QPoint& pos);
	void memberDoubleClicked(QTreeWidgetItem* item, int column);
	void saveLayout();
	void sortChanged();
	void filterMembers();

private:
	void restoreLayout();
	void sortMembers();
	void updateMembers();
	bool memberOnline(const RsDistantRoomMember& m) const;
	void addPersonActions(QMenu& menu, const QList<RsGxsId>& ids);
	void updatePresence();
	void updateAvatars();
	QList<QTreeWidgetItem*> memberItems() const;
	void renderMessages();
	QString authorName(const RsDistantRoomMessage& msg) const;
	bool mayPost() const;
	bool linkColumnShown() const;
	void setMemberRole(const RsGxsId& id, RsDistantRoomRole role);
	void expelMember(const RsGxsId& id);

	RsDistantRoomId mRoomId;
	RsDistantRoomInfo mInfo;
	bool mHaveInfo;
	std::map<RsGxsId, std::string> mNames;	/// last seen, to draw the messages again on change only
	std::set<RsGxsId> mMuted;	/// their messages are not shown, until this page is closed

	std::vector<RsDistantRoomMessage> mMessages;	/// sorted by send time
	std::set<std::pair<RsGxsId, uint64_t> > mHave;	/// (author, counter) of mMessages
	std::map<RsGxsId, rstime_t> mLastActive;	/// last message, or return, of each member, in seconds
	std::map<RsGxsId, bool> mWasOnline;	/// presence last shown
	bool mPresenceKnown = false;		/// the members were shown once: a new one has just joined
	qint64 mPresenceShownMs = 0;
	rstime_t mLastRecvMs;
	bool mFetching;
	bool mFetchedOnce;
	uint64_t mFetchedRevision;	/// rooms revision read before the last fetch

	QLabel* mTitle;
	QLabel* mStatus;
	QPushButton* mInviteButton;
	QPushButton* mSettingsButton;
	QPushButton* mEraseButton;
	QPushButton* mLeaveButton;
	QTextBrowser* mHistory;
	LineEditClear* mFilter;
	RSTreeWidget* mMembers;
	QAction* mSortByName;
	QAction* mSortByActivity;
	QSplitter* mSplitter;
	RSTreeWidgetItemCompareRole* mCompareRole;
	QLineEdit* mInput;
	QPushButton* mSend;
	QTimer* mTimer;
	FontSizeHandler mFontSizeHandler;
};
