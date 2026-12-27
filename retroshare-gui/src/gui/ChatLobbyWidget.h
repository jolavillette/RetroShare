/*******************************************************************************
 * gui/ChatLobbyWidget.h                                                       *
 *                                                                             *
 * Copyright (C) 2012 Retroshare Team <retroshare.project@gmail.com>           *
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

#include <retroshare-gui/RsAutoUpdatePage.h>

#include "ui_ChatLobbyWidget.h"

#include "chat/ChatLobbyUserNotify.h"
#include "gui/gxs/GxsIdChooser.h"
#include "util/FontSizeHandler.h"


#include <retroshare/rschats.h>

#include <QAbstractButton>
#include <QElapsedTimer>
#include <QTreeWidget>

#define IMAGE_CHATLOBBY			    ":/icons/png/chat-lobbies.png"

#define CHAT_LOBBY_PRIVACY_LEVEL_PUBLIC  1
#define CHAT_LOBBY_PRIVACY_LEVEL_PRIVATE 2

class RSTreeWidgetItemCompareRole;
class DistantRoomsPane;
class RetroShareLink;
class ChatTabWidget ;
class ChatDialog ;
class ChatLobbyDialog ;
class QTextBrowser ;

struct ChatLobbyInfoStruct
{
	QIcon default_icon ;
	ChatLobbyDialog *dialog ;
	time_t last_typing_event ;
};

class ChatLobbyWidget : public RsAutoUpdatePage
{
	Q_OBJECT

public:
	/** Default constructor */
	ChatLobbyWidget(QWidget *parent = 0, Qt::WindowFlags flags = Qt::WindowFlags());

	/** Default destructor */
	~ChatLobbyWidget();

	virtual QIcon iconPixmap() const override { return QIcon(IMAGE_CHATLOBBY) ; } //MainPage
	virtual QString pageName() const override { return tr("Chats") ; } //MainPage
	virtual QString helpText() const override { return ""; } //MainPage

	virtual UserNotify *createUserNotify(QObject *parent) override; //MainPage

	virtual void updateDisplay() override; //RsAutoUpdatePage

	void setCurrentChatPage(ChatLobbyDialog *) ;	// used by ChatLobbyDialog to raise.
	void addChatPage(ChatLobbyDialog *) ;
	void removeChatPage(ChatLobbyDialog *) ;
	bool showLobbyAnchor(ChatLobbyId id, QString anchor) ;
	/// Shows the distant room of the link, or asks to join it; false without the distant rooms.
	bool openDistantRoomLink(const RetroShareLink& link);

	uint unreadCount();

	// true while the page creates the dialog of an auto-subscribed room on its own initiative
	static bool creatingDialogInBackground() { return mCreatingDialogInBackground; }

signals:
	void unreadCountChanged(uint unreadCount);

protected slots:
	void dialogClose(ChatDialog*);
	void lobbyChanged();
	void lobbyTreeWidgetCustomPopupMenu(QPoint);
	void createChatLobby();
	void subscribeItem();
	void unsubscribeItem();
	void itemDoubleClicked(QTreeWidgetItem *item, int column);
	void updateCurrentLobby() ;
    void handleChatLobbyEvent(uint64_t lobby_id, RsChatLobbyEventCode event_type, const RsGxsId &gxs_id, const QString& str);
    void handleLobbyHistoryEvent(const RsChatLobbyEvent* ev);
    void readChatLobbyInvites();
	void showLobby(QTreeWidgetItem *lobby_item) ;
	void showBlankPage(ChatLobbyId id, bool subscribed = false, bool hostedElsewhere = false) ;
    void unsubscribeChatLobby(ChatLobbyId id) ;
    void createIdentityAndSubscribe();
    void subscribeChatLobbyAs() ;
    void updateTypingStatus(ChatLobbyId id) ;
	void resetLobbyTreeIcons() ;
	void updateMessageChanged(bool incoming, ChatLobbyId, QDateTime time, QString senderName, QString msg);
	void updatePeerEntering(ChatLobbyId);
	void updatePeerLeaving(ChatLobbyId);
	void autoSubscribeItem();
	void copyItemLink();

private slots:
	void filterColumnChanged(int);
	void filterItems(const QString &text);
	
    void setShowUserCountColumn(bool show);
    void setShowTopicColumn(bool show);

	void updateNotify(ChatLobbyId id, unsigned int count) ;
	void idChooserCurrentIndexChanged(int index);
	void createNextPendingLobbyDialog();

private:
	void autoSubscribeLobby(QTreeWidgetItem *item);
	void scheduleLobbyDialog(ChatLobbyId id);
    void subscribeChatLobby(ChatLobbyId id) ;
    void subscribeChatLobbyAtItem(QTreeWidgetItem *item) ;
    void joinWhenIdentityIsOurs(ChatLobbyId lobby_id, const RsGxsId& gxs_id);

	bool filterItem(QTreeWidgetItem *item, const QString &text, int filterColumn);

	void updateUnreadCounters();

	RSTreeWidgetItemCompareRole *compareRole;
	DistantRoomsPane *mDistantRooms;	/// the "Distant rooms" folder and pages
	QTreeWidgetItem *privateLobbyItem;
	QTreeWidgetItem *publicLobbyItem;
    QTreeWidgetItem *privateSubLobbyItem;
    QTreeWidgetItem *publicSubLobbyItem;
	QTreeWidgetItem *getTreeWidgetItem(ChatLobbyId);

	ChatTabWidget *tabWidget ;

	std::map<ChatLobbyId,ChatLobbyInfoStruct> _lobby_infos ;

	std::map<ChatLobbyId,unsigned int> _unread_counts ;	// unread messages per room, for the tree counters

	std::map<QTreeWidgetItem*,time_t> _icon_changed_map ;

    bool m_bProcessSettings;
    void processSettings(bool bLoad);

    /** Defines the actions for the header context menu */
    QAction* showUserCountAct;
	QAction* showTopicAct;
	int getNumColVisible();

	ChatLobbyUserNotify* myChatLobbyUserNotify; // local copy that avoids dynamic casts

	QAbstractButton* myInviteYesButton;
	GxsIdChooser* myInviteIdChooser;

	FontSizeHandler mFontSizeHandler;

	// lobbyChanged() refreshes the list at most once per LIST_REFRESH_MIN_INTERVAL_MS
	QElapsedTimer mLastListRefresh;
	bool mListRefreshPending = false;

	/* UI - from Designer */
	Ui::ChatLobbyWidget ui;

    RsEventsHandlerId_t mEventHandlerId;

	// subscribed rooms waiting for their dialog, created one per pass of the event loop
	std::list<ChatLobbyId> mPendingLobbyDialogs ;
	static bool mCreatingDialogInBackground ;
};

