/*******************************************************************************
 * gui/connect/WelcomeChatServer.h                                             *
 *                                                                             *
 * Copyright (c) 2026 Retroshare Team <retroshare.project@gmail.com>           *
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

#ifndef WELCOMECHATSERVER_H
#define WELCOMECHATSERVER_H

#include <QObject>
#include <QPointer>
#include <QTimer>

#include <string>

#include "retroshare/rschats.h"
#include "retroshare/rstypes.h"

class QNetworkAccessManager;
class QNetworkReply;
class QWidget;

/**
 * Joins a welcome chat server: a RetroShare node run by a third party (the
 * "Chatserver" program, https://github.com/zapek/Chatserver, runs one at
 * https://retroshare.ch) that befriends whoever submits a Retroshare ID and
 * sits in a public chat room where newcomers can meet people.
 *
 * One click sends one request: our short invite is POSTed to the server's web
 * API, the server's own short invite comes back and is added as an SSL-only
 * friend; then, once the server is connected, the chat room it sits in
 * is joined. Nothing is ever sent without the user asking for it.
 */
class WelcomeChatServer : public QObject
{
	Q_OBJECT

public:
	static WelcomeChatServer *instance();

	static QString defaultServerUrl();
	static QString serverUrl();
	static void setServerUrl(const QString& url);

	/** The host name of the server, for the texts. */
	static QString serverHost(const QString& serverUrl);

	/** What is sent to whom, and why the server is only a temporary friend. */
	static QString explanation(const QString& serverUrl);

	/** Shows the security warning for the server of the settings and, when the
	 *  user accepts, joins it. */
	static void confirmAndJoin(QWidget *parent);

	enum class State
	{
		Idle,           // nothing done in this session
		Sending,        // waiting for the answer of the server
		Failed,         // the last join failed; status() says why
		WaitingForRoom, // the server is a friend; its chat room is not joined yet
		InRoom,         // in the chat room of the server
		NoRoom          // the chat room did not show up, or cannot be joined
	};

	bool isBusy() const;
	State state() const { return mState; }

	/** How many joins were started in this session, failed ones included. */
	int joinCount() const { return mJoinCount; }

	/** The server of the current join, else of the last one. */
	RsPeerId serverId() const;
	bool isServerFriend() const;
	bool isServerConnected() const;

	/** The chat room of the server, once joined. */
	ChatLobbyId roomId() const { return mRoomId; }

	/** Looks again for the chat room of the server of the last join, as after
	 *  a join, when the server is still a friend (a later session). Nothing is
	 *  sent to the web API. */
	void findRoom();

	/** Sends our Retroshare ID to the server at @p serverUrl, adds the
	 *  server as a friend and then joins its chat room. */
	void join(const QString& serverUrl);

	/** The state to show in the settings: the progress of the current join,
	 *  or else what is known of the last one. */
	QString status() const;

signals:
	void statusChanged(const QString& text);

private slots:
	void requestFinished();
	void requestTimedOut();
	void lookForRoom();

private:
	explicit WelcomeChatServer(QObject *parent);

	void setStatus(const QString& text);
	void fail(const QString& text);
	void startRoomSearch(const RsPeerId& serverId);
	bool addServerAsFriend(const std::string& invite, RsPeerId& serverId, QString& error);
	void serverAdded(const RsPeerId& serverId, const QString& message);

	QNetworkAccessManager *mManager;
	QPointer<QNetworkReply> mReply;
	QTimer mRequestTimer;
	bool mTimedOut;

	QTimer mRoomTimer;
	int mRoomChecks;
	RsPeerId mServerId;
	ChatLobbyId mRoomId;

	State mState;
	int mJoinCount;
	QString mStatus;
};

#endif // WELCOMECHATSERVER_H
