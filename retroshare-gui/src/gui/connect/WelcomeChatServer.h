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

	bool isBusy() const;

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
	bool addServerAsFriend(const std::string& invite, RsPeerId& serverId, QString& error);
	void serverAdded(const RsPeerId& serverId, const QString& message);

	QNetworkAccessManager *mManager;
	QPointer<QNetworkReply> mReply;
	QTimer mRequestTimer;
	bool mTimedOut;

	QTimer mRoomTimer;
	int mRoomChecks;
	RsPeerId mServerId;

	QString mStatus;
};

#endif // WELCOMECHATSERVER_H
