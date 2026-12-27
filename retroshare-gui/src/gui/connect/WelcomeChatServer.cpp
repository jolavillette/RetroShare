/*******************************************************************************
 * gui/connect/WelcomeChatServer.cpp                                           *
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

#include "WelcomeChatServer.h"

#include <QApplication>
#include <QDateTime>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLocale>
#include <QMessageBox>
#include <QNetworkAccessManager>
#include <QNetworkReply>
#include <QNetworkRequest>
#include <QPushButton>
#include <QUrl>

#include <algorithm>
#include <list>
#include <memory>
#include <vector>

#include "gui/chat/ChatDialog.h"
#include "gui/settings/rsharesettings.h"
#include "util/rsdebug.h"
#include "util/rsurl.h"

#include "retroshare/rschats.h"
#include "retroshare/rsevents.h"
#include "retroshare/rsidentity.h"
#include "retroshare/rsinit.h"
#include "retroshare/rspeers.h"

/* The Chatserver web API (https://github.com/zapek/Chatserver):
 *   POST <server>/v1/invitation  {"invite": "<short invite>"}
 *   200 {"serverInvite": "<short invite of the server>"}
 *   409 this profile was already submitted, 422 invalid or long invite. */

/* The only place that names the default server: nothing else depends on it
 * (its chat room is found by the server being in it, not by its name). */
static const char DEFAULT_SERVER_URL[] = "https://retroshare.ch";

static const char WELCOME_GROUP[] = "WelcomeChatServer";
static const char INVITATION_PATH[] = "/v1/invitation";
static const int REQUEST_TIMEOUT_MS = 20 * 1000;

/* The server shows up in the chat room list once it is connected and has
 * answered a lobby list request: look every 10 s for 15 min. */
static const int ROOM_CHECK_INTERVAL_MS = 10 * 1000;
static const int ROOM_CHECKS_MAX = 90;

WelcomeChatServer *WelcomeChatServer::instance()
{
	static WelcomeChatServer *sInstance = nullptr;

	if(!sInstance)
		sInstance = new WelcomeChatServer(qApp);

	return sInstance;
}

WelcomeChatServer::WelcomeChatServer(QObject *parent)
    : QObject(parent), mManager(nullptr), mTimedOut(false), mRoomChecks(0), mRoomId(0), mState(State::Idle), mJoinCount(0)
{
	mRequestTimer.setSingleShot(true);
	connect(&mRequestTimer, &QTimer::timeout, this, &WelcomeChatServer::requestTimedOut);

	mRoomTimer.setInterval(ROOM_CHECK_INTERVAL_MS);
	connect(&mRoomTimer, &QTimer::timeout, this, &WelcomeChatServer::lookForRoom);
}

QString WelcomeChatServer::defaultServerUrl()
{
	return QString::fromLatin1(DEFAULT_SERVER_URL);
}

QString WelcomeChatServer::serverUrl()
{
	const QString url = Settings->valueFromGroup(WELCOME_GROUP, "Url").toString().trimmed();

	return url.isEmpty() ? defaultServerUrl() : url;
}

void WelcomeChatServer::setServerUrl(const QString& url)
{
	/* Only an address the user chose is kept, so that a node left on the
	 * default follows a change of the default. */
	const QString chosen = url.trimmed();
	Settings->setValueToGroup(WELCOME_GROUP, "Url", chosen == defaultServerUrl() ? QString() : chosen);
}

QString WelcomeChatServer::serverHost(const QString& serverUrl)
{
	const QString host = QUrl(serverUrl).host();

	return host.isEmpty() ? serverUrl : host;
}

QString WelcomeChatServer::explanation(const QString& serverUrl)
{
	const QString host = serverHost(serverUrl);

	return tr("RetroShare will send your Retroshare ID to %1, a chat server run by a third party, "
	          "and add the server as a friend. Your Retroshare ID contains your IP address, and the "
	          "server sees it when it connects to you.").arg(host)
	        + "\n\n"
	        + tr("The server is only a temporary friend: it keeps its most recent guests and drops "
	             "the older ones. Make friends in its chat room before it drops you.");
}

void WelcomeChatServer::confirmAndJoin(QWidget *parent)
{
	WelcomeChatServer *self = instance();
	if(self->isBusy())
		return;

	const QString url = serverUrl();
	QMessageBox box(parent);
	box.setIcon(QMessageBox::Warning);
	box.setWindowTitle(tr("Welcome chat room"));
	box.setText(tr("Join the welcome chat room of %1?").arg(serverHost(url)));
	box.setInformativeText(explanation(url));
	QPushButton *joinButton = box.addButton(tr("Join"), QMessageBox::AcceptRole);
	box.addButton(QMessageBox::Cancel);
	box.setDefaultButton(joinButton);
	box.exec();

	if(box.clickedButton() == joinButton)
		self->join(url);
}

bool WelcomeChatServer::isBusy() const
{
	return !mReply.isNull();
}

RsPeerId WelcomeChatServer::serverId() const
{
	if(!mServerId.isNull())
		return mServerId;

	return RsPeerId(Settings->valueFromGroup(WELCOME_GROUP, "ServerId").toString().toStdString());
}

bool WelcomeChatServer::isServerFriend() const
{
	const RsPeerId id = serverId();
	return !id.isNull() && rsPeers->isFriend(id);
}

bool WelcomeChatServer::isServerConnected() const
{
	const RsPeerId id = serverId();
	return !id.isNull() && rsPeers->isOnline(id);
}

void WelcomeChatServer::findRoom()
{
	if(isBusy() || mRoomTimer.isActive() || mState == State::InRoom || !isServerFriend())
		return;

	startRoomSearch(serverId());
}

QString WelcomeChatServer::status() const
{
	if(!mStatus.isEmpty())
		return mStatus;

	const QDateTime joined = Settings->valueFromGroup(WELCOME_GROUP, "Joined").toDateTime();
	const RsPeerId serverId(Settings->valueFromGroup(WELCOME_GROUP, "ServerId").toString().toStdString());

	if(!joined.isValid() || serverId.isNull())
		return QString();

	const QString when = QLocale().toString(joined, QLocale::ShortFormat);

	if(rsPeers->isFriend(serverId))
		return tr("Joined on %1. The chat server is in your friend list.").arg(when);

	return tr("Joined on %1. The chat server is no longer in your friend list.").arg(when);
}

void WelcomeChatServer::setStatus(const QString& text)
{
	RsInfo() << "Welcome chat server: " << text.toStdString();

	mStatus = text;
	emit statusChanged(text);
}

void WelcomeChatServer::fail(const QString& text)
{
	mState = State::Failed;
	setStatus(text);
	QMessageBox::warning(QApplication::activeWindow(), tr("Welcome chat room"), text);
}

void WelcomeChatServer::join(const QString& serverUrl)
{
	if(isBusy())
		return;

	++mJoinCount;

	if(RsAccounts::isHiddenNode())
	{
		fail(tr("The welcome chat server cannot be joined from a Tor or I2P node."));
		return;
	}

	QString base = serverUrl.trimmed();
	while(base.endsWith('/'))
		base.chop(1);

	const QUrl url(base + INVITATION_PATH);
	if(!url.isValid() || url.host().isEmpty() || (url.scheme() != "https" && url.scheme() != "http"))
	{
		fail(tr("Invalid server address: %1").arg(serverUrl));
		return;
	}

	/* The server only reads the profile and the location from the invite:
	 * no local address and no address history. */
	std::string invite;
	if(!rsPeers->getShortInvite(invite, rsPeers->getOwnId(),
	                            RetroshareInviteFlags::CURRENT_EXTERNAL_IP |
	                            RetroshareInviteFlags::DNS |
	                            RetroshareInviteFlags::RADIX_FORMAT) || invite.empty())
	{
		fail(tr("Cannot create your Retroshare ID."));
		return;
	}

	if(!mManager)
		mManager = new QNetworkAccessManager(this);

	QJsonObject body;
	body.insert("invite", QString::fromStdString(invite));

	QNetworkRequest request(url);
	request.setHeader(QNetworkRequest::ContentTypeHeader, "application/json");
	request.setRawHeader("Accept", "application/json");
	request.setAttribute(QNetworkRequest::RedirectPolicyAttribute, QNetworkRequest::NoLessSafeRedirectPolicy);

	mTimedOut = false;
	mRoomTimer.stop();
	mState = State::Sending;
	mReply = mManager->post(request, QJsonDocument(body).toJson(QJsonDocument::Compact));
	connect(mReply.data(), &QNetworkReply::finished, this, &WelcomeChatServer::requestFinished);
	mRequestTimer.start(REQUEST_TIMEOUT_MS);

	setStatus(tr("Sending your Retroshare ID to %1...").arg(url.host()));
}

void WelcomeChatServer::requestTimedOut()
{
	if(mReply.isNull())
		return;

	mTimedOut = true;
	mReply->abort();	// finished() follows, with OperationCanceledError
}

void WelcomeChatServer::requestFinished()
{
	QNetworkReply *reply = qobject_cast<QNetworkReply*>(sender());
	if(!reply)
		return;

	reply->deleteLater();
	mRequestTimer.stop();
	mReply = nullptr;

	const QString host = reply->url().host();
	const int code = reply->attribute(QNetworkRequest::HttpStatusCodeAttribute).toInt();

	if(mTimedOut)
	{
		fail(tr("The chat server %1 did not answer within %2 seconds. Nothing was changed.")
		     .arg(host).arg(REQUEST_TIMEOUT_MS / 1000));
		return;
	}

	if(code == 200)
	{
		const QJsonObject answer = QJsonDocument::fromJson(reply->readAll()).object();
		const std::string serverInvite = answer.value("serverInvite").toString().trimmed().toStdString();

		RsPeerId serverId;
		QString error;
		if(serverInvite.empty())
		{
			fail(tr("The chat server %1 sent an answer RetroShare does not understand. Nothing was changed.").arg(host));
			return;
		}
		if(!addServerAsFriend(serverInvite, serverId, error))
		{
			fail(error);
			return;
		}

		Settings->setValueToGroup(WELCOME_GROUP, "ServerInvite", QString::fromStdString(serverInvite));
		serverAdded(serverId, tr("The chat server %1 is now your friend.").arg(host));
		return;
	}

	if(code == 409)
	{
		/* The server already knows this profile (this node, or another node of
		 * the same profile) and does not send its ID again: use the one kept
		 * from the last join, if any. */
		const RsPeerId keptId(Settings->valueFromGroup(WELCOME_GROUP, "ServerId").toString().toStdString());
		const std::string keptInvite = Settings->valueFromGroup(WELCOME_GROUP, "ServerInvite").toString().toStdString();

		if(!keptId.isNull() && rsPeers->isFriend(keptId))
		{
			serverAdded(keptId, tr("Your Retroshare ID is already registered on %1 and the chat server is already your friend.").arg(host));
			return;
		}

		RsPeerId serverId;
		QString error;
		if(!keptInvite.empty() && addServerAsFriend(keptInvite, serverId, error))
		{
			serverAdded(serverId, tr("Your Retroshare ID is already registered on %1. The chat server was added back as a friend.").arg(host));
			return;
		}

		fail(tr("Your Retroshare ID was already sent to %1, from this node or from another node of your profile, "
		        "and the server does not send its ID twice. It forgets its oldest guests after a while: try again later.").arg(host));
		return;
	}

	if(code == 422)
	{
		fail(tr("The chat server %1 refused your Retroshare ID. Nothing was changed.").arg(host));
		return;
	}

	if(code != 0)
	{
		fail(tr("The chat server %1 answered with an error (HTTP %2). Nothing was changed.").arg(host).arg(code));
		return;
	}

	fail(tr("Cannot reach the chat server %1: %2. Nothing was changed.").arg(host, reply->errorString()));
}

bool WelcomeChatServer::addServerAsFriend(const std::string& invite, RsPeerId& serverId, QString& error)
{
	RsPeerDetails details;
	uint32_t errorCode = 0;

	if(!rsPeers->parseShortInvite(invite, details, errorCode) || details.id.isNull() || details.gpg_id.isNull())
	{
		error = tr("The ID sent by the chat server is not valid (error %1). Nothing was changed.").arg(errorCode);
		return false;
	}

	if(details.id == rsPeers->getOwnId() || details.gpg_id == rsPeers->getGPGOwnId())
	{
		error = tr("The chat server sent back your own ID. Nothing was changed.");
		return false;
	}

	/* Same steps as ConnectFriendWizard::accept() for a short invite, with the
	 * default service permissions (no direct download, no push). */
	bool added;
	if(details.skip_pgp_signature_validation)
		added = rsPeers->addSslOnlyFriend(details.id, details.gpg_id, details);
	else
		added = rsPeers->addFriend(details.id, details.gpg_id, RS_NODE_PERM_DEFAULT);

	if(!added)
	{
		error = tr("Cannot add the chat server as a friend. Nothing was changed.");
		return false;
	}

	rsPeers->setServicePermissionFlags(details.gpg_id, RS_NODE_PERM_DEFAULT);

	if(!details.location.empty())
		rsPeers->setLocation(details.id, details.location);

	if(details.isHiddenNode)
		rsPeers->setHiddenNode(details.id, details.hiddenNodeAddress, details.hiddenNodePort);
	else
	{
		if(!details.extAddr.empty() && details.extPort)
			rsPeers->setExtAddress(details.id, details.extAddr, details.extPort);
		if(!details.localAddr.empty() && details.localPort)
			rsPeers->setLocalAddress(details.id, details.localAddr, details.localPort);
		if(!details.dyndns.empty())
			rsPeers->setDynDNS(details.id, details.dyndns);
		for(const std::string& ipr : details.ipAddressList)
			rsPeers->addPeerLocator(details.id, RsUrl(ipr.substr(0, ipr.find(' '))));
	}

	auto ev = std::make_shared<RsFriendListEvent>();
	ev->mEventCode = RsFriendListEventCode::NODE_ADDED;
	ev->mSslId = details.id;
	ev->mPgpId = details.gpg_id;
	rsEvents->postEvent(ev);

	serverId = details.id;
	return true;
}

void WelcomeChatServer::serverAdded(const RsPeerId& serverId, const QString& message)
{
	Settings->setValueToGroup(WELCOME_GROUP, "ServerId", QString::fromStdString(serverId.toStdString()));
	Settings->setValueToGroup(WELCOME_GROUP, "Joined", QDateTime::currentDateTime());

	setStatus(message + " " + tr("It should connect within a few minutes; RetroShare will then open its chat room."));

	startRoomSearch(serverId);
}

void WelcomeChatServer::startRoomSearch(const RsPeerId& serverId)
{
	mServerId = serverId;
	mRoomId = 0;
	mState = State::WaitingForRoom;
	mRoomChecks = 0;
	mRoomTimer.start();
	lookForRoom();
}

void WelcomeChatServer::lookForRoom()
{
	if(++mRoomChecks > ROOM_CHECKS_MAX)
	{
		mRoomTimer.stop();
		mState = State::NoRoom;
		setStatus(tr("The chat room of the server did not show up within %1 minutes. It will be in the "
		             "chat room list once the server is connected.")
		          .arg(ROOM_CHECKS_MAX * ROOM_CHECK_INTERVAL_MS / 60000));
		return;
	}

	std::vector<VisibleChatLobbyRecord> lobbies;
	rsChats->getListOfNearbyChatLobbies(lobbies);	// also asks the connected friends for theirs

	/* A friend only shows us its public rooms, and the private ones we were
	 * already in: any room the server shows and sits in is its welcome room. */
	for(const VisibleChatLobbyRecord& lobby : lobbies)
	{
		if(lobby.participating_friends.find(mServerId) == lobby.participating_friends.end())
			continue;

		const QString name = QString::fromUtf8(lobby.lobby_name.c_str());

		std::list<ChatLobbyId> subscribed;
		rsChats->getChatLobbyList(subscribed);
		for(ChatLobbyId id : subscribed)
			if(id == lobby.lobby_id)
			{
				mRoomTimer.stop();
				mRoomId = lobby.lobby_id;
				mState = State::InRoom;
				setStatus(tr("You are in the chat room \"%1\".").arg(name));
				return;
			}

		/* The default chat room identity if it still exists, else the first
		 * own one; a signed one if the room asks for it. A new profile's
		 * identity may not exist yet: try again at the next check. */
		std::vector<RsGxsId> signedIds, anonIds;
		rsIdentity->getOwnSignedIds(signedIds);
		rsIdentity->getOwnPseudonimousIds(anonIds);
		if(signedIds.empty() && anonIds.empty())
			return;

		RsGxsId gxsId;
		rsChats->getDefaultIdentityForChatLobby(gxsId);
		const bool defaultIsSigned = std::find(signedIds.begin(), signedIds.end(), gxsId) != signedIds.end();
		const bool defaultIsAnon = std::find(anonIds.begin(), anonIds.end(), gxsId) != anonIds.end();

		if(lobby.lobby_flags & RS_CHAT_LOBBY_FLAGS_PGP_SIGNED)
		{
			if(!defaultIsSigned)
			{
				if(signedIds.empty())
				{
					mRoomTimer.stop();
					mState = State::NoRoom;
					setStatus(tr("The chat room \"%1\" only accepts signed identities, and you have none.").arg(name));
					return;
				}
				gxsId = signedIds.front();
			}
		}
		else if(!defaultIsSigned && !defaultIsAnon)
			gxsId = signedIds.empty() ? anonIds.front() : signedIds.front();

		if(!rsChats->joinVisibleChatLobby(lobby.lobby_id, gxsId))
			return;

		rsChats->setLobbyAutoSubscribe(lobby.lobby_id, true);
		ChatDialog::chatFriend(ChatId(lobby.lobby_id), true);

		mRoomTimer.stop();
		mRoomId = lobby.lobby_id;
		mState = State::InRoom;
		setStatus(tr("You joined the chat room \"%1\". The server is only a temporary friend: make friends there.").arg(name));
		return;
	}
}
