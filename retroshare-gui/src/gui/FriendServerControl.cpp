/*******************************************************************************
 * gui/FriendServer.cpp                                                        *
 *                                                                             *
 * Copyright (c) 2021 Retroshare Team  <retroshare.project@gmail.com>          *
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

#include <QPointer>
#include <QTimer>
#include <QMovie>
#include <QMessageBox>
#include <QTcpSocket>
#include <QMenu>

#include "retroshare/rsfriendserver.h"
#include "retroshare/rstor.h"

#include "util/qtthreadsutils.h"
#include "util/misc.h"
#include "gui/common/FilesDefs.h"

#include "FriendServerControl.h"

#include <iostream>

#define ICON_STATUS_UNKNOWN ":/images/ledoff1.png"
#define ICON_STATUS_OK      ":/images/ledon1.png"

#define NAME_COLUMN 0
#define NODE_COLUMN 1
#define ADDR_COLUMN 2
#define STAT_COLUMN 3

/** Constructor */
FriendServerControl::FriendServerControl(QWidget *parent)
    : MainPage(parent)
{
    /* Invoke the Qt Designer generated object setup routine */
    setupUi(this);

    mCurrentlyCheckingServerAddress = false;
    mServerReachable = -1;

    mConnectionCheckTimer = nullptr;
    mCheckingServerMovie = nullptr;
    mEventHandlerId_fs = 0;
    mEventHandlerId_peer = 0;

    if(!rsFriendServer)
    {
        // No friend server client on this node: everything is shown greyed, except the line that says why.
        for(QWidget *w: findChildren<QWidget*>(QString(),Qt::FindDirectChildrenOnly))
            w->setEnabled(false);

        label_4->hide();
        passphrase_LE->hide();

        QLabel *notice = new QLabel(tr("The friend server finds friends for you through Tor. Only Tor nodes can use it: the profiles created "
                                       "as Tor nodes, with the Tor that RetroShare starts itself. This node is not one of them."));
        notice->setWordWrap(true);
        verticalLayout->insertWidget(0,notice);
        return;
    }

    int H = QFontMetricsF(torServerAddress_LE->font()).height();

    QString help_str = tr("\
                          <h1><img width=\"%1\" src=\":/icons/help_64.png\">&nbsp;&nbsp;Friend Server</h1>                           \
                          <p>This configuration panel allows you to specify the onion address of a                                   \
                            friend server. Retroshare will talk to that server anonymously through Tor                               \
                            and use it to acquire a fixed number of friends.</p>                                                     \
                          <p>The friend server will continue supplying new friends until that number is reached                      \
                            in particular if you add your own friends manually, the friend server may become useless                 \
                            and you will save bandwidth disabling it. When disabling it, you will keep existing friends.</p>                                                            \
                          <p>The friend server only knows your peer ID and profile public key. It doesn't know your IP address.</p>  \
                          "
                          ).arg(QString::number(2*H), QString::number(2*H)) ;

    registerHelpButton(helpButton,help_str,"Friend Server") ;

    mConnectionCheckTimer = new QTimer;

    whileBlocking(autoAccept_CB)->setChecked(rsFriendServer->autoAddFriends());

    // Init values

    whileBlocking(torServerFriendsToRequest_SB)->setValue(rsFriendServer->friendsToRequest());

    // Connect slignals/slots

    QObject::connect(startStop_PB,SIGNAL(clicked()),this,SLOT(onStartStopClick()));
    QObject::connect(torServerFriendsToRequest_SB,SIGNAL(valueChanged(int)),this,SLOT(onNbFriendsToRequestsChanged(int)));
    QObject::connect(torServerAddress_LE,SIGNAL(textEdited(const QString&)),this,SLOT(onOnionAddressEdit(const QString&)));
    QObject::connect(torServerPort_SB,SIGNAL(valueChanged(int)),this,SLOT(onOnionPortEdit(int)));
    QObject::connect(autoAccept_CB,SIGNAL(toggled(bool)),this,SLOT(onAutoAddFriends(bool)));

    QObject::connect(mConnectionCheckTimer,SIGNAL(timeout()),this,SLOT(checkServerAddress()));
    QObject::connect(status_TW, SIGNAL(customContextMenuRequested(QPoint)), this, SLOT(launchStatusContextMenu(QPoint)));

    mCheckingServerMovie = new QMovie(":/images/loader/circleball-16.gif");

    // Do not block signal for these two, since we want to trigger a test to initialise the online status.
    torServerAddress_LE->setText(QString::fromStdString(rsFriendServer->friendsServerAddress().c_str()));
    torServerPort_SB->setValue(rsFriendServer->friendsServerPort());

    // The client may already run: started at login, by default or because it was on when RetroShare stopped.
    serverStatusCheckResult_LB->setPixmap(QPixmap(ICON_STATUS_UNKNOWN));
    updateState();

    makeFriend_ACT             = new QAction(tr("Make friend"));			// makes SSL-only friend with the peer

    QObject::connect(makeFriend_ACT,SIGNAL(triggered()),this,SLOT(makeFriend()));

    mEventHandlerId_fs = 0;

    rsEvents->registerEventsHandler( [this](std::shared_ptr<const RsEvent> event)
    {
        RsQThreadUtils::postToObject([=](){ handleEvent_main_thread(event); }, this );
    }, mEventHandlerId_fs, RsEventType::FRIEND_SERVER );

    mEventHandlerId_peer = 0;

    rsEvents->registerEventsHandler( [this](std::shared_ptr<const RsEvent> event)
    {
        RsQThreadUtils::postToObject([=](){ handleEvent_main_thread(event); }, this );
    }, mEventHandlerId_peer, RsEventType::FRIEND_LIST );

    updateContactsStatus();	// the nodes received before this panel was opened
}

void FriendServerControl::onAutoAddFriends(bool b)
{
    rsFriendServer->setAutoAddFriends(b);
}
void FriendServerControl::handleEvent_main_thread(std::shared_ptr<const RsEvent> event)
{
    {
        const RsFriendServerEvent *fe = dynamic_cast<const RsFriendServerEvent*>(event.get());

        if(fe)
            switch(fe->mFriendServerEventType)
            {
            case RsFriendServerEventCode::PEER_INFO_CHANGED: updateContactsStatus();
                updateState();
                break;

            case RsFriendServerEventCode::FRIEND_SERVER_STATUS_CHANGED: updateFriendServerStatusIcon(fe->mFriendServerStatus == RsFriendServerStatus::ONLINE);
                break;

            default:
            case RsFriendServerEventCode::UNKNOWN: break;
            }
    }

    {
        const RsFriendListEvent *pe = dynamic_cast<const RsFriendListEvent*>(event.get());

        if(pe)
            switch(pe->mEventCode)
            {
            case RsFriendListEventCode::NODE_ADDED:
            case RsFriendListEventCode::NODE_REMOVED:
            case RsFriendListEventCode::NODE_CONNECTED: updateContactsStatus();
                break;

            default: ;
            }
    }
}

FriendServerControl::~FriendServerControl()
{
    delete mCheckingServerMovie;
    delete mConnectionCheckTimer;

    if(mEventHandlerId_fs)
        rsEvents->unregisterEventsHandler(mEventHandlerId_fs);
    if(mEventHandlerId_peer)
        rsEvents->unregisterEventsHandler(mEventHandlerId_peer);
}

void FriendServerControl::launchStatusContextMenu(QPoint /* p */)
{
    RsPeerId peer_id = getCurrentPeer();

    RsPeerDetails det;
    if(rsPeers->getPeerDetails(peer_id,det) && det.accept_connection)
        return;

    QMenu contextMnu(this);
    contextMnu.addAction(makeFriend_ACT);

    contextMnu.exec(QCursor::pos());
}
void FriendServerControl::onStartStopClick()
{
    if(rsFriendServer->isEnabled())
    {
        rsFriendServer->stopServer();
        updateState();
        return;
    }

    if(!addressLooksValid())
    {
        QMessageBox::information(nullptr,tr("Friend server"),tr("Paste the address of the friend server first, in the form address.onion:port."));
        return;
    }

    // The answers of the server are encrypted to the profile key. The client already has the passphrase typed
    // at login; the field is shown only when RetroShare logged in by itself (autologin).
    if(!passphrase_LE->text().isEmpty())
        rsFriendServer->setProfilePassphrase(passphrase_LE->text().toStdString());
    else if(!rsFriendServer->hasProfilePassphrase())
    {
        QMessageBox::critical(nullptr,tr("Missing profile passphrase."),tr("Your profile passphrase is missing. Please enter it in the field below before starting."));
        return;
    }
    passphrase_LE->clear();

    rsFriendServer->setServerAddress(torServerAddress_LE->text().trimmed().toStdString(),torServerPort_SB->value());
    rsFriendServer->startServer();
    mServerReachable = -1;
    updateState();
}
void FriendServerControl::onOnionPortEdit(int)
{
    // Setup timer to auto-check the friend server address

    mConnectionCheckTimer->stop();
    mConnectionCheckTimer->setSingleShot(true);
    mConnectionCheckTimer->setInterval(5000); // check in 5 secs unless something is changed in the mean time.

    mConnectionCheckTimer->start();

    if(mCheckingServerMovie->fileName() != QString(":/images/loader/circleball-16.gif" ))
    {
        mCheckingServerMovie->setFileName(":/images/loader/circleball-16.gif");
        mCheckingServerMovie->start();
    }
}

void FriendServerControl::onOnionAddressEdit(const QString& text)
{
    // A pasted "address.onion:port" fills both fields.
    int colon = text.lastIndexOf(':');

    if(colon > 0)
    {
        bool ok = false;
        int port = text.mid(colon+1).trimmed().toInt(&ok);

        if(ok && port > 1024 && port < 65536)
        {
            whileBlocking(torServerPort_SB)->setValue(port);
            whileBlocking(torServerAddress_LE)->setText(text.left(colon).trimmed());
        }
    }

    // Check the address 2 s after the last change. No waiting here for a check in progress: this is the GUI
    // thread; a check in progress starts the timer again when it ends.
    mConnectionCheckTimer->setSingleShot(true);
    mConnectionCheckTimer->setInterval(2000);
    mConnectionCheckTimer->start();

    updateState();
}

bool FriendServerControl::addressLooksValid() const
{
    QString a = torServerAddress_LE->text().trimmed();
    return a.length() == 62 && a.endsWith(".onion");
}

void FriendServerControl::checkServerAddress()
{
    if(mCurrentlyCheckingServerAddress)
    {
        mConnectionCheckTimer->start();
        return;
    }
    if(!addressLooksValid())
    {
        updateState();
        return;
    }

    mCurrentlyCheckingServerAddress = true;

    serverStatusCheckResult_LB->setMovie(mCheckingServerMovie);
    serverStatusCheckResult_LB->setToolTip(tr("Trying to contact friend server\nThis may take up to 1 min.")) ;
    mCheckingServerMovie->setFileName(":/images/loader/circleball-16.gif");
    mCheckingServerMovie->start();

    // Read the fields here, in the GUI thread.
    const auto port = torServerPort_SB->value();
    const auto addr = torServerAddress_LE->text().trimmed().toStdString();

    // The Preferences window may be closed before the answer: the answer goes to the application, which then
    // looks whether the panel still exists.
    QPointer<FriendServerControl> panel(this);

    RsThread::async( [addr,port,panel]()
    {
        // Through Tor the first circuit to a hidden service may take long.
        bool succeed = rsFriendServer->checkServerAddress(addr,port,30000);

        RsQThreadUtils::postToObject( [addr,port,succeed,panel]()
        {
            if(succeed)
                rsFriendServer->setServerAddress(addr,port);

            if(!panel)
                return;

            panel->mCheckingServerMovie->stop();
            panel->updateFriendServerStatusIcon(succeed);
            panel->mCurrentlyCheckingServerAddress = false;

        });
    });
}

void FriendServerControl::onNbFriendsToRequestsChanged(int n)
{
    rsFriendServer->setFriendsToRequest(n);
}

void FriendServerControl::updateFriendServerStatusIcon(bool ok)
{
    // Only the status: a server out of reach once (common through Tor) must not stop the client, which tries
    // again by itself.
    mServerReachable = ok? 1 : 0;

    if(ok)
    {
        serverStatusCheckResult_LB->setToolTip(tr("Friend server is currently reachable.")) ;
        serverStatusCheckResult_LB->setPixmap(QPixmap(ICON_STATUS_OK));
    }
    else
    {
        serverStatusCheckResult_LB->setToolTip(tr("The friend server cannot be reached for now.")) ;
        serverStatusCheckResult_LB->setPixmap(QPixmap(ICON_STATUS_UNKNOWN));
    }
    updateState();
}

void FriendServerControl::updateState()
{
    const bool on = rsFriendServer->isEnabled();

    startStop_PB->setText(on? tr("Stop") : tr("Start"));
    startStop_PB->setEnabled(on || addressLooksValid());

    // The passphrase is asked only when the client lacks it (RetroShare logged in by itself).
    const bool need_passphrase = !rsFriendServer->hasProfilePassphrase();
    label_4->setVisible(need_passphrase);
    passphrase_LE->setVisible(need_passphrase);

    QString s;

    if(!on)
        s = addressLooksValid()? tr("Stopped. Press Start to receive friends from this server.")
                               : tr("Paste the address of the friend server (address.onion:port), then press Start.");
    else
    {
        size_t n = rsFriendServer->getPeersInfo().size();

        if(mServerReachable == 0)
            s = tr("Running. The server cannot be reached for now; RetroShare tries again by itself.");
        else if(n == 0)
            s = tr("Running. Waiting for the answer of the server (it can take a minute through Tor).");
        else
            s = tr("Running. %1 nodes received from the server.").arg(n);
    }
    state_LB->setText(s);
}

void FriendServerControl::updateContactsStatus()
{
    std::map<RsPeerId,RsFriendServer::RsFsPeerInfo> pinfo = rsFriendServer->getPeersInfo();

    status_TW->clear();
    int row = 0;
    status_TW->setRowCount(pinfo.size());
    status_TW->setColumnCount(4);

    status_TW->setHorizontalHeaderItem(NAME_COLUMN,new QTableWidgetItem(QObject::tr("Name")));
    status_TW->setHorizontalHeaderItem(NODE_COLUMN,new QTableWidgetItem(QObject::tr("Node")));
    status_TW->setHorizontalHeaderItem(ADDR_COLUMN,new QTableWidgetItem(QObject::tr("Address")));
    status_TW->setHorizontalHeaderItem(STAT_COLUMN,new QTableWidgetItem(QObject::tr("Status")));

    for(auto it:pinfo)
    {
        uint32_t err_code=0;
        RsPeerDetails details;

        rsPeers->parseShortInvite(it.second.mInvite,details,err_code);

        status_TW->setItem(row,NAME_COLUMN,new QTableWidgetItem(QString::fromStdString(details.name)));
        status_TW->setItem(row,NODE_COLUMN,new QTableWidgetItem(QString::fromStdString(details.id.toStdString())));
        status_TW->setItem(row,ADDR_COLUMN,new QTableWidgetItem(QString::fromStdString(details.hiddenNodeAddress)+":"+QString::number(details.hiddenNodePort)));

        QString status_string;
        if(details.accept_connection)
            status_string += QString("Friend");
        else
            status_string += QString("Not friend");

        status_string += QString(" / ");

        switch(it.second.mPeerLevel)
        {
        case RsFriendServer::PeerFriendshipLevel::NO_KEY:   status_string += "Doesn't have my key" ; break;
        case RsFriendServer::PeerFriendshipLevel::HAS_KEY:  status_string += "Has my key" ; break;
        case RsFriendServer::PeerFriendshipLevel::HAS_ACCEPTED_KEY:  status_string += "Has friended me" ; break;
        default:
        case RsFriendServer::PeerFriendshipLevel::UNKNOWN:  status_string += "Unkn" ; break;
        }

        status_TW->setItem(row,STAT_COLUMN,new QTableWidgetItem(status_string));

        row++;
    }
}

RsPeerId FriendServerControl::getCurrentPeer()
{
    QTableWidgetItem *item = status_TW->currentItem();

    if(!item)
        return RsPeerId();

    return RsPeerId(status_TW->item(item->row(),NODE_COLUMN)->text().toStdString());
}
void FriendServerControl::makeFriend()
{
    RsPeerId peer_id = getCurrentPeer();

    rsFriendServer->allowPeer(peer_id);
}






