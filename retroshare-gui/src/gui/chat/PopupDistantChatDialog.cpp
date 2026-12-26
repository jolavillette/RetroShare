/*******************************************************************************
 * retroshare-gui/src/gui/chat/PopupDistantChatDialog.cpp                      *
 *                                                                             *
 * LibResAPI: API for local socket server                                      *
 *                                                                             *
 * Copyright (C) 2013, Cyril Soler <csoler@users.sourceforge.net>              *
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

#include <QTimer>
#include <QCloseEvent>
#include <QMessageBox>
#include <QPointer>

#include <unistd.h>

#include "gui/common/FilesDefs.h"
#include "util/qtthreadsutils.h"
#include <retroshare/rsstatus.h>
#include <retroshare/rspeers.h>
#include <retroshare/rsidentity.h>

#include <retroshare-gui/RsAutoUpdatePage.h>

#include "PopupDistantChatDialog.h"

#define IMAGE_RED_LED ":/icons/bullet_red_128.png"
#define IMAGE_YEL_LED ":/icons/bullet_yellow_128.png"
#define IMAGE_GRN_LED ":/icons/bullet_green_128.png"
#define IMAGE_GRY_LED ":/icons/bullet_grey_128.png"

// Peer identity not loaded yet: checkPeerIdentity() looks for it every PEER_ID_CHECK_INTERVAL_MS, at most PEER_ID_CHECK_COUNT times
#define PEER_ID_CHECK_INTERVAL_MS 2000
#define PEER_ID_CHECK_COUNT       30

PopupDistantChatDialog::~PopupDistantChatDialog() 
{ 
    rsEvents->unregisterEventsHandler(mEventHandlerId);

    if(mIdentityEventHandlerId)
        rsEvents->unregisterEventsHandler(mIdentityEventHandlerId);
}

PopupDistantChatDialog::PopupDistantChatDialog(const DistantChatPeerId& tunnel_id,QWidget *parent, Qt::WindowFlags flags)
	: PopupChatDialog(parent,flags)
{
    _tunnel_id = tunnel_id ;
    
	_status_label = new QToolButton ;
	_status_label->setAutoRaise(true);
	_status_label->setIconSize(QSize(24,24));

	_remotely_closed = false ;

	_restart_button = new QToolButton ;
	_restart_button->setText(tr("Restart")) ;
	_restart_button->setToolTip(tr("Start the conversation again, with the same identities")) ;
	_restart_button->setVisible(false) ;
	connect(_restart_button, SIGNAL(clicked()), this, SLOT(restartConversation())) ;

    mEventHandlerId = 0;
    rsEvents->registerEventsHandler( [this](std::shared_ptr<const RsEvent> event)
    {
        RsQThreadUtils::postToObject([=](){ handleEvent_main_thread(event); }, this );
    }, mEventHandlerId, RsEventType::CHAT_SERVICE );

    getChatWidget()->addTopBarWidget(_status_label) ;
    getChatWidget()->addTopBarWidget(_restart_button) ;

    // Direct connection: the tunnel must be asked for before the message reaches the core.
    connect(getChatWidget(), SIGNAL(aboutToSendMessage(ChatWidget*)), this, SLOT(restartIfClosed())) ;
}

void PopupDistantChatDialog::init(const ChatId &chat_id, const QString &/*title*/)
{
    if (!chat_id.isDistantChatId())
        return;

    _tunnel_id = chat_id.toDistantChatId();
    DistantChatPeerInfo tinfo;
    
    if(!rsChats->getDistantChatStatus(_tunnel_id,tinfo))
        return ;

    _to_id = tinfo.to_id ;
    _own_id = tinfo.own_id ;

    RsIdentityDetails iddetails ;
    
    if(rsIdentity->getIdDetails(tinfo.to_id,iddetails))
	    PopupChatDialog::init(chat_id, QString::fromUtf8(iddetails.mNickname.c_str())) ;
    else
    {
	    PopupChatDialog::init(chat_id, QString::fromStdString(tinfo.to_id.toStdString())) ;
	    waitForPeerIdentity(tinfo.to_id) ;
    }

    // Do not use setOwnId, because we don't want the user to change the GXS avatar from the chat window
    // it will not be transmitted.

    ui.ownAvatarWidget->setOwnId() ;			// sets the flag
    ui.ownAvatarWidget->setId(chat_id) ;	// sets the actual Id

    _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_GRY_LED));

    switch(tinfo.status)
    {
    case RS_DISTANT_CHAT_STATUS_CAN_TALK:
        _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_GRN_LED));
        {
            auto msg = tr("End-to-end encrypted conversation established");
            _status_label->setToolTip(msg);
            getChatWidget()->updateStatusString("%1", msg, true);
        }
        getChatWidget()->unblockSending();
        setPeerStatus(RsStatusValue::RS_STATUS_ONLINE);
        break;

    case RS_DISTANT_CHAT_STATUS_REMOTELY_CLOSED:
        showRemotelyClosed(false);
        break;

    case RS_DISTANT_CHAT_STATUS_TUNNEL_DN:
        _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_YEL_LED));
        {
            auto msg = tr("Tunnel is being established. Please wait...");
            _status_label->setToolTip(msg);
            getChatWidget()->updateStatusString("%1", msg, true);
        }
        getChatWidget()->blockSending(tr( "Can't send message immediately, "
                          "because there is no tunnel "
                          "available." ));
        setPeerStatus(RsStatusValue::RS_STATUS_OFFLINE);
        break;

    default:
    case RS_DISTANT_CHAT_STATUS_UNKNOWN:
        {
            auto msg = tr("Remote status unknown.");
            _status_label->setToolTip(msg);
            getChatWidget()->updateStatusString("%1", msg, true);
        }
        getChatWidget()->blockSending(tr( "Can't send message immediately, "
                          "because there is no tunnel "
                          "available." ));
        setPeerStatus(RsStatusValue::RS_STATUS_OFFLINE);
        break;
    }
}

void PopupDistantChatDialog::handleEvent_main_thread(std::shared_ptr<const RsEvent> e)
{
    // Receipts for the messages sent from this window: delivered (tunnel acknowledgement) or read (the peer allows it)
    auto rev = dynamic_cast<const RsChatReceiptEvent*>(e.get());

    if(rev)
    {
        if(rev->mChatId.isDistantChatId() && rev->mChatId.toDistantChatId() == _tunnel_id)
            for(const RsChatMsgRef& ref: rev->mMsgs)
                getChatWidget()->setMessageReceipt(ref, rev->mKind);
        return;
    }

    auto ev = dynamic_cast<const RsDistantChatEvent*>(e.get());

    if(!ev)
        return;

    if(ev->mId != _tunnel_id)
        return;

    std::cerr << "Got event!" << std::endl;
    std::cerr << "Event code = " << (int)ev->mEventCode << std::endl;

    ui.avatarWidget->setId(ChatId(_tunnel_id));

    QString msg;

    switch(ev->mEventCode)
	{
    case RsDistantChatEventCode::TUNNEL_STATUS_CONNECTION_REFUSED:

        _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_RED_LED));
        msg = tr("Connexion refused.");
        _status_label->setToolTip(msg);
        getChatWidget()->updateStatusString("%1", msg, true);
        getChatWidget()->blockSending(tr( "The distant peer refuses distant chat." ));
        getChatWidget()->addChatMsg(true, tr("Chat status"), QDateTime::currentDateTime(), QDateTime::currentDateTime()
            , tr("The distant peer refuses distant chat."), ChatWidget::MSGTYPE_SYSTEM);
        setPeerStatus(RsStatusValue::RS_STATUS_OFFLINE);
        break ;

    case RsDistantChatEventCode::TUNNEL_STATUS_UNKNOWN:

        _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_GRY_LED));
		msg = tr("Remote status unknown.");
		_status_label->setToolTip(msg);
		getChatWidget()->updateStatusString("%1", msg, true);
		getChatWidget()->blockSending(tr( "Can't send message immediately, "
		                                  "because there is no tunnel "
		                                  "available." ));
        setPeerStatus(RsStatusValue::RS_STATUS_OFFLINE);
		break ;
    case RsDistantChatEventCode::TUNNEL_STATUS_REMOTELY_CLOSED:
		std::cerr << "Chat remotely closed. " << std::endl;
		showRemotelyClosed(true);
		break ;

    case RsDistantChatEventCode::TUNNEL_STATUS_TUNNEL_DN:

        leaveRemotelyClosed();
        _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_YEL_LED));
		msg = QObject::tr( "Tunnel is pending");

        {
            DistantChatPeerInfo tinfo;
            rsChats->getDistantChatStatus(_tunnel_id,tinfo) ;

            if(tinfo.pending_items > 0)
                msg += QObject::tr("(some undelivered messages)") ;	// we cannot use the pending_items count because it accounts for ACKS and keep alive packets as well.
        }

		_status_label->setToolTip(msg);
		getChatWidget()->updateStatusString("%1", msg, true);
		getChatWidget()->blockSending(msg);
        setPeerStatus(RsStatusValue::RS_STATUS_OFFLINE);
		break;

    case RsDistantChatEventCode::TUNNEL_STATUS_CAN_TALK:

        leaveRemotelyClosed();
        _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_GRN_LED));
		msg = QObject::tr( "End-to-end encrypted conversation established");
        getChatWidget()->updateStatusString("%1", msg, true);
        _status_label->setToolTip(msg);
		getChatWidget()->addChatMsg(true, tr("Chat status"), QDateTime::currentDateTime(), QDateTime::currentDateTime()
			, tr("Tunnel is secured. You can talk!"), ChatWidget::MSGTYPE_SYSTEM);
		getChatWidget()->unblockSending();
        setPeerStatus(RsStatusValue::RS_STATUS_ONLINE);
		break;

    case RsDistantChatEventCode::TUNNEL_STATUS_LOCALLY_CLOSED:
        // Closed by another client of this core -- the web UI, or a JSON API
        // caller. Closing it from this window never reaches here: the window
        // is gone before the event arrives. Ending a conversation closes its
        // window when done from here; done from elsewhere it must end the
        // same way. closeEvent() asks nothing: the core has no tunnel left.
        close();
        break;
	}
}

void PopupDistantChatDialog::closeEvent(QCloseEvent *e)
{
    DistantChatPeerInfo tinfo ;

    // getDistantChatStatus() answers false once the core has dropped the
    // tunnel -- closed from another client, or died on its own. Its return
    // value was ignored and tinfo left at its default, status 0, which is not
    // REMOTELY_CLOSED: the user was then asked whether to end a conversation
    // that did not exist, and closeDistantChatConnexion() ran on nothing.
    bool tunnel_known = rsChats->getDistantChatStatus(_tunnel_id,tinfo) ;

	// The partner closed it: nothing to ask, but a core that keeps the conversation so that a message can restart
	// it must forget it now that its window is gone.
	if(tunnel_known && tinfo.status == RS_DISTANT_CHAT_STATUS_REMOTELY_CLOSED)
		rsChats->closeDistantChatConnexion(_tunnel_id) ;

	if(tunnel_known && tinfo.status != RS_DISTANT_CHAT_STATUS_REMOTELY_CLOSED)
	{
		QString msg = tr("Closing this window will end the conversation. Unsent messages will be dropped.") ;

		if(QMessageBox::Ok == QMessageBox::critical(NULL,tr("Close conversation?"),msg, QMessageBox::Ok | QMessageBox::Cancel))
            rsChats->closeDistantChatConnexion(_tunnel_id) ;
		else
		{
			e->ignore() ;
			return ;
		}
	}

	e->accept() ;

	PopupChatDialog::closeEvent(e) ;
}

void PopupDistantChatDialog::showRemotelyClosed(bool add_chat_line)
{
    _remotely_closed = true ;

    _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_RED_LED));
    _status_label->setToolTip( QObject::tr("Distant peer has closed the chat") );
    _restart_button->setVisible(!_to_id.isNull() && !_own_id.isNull()) ;

    // Sending stays possible: a message restarts the conversation (restartIfClosed()).
    getChatWidget()->updateStatusString("%1", tr( "Your partner closed the conversation. Send a message or press Restart to start it again." ), true );
    getChatWidget()->blockSending(tr( "Sending a message restarts the conversation."));

    if(add_chat_line)
        getChatWidget()->addChatMsg(true, tr("Chat status"), QDateTime::currentDateTime(), QDateTime::currentDateTime()
                                    , tr("Your partner closed the conversation. Send a message or press Restart to start it again."), ChatWidget::MSGTYPE_SYSTEM);

    setPeerStatus(RsStatusValue::RS_STATUS_OFFLINE) ;
}

void PopupDistantChatDialog::leaveRemotelyClosed()
{
    _remotely_closed = false ;
    _restart_button->setVisible(false) ;
}

void PopupDistantChatDialog::restartIfClosed()
{
    if(_remotely_closed)
        restartConversation() ;
}

void PopupDistantChatDialog::restartConversation()
{
    if(!_remotely_closed || _to_id.isNull() || _own_id.isNull())
        return ;

    DistantChatPeerId tunnel_id ;
    uint32_t error_code = 0 ;

    // notify = false: this window is already there, no "[Starting distant chat...]" line to raise it.
    if(!rsChats->initiateDistantChatConnexion(_to_id, _own_id, tunnel_id, error_code, false))
    {
        getChatWidget()->addChatMsg(true, tr("Chat status"), QDateTime::currentDateTime(), QDateTime::currentDateTime()
                                    , tr("The conversation cannot be restarted (error %1).").arg(error_code), ChatWidget::MSGTYPE_SYSTEM);
        return ;
    }

    if(tunnel_id != _tunnel_id)	// cannot happen: the tunnel id is made of the identity pair
        std::cerr << "(EE) PopupDistantChatDialog: restarting conversation " << _tunnel_id << " gave tunnel " << tunnel_id << std::endl;

    leaveRemotelyClosed() ;

    QString msg = tr("Restarting the conversation. Messages wait for the tunnel.") ;
    _status_label->setIcon(FilesDefs::getIconFromQtResourcePath(IMAGE_YEL_LED));
    _status_label->setToolTip(msg);
    getChatWidget()->updateStatusString("%1", msg, true);
    getChatWidget()->blockSending(msg);
    getChatWidget()->addChatMsg(true, tr("Chat status"), QDateTime::currentDateTime(), QDateTime::currentDateTime()
                                , msg, ChatWidget::MSGTYPE_SYSTEM);
}

QString PopupDistantChatDialog::getPeerName(const ChatId& /*id*/, QString& additional_info) const
{
    DistantChatPeerInfo tinfo;

    rsChats->getDistantChatStatus(_tunnel_id,tinfo) ;

	additional_info = QString("Identity ID: ") + QString::fromStdString(tinfo.to_id.toStdString());

    RsIdentityDetails details  ;
    if(rsIdentity->getIdDetails(tinfo.to_id,details))
         return QString::fromUtf8( details.mNickname.c_str() ) ;
     else
         return QString::fromStdString(tinfo.to_id.toStdString()) ;
}

QString PopupDistantChatDialog::getOwnName() const
{
    DistantChatPeerInfo tinfo;

    rsChats->getDistantChatStatus(_tunnel_id,tinfo) ;

    RsIdentityDetails details  ;
    if(rsIdentity->getIdDetails(tinfo.own_id,details))
         return QString::fromUtf8( details.mNickname.c_str() ) ;
     else
         return QString::fromStdString(tinfo.own_id.toStdString()) ;
}

void PopupDistantChatDialog::waitForPeerIdentity(const RsGxsId& id)
{
    mWaitedPeerId = id ;

    // A node gets an identity it never met only by asking its friends for it: ask the friends online. If the
    // identity is in the database already, it is only loaded from there.
    rsIdentity->requestIdentity(id) ;

    // An identity that comes after the last check, or that changes later, sends an event: look again then.
    // The handler runs on a library thread and can still run while the window is being deleted: it goes through qApp
    // and the window is reached only if it still exists.
    QPointer<PopupDistantChatDialog> self(this) ;

    if(!mIdentityEventHandlerId)
        rsEvents->registerEventsHandler( [self,id](std::shared_ptr<const RsEvent> event)
        {
            auto ev = dynamic_cast<const RsGxsIdentityEvent*>(event.get());

            if(ev && RsGxsId(ev->mIdentityId) == id && ev->mIdentityEventCode != RsGxsIdentityEventCode::DELETED_IDENTITY)
                RsQThreadUtils::postToObject([self](){ if(self) self->startPeerIdentityChecks(); }, qApp );
        }, mIdentityEventHandlerId, RsEventType::GXS_IDENTITY );

    startPeerIdentityChecks() ;
}

void PopupDistantChatDialog::startPeerIdentityChecks()
{
    // The identity is loaded in the background: getIdDetails() answers false until it is in the cache.
    bool checking = mPeerIdChecksLeft > 0 ;

    mPeerIdChecksLeft = PEER_ID_CHECK_COUNT ;

    if(!checking)
        QTimer::singleShot(PEER_ID_CHECK_INTERVAL_MS, this, [this](){ checkPeerIdentity(); }) ;
}

void PopupDistantChatDialog::checkPeerIdentity()
{
    RsIdentityDetails details ;

    if(!rsIdentity->getIdDetails(mWaitedPeerId,details))
    {
        if(--mPeerIdChecksLeft > 0)
            QTimer::singleShot(PEER_ID_CHECK_INTERVAL_MS, this, [this](){ checkPeerIdentity(); }) ;
        return ;
    }

    mPeerIdChecksLeft = 0 ;

    // The window title and its tab show the new title; setPeerStatus() draws the chat header and the status line again.
    getChatWidget()->setTitle(QString::fromUtf8(details.mNickname.c_str())) ;
    setPeerStatus(getPeerStatus()) ;
    ui.avatarWidget->setId(ChatId(_tunnel_id)) ;
}
