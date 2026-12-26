/*******************************************************************************
 * retroshare-gui/src/gui/chat/DistantRoomDialogs.cpp                          *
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

#include "gui/chat/DistantRoomDialogs.h"

#include <algorithm>

#include <QApplication>
#include <QCheckBox>
#include <QClipboard>
#include <QComboBox>
#include <QCoreApplication>
#include <QDialogButtonBox>
#include <QElapsedTimer>
#include <QFormLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QSpinBox>
#include <QThread>
#include <QVBoxLayout>

#include "gui/RetroShareLink.h"
#include "gui/common/FriendSelectionWidget.h"
#include "gui/gxs/GxsIdChooser.h"
#include "gui/msgs/MessageComposer.h"
#include "retroshare/rsidentity.h"
#include "util/rsdebug.h"

namespace
{
const uint32_t DAY_SECS = 86400;

uint32_t toDays(uint32_t secs) { return (secs + DAY_SECS/2) / DAY_SECS; }
}

QObject* distantRoomsWorker()
{
	static QThread* thread = nullptr;
	static QObject* worker = nullptr;
	if(!worker)
	{
		thread = new QThread;
		thread->setObjectName("distant rooms");
		worker = new QObject;
		worker->moveToThread(thread);
		QObject::connect(thread, &QThread::finished, worker, &QObject::deleteLater);
		// Before the core stops: no call may reach a stopped service. The wait
		// has no limit for that reason; the log shows where a stuck call holds.
		QObject::connect(qApp, &QCoreApplication::aboutToQuit, []()
		{
			RsInfo() << "shutdown: stopping the distant rooms worker";
			QElapsedTimer t;
			t.start();
			thread->quit();
			thread->wait();
			RsInfo() << "shutdown: distant rooms worker stopped in " << t.elapsed() << " ms";
		});
		thread->start();
	}
	return worker;
}

QString distantRoomRoleName(RsDistantRoomRole role)
{
	switch(role)
	{
	case RsDistantRoomRole::OWNER:  return QCoreApplication::translate("DistantRooms", "Owner");
	case RsDistantRoomRole::ADMIN:  return QCoreApplication::translate("DistantRooms", "Admin");
	case RsDistantRoomRole::WRITER: return QCoreApplication::translate("DistantRooms", "Writer");
	case RsDistantRoomRole::READER: return QCoreApplication::translate("DistantRooms", "Reader");
	case RsDistantRoomRole::NONE:   break;
	}
	return QCoreApplication::translate("DistantRooms", "Not a member");
}

bool distantRoomMayInvite(const RsDistantRoomInfo& info)
{
	return !info.mClosed && info.mOwnRole != RsDistantRoomRole::NONE
	        && ( info.mOwnRole >= RsDistantRoomRole::ADMIN || info.mPolicy.mPublic );
}

/* DistantRoomPolicyBox */

DistantRoomPolicyBox::DistantRoomPolicyBox(QWidget* parent) :
    QWidget(parent), mRouting(RsDistantRoomRouting::HOSTED), mChords(1),
    mPublic(false)
{
	mOneWay = new QCheckBox(tr("Only the owner and the admins may post"), this);

	mJoinRole = new QComboBox(this);
	mJoinRole->addItem(distantRoomRoleName(RsDistantRoomRole::WRITER), int(RsDistantRoomRole::WRITER));
	mJoinRole->addItem(distantRoomRoleName(RsDistantRoomRole::READER), int(RsDistantRoomRole::READER));

	mListVisibility = new QComboBox(this);
	mListVisibility->addItem(tr("Every member"), int(RsDistantRoomListVisibility::ALL));
	mListVisibility->addItem(tr("Owner and admins"), int(RsDistantRoomListVisibility::ADMINS));
	mListVisibility->addItem(tr("Owner only"), int(RsDistantRoomListVisibility::NOBODY));

	mRetentionDays = new QSpinBox(this);
	mRetentionDays->setRange(1, 365);
	mRetentionDays->setSuffix(tr(" days"));

	mHistoryDays = new QSpinBox(this);
	mHistoryDays->setRange(0, 3650);
	mHistoryDays->setSuffix(tr(" days"));
	mHistoryDays->setSpecialValueText(tr("Not kept"));

	mForm = new QFormLayout(this);
	mForm->setContentsMargins(0, 0, 0, 0);
	mForm->addRow(mOneWay);
	mForm->addRow(tr("Role of a new member:"), mJoinRole);
	mForm->addRow(tr("Who sees the member list:"), mListVisibility);
	mForm->addRow(tr("Messages kept for absent members:"), mRetentionDays);
	mForm->addRow(tr("History kept by each member:"), mHistoryDays);

	mRetentionDays->setToolTip(tr("The node that hosts the room keeps each message this long for the members who are away."));

	setPolicy(RsDistantRoomPolicy());
}

void DistantRoomPolicyBox::setMesh(bool mesh)
{
	mRouting = mesh ? RsDistantRoomRouting::MESH : RsDistantRoomRouting::HOSTED;

	mRetentionDays->setVisible(!mesh);
	if(QWidget* label = mForm->labelForField(mRetentionDays)) label->setVisible(!mesh);

	if(mesh) mListVisibility->setCurrentIndex(mListVisibility->findData(int(RsDistantRoomListVisibility::ALL)));
	mListVisibility->setEnabled(!mesh);
	mListVisibility->setToolTip(mesh ? tr("In a room without a host, every member holds the member list: "
	                                      "each one finds the members to link to in it.")
	                                 : QString());
	mHistoryDays->setToolTip(mesh ? tr("How long each member keeps the messages on its disk; the members bring them "
	                                   "to those who were away. Not kept: only while RetroShare runs.")
	                              : tr("How long each member keeps the messages on its disk. Not kept: only while RetroShare runs."));
}

void DistantRoomPolicyBox::setPublic(bool isPublic)
{
	mOneWay->setVisible(!isPublic);
	for(QWidget* field : {mJoinRole, mListVisibility})
	{
		field->setVisible(!isPublic);
		if(QWidget* label = mForm->labelForField(field)) label->setVisible(!isPublic);
	}
}

void DistantRoomPolicyBox::setPolicy(const RsDistantRoomPolicy& policy)
{
	mOneWay->setChecked(policy.mPostRole >= RsDistantRoomRole::ADMIN);
	int i = mJoinRole->findData(int(policy.mJoinRole));
	mJoinRole->setCurrentIndex(i < 0 ? 0 : i);
	i = mListVisibility->findData(int(policy.mListVisibility));
	mListVisibility->setCurrentIndex(i < 0 ? 0 : i);
	mRetentionDays->setValue(std::max<uint32_t>(1, toDays(policy.mRetentionSecs)));
	mHistoryDays->setValue(int(toDays(policy.mHistorySecs)));
	mChords = policy.mMeshChords;
	mPublic = policy.mPublic;
	setPublic(mPublic);
	setMesh(policy.mRouting == RsDistantRoomRouting::MESH);
}

RsDistantRoomPolicy DistantRoomPolicyBox::policy() const
{
	RsDistantRoomPolicy p;
	p.mPostRole = mOneWay->isChecked() ? RsDistantRoomRole::ADMIN : RsDistantRoomRole::WRITER;
	p.mJoinRole = RsDistantRoomRole(mJoinRole->currentData().toInt());
	p.mListVisibility = RsDistantRoomListVisibility(mListVisibility->currentData().toInt());
	p.mRetentionSecs = uint32_t(mRetentionDays->value()) * DAY_SECS;
	p.mHistorySecs = uint32_t(mHistoryDays->value()) * DAY_SECS;
	p.mRouting = mRouting;	// fixed at creation: the core keeps it anyway
	p.mMeshChords = mChords;
	p.mPublic = mPublic;
	return p;
}

/* CreateDistantRoomDialog */

CreateDistantRoomDialog::CreateDistantRoomDialog(QWidget* parent) : QDialog(parent)
{
	setWindowTitle(tr("Create Distant Chat Room"));

	QLabel* intro = new QLabel(
	        tr("A public room: whoever has its link can join, every member can pass the link on, and nobody owns it. The members pass the messages to each other through "
	           "encrypted tunnels: the room lives as long as one member is online. Friends who are not members "
	           "only relay what they cannot read."), this);
	intro->setWordWrap(true);

	mName = new QLineEdit(this);
	mOwner = new GxsIdChooser(this);
	mOwner->loadIds(IDCHOOSER_ID_REQUIRED, RsGxsId());
	mPolicy = new DistantRoomPolicyBox(this);
	RsDistantRoomPolicy policy;
	policy.mRouting = RsDistantRoomRouting::MESH;
	policy.mPublic = true;
	mPolicy->setPolicy(policy);

	mState = new QLabel(this);
	mState->setWordWrap(true);

	mButtons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, this);
	mButtons->button(QDialogButtonBox::Ok)->setText(tr("Create"));
	connect(mButtons, SIGNAL(accepted()), this, SLOT(accept()));
	connect(mButtons, SIGNAL(rejected()), this, SLOT(reject()));

	QFormLayout* form = new QFormLayout;
	form->addRow(tr("Room name:"), mName);
	form->addRow(tr("Your identity:"), mOwner);

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addWidget(intro);
	layout->addLayout(form);
	layout->addWidget(mPolicy);
	layout->addWidget(mState);
	layout->addWidget(mButtons);
}

void CreateDistantRoomDialog::accept()
{
	const std::string name = mName->text().trimmed().toUtf8().constData();
	RsGxsId owner;
	GxsIdChooser::ChosenId_Ret chosen = mOwner->getChosenId(owner);
	if(name.empty())
	{
		mState->setText(tr("Give the room a name."));
		return;
	}
	if(owner.isNull() || (chosen != GxsIdChooser::KnowId && chosen != GxsIdChooser::UnKnowId))
	{
		mState->setText(tr("Choose the identity you use in the room."));
		return;
	}

	const RsDistantRoomPolicy policy = mPolicy->policy();
	mButtons->setEnabled(false);
	mState->setText(tr("Creating the room..."));

	distantRoomsAsync(this, [name, owner, policy]()
	{
		RsDistantRoomId id;
		if(!rsDistantRooms->createRoom(name, owner, policy, id)) id.clear();
		return id;
	},
	[](CreateDistantRoomDialog* d, const RsDistantRoomId& id)
	{
		d->mButtons->setEnabled(true);
		if(id.isNull())
		{
			d->mState->setText(tr("The room could not be created: your identity is not available."));
			return;
		}
		d->mRoomId = id;
		d->QDialog::accept();
	});
}

/* JoinDistantRoomDialog */

JoinDistantRoomDialog::JoinDistantRoomDialog(QWidget* parent, const RetroShareLink* link) : QDialog(parent)
{
	setWindowTitle(tr("Join Distant Chat Room"));
	if(link) mLinkInvitation = link->radix();

	QLabel* intro = new QLabel(link
	        ? tr("Join the public room \"%1\"? Its members will see the identity you choose.").arg(link->name())
	        : tr("Paste the link of the room, or the invitation you received."), this);
	intro->setTextFormat(Qt::PlainText);
	intro->setWordWrap(true);

	mText = new QPlainTextEdit(this);
	mText->setVisible(!link);
	connect(mText, SIGNAL(textChanged()), this, SLOT(textChanged()));

	mOwnIdLabel = new QLabel(tr("Your identity:"), this);
	mOwnId = new GxsIdChooser(this);
	mOwnId->loadIds(IDCHOOSER_ID_REQUIRED, RsGxsId());

	mState = new QLabel(this);
	mState->setWordWrap(true);

	mButtons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, this);
	mButtons->button(QDialogButtonBox::Ok)->setText(tr("Join"));
	connect(mButtons, SIGNAL(accepted()), this, SLOT(accept()));
	connect(mButtons, SIGNAL(rejected()), this, SLOT(reject()));

	QHBoxLayout* idRow = new QHBoxLayout;
	idRow->addWidget(mOwnIdLabel);
	idRow->addWidget(mOwnId, 1);

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addWidget(intro);
	layout->addWidget(mText);
	layout->addLayout(idRow);
	layout->addWidget(mState);
	layout->addWidget(mButtons);

	textChanged();
}

QString JoinDistantRoomDialog::publicInvitation() const
{
	if(!mLinkInvitation.isEmpty()) return mLinkInvitation;
	const RetroShareLink link(mText->toPlainText().simplified().remove(QChar(' ')));
	return link.type() == RetroShareLink::TYPE_CHAT_ROOM ? link.radix() : QString();
}

void JoinDistantRoomDialog::textChanged()
{
	// Any other invitation is made for one identity.
	const bool isPublic = !publicInvitation().isEmpty();
	mOwnIdLabel->setVisible(isPublic);
	mOwnId->setVisible(isPublic);
}

void JoinDistantRoomDialog::accept()
{
	// Mail clients and editors may wrap the text or add spaces.
	QString text = publicInvitation();
	const bool isPublic = !text.isEmpty();
	if(!isPublic) text = mText->toPlainText();
	text.remove(QChar(' ')).remove(QChar('\n')).remove(QChar('\r')).remove(QChar('\t'));
	if(text.isEmpty())
	{
		mState->setText(tr("Paste the link or the invitation first."));
		return;
	}

	RsGxsId ownId;
	if(isPublic)
	{
		GxsIdChooser::ChosenId_Ret chosen = mOwnId->getChosenId(ownId);
		if(ownId.isNull() || (chosen != GxsIdChooser::KnowId && chosen != GxsIdChooser::UnKnowId))
		{
			mState->setText(tr("Choose the identity you use in the room."));
			return;
		}
	}

	const std::string invitation = text.toStdString();
	mButtons->setEnabled(false);
	mState->setText(tr("Joining..."));

	distantRoomsAsync(this, [invitation, isPublic, ownId]()
	{
		RsDistantRoomId id;
		const bool ok = isPublic ? rsDistantRooms->joinPublicRoom(invitation, ownId, id)
		                         : rsDistantRooms->joinRoom(invitation, id);
		if(!ok) id.clear();
		return id;
	},
	[isPublic](JoinDistantRoomDialog* d, const RsDistantRoomId& id)
	{
		d->mButtons->setEnabled(true);
		if(id.isNull())
		{
			d->mState->setText(isPublic
			        ? tr("This link is not valid, or you are already in that room.")
			        : tr("This invitation is not valid, is not made for one of your identities, "
			             "or you are already in that room."));
			return;
		}
		d->mRoomId = id;
		d->QDialog::accept();
	});
}

/* DistantRoomLinkDialog */

DistantRoomLinkDialog::DistantRoomLinkDialog(
        const RsDistantRoomId& roomId, const QString& roomName, QWidget* parent )
    : QDialog(parent), mRoomName(roomName)
{
	setWindowTitle(tr("Invite to %1").arg(roomName));

	QLabel* intro = new QLabel(tr(
	        "Whoever has this link can join the room and pass the link on. Send it, or publish it in a forum or a "
	        "channel. It works while one of the members it names is online."), this);
	intro->setWordWrap(true);

	mText = new QPlainTextEdit(this);
	mText->setReadOnly(true);

	mState = new QLabel(this);
	mState->setWordWrap(true);

	mCopy = new QPushButton(tr("Copy link"), this);
	mMail = new QPushButton(tr("Send by mail"), this);
	mCopy->setEnabled(false);
	mMail->setEnabled(false);
	connect(mCopy, SIGNAL(clicked()), this, SLOT(copyLink()));
	connect(mMail, SIGNAL(clicked()), this, SLOT(mailLink()));

	QDialogButtonBox* buttons = new QDialogButtonBox(QDialogButtonBox::Close, this);
	buttons->addButton(mCopy, QDialogButtonBox::ActionRole);
	buttons->addButton(mMail, QDialogButtonBox::ActionRole);
	connect(buttons, SIGNAL(rejected()), this, SLOT(reject()));

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addWidget(intro);
	layout->addWidget(mText);
	layout->addWidget(mState);
	layout->addWidget(buttons);
	resize(500, 260);

	distantRoomsAsync(this, [roomId]()
	{
		std::string invitation;
		if(!rsDistantRooms->inviteToRoom(roomId, RsGxsId(), invitation)) invitation.clear();
		return std::make_pair(roomId, invitation);
	},
	[](DistantRoomLinkDialog* d, const std::pair<RsDistantRoomId, std::string>& r)
	{
		if(r.second.empty())
		{
			d->mState->setText(tr("The link could not be made."));
			return;
		}
		d->mLink = RetroShareLink::createDistantRoom(QString::fromStdString(r.first.toStdString()), d->mRoomName,
		                                             QString::fromStdString(r.second)).toString();
		d->mText->setPlainText(d->mLink);
		d->mCopy->setEnabled(true);
		d->mMail->setEnabled(true);
	});
}

void DistantRoomLinkDialog::copyLink()
{
	RSLinkClipboard::copyLinks(QList<RetroShareLink>() << RetroShareLink(mLink));
	mState->setText(tr("Link copied."));
}

void DistantRoomLinkDialog::mailLink()
{
	MessageComposer* composer = MessageComposer::newMsg();
	if(!composer) return;

	composer->setTitleText(tr("Invitation to the distant chat room %1").arg(mRoomName));
	composer->setMsgText("<p>" + tr("You are invited to a public chat room. Click the link to join it:").toHtmlEscaped()
	                     + "</p><p>" + RetroShareLink(mLink).toHtml() + "</p>", true);
	composer->show();

	// This dialog is modal: open, it would keep the composer from being used.
	QDialog::accept();
}

/* InviteDistantRoomDialog */

InviteDistantRoomDialog::InviteDistantRoomDialog(
        const RsDistantRoomId& roomId, const QString& roomName, QWidget* parent )
    : QDialog(parent), mRoomId(roomId), mRoomName(roomName)
{
	setWindowTitle(tr("Invite to %1").arg(roomName));

	QLabel* intro = new QLabel(tr(
	        "Choose the identity to invite, or paste its id. The invitation is a text "
	        "that only this identity can use: send it by mail, or copy it."), this);
	intro->setWordWrap(true);

	mIds = new FriendSelectionWidget(this);
	mIds->setModus(FriendSelectionWidget::MODUS_SINGLE);
	mIds->setShowType(FriendSelectionWidget::SHOW_GXS);
	mIds->start();

	mIdEdit = new QLineEdit(this);
	mIdEdit->setPlaceholderText(tr("or the id of the identity"));

	mMake = new QPushButton(tr("Make the invitation"), this);
	connect(mMake, SIGNAL(clicked()), this, SLOT(makeInvitation()));

	mState = new QLabel(this);
	mState->setWordWrap(true);

	mText = new QPlainTextEdit(this);
	mText->setReadOnly(true);
	mText->setMaximumHeight(100);

	mCopy = new QPushButton(tr("Copy"), this);
	mMail = new QPushButton(tr("Send by mail"), this);
	mCopy->setEnabled(false);
	mMail->setEnabled(false);
	connect(mCopy, SIGNAL(clicked()), this, SLOT(copyInvitation()));
	connect(mMail, SIGNAL(clicked()), this, SLOT(mailInvitation()));

	QDialogButtonBox* buttons = new QDialogButtonBox(QDialogButtonBox::Close, this);
	connect(buttons, SIGNAL(rejected()), this, SLOT(reject()));

	QHBoxLayout* idRow = new QHBoxLayout;
	idRow->addWidget(mIdEdit);
	idRow->addWidget(mMake);

	QHBoxLayout* textButtons = new QHBoxLayout;
	textButtons->addStretch();
	textButtons->addWidget(mCopy);
	textButtons->addWidget(mMail);

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addWidget(intro);
	layout->addWidget(mIds);
	layout->addLayout(idRow);
	layout->addWidget(mState);
	layout->addWidget(mText);
	layout->addLayout(textButtons);
	layout->addWidget(buttons);

	resize(500, 550);
}

void InviteDistantRoomDialog::makeInvitation()
{
	RsGxsId invitee;
	const QString typed = mIdEdit->text().trimmed();
	if(!typed.isEmpty())
	{
		invitee = RsGxsId(typed.toStdString());
		if(invitee.isNull())
		{
			mState->setText(tr("This is not an identity id."));
			return;
		}
	}
	else
	{
		std::set<RsGxsId> ids;
		mIds->selectedIds<RsGxsId, FriendSelectionWidget::IDTYPE_GXS>(ids, true);
		if(ids.empty())
		{
			mState->setText(tr("Choose an identity first."));
			return;
		}
		invitee = *ids.begin();
	}

	const RsDistantRoomId roomId = mRoomId;
	mMake->setEnabled(false);
	mState->setText(tr("Making the invitation..."));

	distantRoomsAsync(this, [roomId, invitee]()
	{
		std::string invitation;
		if(!rsDistantRooms->inviteToRoom(roomId, invitee, invitation)) invitation.clear();
		return std::make_pair(invitee, invitation);
	},
	[](InviteDistantRoomDialog* d, const std::pair<RsGxsId, std::string>& r)
	{
		d->mMake->setEnabled(true);
		if(r.second.empty())
		{
			d->mState->setText(tr("The invitation could not be made: you may not invite in this room, "
			                      "or this identity is already a member."));
			return;
		}
		d->mInvitee = r.first;
		d->mText->setPlainText(QString::fromStdString(r.second));
		d->mCopy->setEnabled(true);
		d->mMail->setEnabled(true);

		QString name;
		RsIdentityDetails details;
		if(rsIdentity->getIdDetails(r.first, details)) name = QString::fromUtf8(details.mNickname.c_str());
		if(name.isEmpty()) name = QString::fromStdString(r.first.toStdString());
		d->mState->setText(tr("Invitation for %1. Send it to that identity.").arg(name));
	});
}

void InviteDistantRoomDialog::copyInvitation()
{
	QApplication::clipboard()->setText(mText->toPlainText());
	mState->setText(tr("Invitation copied."));
}

void InviteDistantRoomDialog::mailInvitation()
{
	if(mInvitee.isNull() || mText->toPlainText().isEmpty()) return;

	MessageComposer* composer = MessageComposer::newMsg();
	if(!composer) return;

	composer->addRecipient(MessageComposer::TO, mInvitee);
	composer->setTitleText(tr("Invitation to the distant chat room %1").arg(mRoomName));
	composer->setMsgText(
	            "<p>" + tr("You are invited to the distant chat room %1.").arg(mRoomName.toHtmlEscaped()) + "</p>"
	            "<p>" + tr("To join it: in Chats, click the + button beside the room filter, choose \"Join distant chat room\" "
	                       "and paste this invitation:").toHtmlEscaped() + "</p>"
	            "<p><tt>" + mText->toPlainText().toHtmlEscaped() + "</tt></p>", true);
	composer->show();

	// This dialog is modal: open, it would keep the composer from being used.
	accept();
}

/* DistantRoomSettingsDialog */

DistantRoomSettingsDialog::DistantRoomSettingsDialog(
        const RsDistantRoomId& roomId, const RsDistantRoomPolicy& policy, QWidget* parent )
    : QDialog(parent), mRoomId(roomId)
{
	setWindowTitle(tr("Room settings"));

	mPolicy = new DistantRoomPolicyBox(this);
	mPolicy->setPolicy(policy);

	mButtons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, this);
	connect(mButtons, SIGNAL(accepted()), this, SLOT(accept()));
	connect(mButtons, SIGNAL(rejected()), this, SLOT(reject()));

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addWidget(mPolicy);
	layout->addWidget(mButtons);
}

void DistantRoomSettingsDialog::accept()
{
	const RsDistantRoomId roomId = mRoomId;
	const RsDistantRoomPolicy policy = mPolicy->policy();
	mButtons->setEnabled(false);

	distantRoomsAsync(this, [roomId, policy]()
	{
		return rsDistantRooms->setRoomPolicy(roomId, policy);
	},
	[](DistantRoomSettingsDialog* d, bool ok)
	{
		d->mButtons->setEnabled(true);
		if(!ok)
		{
			QMessageBox::warning(d, tr("Room settings"), tr("The settings could not be changed."));
			return;
		}
		d->QDialog::accept();
	});
}
