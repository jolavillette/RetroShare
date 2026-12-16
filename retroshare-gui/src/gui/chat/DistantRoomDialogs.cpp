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

/* DistantRoomPolicyBox */

DistantRoomPolicyBox::DistantRoomPolicyBox(QWidget* parent) :
    QWidget(parent), mRouting(RsDistantRoomRouting::HOSTED), mChords(1)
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
	return p;
}

/* CreateDistantRoomDialog */

CreateDistantRoomDialog::CreateDistantRoomDialog(QWidget* parent) : QDialog(parent)
{
	setWindowTitle(tr("Create Distant Chat Room"));

	mIntro = new QLabel(this);
	mIntro->setWordWrap(true);

	mKind = new QComboBox(this);
	mKind->addItem(tr("Without a host"), int(RsDistantRoomRouting::MESH));
	mKind->addItem(tr("Hosted by this node"), int(RsDistantRoomRouting::HOSTED));
	connect(mKind, SIGNAL(currentIndexChanged(int)), this, SLOT(kindChanged()));

	mName = new QLineEdit(this);
	mOwner = new GxsIdChooser(this);
	mOwner->loadIds(IDCHOOSER_ID_REQUIRED, RsGxsId());
	mPolicy = new DistantRoomPolicyBox(this);
	mState = new QLabel(this);
	mState->setWordWrap(true);

	mButtons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, this);
	mButtons->button(QDialogButtonBox::Ok)->setText(tr("Create"));
	connect(mButtons, SIGNAL(accepted()), this, SLOT(accept()));
	connect(mButtons, SIGNAL(rejected()), this, SLOT(reject()));

	QFormLayout* form = new QFormLayout;
	form->addRow(tr("Room name:"), mName);
	form->addRow(tr("Owner:"), mOwner);
	form->addRow(tr("Kind of room:"), mKind);

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addWidget(mIntro);
	layout->addLayout(form);
	layout->addWidget(mPolicy);
	layout->addWidget(mState);
	layout->addWidget(mButtons);

	kindChanged();
}

bool CreateDistantRoomDialog::mesh() const
{
	return mKind->currentData().toInt() == int(RsDistantRoomRouting::MESH);
}

void CreateDistantRoomDialog::kindChanged()
{
	mIntro->setText(mesh()
	        ? tr("The members pass the messages to each other through encrypted tunnels: the room lives as long "
	             "as one member is online, and nobody has to stay connected for it. Friends who are not members "
	             "only relay what they cannot read.")
	        : tr("This node hosts the room: it must stay online for the members to talk. "
	             "Members reach it through encrypted tunnels; friends who are not members "
	             "only relay what they cannot read."));
	mPolicy->setMesh(mesh());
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
		mState->setText(tr("Choose the identity that owns the room."));
		return;
	}

	const RsDistantRoomPolicy policy = mPolicy->policy();
	mButtons->setEnabled(false);
	mState->setText(mesh() ? tr("Creating the room...") : tr("Creating the room and its identity..."));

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
			d->mState->setText(tr("The room could not be created: the identity of the owner or of the room is not available."));
			return;
		}
		d->mRoomId = id;
		d->QDialog::accept();
	});
}

/* JoinDistantRoomDialog */

JoinDistantRoomDialog::JoinDistantRoomDialog(QWidget* parent) : QDialog(parent)
{
	setWindowTitle(tr("Join Distant Chat Room"));

	QLabel* intro = new QLabel(tr(
	        "Paste the invitation you received. It is made for one of your identities, "
	        "which you will use in the room."), this);
	intro->setWordWrap(true);

	mText = new QPlainTextEdit(this);
	mState = new QLabel(this);
	mState->setWordWrap(true);

	mButtons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, this);
	mButtons->button(QDialogButtonBox::Ok)->setText(tr("Join"));
	connect(mButtons, SIGNAL(accepted()), this, SLOT(accept()));
	connect(mButtons, SIGNAL(rejected()), this, SLOT(reject()));

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addWidget(intro);
	layout->addWidget(mText);
	layout->addWidget(mState);
	layout->addWidget(mButtons);
}

void JoinDistantRoomDialog::accept()
{
	// Mail clients and editors may wrap the text or add spaces.
	QString text = mText->toPlainText();
	text.remove(QChar(' ')).remove(QChar('\n')).remove(QChar('\r')).remove(QChar('\t'));
	if(text.isEmpty())
	{
		mState->setText(tr("Paste the invitation first."));
		return;
	}

	const std::string invitation = text.toStdString();
	mButtons->setEnabled(false);
	mState->setText(tr("Joining..."));

	distantRoomsAsync(this, [invitation]()
	{
		RsDistantRoomId id;
		if(!rsDistantRooms->joinRoom(invitation, id)) id.clear();
		return id;
	},
	[](JoinDistantRoomDialog* d, const RsDistantRoomId& id)
	{
		d->mButtons->setEnabled(true);
		if(id.isNull())
		{
			d->mState->setText(tr("This invitation is not valid, is not made for one of your identities, "
			                      "or you are already in that room."));
			return;
		}
		d->mRoomId = id;
		d->QDialog::accept();
	});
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
