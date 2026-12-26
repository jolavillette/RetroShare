/*******************************************************************************
 * retroshare-gui/src/gui/chat/DistantRoomWidget.cpp                           *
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

#include "gui/chat/DistantRoomWidget.h"

#include <algorithm>

#include <QApplication>
#include <QClipboard>
#include <QDateTime>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QMenu>
#include <QMessageBox>
#include <QPushButton>
#include <QScrollBar>
#include <QSplitter>
#include <QTextBrowser>
#include <QTimer>
#include <QTreeWidget>
#include <QVBoxLayout>

#include "gui/chat/DistantRoomDialogs.h"
#include "gui/common/FilesDefs.h"
#include "gui/common/RSTreeWidgetItem.h"
#include "gui/gxs/GxsIdDetails.h"
#include "gui/gxs/GxsIdTreeWidgetItem.h"
#include "gui/settings/rsharesettings.h"
#include "retroshare/rsidentity.h"

namespace
{
const int COLUMN_MEMBER = 0;
const int COLUMN_ROLE   = 1;
const int COLUMN_PRESENCE = 2;
const int COLUMN_TUNNEL = 3;	/// a tunnel links this node to the member
const int ROLE_MEMBER_ID = Qt::UserRole + 1;
const int ROLE_SORT      = Qt::UserRole + 2;

/// silent for longer, in seconds, as in the normal chat rooms
const rstime_t TIME_TO_IDLE = 60 * 5;	/// yellow bullet
const rstime_t TIME_TO_INACTIVITY = 60 * 10;	/// grey bullet
const qint64 PRESENCE_REFRESH_MS = 10 * 1000;

QString shortId(const RsGxsId& id)
{
	return QString::fromStdString(id.toStdString()).left(8);
}

/** A member, with the avatar of its identity. The name is the one the room knows: the identity may be unknown here. */
class MemberItem : public GxsIdRSTreeWidgetItem
{
public:
	MemberItem(const RSTreeWidgetItemCompareRole* compareRole, const RsGxsId& id, const QString& name)
	    : GxsIdRSTreeWidgetItem(compareRole, GxsIdDetails::ICON_TYPE_AVATAR), mMemberId(id), mName(name) {}

	QVariant data(int column, int role) const override
	{
		if(column == COLUMN_MEMBER && role == Qt::DisplayRole) return mName;
		const QVariant value = GxsIdRSTreeWidgetItem::data(column, role);
		if(column == COLUMN_MEMBER && role == Qt::DecorationRole && value.value<QPixmap>().isNull())
			return GxsIdDetails::makeDefaultIcon(mMemberId, GxsIdDetails::SMALL);
		return value;
	}

private:
	const RsGxsId mMemberId;
	const QString mName;
};
}

DistantRoomWidget::DistantRoomWidget(const RsDistantRoomId& roomId, QWidget* parent)
    : QWidget(parent), mRoomId(roomId), mHaveInfo(false), mLastRecvMs(0), mFetching(false),
      mFetchedOnce(false), mFetchedRevision(0), mLayoutByCode(false), mRoleWidthSet(false)
{
	mTitle = new QLabel(this);
	mTitle->setTextFormat(Qt::PlainText);
	QFont titleFont = mTitle->font();
	titleFont.setBold(true);
	if(titleFont.pointSizeF() > 0) titleFont.setPointSizeF(titleFont.pointSizeF() * 1.3);
	mTitle->setFont(titleFont);

	mStatus = new QLabel(this);
	mStatus->setTextFormat(Qt::PlainText);
	mStatus->setWordWrap(true);

	mInviteButton = new QPushButton(tr("Invite..."), this);
	mSettingsButton = new QPushButton(tr("Settings..."), this);
	mEraseButton = new QPushButton(tr("Erase history"), this);
	mLeaveButton = new QPushButton(tr("Leave"), this);
	connect(mInviteButton, SIGNAL(clicked()), this, SLOT(invite()));
	connect(mSettingsButton, SIGNAL(clicked()), this, SLOT(editSettings()));
	connect(mEraseButton, SIGNAL(clicked()), this, SLOT(eraseHistory()));
	connect(mLeaveButton, SIGNAL(clicked()), this, SLOT(leave()));

	mHistory = new QTextBrowser(this);
	mHistory->setOpenLinks(false);

	mCompareRole = new RSTreeWidgetItemCompareRole;
	mCompareRole->setRole(COLUMN_MEMBER, ROLE_SORT);
	mCompareRole->setRole(COLUMN_PRESENCE, ROLE_SORT);
	mCompareRole->setRole(COLUMN_TUNNEL, ROLE_SORT);

	mMembers = new QTreeWidget(this);
	mMembers->setColumnCount(4);
	mMembers->setHeaderLabels(QStringList() << tr("Member") << tr("Role") << tr("Link") << QString());
	mMembers->headerItem()->setIcon(COLUMN_TUNNEL, FilesDefs::getIconFromQtResourcePath(":/icons/textedit/link.png"));
	mMembers->headerItem()->setToolTip(COLUMN_TUNNEL, tr("Members your node has a direct tunnel to"));
	mMembers->setRootIsDecorated(false);
	mMembers->setSortingEnabled(true);
	mMembers->sortItems(COLUMN_MEMBER, Qt::AscendingOrder);
	mMembers->setContextMenuPolicy(Qt::CustomContextMenu);
	mMembers->header()->setStretchLastSection(false);
	connect(mMembers, SIGNAL(customContextMenuRequested(QPoint)), this, SLOT(memberContextMenu(QPoint)));
	// The avatars are drawn at the size of the list font.
	mFontSizeHandler.registerFontSize(mMembers, 1.4f, [this](QAbstractItemView*, int) { updateAvatars(); });

	mSplitter = new QSplitter(Qt::Horizontal, this);
	mSplitter->addWidget(mHistory);
	mSplitter->addWidget(mMembers);
	mSplitter->setStretchFactor(0, 3);
	mSplitter->setStretchFactor(1, 1);

	mInput = new QLineEdit(this);
	mSend = new QPushButton(tr("Send"), this);
	connect(mInput, SIGNAL(returnPressed()), this, SLOT(sendMessage()));
	connect(mSend, SIGNAL(clicked()), this, SLOT(sendMessage()));

	QHBoxLayout* top = new QHBoxLayout;
	top->addWidget(mTitle, 1);
	top->addWidget(mInviteButton);
	top->addWidget(mSettingsButton);
	top->addWidget(mEraseButton);
	top->addWidget(mLeaveButton);

	QHBoxLayout* bottom = new QHBoxLayout;
	bottom->addWidget(mInput, 1);
	bottom->addWidget(mSend);

	QVBoxLayout* layout = new QVBoxLayout(this);
	layout->addLayout(top);
	layout->addWidget(mStatus);
	layout->addWidget(mSplitter, 1);
	layout->addLayout(bottom);

	mTimer = new QTimer(this);
	mTimer->setInterval(1000);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(fetchMessages()));
	mTimer->start();

	restoreLayout();
	connect(mSplitter, SIGNAL(splitterMoved(int,int)), this, SLOT(saveLayout()));
	connect(mMembers->header(), SIGNAL(sectionResized(int,int,int)), this, SLOT(saveLayout()));
	connect(mMembers->header(), SIGNAL(sectionMoved(int,int,int)), this, SLOT(saveLayout()));
	connect(mMembers->header(), SIGNAL(sortIndicatorChanged(int,Qt::SortOrder)), this, SLOT(saveLayout()));
}

/* One layout for every room page: the column widths, their order, the sort
 * column and the splitter that the user last set, in any room. Read again
 * each time the page is shown, for a change made in another room. */
void DistantRoomWidget::restoreLayout()
{
	mLayoutByCode = true;
	Settings->beginGroup(QString("DistantRoomWidget"));
	mSplitter->restoreState(Settings->value("splitter").toByteArray());
	// A layout saved before the tunnel column existed has one column less: recent
	// Qt versions then compute a wrong header length, and the last columns can no
	// longer be resized with the mouse.
	if(Settings->value("tunnelColumn", false).toBool()
	        && mMembers->header()->restoreState(Settings->value("memberList").toByteArray()))
		mRoleWidthSet = true;
	Settings->endGroup();
	// the state may come from a page where other columns are hidden
	if(mHaveInfo)
	{
		mMembers->setColumnHidden(COLUMN_PRESENCE, !linkColumnShown());
		mMembers->setColumnHidden(COLUMN_ROLE, mInfo.mPolicy.mPublic);
		mMembers->setColumnHidden(COLUMN_TUNNEL, mInfo.mPolicy.mRouting != RsDistantRoomRouting::MESH);
	}
	mLayoutByCode = false;
}

void DistantRoomWidget::saveLayout()
{
	if(mLayoutByCode) return;
	Settings->beginGroup(QString("DistantRoomWidget"));
	Settings->setValue("splitter", mSplitter->saveState());
	Settings->setValue("memberList", mMembers->header()->saveState());
	Settings->setValue("tunnelColumn", true);
	Settings->endGroup();
}

DistantRoomWidget::~DistantRoomWidget()
{
	delete mCompareRole;
}

void DistantRoomWidget::showEvent(QShowEvent* event)
{
	QWidget::showEvent(event);
	restoreLayout();
	updateAvatars();	// an identity may have a new avatar
	fetchMessages();
}

/// links: the host sees them, every member of a mesh room sees the presence
bool DistantRoomWidget::linkColumnShown() const
{
	return mInfo.mIsConductor || mInfo.mPolicy.mRouting == RsDistantRoomRouting::MESH;
}

bool DistantRoomWidget::mayPost() const
{
	return mHaveInfo && !mInfo.mClosed && mInfo.mOwnRole != RsDistantRoomRole::NONE
	        && mInfo.mOwnRole >= mInfo.mPolicy.mPostRole;
}

void DistantRoomWidget::setInfo(const RsDistantRoomInfo& info)
{
	mInfo = info;
	mHaveInfo = true;

	mTitle->setText(QString::fromUtf8(info.mName.c_str()));

	QString ownName;
	for(const RsDistantRoomMember& m : info.mMembers)
		if(m.mId == info.mOwnId) ownName = QString::fromUtf8(m.mName.c_str());
	RsIdentityDetails details;
	if(ownName.isEmpty() && rsIdentity->getIdDetails(info.mOwnId, details))
		ownName = QString::fromUtf8(details.mNickname.c_str());
	if(ownName.isEmpty()) ownName = shortId(info.mOwnId);

	const bool joining = !info.mIsConductor && !info.mRemoved && info.mOwnRole == RsDistantRoomRole::NONE;
	const bool mesh = info.mPolicy.mRouting == RsDistantRoomRouting::MESH;

	QString who = info.mPolicy.mPublic ? tr("You take part as %1.").arg(ownName)
	        : tr("You take part as %1 (%2).").arg(ownName, distantRoomRoleName(info.mOwnRole));
	if(info.mClosed)
		who = tr("The owner closed this room: you keep its history, read only, until you forget it.");
	else if(info.mRemoved)
		who = tr("You were expelled from this room: you keep its history until you leave it.");
	else if(joining && mesh)
		who = tr("You join as %1: no member has brought you the room yet.").arg(ownName);
	else if(joining)
		who = tr("You join as %1: the node that hosts the room has not confirmed it yet.").arg(ownName);

	QString link;
	if(info.mIsConductor)
		link = tr("This node hosts the room.");
	else if(info.mRemoved || info.mClosed)
		link.clear();
	else if(mesh)
	{
		// The member list shows the tunnels: only their absence is worth a sentence.
		if(!info.mLinks) link = tr("Not connected to any member: your messages wait and go when one is back.");
	}
	else if(info.mConductorReachable)
		link = tr("Connected to the node that hosts the room.");
	else
		link = tr("Not connected to the node that hosts the room: your messages wait and go when it is back.");

	QStringList status;
	status << who;
	if(!link.isEmpty()) status << link;
	// Members online: heard of lately; 0 when this node has heard of nobody yet.
	if(!info.mRemoved && !info.mClosed && mesh && info.mPresent)
		status << tr("%1 of %n member(s) online.", "", int(info.mMemberCount)).arg(info.mPresent);
	else if(!info.mRemoved)
		status << tr("%n member(s).", "", int(info.mMemberCount));
	mStatus->setText(status.join(" "));

	const bool admin = !info.mClosed && info.mOwnRole >= RsDistantRoomRole::ADMIN;
	mInviteButton->setVisible(distantRoomMayInvite(info));
	mSettingsButton->setVisible(admin);
	mLeaveButton->setText(info.mClosed ? tr("Forget") : tr("Leave"));

	const bool canPost = mayPost();
	mInput->setEnabled(canPost);
	mSend->setEnabled(canPost);
	if(canPost)
		mInput->setPlaceholderText(tr("Write a message"));
	else if(info.mClosed)
		mInput->setPlaceholderText(tr("The room is closed."));
	else if(info.mRemoved)
		mInput->setPlaceholderText(tr("You were expelled from this room."));
	else if(joining && mesh)
		mInput->setPlaceholderText(tr("You can post once a member has brought you the room."));
	else if(joining)
		mInput->setPlaceholderText(tr("You can post once the host has confirmed your joining."));
	else if(info.mPolicy.mPostRole >= RsDistantRoomRole::ADMIN)
		mInput->setPlaceholderText(tr("Only the owner and the admins post in this room."));
	else
		mInput->setPlaceholderText(tr("Only the owner, the admins and the writers post in this room."));

	mLayoutByCode = true;
	mMembers->setColumnHidden(COLUMN_PRESENCE, !linkColumnShown());
	mMembers->setColumnHidden(COLUMN_ROLE, info.mPolicy.mPublic);
	mMembers->setColumnHidden(COLUMN_TUNNEL, !mesh);
	mLayoutByCode = false;
	mMembers->headerItem()->setText(COLUMN_PRESENCE, mesh ? tr("Presence") : tr("Link"));
	updateMembers();
}

void DistantRoomWidget::updateMembers()
{
	// Rebuild the list only when members, names or roles change.
	QString key;
	for(const RsDistantRoomMember& m : mInfo.mMembers)
		key += QString::fromStdString(m.mId.toStdString()) + QString::number(int(m.mRole))
		        + QString::fromUtf8(m.mName.c_str()) + ";";
	if(mInfo.mMembers.empty()) key = QString::number(mInfo.mMemberCount);
	if(key == mMemberKey)
	{
		updatePresence();
		return;
	}
	mMemberKey = key;

	mMembers->clear();
	if(mInfo.mMembers.empty() && mInfo.mMemberCount > 0)
	{
		QTreeWidgetItem* item = new QTreeWidgetItem(mMembers);
		item->setText(COLUMN_MEMBER, tr("%n member(s), list hidden", "", int(mInfo.mMemberCount)));
		item->setFlags(Qt::ItemIsEnabled);
	}

	for(const RsDistantRoomMember& m : mInfo.mMembers)
	{
		QString name = QString::fromUtf8(m.mName.c_str());
		if(name.isEmpty()) name = shortId(m.mId);
		if(m.mId == mInfo.mOwnId) name = tr("%1 (you)").arg(name);

		MemberItem* item = new MemberItem(mCompareRole, m.mId, name);
		item->setData(COLUMN_MEMBER, ROLE_MEMBER_ID, QString::fromStdString(m.mId.toStdString()));
		// owner first, then admins, writers, readers; by name inside a role
		item->setData(COLUMN_MEMBER, ROLE_SORT, QString::number(9 - int(m.mRole)) + name.toLower());
		item->setText(COLUMN_ROLE, distantRoomRoleName(m.mRole));
		mMembers->addTopLevelItem(item);
		// Once in the list, so that the avatar gets the size of the list font
		item->setId(m.mId, COLUMN_MEMBER, true);
	}
	updatePresence();
	// Fitted once, when no width was saved: a width the user sets stays.
	if(!mRoleWidthSet && mMembers->topLevelItemCount() > 0)
	{
		mLayoutByCode = true;
		mMembers->resizeColumnToContents(COLUMN_MEMBER);
		mMembers->resizeColumnToContents(COLUMN_ROLE);
		mMembers->resizeColumnToContents(COLUMN_PRESENCE);
		mMembers->resizeColumnToContents(COLUMN_TUNNEL);
		mLayoutByCode = false;
		mRoleWidthSet = true;
	}

	// The names of the authors may have changed with the list.
	renderMessages();
}

/// The rows as they are now: changing one may move it in the sorted list.
QList<QTreeWidgetItem*> DistantRoomWidget::memberItems() const
{
	QList<QTreeWidgetItem*> items;
	for(int i = 0; i < mMembers->topLevelItemCount(); ++i)
		items.push_back(mMembers->topLevelItem(i));
	return items;
}

/* The bullets of the normal chat rooms: blue for us, green online, yellow online
 * but silent for a while, grey away or silent for long; the tooltip tells which. */
void DistantRoomWidget::updatePresence()
{
	const bool mesh = mInfo.mPolicy.mRouting == RsDistantRoomRouting::MESH;
	const rstime_t now = QDateTime::currentSecsSinceEpoch();
	mPresenceShownMs = QDateTime::currentMSecsSinceEpoch();

	std::map<RsGxsId, const RsDistantRoomMember*> members;
	for(const RsDistantRoomMember& m : mInfo.mMembers) members[m.mId] = &m;

	for(QTreeWidgetItem* item : memberItems())
	{
		const auto it = members.find(RsGxsId(item->data(COLUMN_MEMBER, ROLE_MEMBER_ID).toString().toStdString()));
		if(it == members.end()) continue;
		const RsDistantRoomMember& m = *it->second;
		const bool own = m.mId == mInfo.mOwnId;
		// Mesh: online as the presence announces say, or a tunnel to it is up.
		const bool online = own || m.mReachable || (mesh && m.mOnline);

		// Coming back, or joining, while the page exists is an activity too.
		const auto was = mWasOnline.find(m.mId);
		if(online && (was == mWasOnline.end() ? mPresenceKnown : !was->second)) mLastActive[m.mId] = now;
		mWasOnline[m.mId] = online;
		const auto last = mLastActive.find(m.mId);
		const rstime_t since = last != mLastActive.end() ? now - last->second : TIME_TO_INACTIVITY + 1;
		const bool active = since <= TIME_TO_IDLE;
		const bool inactive = since > TIME_TO_INACTIVITY;	// or nothing seen from it yet

		item->setIcon(COLUMN_PRESENCE, FilesDefs::getIconFromQtResourcePath(
		                  own ? ":/icons/bullet_blue_128.png" : !online || inactive ? ":/icons/bullet_grey_128.png"
		                      : active ? ":/icons/bullet_green_128.png" : ":/icons/bullet_yellow_128.png"));
		item->setData(COLUMN_PRESENCE, ROLE_SORT, own ? 0 : !online ? 4 : inactive ? 3 : active ? 1 : 2);
		QString tip = own ? tr("You") : !online ? tr("Away") : active ? tr("Online") : tr("Online, inactive for a while");
		if(!own && last != mLastActive.end())
			tip += "\n" + tr("Last activity: %1").arg(
			            QDateTime::fromSecsSinceEpoch(qint64(last->second)).toString("yyyy-MM-dd hh:mm"));
		item->setToolTip(COLUMN_PRESENCE, tip);

		const bool tunnel = mesh && !own && m.mReachable;
		item->setIcon(COLUMN_TUNNEL, tunnel ? FilesDefs::getIconFromQtResourcePath(":/icons/textedit/link.png") : QIcon());
		item->setData(COLUMN_TUNNEL, ROLE_SORT, tunnel ? 0 : 1);
		item->setToolTip(COLUMN_TUNNEL, tunnel ? tr("Direct tunnel between this member and you")
		                 : own || !online ? QString() : tr("Reached through other members"));
	}
	if(!mInfo.mMembers.empty()) mPresenceKnown = true;
}

void DistantRoomWidget::updateAvatars()
{
	for(QTreeWidgetItem* i : memberItems())
		if(GxsIdRSTreeWidgetItem* item = dynamic_cast<GxsIdRSTreeWidgetItem*>(i))
			item->forceUpdate();
}

QString DistantRoomWidget::authorName(const RsDistantRoomMessage& msg) const
{
	if(!msg.mAuthorName.empty()) return QString::fromUtf8(msg.mAuthorName.c_str());
	for(const RsDistantRoomMember& m : mInfo.mMembers)
		if(m.mId == msg.mAuthor && !m.mName.empty()) return QString::fromUtf8(m.mName.c_str());
	return shortId(msg.mAuthor);
}

void DistantRoomWidget::renderMessages()
{
	QScrollBar* bar = mHistory->verticalScrollBar();
	const bool atBottom = bar->value() >= bar->maximum() - 4;
	const int position = bar->value();

	const QDate today = QDate::currentDate();
	QString html;
	for(const RsDistantRoomMessage& m : mMessages)
	{
		const QDateTime when = QDateTime::fromSecsSinceEpoch(qint64(m.mSendTime));
		const QString time = when.date() == today ? when.toString("hh:mm") : when.toString("yyyy-MM-dd hh:mm");
		QString text = QString::fromUtf8(m.mText.c_str()).toHtmlEscaped();
		text.replace("\n", "<br/>");
		html += QString("<p style=\"margin:2px 0\"><span style=\"color:#808080\">%1</span> <b>%2</b>%3 %4</p>")
		        .arg(time, authorName(m).toHtmlEscaped(),
		             m.mAuthor == mInfo.mOwnId ? QString(" <span style=\"color:#808080\">(%1)</span>").arg(tr("you")) : QString(),
		             text);
	}
	mHistory->setHtml(html);

	if(atBottom) bar->setValue(bar->maximum());
	else bar->setValue(position);
}

void DistantRoomWidget::fetchMessages()
{
	if(!isVisible()) return;
	// A member turns inactive by the time alone.
	if(QDateTime::currentMSecsSinceEpoch() - mPresenceShownMs >= PRESENCE_REFRESH_MS) updatePresence();
	if(mFetching) return;

	// The rooms revision moves with every message stored: nothing new while it stays.
	uint64_t revision = 0;
	rsDistantRooms->getRoomsRevision(revision);
	if(mFetchedOnce && revision == mFetchedRevision) return;
	mFetchedOnce = true;
	mFetchedRevision = revision;
	mFetching = true;

	// Several messages can be stored in the same millisecond (a catch-up):
	// read that millisecond again, mHave drops what we hold.
	const RsDistantRoomId roomId = mRoomId;
	const rstime_t since = mLastRecvMs > 0 ? mLastRecvMs - 1 : 0;
	distantRoomsAsync(this, [roomId, since]()
	{
		std::vector<RsDistantRoomMessage> msgs;
		bool ok = rsDistantRooms->getRoomMessages(roomId, since, msgs);
		return std::make_pair(ok, msgs);
	},
	[](DistantRoomWidget* w, const std::pair<bool, std::vector<RsDistantRoomMessage> >& r)
	{
		w->mFetching = false;
		if(!r.first) return;

		bool added = false;
		for(const RsDistantRoomMessage& m : r.second)
		{
			w->mLastRecvMs = std::max(w->mLastRecvMs, m.mRecvTime);
			if(!w->mHave.insert(std::make_pair(m.mAuthor, m.mCounter)).second) continue;
			w->mMessages.push_back(m);
			// The earlier of both clocks: a message caught up late is old, the author's clock may be ahead.
			rstime_t& last = w->mLastActive[m.mAuthor];
			last = std::max(last, std::min(m.mSendTime, m.mRecvTime / 1000));
			added = true;
		}
		if(!added) return;

		std::stable_sort(w->mMessages.begin(), w->mMessages.end(),
		                 [](const RsDistantRoomMessage& a, const RsDistantRoomMessage& b)
		{ return a.mSendTime < b.mSendTime; });
		w->renderMessages();
		w->updatePresence();
	});
}

void DistantRoomWidget::sendMessage()
{
	const QString text = mInput->text().trimmed();
	if(text.isEmpty() || !mayPost()) return;

	mInput->clear();
	mSend->setEnabled(false);

	const RsDistantRoomId roomId = mRoomId;
	const std::string utf8 = text.toUtf8().constData();
	distantRoomsAsync(this, [roomId, utf8]()
	{
		uint64_t counter = 0;
		return rsDistantRooms->sendRoomMessage(roomId, utf8, counter);
	},
	[text](DistantRoomWidget* w, bool ok)
	{
		w->mSend->setEnabled(w->mayPost());
		if(!ok)
		{
			if(w->mInput->text().isEmpty()) w->mInput->setText(text);
			QMessageBox::warning(w, tr("Distant chat room"), tr("The message could not be sent: you may not post in this room."));
			return;
		}
		w->fetchMessages();
	});
}

void DistantRoomWidget::invite()
{
	const QString name = QString::fromUtf8(mInfo.mName.c_str());
	if(mInfo.mPolicy.mPublic) DistantRoomLinkDialog(mRoomId, name, this).exec();
	else InviteDistantRoomDialog(mRoomId, name, this).exec();
	emit roomChanged();
}

void DistantRoomWidget::editSettings()
{
	DistantRoomSettingsDialog dialog(mRoomId, mInfo.mPolicy, this);
	if(dialog.exec() == QDialog::Accepted) emit roomChanged();
}

void DistantRoomWidget::eraseHistory()
{
	if(QMessageBox::question(this, tr("Erase history"),
	                         tr("Erase the messages of this room kept on this node?"),
	                         QMessageBox::Yes | QMessageBox::No, QMessageBox::No) != QMessageBox::Yes)
		return;

	const RsDistantRoomId roomId = mRoomId;
	distantRoomsAsync(this, [roomId]() { return rsDistantRooms->eraseRoomHistory(roomId); },
	[](DistantRoomWidget* w, bool ok)
	{
		if(!ok) return;
		w->mMessages.clear();
		w->mHave.clear();
		w->mLastRecvMs = 0;
		w->renderMessages();
		emit w->roomChanged();
	});
}

void DistantRoomWidget::leave()
{
	QString question = tr("You will leave the room and stop receiving its messages. Leave?");
	if(mInfo.mClosed)
		question = tr("The room is closed. Forget it here, with its history?");
	else if(mInfo.mRemoved)
		question = tr("You were expelled from this room. Forget it here, with its history?");
	else if(mInfo.mOwnRole == RsDistantRoomRole::OWNER)
		question = tr("You own this room: leaving closes it. Every member keeps it, read only, and nobody can post "
		              "in it any more. Leave?");
	if(QMessageBox::question(this, tr("Leave the room"), question,
	                         QMessageBox::Yes | QMessageBox::No, QMessageBox::No) != QMessageBox::Yes)
		return;

	const RsDistantRoomId roomId = mRoomId;
	distantRoomsAsync(this, [roomId]() { return rsDistantRooms->leaveRoom(roomId); },
	[](DistantRoomWidget* w, bool ok)
	{
		if(!ok) QMessageBox::warning(w, tr("Leave the room"), tr("The room could not be left."));
		emit w->roomChanged();
	});
}

void DistantRoomWidget::memberContextMenu(const QPoint& pos)
{
	QTreeWidgetItem* item = mMembers->itemAt(pos);
	if(!item) return;
	const QString idText = item->data(COLUMN_MEMBER, ROLE_MEMBER_ID).toString();
	if(idText.isEmpty()) return;
	const RsGxsId id(idText.toStdString());

	RsDistantRoomRole role = RsDistantRoomRole::NONE;
	for(const RsDistantRoomMember& m : mInfo.mMembers)
		if(m.mId == id) role = m.mRole;

	QMenu menu(this);
	menu.addAction(tr("Copy identity id"), [idText]() { QApplication::clipboard()->setText(idText); });

	// Owner: anyone but itself. Admins: readers and writers.
	const bool mayManage = id != mInfo.mOwnId && role != RsDistantRoomRole::OWNER
	        && ( mInfo.mOwnRole == RsDistantRoomRole::OWNER
	             || (mInfo.mOwnRole == RsDistantRoomRole::ADMIN && role < RsDistantRoomRole::ADMIN) );
	if(mayManage)
	{
		menu.addSeparator();
		QList<RsDistantRoomRole> roles;
		roles << RsDistantRoomRole::READER << RsDistantRoomRole::WRITER;
		if(mInfo.mOwnRole == RsDistantRoomRole::OWNER) roles << RsDistantRoomRole::ADMIN;
		for(RsDistantRoomRole r : roles)
		{
			QAction* a = menu.addAction(tr("Make %1").arg(distantRoomRoleName(r).toLower()),
			                            [this, id, r]() { setMemberRole(id, r); });
			a->setEnabled(r != role);
		}
		menu.addSeparator();
		menu.addAction(tr("Expel"), [this, id]() { expelMember(id); });
	}
	menu.exec(mMembers->viewport()->mapToGlobal(pos));
}

void DistantRoomWidget::setMemberRole(const RsGxsId& id, RsDistantRoomRole role)
{
	const RsDistantRoomId roomId = mRoomId;
	distantRoomsAsync(this, [roomId, id, role]() { return rsDistantRooms->setMemberRole(roomId, id, role); },
	[](DistantRoomWidget* w, bool ok)
	{
		if(!ok) QMessageBox::warning(w, tr("Distant chat room"), tr("The role could not be changed."));
		emit w->roomChanged();
	});
}

void DistantRoomWidget::expelMember(const RsGxsId& id)
{
	if(QMessageBox::question(this, tr("Expel"),
	                         tr("Expel this member? It will no longer receive the messages of the room."),
	                         QMessageBox::Yes | QMessageBox::No, QMessageBox::No) != QMessageBox::Yes)
		return;

	const RsDistantRoomId roomId = mRoomId;
	distantRoomsAsync(this, [roomId, id]() { return rsDistantRooms->expelMember(roomId, id); },
	[](DistantRoomWidget* w, bool ok)
	{
		if(!ok) QMessageBox::warning(w, tr("Expel"), tr("The member could not be expelled."));
		emit w->roomChanged();
	});
}
