/*******************************************************************************
 * retroshare-gui/src/gui/chat/DistantRoomDialogs.h                            *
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

#include <QDialog>
#include <QPointer>

#include "retroshare/rsdistantrooms.h"
#include "util/qtthreadsutils.h"

class QCheckBox;
class QComboBox;
class QDialogButtonBox;
class QFormLayout;
class QLabel;
class QLineEdit;
class QPlainTextEdit;
class QSpinBox;
class GxsIdChooser;
class RetroShareLink;

/**
 * The object the distant rooms calls run on: one thread for all of them,
 * started at the first call and stopped when the application quits. Call it
 * from the GUI thread.
 */
QObject* distantRoomsWorker();

/**
 * Runs work() off the GUI thread, then done(obj, result) on the GUI thread if
 * obj still exists. The distant rooms calls may wait on identities and keys.
 * They run one at a time, in order, on distantRoomsWorker(): no thread is
 * created per call.
 */
template<class Obj, class Work, class Done>
void distantRoomsAsync(Obj* obj, Work work, Done done)
{
	QPointer<Obj> guard(obj);
	QMetaObject::invokeMethod(distantRoomsWorker(), [guard, work, done]()
	{
		auto result = work();
		RsQThreadUtils::postToObject([guard, done, result]()
		{
			if(guard) done(guard.data(), result);
		});
	}, Qt::QueuedConnection);
}

QString distantRoomRoleName(RsDistantRoomRole role);

/** Room rules, as the create dialog shows them. */
class DistantRoomPolicyBox : public QWidget
{
	Q_OBJECT

public:
	explicit DistantRoomPolicyBox(QWidget* parent = nullptr);

	/// also says whether the room has a host: the rules shown follow
	void setPolicy(const RsDistantRoomPolicy& policy);
	RsDistantRoomPolicy policy() const;
	/// A room without a host: no retention by a host, and every member holds
	/// the member list, so it cannot be hidden.
	void setMesh(bool mesh);

private:
	/// A public room has no owner nor roles: only its history is set.
	void setPublic(bool isPublic);

	QFormLayout* mForm;
	QCheckBox* mOneWay;
	QComboBox* mJoinRole;
	QComboBox* mListVisibility;
	QSpinBox* mRetentionDays;
	QSpinBox* mHistoryDays;
	RsDistantRoomRouting mRouting;
	uint8_t mChords;
	bool mPublic;
};

/** Creates a public room: no host, no owner, every member may invite. */
class CreateDistantRoomDialog : public QDialog
{
	Q_OBJECT

public:
	explicit CreateDistantRoomDialog(QWidget* parent = nullptr);
	const RsDistantRoomId& roomId() const { return mRoomId; }

public slots:
	void accept() override;

private:
	QLineEdit* mName;
	GxsIdChooser* mOwner;
	DistantRoomPolicyBox* mPolicy;
	QLabel* mState;
	QDialogButtonBox* mButtons;
	RsDistantRoomId mRoomId;
};

/**
 * Joins a room: a public one with its link, another one with the invitation text
 * made for one of our identities.
 */
class JoinDistantRoomDialog : public QDialog
{
	Q_OBJECT

public:
	/// link: the room to join; nullptr asks for the link or the invitation
	explicit JoinDistantRoomDialog(QWidget* parent = nullptr, const RetroShareLink* link = nullptr);
	const RsDistantRoomId& roomId() const { return mRoomId; }

public slots:
	void accept() override;

private slots:
	void textChanged();

private:
	/// The invitation of a public room: the one of the link opened or pasted; empty if none.
	QString publicInvitation() const;

	QString mLinkInvitation;
	QPlainTextEdit* mText;
	QLabel* mOwnIdLabel;
	GxsIdChooser* mOwnId;
	QLabel* mState;
	QDialogButtonBox* mButtons;
	RsDistantRoomId mRoomId;
};
