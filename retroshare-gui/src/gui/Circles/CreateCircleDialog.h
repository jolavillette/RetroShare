/*******************************************************************************
 * retroshare-gui/src/gui/Circles/CreateCirclesDialog.h                        *
 *                                                                             *
 * LibResAPI: API for local socket server                                      *
 *                                                                             *
 * Copyright (C) 2012, Robert Fernie <retroshare.project@gmail.com>            *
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

#ifndef MRK_CREATE_CIRCLE_DIALOG_H
#define MRK_CREATE_CIRCLE_DIALOG_H

#include "ui_CreateCircleDialog.h"

#include <retroshare/rsgxscircles.h>
#include <QDialog>
#include <QImage>

class CreateCircleDialog : public QDialog
{
	Q_OBJECT

public:
	CreateCircleDialog();
	~CreateCircleDialog();

	void editNewId(bool isExternal);
	void editExistingId(const RsGxsGroupId &circleId, const bool &clearList = true, bool readonly=true);
	void addMember(const QString &keyId, const QString &idtype, const QString &nickname, const QIcon &icon);
	void addMember(const QString &keyId, const QString &idtype, const QString &nickname);
	void addMember(const RsGxsIdGroup &idGroup);
	void addCircle(const RsGxsCircleDetails &cirDetails);

private slots:

    void addMember();
	void removeMember();

	void updateCircleType(bool b);
	void selectedId(QTreeWidgetItem*, QTreeWidgetItem*);
	void selectedMember(QTreeWidgetItem*, QTreeWidgetItem*);

	void createCircle();
	void filterChanged(const QString &text);
	void createNewGxsId();
	void idTypeChanged();
	void updateMembership();
	
	/** Create the context popup menu and it's submenus */
	void IdListCustomPopupMenu( QPoint point );
	void MembershipListCustomPopupMenu( QPoint point);

private:

	void updateCircleGUI();

	void setupForPersonalCircle();
	void setupForExternalCircle();

	bool mIsExistingCircle;
	bool mIsExternalCircle;
    bool mReadOnly;
    bool mIdentitiesLoading;
    bool mCircleLoading;
    bool mCircleMembersAdded; // the members of the loaded circle are in the member list, which holds the user's choice from then on

	void loadCircle(const RsGxsGroupId& groupId);
	void loadIdentities();
	void requestCircle(const RsGxsGroupId& groupId, int attemptsLeft);
	void requestIdentities(int attemptsLeft);

	// A load that fails is tried again every LOAD_RETRY_MS, at most LOAD_ATTEMPTS times.
	static constexpr int LOAD_ATTEMPTS = 30;
	static constexpr int LOAD_RETRY_MS = 1000;
	
	void filterIds();
	// An identity of the list, with everything that does not need the GUI thread
	// read or decoded on the thread that loads them.
	struct PreparedIdentity
	{
		RsGxsId id;
		QString keyId;
		QString nickname;
		QString idtype;    // name of the signing node
		QString tooltip;
		QImage avatar;     // null: none, or not readable
		bool isSigned = false;
		bool isSignedByFriendNode = false;
	};

	void fillIdentitiesList(const std::vector<PreparedIdentity>& identities);

	RsGxsCircleGroup mCircleGroup; // for editting existing Circles.
	bool mClearList;

	/** Qt Designer generated object */
	Ui::CreateCircleDialog ui;
};

#endif
