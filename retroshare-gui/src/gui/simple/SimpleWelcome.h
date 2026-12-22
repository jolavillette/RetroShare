/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleWelcome.h                               *
 *                                                                             *
 * Copyright (C) 2026 RetroShare Team <contact@retroshare.cc>                  *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify       *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,            *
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

#include <utility>
#include <vector>

#include "retroshare/rstypes.h"

class QComboBox;
class QLabel;
class QLineEdit;
class QPushButton;

/**
 * A new profile of the simple interface: a nickname and a password. The profile is a Tor one, made in the
 * background.
 */
class SimpleWelcome: public QDialog
{
	Q_OBJECT
public:
	/// from_login: opened by "New profile" of the password window, to which it goes back.
	explicit SimpleWelcome(bool from_login = false, QWidget *parent = nullptr);

	/// The user asked for the classic profile creation instead.
	bool wantsClassic() const { return mWantsClassic; }

public slots:
	void reject() override;

private slots:
	void start();
	void classic();
	void finished(bool ok, QString error);

private:
	QLineEdit *mNick;
	QLineEdit *mPassword;
	QLineEdit *mPassword2;
	QPushButton *mGo;
	QPushButton *mClassic;
	QLabel *mState;
	bool mWantsClassic;
	bool mBusy;
};

/// The start of a profile made by the simple first start: its password, nothing else.
class SimpleLogin: public QDialog
{
	Q_OBJECT
public:
	/// profiles: those of the simple interface, with their nicknames; current is the one shown first.
	/// others: profiles of the classic interface exist too, a link leads to their login window.
	SimpleLogin(const std::vector<std::pair<RsPeerId,QString> >& profiles, const RsPeerId& current, bool others,
	            QWidget *parent = nullptr);

	/// The user asked for the login window of the classic interface.
	bool wantsClassic() const { return mWantsClassic; }

	/// The user asked for a new profile.
	bool wantsNew() const { return mWantsNew; }

private slots:
	void open();
	void classic();
	void newProfile();

private:
	std::vector<std::pair<RsPeerId,QString> > mProfiles;
	QComboBox *mChoice;	// null with one profile
	QLineEdit *mPassword;
	QPushButton *mOpen;
	QLabel *mState;
	bool mWantsClassic;
	bool mWantsNew;
};
