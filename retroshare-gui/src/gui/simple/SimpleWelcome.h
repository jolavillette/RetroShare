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

#include "retroshare/rstypes.h"

class QLabel;
class QLineEdit;
class QPushButton;

/**
 * First start of the simple interface: a nickname, nothing else. The profile is a Tor one, made in the
 * background with a generated passphrase that RetroShare keeps (SimpleUi::storePassphrase), so that the user
 * never has to know or type it.
 */
class SimpleWelcome: public QDialog
{
	Q_OBJECT
public:
	explicit SimpleWelcome(QWidget *parent = nullptr);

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
	SimpleLogin(const RsPeerId& id, const QString& nickname, QWidget *parent = nullptr);

	/// The user asked for the classic login window (another profile, options).
	bool wantsClassic() const { return mWantsClassic; }

private slots:
	void open();
	void classic();

private:
	RsPeerId mId;
	QLineEdit *mPassword;
	QPushButton *mOpen;
	QLabel *mState;
	bool mWantsClassic;
};
