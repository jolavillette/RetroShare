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

#include <QElapsedTimer>

#include "retroshare/rsgxsifacetypes.h"
#include "retroshare/rstypes.h"

class QComboBox;
class QLabel;
class QTimer;
class QLineEdit;
class QProgressBar;
class QPushButton;
class SimpleScene;

/// The steps of a start: a picture that builds up with them, then one line each: a light (grey, orange while it runs,
/// green), what it is, how far.
class SimpleSteps: public QWidget
{
	Q_OBJECT
public:
	enum Step { PROFILE, TOR, FRIENDS, CONNECTIONS, CHANNELS, FOLLOW, POSTS, COUNT };
	enum State { WAITING, RUNNING, DONE };

	/// first_start: a new profile, which goes through all the steps.
	explicit SimpleSteps(bool first_start, QWidget *parent = nullptr);
	~SimpleSteps() override;
	void set(Step step, State state, const QString& detail = QString());
	State state(Step step) const { return mStates[step]; }
	void setCount(Step step, int count);	///< for the picture: friends, connections, channels...; per cent for TOR
	void setName(const QString& name);	///< of the user, in the picture
	void profileMade();	///< keeps the time the profile took, for the list of the next window
	void addProfileTime();	///< counts it here

private slots:
	void blink();
	void moveBar();

private:
	void paintLight(int step);
	void keepTime(int step);
	void showTimes();
	double partDone(int step) const;	// 0 to 1

	SimpleScene *mScene;
	int mTorPercent;
	QLabel *mLights[COUNT];
	QLabel *mDetails[COUNT];
	QLabel *mTimes[COUNT];
	QLabel *mTotal;
	State mStates[COUNT];
	QElapsedTimer mClock;	// since the first step began; the two arrays below in milliseconds of it
	qint64 mBegin[COUNT];
	qint64 mTook[COUNT];
	qint64 mBefore = 0;	// time spent before this list was shown
	static qint64 sProfileTime;
	static double sProfileShown;
	QProgressBar *mBar;	// all the steps together, by the time they take
	double mExpected[COUNT];	// milliseconds
	double mShown = 0;
	bool mFirst;
	bool mStarted;
	bool mBright;
};

/**
 * The start of the simple interface, from the password to the window of the simple interface: nothing else shows
 * meanwhile. For a new profile it goes on until the first posts are there: friends from the friend server,
 * channels from them, the most popular ones followed, all without a click.
 */
class SimpleStart: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleStart(bool new_profile);

	bool newProfile() const { return mNew; }
	void torReady();	///< Tor runs; the library starts, which keeps the GUI thread busy
	void followNetwork();	///< the library runs: watch friends, channels and posts

signals:
	void finished();	///< the window of the simple interface can open

protected:
	void closeEvent(QCloseEvent *event) override;

private slots:
	void tick();

private:
	static QString torText();
	void loadChannels();
	void followChannels(const std::vector<RsGroupMetaData>& channels);

	SimpleSteps *mSteps;
	QLabel *mHint;
	QPushButton *mOpen;
	QTimer *mTimer;
	QElapsedTimer mSince;	// since the step that runs began
	QElapsedTimer mSame;	// since the number of channels, then of posts, last changed
	bool mNew;
	bool mNetwork;
	bool mLoading;
	bool mFollowing;
	int mTicks;
	int mOnline;	// friends connected at the last tick
	int mAskAt;	// tick of the next request for channels and posts, 0 for none
	int mChannels;
	int mPosts;
};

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
	void showForm(bool form);

private:
	QLineEdit *mNick;
	QLineEdit *mPassword;
	QLineEdit *mPassword2;
	QPushButton *mGo;
	QPushButton *mClassic;
	QLabel *mState;
	QLabel *mTitle;
	QLabel *mHint;
	SimpleSteps *mSteps;	// takes the place of the form while the profile is made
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
