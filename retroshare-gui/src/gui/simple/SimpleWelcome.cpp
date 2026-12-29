/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleWelcome.cpp                             *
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

#include "SimpleWelcome.h"
#include "SimpleScene.h"
#include "SimpleUi.h"
#include "SimpleWindow.h"

#include <QApplication>
#include <QCloseEvent>
#include <QComboBox>
#include <QFontMetrics>
#include <QGridLayout>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QListView>
#include <QPointer>
#include <QProgressBar>
#include <QPushButton>
#include <QRegularExpression>
#include <QSettings>
#include <QTimer>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <thread>

#include "rshare.h"
#include "retroshare/rsgxschannels.h"
#include "retroshare/rsgxsflags.h"
#include "retroshare/rsinit.h"
#include "retroshare/rspeers.h"
#include "retroshare/rstor.h"
#include "util/qtthreadsutils.h"
#include "util/rsrandom.h"
#include "util/rsthreads.h"

static const char *WELCOME_STYLE = R"(
QWidget { background: #0E1014; color: #ECEEF2; font-size: 12pt; }
QLabel#title { font-size: 22pt; font-weight: bold; }
QLabel#hint { color: #A9B0BC; }
QLineEdit { background: #1A1E26; border: 1px solid #2A303B; border-radius: 8px; padding: 10px 12px; }
QLineEdit:focus { border-color: #FF9F43; }
QComboBox { background: #1A1E26; border: 1px solid #2A303B; border-radius: 8px; padding: 10px 12px; }
QComboBox::drop-down { border: none; width: 28px; }
QComboBox QAbstractItemView { background: #1A1E26; border: 1px solid #2A303B; outline: 0; }
QComboBox QAbstractItemView::item { padding: 8px 12px; min-height: 24px; }
QComboBox QAbstractItemView::item:selected { background: #FF9F43; color: #17120A; }
QPushButton { background: #FF9F43; color: #17120A; font-weight: bold; border: none; border-radius: 8px; padding: 10px 16px; }
QPushButton:disabled { background: #262C36; color: #5B6372; }
QProgressBar { background: #1A1E26; border: none; border-radius: 5px; }
QProgressBar::chunk { background: #FF9F43; border-radius: 5px; }
QPushButton#link { background: transparent; color: #A9B0BC; font-weight: normal; text-decoration: underline; }
)";

/******************************************************************************/

qint64 SimpleSteps::sProfileTime = 0;
double SimpleSteps::sProfileShown = 0;

static QString inSeconds(qint64 ms)
{
	const int s = int(ms / 1000);
	return s < 60? QObject::tr("%1 s").arg(s) : QObject::tr("%1 min %2 s").arg(s / 60).arg(s % 60, 2, 10, QChar('0'));
}

// How long each step takes, in seconds, on a computer that has not measured it yet: a first start, then the next ones.
static const double USUAL_FIRST[SimpleSteps::COUNT] = { 4, 25, 15, 8, 60, 3, 15 };
static const double USUAL_NEXT[SimpleSteps::COUNT] = { 0, 15, 8, 0, 0, 0, 0 };
static const int BAR_MAX = 1000;

// The times measured here, beside the profiles: they are needed before one is open.
static QString timesFile()
{
	return QString::fromUtf8(RsAccounts::ConfigDirectory().c_str()) + "/simple-ui.ini";
}

static QString timeKey(bool first, int step)
{
	return QString("StepTimes/%1%2").arg(first? "first" : "next").arg(step);
}

SimpleSteps::SimpleSteps(bool first_start, QWidget *parent): QWidget(parent), mTorPercent(-1), mFirst(first_start),
    mStarted(false), mBright(true)
{
	const QSettings times(timesFile(), QSettings::IniFormat);
	for(int i = 0; i < COUNT; ++i)
	{
		const double usual = (mFirst? USUAL_FIRST : USUAL_NEXT)[i];
		mExpected[i] = 1000 * qBound(usual / 4, times.value(timeKey(mFirst, i), usual).toDouble(), usual * 4);
	}

	const QString names[COUNT] = {
		tr("Creating your profile"),
		tr("Connecting to Tor"),
		mFirst? tr("Finding friends") : tr("Opening your profile"),
		tr("Connecting to friends"),
		tr("Receiving channels"),
		tr("Following the most popular channels"),
		tr("Receiving posts and posters"),
	};

	setMinimumWidth(640);	// room for the names, the details and the times
	QVBoxLayout *l = new QVBoxLayout(this);
	l->setContentsMargins(0, 0, 0, 8);
	mScene = new SimpleScene(mFirst);
	l->addWidget(mScene);
	QGridLayout *g = new QGridLayout;
	l->addLayout(g);
	g->setContentsMargins(0, 8, 0, 0);
	g->setHorizontalSpacing(14);
	g->setVerticalSpacing(8);
	g->setColumnStretch(1, 1);

	QFont style_font = font();	// the one of WELCOME_STYLE, which applies later
	style_font.setPointSize(12);
	for(int i = 0; i < COUNT; ++i)
	{
		mStates[i] = WAITING;
		mBegin[i] = mTook[i] = 0;
		mLights[i] = new QLabel;
		mLights[i]->setFixedSize(16, 16);
		mDetails[i] = new QLabel;
		mDetails[i]->setObjectName("hint");
		g->addWidget(mLights[i], i, 0);
		QLabel *name = new QLabel(names[i]);
		name->setMinimumWidth(QFontMetrics(style_font).boundingRect(names[i]).width() + 12);
		g->addWidget(name, i, 1);
		g->addWidget(mDetails[i], i, 2, Qt::AlignRight);
		mTimes[i] = new QLabel;
		mTimes[i]->setMinimumWidth(100);	// the other columns do not move when a minute is reached
		mTimes[i]->setAlignment(Qt::AlignRight | Qt::AlignVCenter);
		g->addWidget(mTimes[i], i, 3);
		paintLight(i);
		if(!mFirst && (i == PROFILE || i > FRIENDS))	// a profile that has its friends and channels opens before
			for(QWidget *w: std::initializer_list<QWidget*>{ mLights[i], name, mDetails[i], mTimes[i] })
				w->hide();
	}
	g->addWidget(new QLabel(tr("Total")), COUNT, 1);
	mTotal = new QLabel;
	mTotal->setAlignment(Qt::AlignRight | Qt::AlignVCenter);
	g->addWidget(mTotal, COUNT, 3);

	mBar = new QProgressBar;
	mBar->setRange(0, BAR_MAX);
	mBar->setTextVisible(false);
	mBar->setFixedHeight(10);
	g->addWidget(mBar, COUNT + 1, 0, 1, 4);
	QTimer *moves = new QTimer(this);
	connect(moves, SIGNAL(timeout()), this, SLOT(moveBar()));
	moves->start(100);

	QTimer *timer = new QTimer(this);
	connect(timer, SIGNAL(timeout()), this, SLOT(blink()));
	timer->start(500);
}

SimpleSteps::~SimpleSteps()
{
	// The last step of a start that is not the first ends when this window makes room for the main one.
	if(!mFirst && mStates[FRIENDS] == RUNNING)
	{
		mTook[FRIENDS] = mClock.elapsed() - mBegin[FRIENDS];
		keepTime(FRIENDS);
	}
}

// Half of what was known, half of this time: one slow start does not count for all.
void SimpleSteps::keepTime(int step)
{
	QSettings times(timesFile(), QSettings::IniFormat);
	times.setValue(timeKey(mFirst, step), (mExpected[step] + mTook[step]) / 2000.0);
}

void SimpleSteps::paintLight(int i)
{
	const char *color = mStates[i] == DONE? "#3DDC84" : mStates[i] == WAITING? "#2A303B" : mBright? "#FF9F43" : "#7A5228";
	mLights[i]->setStyleSheet(QString("background: %1; border-radius: 8px;").arg(color));
}

void SimpleSteps::blink()
{
	mBright = !mBright;
	for(int i = 0; i < COUNT; ++i)
		if(mStates[i] == RUNNING)
			paintLight(i);
	showTimes();
}

// By the time the step usually takes; one that lasts longer slows down but does not stop.
double SimpleSteps::partDone(int i) const
{
	if(mStates[i] != RUNNING || mExpected[i] <= 0)
		return mStates[i] == DONE? 1 : 0;
	const double t = double(mClock.elapsed() - mBegin[i]) / mExpected[i];
	return t < 0.7? t : 1 - 0.3 * std::exp(-(t - 0.7) / 0.3);
}

void SimpleSteps::setCount(Step step, int count)
{
	if(step == TOR)
		mTorPercent = count;
	else
		mScene->setCount(SimpleScene::Part(step), count);
}

void SimpleSteps::setName(const QString& name)
{
	mScene->setName(name);
}

// The part of the whole time that has passed; the bar never goes back.
void SimpleSteps::moveBar()
{
	double all = 0, done = 0;
	for(int i = 0; i < COUNT; ++i)
	{
		all += mExpected[i];
		if(mStates[i] == DONE)
			done += mExpected[i];
		else if(mStates[i] == RUNNING)
			done += mExpected[i] * partDone(i);
		const double progress = i == TOR && mTorPercent >= 0? mTorPercent / 100.0 : partDone(i);
		mScene->setPart(SimpleScene::Part(i), mStates[i] == RUNNING, mStates[i] == DONE, progress);
	}
	if(all <= 0)
		return;
	const double target = BAR_MAX * done / all;
	if(target > mShown)
		mShown += (target - mShown) * 0.25;
	mBar->setValue(int(mShown + 0.5));
}

void SimpleSteps::showTimes()
{
	if(!mStarted)
		return;
	bool running = false;
	for(int i = 0; i < COUNT; ++i)
	{
		running = running || mStates[i] != DONE;
		if(mStates[i] != WAITING)
			mTimes[i]->setText(inSeconds(mStates[i] == RUNNING? mClock.elapsed() - mBegin[i] : mTook[i]));
	}
	if(running)
		mTotal->setText(inSeconds(mClock.elapsed() + mBefore));
}

void SimpleSteps::profileMade()
{
	sProfileTime = mClock.elapsed() - mBegin[PROFILE];
	sProfileShown = mShown;
}

void SimpleSteps::addProfileTime()
{
	mTook[PROFILE] = mBefore = sProfileTime;
	mShown = sProfileShown;	// the bar goes on from where it was in the window before
	showTimes();
}

void SimpleSteps::set(Step step, State state, const QString& detail)
{
	mDetails[step]->setText(detail);
	if(mStates[step] == state)
		return;
	if(!mStarted)
	{
		mStarted = true;
		mClock.start();
	}
	if(state == DONE)
	{
		mTook[step] = mStates[step] == RUNNING? mClock.elapsed() - mBegin[step] : 0;
		if(mStates[step] == RUNNING)
			keepTime(step);
	}
	else
		mBegin[step] = mClock.elapsed();
	mStates[step] = state;
	paintLight(step);
	showTimes();
	if(state == DONE)	// a step that was over before this list was shown is drawn as such
		mScene->setPart(SimpleScene::Part(step), false, true, 1, mTook[step] == 0 && step == PROFILE);
}

/******************************************************************************/

static const int START_CHANNELS = 12;	// followed for a new profile
static const int START_POSTS = 12;	// enough to fill the first screen

SimpleStart::SimpleStart(bool new_profile): QWidget(nullptr, Qt::Window), mNew(new_profile), mNetwork(false), mLoading(false),
    mFollowing(false), mTicks(0), mOnline(0), mAskAt(0), mChannels(0), mPosts(0)
{
	setWindowTitle(tr("RetroShare"));
	setStyleSheet(WELCOME_STYLE);
	setMinimumWidth(520);

	QVBoxLayout *l = new QVBoxLayout(this);
	l->setContentsMargins(36, 32, 36, 28);
	l->setSpacing(14);
	QLabel *title = new QLabel(mNew? tr("Getting everything ready") : tr("Opening RetroShare"));
	title->setObjectName("title");
	l->addWidget(title);

	mSteps = new SimpleSteps(mNew);
	RsPeerId own;
	RsPgpId pgp_id;
	std::string pgp_name, pgp_email, location;
	if(RsAccounts::GetPreferredAccountId(own) && RsAccounts::GetAccountDetails(own, pgp_id, pgp_name, pgp_email, location))
		mSteps->setName(QString::fromUtf8(pgp_name.c_str()));
	l->addWidget(mSteps);

	mHint = new QLabel(mNew? torText() : QString());
	mHint->setObjectName("hint");
	mHint->setWordWrap(true);
	l->addWidget(mHint);

	mOpen = new QPushButton(tr("Open RetroShare now, the rest goes on by itself"));
	mOpen->setObjectName("link");
	if(mNew)
	{
		// Room for two lines and for the link from the start: the window does not grow later.
		ensurePolished();
		mHint->ensurePolished();
		mHint->setMinimumHeight(2 * mHint->fontMetrics().lineSpacing() + 4);
		QSizePolicy policy = mOpen->sizePolicy();
		policy.setRetainSizeWhenHidden(true);
		mOpen->setSizePolicy(policy);
	}
	mOpen->hide();
	l->addWidget(mOpen);
	connect(mOpen, SIGNAL(clicked()), this, SIGNAL(finished()));

	mSteps->set(SimpleSteps::PROFILE, SimpleSteps::DONE);
	mSteps->set(SimpleSteps::TOR, SimpleSteps::RUNNING);
	if(mNew)
		mSteps->addProfileTime();

	mTimer = new QTimer(this);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(tick()));
	mTimer->start(1000);
	mSince.start();
	mSame.start();
}

QString SimpleStart::torText()
{
	return tr("The first connection to Tor can take up to 2 or 3 minutes. Nothing to do: the rest follows by itself, "
	          "and the next starts are much faster.");
}

void SimpleStart::torReady()
{
	mSteps->set(SimpleSteps::TOR, SimpleSteps::DONE);
	mSteps->set(SimpleSteps::FRIENDS, SimpleSteps::RUNNING, mNew? tr("starting RetroShare") : QString());
	mHint->setText(mNew? tr("Nothing to do: it all happens by itself, once. The next starts are much faster.") : QString());
	QCoreApplication::processEvents();
	repaint();
}

void SimpleStart::followNetwork()
{
	mNetwork = true;
	mSince.restart();
	mOpen->show();
	adjustSize();
	tick();
}

void SimpleStart::tick()
{
	if(!mNetwork)
	{
		if(mSteps->state(SimpleSteps::TOR) != SimpleSteps::RUNNING)
			return;
		if(!mNew && mSince.elapsed() > 20 * 1000)
			mHint->setText(tr("Tor is slower than usual: it can take up to 2 or 3 minutes."));
		// The startup loop runs the event queue while it waits for Tor, which drives this timer.
		const std::map<std::string,std::string> st = RsTor::bootstrapStatus();
		const auto p = st.find("progress");
		if(p != st.end() && !p->second.empty())
		{
			mSteps->set(SimpleSteps::TOR, SimpleSteps::RUNNING, QString::fromStdString(p->second) + " %");
			mSteps->setCount(SimpleSteps::TOR, atoi(p->second.c_str()));
		}
		return;
	}

	std::list<RsPeerId> friends, online;
	rsPeers->getFriendList(friends);
	rsPeers->getOnlineList(online);

	mSteps->setCount(SimpleSteps::FRIENDS, int(friends.size()));
	mSteps->setCount(SimpleSteps::CONNECTIONS, int(online.size()));
	if(friends.empty())
		mSteps->set(SimpleSteps::FRIENDS, SimpleSteps::RUNNING, tr("asking the friend server"));
	else
		mSteps->set(SimpleSteps::FRIENDS, SimpleSteps::DONE, tr("%1 found").arg(friends.size()));

	if(!online.empty())
	{
		if(mSteps->state(SimpleSteps::CONNECTIONS) != SimpleSteps::DONE)
		{
			mSince.restart();
			mSame.restart();
		}
		mSteps->set(SimpleSteps::CONNECTIONS, SimpleSteps::DONE, tr("%1 connected").arg(online.size()));
		if(mSteps->state(SimpleSteps::CHANNELS) == SimpleSteps::WAITING)
			mSteps->set(SimpleSteps::CHANNELS, SimpleSteps::RUNNING);
	}
	else if(!friends.empty() && mSteps->state(SimpleSteps::CONNECTIONS) != SimpleSteps::DONE)
		mSteps->set(SimpleSteps::CONNECTIONS, SimpleSteps::RUNNING, tr("through Tor"));

	if(mSince.elapsed() > 90 * 1000)
		mHint->setText(tr("Slower than usual, still working on it. You can open RetroShare now: the rest goes on by itself."));

	++mTicks;

	// Each friend is asked as soon as it is there, then again while something is missing, not at RetroShare's
	// next turn, up to a minute later. A moment after the connection: the services agree first.
	if(int(online.size()) > mOnline)
		mAskAt = mTicks + 2;
	mOnline = int(online.size());
#ifdef RS_GXS_CHANNELS_REQUEST_SYNCHRONIZATION
	if(mAskAt && mTicks >= mAskAt && mOnline > 0)
	{
		mAskAt = mTicks + 15;
		RsThread::async([]() { rsGxsChannels->requestSynchronization(); });
	}
#endif

	if(mTicks % 2 == 0)
		loadChannels();
}

void SimpleStart::loadChannels()
{
	if(mLoading || mFollowing || mSteps->state(SimpleSteps::CONNECTIONS) != SimpleSteps::DONE)
		return;
	mLoading = true;
	QPointer<SimpleStart> self(this);

	// Blocking channel calls: not on the GUI thread.
	RsThread::async([self]()
	{
		std::list<RsGroupMetaData> l;
		rsGxsChannels->getChannelsSummaries(l);
		std::vector<RsGroupMetaData> channels(l.begin(), l.end());
		int followed = 0, posts = 0;
		for(const RsGroupMetaData& g: channels)
			if(IS_GROUP_SUBSCRIBED(g.mSubscribeFlags))
			{
				++followed;
				std::vector<RsMsgMetaData> m;
				if(rsGxsChannels->getContentSummaries(g.mGroupId, m))
					posts += int(m.size());
			}

		RsQThreadUtils::postToObject([self,channels,followed,posts]()
		{
			if(!self)
				return;
			SimpleStart& s(*self);
			s.mLoading = false;

			if(s.mChannels != int(channels.size()) || s.mPosts != posts)
				s.mSame.restart();
			s.mChannels = int(channels.size());
			s.mPosts = posts;
			s.mSteps->setCount(SimpleSteps::CHANNELS, s.mChannels);
			s.mSteps->setCount(SimpleSteps::FOLLOW, followed);
			s.mSteps->setCount(SimpleSteps::POSTS, posts);

			// The list of channels comes in several parts: complete once it stops growing.
			const bool all = !channels.empty() && (followed > 0 || s.mSame.elapsed() > 6000);
			s.mSteps->set(SimpleSteps::CHANNELS, all? SimpleSteps::DONE : SimpleSteps::RUNNING,
			              channels.empty()? QString() : tr("%1 received").arg(channels.size()));
			if(!all)
				return;
			if(followed == 0)
			{
				s.followChannels(channels);
				return;
			}
			s.mSteps->set(SimpleSteps::FOLLOW, SimpleSteps::DONE, tr("%1 followed").arg(followed));

			const bool ready = posts >= START_POSTS || (posts > 0 && s.mSame.elapsed() > 10000);
			s.mSteps->set(SimpleSteps::POSTS, ready? SimpleSteps::DONE : SimpleSteps::RUNNING,
			              posts? tr("%1 received").arg(posts) : QString());
			if(ready)
				QTimer::singleShot(1200, self.data(), SIGNAL(finished()));	// the last light is seen green
		}, qApp);
	});
}

/* Films, series, music and games first, then the channels most friends follow; recent posts count. A channel whose name says it is for adults is
 * never followed on its own: it is in the list of channels, for whoever wants it. */
void SimpleStart::followChannels(const std::vector<RsGroupMetaData>& all)
{
	static const QRegularExpression adult("(^|[^a-z])(xxx|porn[a-z]*|jav|adults?|adultes?|sex[a-z]*|nsfw|hentai|erotic|erotique|18\\+)([^a-z]|$)",
	                                      QRegularExpression::CaseInsensitiveOption);
	std::vector<RsGroupMetaData> channels;
	for(const RsGroupMetaData& g: all)
		if(!adult.match(QString::fromUtf8(g.mGroupName.c_str())).hasMatch())
			channels.push_back(g);

	const rstime_t recent = time(nullptr) - 120 * 86400;
	auto score = [recent](const RsGroupMetaData& g)
	{
		const QString kind = SimpleChannelsPage::guessCategory(QString::fromUtf8(g.mGroupName.c_str()));
		const bool media = kind != "software" && kind != "other";
		return (media? 1000 : 0) + (g.mLastPost > recent? 5 : 0) + int(g.mPop);
	};
	std::sort(channels.begin(), channels.end(), [score](const RsGroupMetaData& a, const RsGroupMetaData& b)
	{ return score(a) > score(b); });
	if(channels.size() > size_t(START_CHANNELS))
		channels.resize(START_CHANNELS);

	if(channels.empty())
		return;

	mFollowing = true;
	mSteps->set(SimpleSteps::FOLLOW, SimpleSteps::RUNNING);
	QPointer<SimpleStart> self(this);

	RsThread::async([self,channels]()
	{
		for(const RsGroupMetaData& g: channels)
			SimpleUi::followChannel(g.mGroupId);
#ifdef RS_GXS_CHANNELS_REQUEST_SYNCHRONIZATION
		rsGxsChannels->requestSynchronization();
#endif
		RsQThreadUtils::postToObject([self]()
		{
			if(!self)
				return;
			self->mFollowing = false;
			self->mSince.restart();
			self->mSame.restart();
		}, qApp);
	});
}

void SimpleStart::closeEvent(QCloseEvent *event)
{
	event->ignore();
	// Before the library runs there is nothing to stop cleanly.
	if(mNetwork && QMessageBox::question(this, tr("Quit"), tr("Quit RetroShare?")) == QMessageBox::Yes)
		QCoreApplication::quit();
}

/******************************************************************************/

SimpleWelcome::SimpleWelcome(bool from_login, QWidget *parent): QDialog(parent), mWantsClassic(false), mBusy(false)
{
	setWindowTitle(tr("Welcome to RetroShare"));
	setStyleSheet(WELCOME_STYLE);
	setMinimumWidth(520);

	QVBoxLayout *l = new QVBoxLayout(this);
	l->setContentsMargins(36, 32, 36, 28);
	l->setSpacing(14);

	mTitle = new QLabel(from_login? tr("New profile") : tr("Welcome"));
	mTitle->setObjectName("title");
	l->addWidget(mTitle);

	mHint = new QLabel(tr("Choose a nickname: it is the name your friends will see. ")
#ifdef RS_AUTOLOGIN
	                   + tr("Then a password: this computer remembers it for you. Write it down all the same: nobody can give it back. ")
#else
	                   + tr("Then a password: RetroShare asks for it at each start. ")
#endif
	                   + tr("No account, no mail address."));
	mHint->setObjectName("hint");
	mHint->setWordWrap(true);
	l->addWidget(mHint);

	mSteps = new SimpleSteps(true);
	mSteps->hide();
	l->addWidget(mSteps);

	mNick = new QLineEdit;
	mNick->setPlaceholderText(tr("Your nickname"));
	mNick->setMaxLength(40);
	l->addWidget(mNick);

	mPassword = new QLineEdit;
	mPassword->setPlaceholderText(tr("Your password"));
	mPassword->setEchoMode(QLineEdit::Password);
	l->addWidget(mPassword);

	mPassword2 = new QLineEdit;
	mPassword2->setPlaceholderText(tr("Your password again"));
	mPassword2->setEchoMode(QLineEdit::Password);
	l->addWidget(mPassword2);

	// Continue is the only button Return presses: the link below must never become the default
	// button, even when it gets the focus while the profile is made.
	mGo = new QPushButton(tr("Continue"));
	mGo->setDefault(true);
	l->addWidget(mGo);

	mState = new QLabel(tr("Everything goes through Tor: nobody sees your address."));
	mState->setObjectName("hint");
	mState->setWordWrap(true);
	l->addWidget(mState);

	mClassic = new QPushButton(from_login? tr("Back") : tr("Advanced: create the profile with all its options"));
	mClassic->setObjectName("link");
	mClassic->setAutoDefault(false);
	l->addWidget(mClassic);

	connect(mGo, SIGNAL(clicked()), this, SLOT(start()));
	connect(mClassic, SIGNAL(clicked()), this, SLOT(classic()));
}

void SimpleWelcome::classic()
{
	if(mBusy)
		return;
	mWantsClassic = true;
	reject();
}

void SimpleWelcome::reject()
{
	// While the profile is made the window stays: closing it would leave a half-made profile.
	if(mBusy)
		return;
	QDialog::reject();
}

void SimpleWelcome::start()
{
	if(mBusy)
		return;

	const QString nick = mNick->text().trimmed();

	if(nick.length() < 3)
	{
		mState->setText(tr("A nickname of 3 characters at least, please."));
		return;
	}
	const QString password = mPassword->text();
	if(password.length() < 6)
	{
		mState->setText(tr("A password of 6 characters at least, please."));
		return;
	}
	if(password != mPassword2->text())
	{
		mState->setText(tr("The two passwords differ: type it again."));
		mPassword2->clear();
		mPassword2->setFocus();
		return;
	}
	if(!RsTor::isTorAvailable())
	{
		mState->setText(tr("Tor was not found: it is needed to protect your address. Use the advanced creation."));
		return;
	}

	mBusy = true;
	mSteps->setName(nick);
	showForm(false);
	mSteps->set(SimpleSteps::PROFILE, SimpleSteps::RUNNING, tr("a few seconds"));

	// The user's password protects the profile; what the system keeps opens the node, it is not this password.
	const std::string passphrase = password.toUtf8().constData();
	const std::string name = nick.toUtf8().constData();
	QPointer<SimpleWelcome> self(this);

	// Key generation takes seconds: in a thread, the window stays alive.
	std::thread([self,name,passphrase]()
	{
		RsPgpId pgp_id;
		RsPeerId ssl_id;
		std::string err;
		const std::string ssl_password = RsRandom::random_alphaNumericString(RsInit::getSslPwdLen());

		bool ok = RsAccounts::GeneratePGPCertificate(name, "", passphrase, pgp_id, 2048, err);

		if(ok)
		{
			RsLoginHelper::cachePgpPassphrase(passphrase);
			ok = RsAccounts::createNewAccount(pgp_id, "", name, "", true, true, ssl_password, ssl_id, err);
		}

		QMetaObject::invokeMethod(qApp, [self,ok,err,ssl_id,ssl_password,passphrase]()
		{
			if(!self)
				return;

			if(ok)
			{
				SimpleUi::storeSimpleProfile(ssl_id);
				SimpleUi::setNewProfile();
				RsInit::LoadPassword(ssl_password);

				QString why;
				if(SimpleUi::loadCertificate(ssl_id, SimpleUi::remember(ssl_id), why))
				{
					SimpleUi::chooseAtLogin();
					self->finished(true, QString());
					return;
				}
				self->finished(false, why.isEmpty()? tr("The profile was made but could not be opened.") : why);
				return;
			}
			self->finished(false, QString::fromUtf8(err.c_str()));
		}, Qt::QueuedConnection);
	}).detach();
}

void SimpleWelcome::showForm(bool form)
{
	for(QWidget *w: std::initializer_list<QWidget*>{ mHint, mNick, mPassword, mPassword2, mGo, mState, mClassic })
		w->setVisible(form);
	mSteps->setVisible(!form);
	mTitle->setText(form? tr("New profile") : tr("Getting everything ready"));
	adjustSize();
}

void SimpleWelcome::finished(bool ok, QString error)
{
	mBusy = false;
	if(ok)
	{
		mSteps->profileMade();
		SimpleUi::showStart(true, this);	// before this window goes: the same list, at the same place
		accept();
		return;
	}
	showForm(true);
	mState->setText(tr("Something went wrong: %1").arg(error));
}

/******************************************************************************/

SimpleLogin::SimpleLogin(const std::vector<std::pair<RsPeerId,QString> >& profiles, const RsPeerId& current, bool others,
                         QWidget *parent):
    QDialog(parent), mProfiles(profiles), mChoice(nullptr), mWantsClassic(false), mWantsNew(false)
{
	setWindowTitle(tr("RetroShare"));
	setStyleSheet(WELCOME_STYLE);
	setMinimumWidth(460);

	QVBoxLayout *l = new QVBoxLayout(this);
	l->setContentsMargins(36, 32, 36, 28);
	l->setSpacing(14);

	QLabel *title = new QLabel(tr("Welcome back"));
	title->setTextFormat(Qt::PlainText);
	title->setObjectName("title");
	l->addWidget(title);

	if(mProfiles.size() == 1)
	{
		if(!mProfiles[0].second.isEmpty())
			title->setText(tr("Welcome back, %1").arg(mProfiles[0].second));
	}
	else
	{
		mChoice = new QComboBox;
		mChoice->setView(new QListView);	// the items follow the style sheet
		for(const auto& p: mProfiles)
		{
			mChoice->addItem(p.second);
			if(p.first == current)
				mChoice->setCurrentIndex(mChoice->count() - 1);
		}
		l->addWidget(mChoice);
	}

	mPassword = new QLineEdit;
	mPassword->setPlaceholderText(tr("Your password"));
	mPassword->setEchoMode(QLineEdit::Password);
	l->addWidget(mPassword);

	mOpen = new QPushButton(tr("Open"));
	mOpen->setDefault(true);
	l->addWidget(mOpen);

	mState = new QLabel;
	mState->setObjectName("hint");
	mState->setWordWrap(true);
	l->addWidget(mState);

	QPushButton *newButton = new QPushButton(tr("New profile"));
	newButton->setObjectName("link");
	newButton->setAutoDefault(false);
	l->addWidget(newButton);
	connect(newButton, SIGNAL(clicked()), this, SLOT(newProfile()));

	if(others)
	{
		QPushButton *classicButton = new QPushButton(tr("Profiles of the classic interface"));
		classicButton->setObjectName("link");
		classicButton->setAutoDefault(false);
		l->addWidget(classicButton);
		connect(classicButton, SIGNAL(clicked()), this, SLOT(classic()));
	}

	QLabel *version = new QLabel(tr("Version %1").arg(RsApplication::retroshareVersion()));
	version->setStyleSheet("color: #7B8494; font-size: 9pt;");
	version->setAlignment(Qt::AlignCenter);
	l->addWidget(version);

	connect(mOpen, SIGNAL(clicked()), this, SLOT(open()));
	mPassword->setFocus();
}

void SimpleLogin::classic()
{
	mWantsClassic = true;
	reject();
}

void SimpleLogin::newProfile()
{
	mWantsNew = true;
	reject();
}

void SimpleLogin::open()
{
	if(mPassword->text().isEmpty())
		return;

	mOpen->setEnabled(false);
	mState->setText(tr("Opening..."));
	QApplication::processEvents();

	// As the classic login: the password is handed to the library, which opens the profile with it.
	RsLoginHelper::cachePgpPassphrase(mPassword->text().toUtf8().constData());
	SimpleUi::setLoggingIn(true);
	const RsPeerId id = mProfiles[mChoice? mChoice->currentIndex() : 0].first;
	QString why;
	const bool ok = SimpleUi::loadCertificate(id, SimpleUi::remember(id), why);
	SimpleUi::setLoggingIn(false);
	if(ok)
	{
		SimpleUi::chooseAtLogin();
		SimpleUi::showStart(false, this);
		accept();
		return;
	}

	mOpen->setEnabled(true);
	mPassword->clear();
	mPassword->setFocus();
	mState->setText(why.isEmpty()? tr("Wrong password, try again.") : why);
}
