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
#include "SimpleUi.h"

#include <QApplication>
#include <QComboBox>
#include <QLabel>
#include <QLineEdit>
#include <QListView>
#include <QPointer>
#include <QPushButton>
#include <QVBoxLayout>
#include <thread>

#include "rshare.h"
#include "retroshare/rsinit.h"
#include "retroshare/rstor.h"
#include "util/rsrandom.h"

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
QPushButton#link { background: transparent; color: #A9B0BC; font-weight: normal; text-decoration: underline; }
)";

SimpleWelcome::SimpleWelcome(bool from_login, QWidget *parent): QDialog(parent), mWantsClassic(false), mBusy(false)
{
	setWindowTitle(tr("Welcome to RetroShare"));
	setStyleSheet(WELCOME_STYLE);
	setMinimumWidth(520);

	QVBoxLayout *l = new QVBoxLayout(this);
	l->setContentsMargins(36, 32, 36, 28);
	l->setSpacing(14);

	QLabel *title = new QLabel(from_login? tr("New profile") : tr("Welcome"));
	title->setObjectName("title");
	l->addWidget(title);

	QLabel *hint = new QLabel(tr("Choose a nickname: it is the name your friends will see. "
	                             "Then a password: RetroShare asks for it at each start. No account, no mail address."));
	hint->setObjectName("hint");
	hint->setWordWrap(true);
	l->addWidget(hint);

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
	mNick->setEnabled(false);
	mPassword->setEnabled(false);
	mPassword2->setEnabled(false);
	mGo->setEnabled(false);
	mClassic->setEnabled(false);
	mState->setText(tr("Making your profile, a few seconds..."));

	// The user's password protects the profile; it is not kept: RetroShare asks for it at each start.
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
				RsInit::LoadPassword(ssl_password);

				// No automatic login: the password is asked at each start.
				if(RsApplication::loadCertificate(ssl_id, false))
				{
					SimpleUi::chooseAtLogin();
					self->finished(true, QString());
					return;
				}
				self->finished(false, tr("The profile was made but could not be opened."));
				return;
			}
			self->finished(false, QString::fromUtf8(err.c_str()));
		}, Qt::QueuedConnection);
	}).detach();
}

void SimpleWelcome::finished(bool ok, QString error)
{
	mBusy = false;
	if(ok)
	{
		accept();
		return;
	}
	mNick->setEnabled(true);
	mPassword->setEnabled(true);
	mPassword2->setEnabled(true);
	mGo->setEnabled(true);
	mClassic->setEnabled(true);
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
	const bool ok = RsApplication::loadCertificate(mProfiles[mChoice? mChoice->currentIndex() : 0].first, false);
	SimpleUi::setLoggingIn(false);
	if(ok)
	{
		SimpleUi::chooseAtLogin();
		accept();
		return;
	}

	mOpen->setEnabled(true);
	mPassword->clear();
	mPassword->setFocus();
	mState->setText(tr("Wrong password, try again."));
}
