/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleUi.cpp                                  *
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

#include "SimpleUi.h"
#include "SimpleWelcome.h"
#include "SimpleWindow.h"

#include <QLabel>
#include <QSettings>
#include "retroshare/rstor.h"
#include <QTimer>
#include <QVBoxLayout>

#include "rshare.h"
#include "gui/MainWindow.h"
#include "gui/common/UserNotify.h"
#include <QSystemTrayIcon>
#include "retroshare/rsinit.h"
#include "gui/RsGUIEventManager.h"
#include "gui/settings/rsharesettings.h"

static const char *SETTINGS_GROUP = "SimpleUi";
static const char *SETTINGS_KEY   = "Active";

bool SimpleUi::sActive = false;
bool SimpleUi::sLoggingIn = false;
bool SimpleUi::sChooseAtLogin = false;
bool SimpleUi::sToastersWereDisabled = false;
SimpleWindow *SimpleUi::sWindow = nullptr;

bool SimpleUi::active() { return sActive; }

// Not in the profile's settings: they can be read only after login, and the passphrase is needed for it.
static QString passphraseFile()
{
	return QString::fromUtf8(RsAccounts::ConfigDirectory().c_str()) + "/simple-ui.ini";
}

void SimpleUi::storePassphrase(const RsPeerId& ssl_id, const std::string& passphrase)
{
	QSettings s(passphraseFile(), QSettings::IniFormat);
	s.setValue(QString("Passphrases/") + QString::fromStdString(ssl_id.toStdString()), QString::fromUtf8(passphrase.c_str()));
}

std::string SimpleUi::storedPassphrase(const RsPeerId& ssl_id)
{
	QSettings s(passphraseFile(), QSettings::IniFormat);
	return s.value(QString("Passphrases/") + QString::fromStdString(ssl_id.toStdString())).toString().toUtf8().constData();
}

bool SimpleUi::loginWithKeptPassphrase()
{
	RsPeerId preferred_id;

	if(!RsAccounts::GetPreferredAccountId(preferred_id))
		return false;

	const std::string kept = storedPassphrase(preferred_id);

	if(kept.empty())
		return false;

	RsLoginHelper::cachePgpPassphrase(kept);
	return RsApplication::loadCertificate(preferred_id, false);
}

void SimpleUi::storeSimpleProfile(const RsPeerId& ssl_id)
{
	QSettings s(passphraseFile(), QSettings::IniFormat);
	s.setValue(QString("Profiles/") + QString::fromStdString(ssl_id.toStdString()), true);
}

int SimpleUi::loginWithPassword()
{
	RsPeerId preferred_id;
	if(!RsAccounts::GetPreferredAccountId(preferred_id))
		return 0;

	QSettings s(passphraseFile(), QSettings::IniFormat);
	if(!s.value(QString("Profiles/") + QString::fromStdString(preferred_id.toStdString()), false).toBool())
		return 0;

	std::list<RsPeerId> ids;
	RsAccounts::GetAccountIds(ids);

	std::vector<std::pair<RsPeerId,QString> > profiles;
	for(const RsPeerId& id: ids)
	{
		if(!s.value(QString("Profiles/") + QString::fromStdString(id.toStdString()), false).toBool())
			continue;
		RsPgpId pgp_id;
		std::string name, email, location;
		RsAccounts::GetAccountDetails(id, pgp_id, name, email, location);
		profiles.push_back(std::make_pair(id, QString::fromUtf8(name.c_str())));
	}

	while(true)
	{
		SimpleLogin login(profiles, preferred_id, profiles.size() < ids.size());
		if(login.exec() == QDialog::Accepted)
			return 1;
		if(login.wantsClassic())
			return 0;
		if(!login.wantsNew())
			return -1;

		SimpleWelcome welcome(true);
		if(welcome.exec() == QDialog::Accepted)
			return 1;
		if(!welcome.wantsClassic())	// its link is "Back" here
			return -1;
	}
}

void SimpleUi::chooseAtLogin() { sChooseAtLogin = true; }

QWidget *SimpleUi::makeTorWaitWindow()
{
	QWidget *w = new QWidget(nullptr, Qt::Window | Qt::FramelessWindowHint);
	w->setStyleSheet("QWidget { background: #0E1014; color: #ECEEF2; font-size: 13pt; } QLabel#hint { color: #A9B0BC; font-size: 11pt; }");
	QVBoxLayout *l = new QVBoxLayout(w);
	l->setContentsMargins(40, 32, 40, 32);
	l->addWidget(new QLabel(QObject::tr("Connecting through Tor...")));
	QLabel *hint = new QLabel(QObject::tr("Tor hides your address from everyone. Usually a few seconds; "
	                                      "up to a minute or two the first time."));
	hint->setObjectName("hint");
	hint->setWordWrap(true);
	l->addWidget(hint);

	// Where Tor stands, so that a long first start does not look stuck. The startup loop runs the event
	// queue while it waits for Tor, which drives this timer.
	QLabel *progress = new QLabel;
	progress->setObjectName("hint");
	l->addWidget(progress);
	QTimer *timer = new QTimer(w);
	QObject::connect(timer, &QTimer::timeout, progress, [progress]()
	{
		const std::map<std::string,std::string> st = RsTor::bootstrapStatus();
		const auto p = st.find("progress"), s = st.find("summary");
		if(p != st.end() && !p->second.empty())
			progress->setText(QObject::tr("Tor: %1% - %2").arg(QString::fromStdString(p->second))
			                  .arg(s != st.end()? QString::fromStdString(s->second) : QString()));
	});
	timer->start(500);

	w->setMinimumWidth(520);
	w->adjustSize();
	return w;
}

void SimpleUi::afterLogin()
{
	if(sChooseAtLogin)
	{
		Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_KEY, true);
		Settings->sync();
	}

#ifdef RS_AUTOLOGIN
	// A profile with a password of the user's asks for it at each start: an automatic login saved for it
	// (the first simple builds saved one when the profile was made) is erased, as Settings > General does.
	RsPeerId id;
	if(RsAccounts::GetPreferredAccountId(id))
	{
		QSettings s(passphraseFile(), QSettings::IniFormat);
		if(s.value(QString("Profiles/") + QString::fromStdString(id.toStdString()), false).toBool())
		{
			RsInit::setAutoLogin(false);
			RsInit::RsClearAutoLogin();
		}
	}
#endif
}

bool SimpleUi::chosen()
{
	return Settings->valueFromGroup(SETTINGS_GROUP, SETTINGS_KEY, false).toBool();
}

void SimpleUi::enter()
{
	if(sActive)
		return;

	sActive = true;
	Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_KEY, true);
	Settings->sync();	// kept even if RetroShare is killed

	// Nothing of the classic interface must show: window, tray icon, toasters. Chat windows no longer
	// open by themselves either (ChatDialog::chatMessageReceived() checks active()).
	if(MainWindow *w = MainWindow::getInstance())
	{
		w->hide();
		w->setTrayIconVisible(false);
		for(UserNotify *n: w->getUserNotifyList())
			if(QSystemTrayIcon *t = n->getTrayIcon())
				t->hide();	// UserNotify::update() keeps them hidden while the simple interface is active
	}
	sToastersWereDisabled = RsGUIEventManager::isAllDisable();
	if(RsGUIEventManager *em = RsGUIEventManager::getInstance())
		em->SetDisableAll(true);

	if(!sWindow)
		sWindow = new SimpleWindow();

	sWindow->show();
	sWindow->raise();
	sWindow->activateWindow();
}

void SimpleUi::leave()
{
	if(!sActive)
		return;

	sActive = false;
	Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_KEY, false);
	Settings->sync();

	if(sWindow)
	{
		sWindow->hide();
		sWindow->deleteLater();
		sWindow = nullptr;
	}
	if(RsGUIEventManager *em = RsGUIEventManager::getInstance())
		em->SetDisableAll(sToastersWereDisabled);

	if(MainWindow *w = MainWindow::getInstance())
	{
		w->setTrayIconVisible(true);
		for(UserNotify *n: w->getUserNotifyList())
			n->updateIcon();
		w->show();
		w->raise();
		w->activateWindow();
	}
}
