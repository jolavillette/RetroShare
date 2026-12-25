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

#include <QEventLoop>
#include <QLabel>
#include <QSettings>
#include "retroshare/rstor.h"
#include <QThread>
#include <QTimer>
#include <QVBoxLayout>
#include <functional>
#include <memory>

#include "rshare.h"
#include "gui/MainWindow.h"
#include "gui/common/UserNotify.h"
#include <QSystemTrayIcon>
#include "retroshare/rsinit.h"
#include "retroshare/rsgxschannels.h"
#include "retroshare/rspeers.h"
#include "gui/RsGUIEventManager.h"
#include "gui/settings/rsharesettings.h"

static const char *SETTINGS_GROUP = "SimpleUi";
static const char *SETTINGS_KEY   = "Active";
static const char *STARTING_KEY   = "Starting";	// the first start of this profile is not over
static const uint32_t CHANNEL_SYNC_PERIOD = 365 * 86400;

bool SimpleUi::sActive = false;
bool SimpleUi::sLoggingIn = false;
bool SimpleUi::sChooseAtLogin = false;
bool SimpleUi::sToastersWereDisabled = false;
bool SimpleUi::sNewProfile = false;
bool SimpleUi::sKept = false;
bool SimpleUi::sWasAsked = false;
SimpleWindow *SimpleUi::sWindow = nullptr;
SimpleStart *SimpleUi::sStart = nullptr;

bool SimpleUi::active() { return sActive && !trial(); }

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
	if(trial())
		return false;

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

bool SimpleUi::remember(const RsPeerId& ssl_id)
{
	const QSettings s(passphraseFile(), QSettings::IniFormat);
	return s.value(QString("Remember/") + QString::fromStdString(ssl_id.toStdString()), true).toBool();
}

SimpleUi::Remember SimpleUi::remembered()
{
#ifdef RS_AUTOLOGIN
	if(trial())
		return NOT_POSSIBLE;
	RsPeerId id;
	if(!RsAccounts::GetPreferredAccountId(id) || !storedPassphrase(id).empty())
		return NOT_POSSIBLE;
	if(!remember(id))
		return ASKED;
	return sKept? REMEMBERED : sWasAsked? NEXT_TIME : REFUSED;
#else
	return NOT_POSSIBLE;
#endif
}

void SimpleUi::setRemember(bool on)
{
#ifdef RS_AUTOLOGIN
	RsPeerId id;
	if(!RsAccounts::GetPreferredAccountId(id))
		return;
	QSettings s(passphraseFile(), QSettings::IniFormat);
	s.setValue(QString("Remember/") + QString::fromStdString(id.toStdString()), on);
	RsInit::setAutoLogin(on);
	if(!on)
	{
		RsInit::RsClearAutoLogin();
		sKept = false;
		sWasAsked = true;	// turned on again, it needs the password: at the next start
	}
#else
	(void) on;
#endif
}

int SimpleUi::loginWithPassword()
{
	if(trial())
		return 0;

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

// Runs work in a thread of its own and comes back when it is done. The windows are drawn meanwhile, clicks and keys wait.
static void runAside(const std::function<void()>& work)
{
	QEventLoop loop;
	std::unique_ptr<QThread> thread(QThread::create(work));
	thread->setStackSize(8 * 1024 * 1024);	// as the main thread, where this work is usually done
	QObject::connect(thread.get(), &QThread::finished, &loop, &QEventLoop::quit);
	thread->start();
	loop.exec(QEventLoop::ExcludeUserInputEvents);
	thread->wait();
}

bool SimpleUi::loadCertificate(const RsPeerId& ssl_id, bool auto_login, QString& error)
{
	error.clear();
	if(!RsAccounts::SelectAccount(ssl_id))
		return false;

	RsInit::LoadCertificateStatus status = RsInit::ERR_UNKNOWN;
	std::string lock_file;
	runAside([&]() { status = RsInit::LockAndLoadCertificates(auto_login, lock_file); });

	if(status == RsInit::ERR_ALREADY_RUNNING)
		error = QObject::tr("RetroShare is already open with this profile.");
	else if(status == RsInit::ERR_CANT_ACQUIRE_LOCK)
		error = QObject::tr("RetroShare cannot write in the folder of this profile: %1").arg(QString::fromUtf8(lock_file.c_str()));
	return status == RsInit::OK;
}

bool SimpleUi::startLibrary()
{
	bool ok = false;
	runAside([&ok]() { ok = RsControl::instance()->StartupRetroShare() != 0; });
	return ok;
}

void SimpleUi::chooseAtLogin() { sChooseAtLogin = true; }

void SimpleUi::setNewProfile() { sNewProfile = true; }

void SimpleUi::showStart(bool new_profile, const QWidget *place)
{
	if(sStart)
		return;
	sStart = new SimpleStart(new_profile);
	sStart->adjustSize();
	if(place)
		sStart->move(place->frameGeometry().center() - sStart->rect().center());
	sStart->show();
}

void SimpleUi::torReady()
{
	if(sStart)
		sStart->torReady();
}

void SimpleUi::showWindow()
{
	if(!sWindow)
		sWindow = new SimpleWindow();

	sWindow->show();
	sWindow->raise();
	sWindow->activateWindow();
}

void SimpleUi::followChannel(const RsGxsGroupId& id)
{
	// One year of posts, not RetroShare's default month: the channels that post less often would stay empty.
	// Set before subscribing, so the first request to friends asks for the whole year.
	if(!trial() && rsGxsChannels->getSyncPeriod(id) < CHANNEL_SYNC_PERIOD)
		rsGxsChannels->setSyncPeriod(id, CHANNEL_SYNC_PERIOD);
	rsGxsChannels->subscribeToChannel(id, true);
}

void SimpleUi::afterLogin()
{
	if(trial())
		return;

	if(sChooseAtLogin)
	{
		Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_KEY, true);
		if(sNewProfile)
			Settings->setValueToGroup(SETTINGS_GROUP, STARTING_KEY, true);	// until its first posts are there
		Settings->sync();
	}

#ifdef RS_AUTOLOGIN
	// A password kept although the user wants to be asked is erased, as Settings > General does.
	RsPeerId id;
	if(RsAccounts::GetPreferredAccountId(id))
	{
		QSettings s(passphraseFile(), QSettings::IniFormat);
		sKept = RsInit::getAutoLogin();
		sWasAsked = !remember(id);
		if(sWasAsked && s.value(QString("Profiles/") + QString::fromStdString(id.toStdString()), false).toBool())
		{
			RsInit::setAutoLogin(false);
			RsInit::RsClearAutoLogin();
			sKept = false;
		}
	}
#endif
}

bool SimpleUi::chosen()
{
	return !trial() && Settings->valueFromGroup(SETTINGS_GROUP, SETTINGS_KEY, false).toBool();
}

void SimpleUi::enter()
{
	if(trial())
	{
		sActive = true;
		showWindow();
		if(MainWindow *w = MainWindow::getInstance())
			w->hide();
		return;
	}
	if(sActive)
		return;

	sActive = true;
	Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_KEY, true);
	Settings->sync();	// kept even if RetroShare is killed

	// Any friend can be added here, also one who does not use Tor.
	rsPeers->setNormalFriendsThroughTor(true);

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

	// A new profile, or one whose first start was cut short: the start window stays until there is something to see.
	if(Settings->valueFromGroup(SETTINGS_GROUP, STARTING_KEY, false).toBool())
	{
		if(sStart && !sStart->newProfile())
		{
			sStart->deleteLater();
			sStart = nullptr;
		}
		if(!sStart)
		{
			showStart(true, nullptr);
			sStart->torReady();
		}
		QObject::connect(sStart, &SimpleStart::finished, qApp, []()
		{
			if(!sStart)
				return;
			Settings->setValueToGroup(SETTINGS_GROUP, STARTING_KEY, false);
			showWindow();	// first: RetroShare quits when its last window closes
			sStart->hide();
			sStart->deleteLater();
			sStart = nullptr;
		});
		sStart->followNetwork();
		return;
	}

	showWindow();
	if(sStart)
	{
		sStart->hide();
		sStart->deleteLater();
		sStart = nullptr;
	}
}

void SimpleUi::leave()
{
	if(!sActive)
		return;

	sActive = false;
	if(!trial())
	{
		Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_KEY, false);
		Settings->sync();
	}

	if(sWindow)
	{
		sWindow->hide();
		sWindow->deleteLater();
		sWindow = nullptr;
	}
	if(!trial())
		if(RsGUIEventManager *em = RsGUIEventManager::getInstance())
			em->SetDisableAll(sToastersWereDisabled);

	if(MainWindow *w = MainWindow::getInstance())
	{
		if(!trial())
		{
			w->setTrayIconVisible(true);
			for(UserNotify *n: w->getUserNotifyList())
				n->updateIcon();
		}
		w->show();
		w->raise();
		w->activateWindow();
	}
}
