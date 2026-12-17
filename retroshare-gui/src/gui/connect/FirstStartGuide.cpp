/*******************************************************************************
 * gui/connect/FirstStartGuide.cpp                                             *
 *                                                                             *
 * Copyright (c) 2026 Retroshare Team <retroshare.project@gmail.com>           *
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

#include "FirstStartGuide.h"

#include <QDialog>
#include <QLineEdit>
#include <QPointer>
#include <QProgressBar>
#include <QPushButton>
#include <QTimer>

#include <list>
#include <memory>

#include "WelcomeChatServer.h"
#include "gui/MainWindow.h"
#include "gui/chat/ChatDialog.h"
#include "gui/common/GuidedTour.h"

#include "retroshare/rsinit.h"
#include "retroshare/rspeers.h"

static const int PROFILE_STEPS = 6;
static const int ROOM_STEPS = 6;

/* After the profile is made, RetroShare loads it and builds its main window:
 * look for that window twice a second, for 20 min at most. */
static const int MAIN_WINDOW_CHECK_MS = 500;
static const int MAIN_WINDOW_CHECKS_MAX = 20 * 60 * 2;

/* The profile creation dialog needs at least this much randomness. */
static const int ENTROPY_NEEDED = 20;

/* After this long without the server, the guide says it may be closed. */
static const int LONG_WAIT_S = 5 * 60;

static bool sProfileGuideClosed = false;
static QPointer<GuidedTour> sProfileGuide;
static QPointer<GuidedTour> sRoomGuide;

static void continueInMainWindow()
{
	QTimer *timer = new QTimer(qApp);
	int checks = 0;

	QObject::connect(timer, &QTimer::timeout, timer, [timer, checks]() mutable
	{
		MainWindow *window = MainWindow::getInstance();
		const bool shown = window && window->isVisible();

		if(shown || ++checks > MAIN_WINDOW_CHECKS_MAX)
		{
			timer->stop();
			timer->deleteLater();
		}

		if(shown)
			FirstStartGuide::startRoomSteps(true);
	});

	timer->start(MAIN_WINDOW_CHECK_MS);
}

void FirstStartGuide::startProfileSteps(QDialog *dialog, bool asked)
{
#ifdef RS_ONLYHIDDENNODE
	/* Such a node cannot join the welcome chat server. */
	Q_UNUSED(dialog)
	Q_UNUSED(asked)
#else
	if(sProfileGuide && sProfileGuide->window() == dialog)
		return;

	std::list<RsPeerId> accounts;
	if(!asked && RsAccounts::GetAccountIds(accounts) && !accounts.empty())
		return;

	QLineEdit *name = dialog->findChild<QLineEdit*>("name_input");
	QLineEdit *password = dialog->findChild<QLineEdit*>("password_input");
	QLineEdit *password2 = dialog->findChild<QLineEdit*>("password2_input");
	QProgressBar *entropy = dialog->findChild<QProgressBar*>("entropy_bar");
	QPushButton *create = dialog->findChild<QPushButton*>("genButton");

	if(!name || !password || !password2 || !entropy || !create)
		return;

	const QString host = WelcomeChatServer::serverHost(WelcomeChatServer::serverUrl());

	/* The widgets belong to the dialog, and so does the guide. */
	auto nameOk = [name]() { return name->text().trimmed().length() >= 3; };
	auto passwordOk = [password]() { return password->text().length() >= 3; };
	auto passwordsOk = [password, password2]() { return password->text().length() >= 3 && password->text() == password2->text(); };
	auto then = [](bool done) { return done ? tr("Then click Next, or press Enter.") : QString(); };

	GuidedTour *tour = new GuidedTour(dialog, 1, PROFILE_STEPS + ROOM_STEPS);
	GuidedTour::Step step;

	step.title = tr("Get connected");
	step.text = tr("Retroshare has no central server: your node only talks to the nodes of your friends. This "
	               "assistant helps you create your profile, then makes the welcome chat server of %1 your first "
	               "friend and takes you into its chat room, where you can meet people and exchange Retroshare "
	               "IDs.").arg(host)
	            + "\n\n"
	            + tr("Next and Previous move from step to step, Restart goes back to the first step and Close "
	                 "leaves the assistant.");
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Profile name");
	step.text = tr("Type the name of your profile in the \"Username\" field, at least 3 characters. Your friends see "
	               "it, and it is also your name in chat rooms; it does not have to be your real name.");
	step.target = "name_input";
	step.done = nameOk;
	step.note = [nameOk, then](int) { return then(nameOk()); };
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Password");
	step.text = tr("Type a password in the \"Password\" field, at least 3 characters. It protects the keys of your "
	               "profile: RetroShare asks for it at each start, and nobody can recover it if you forget it.");
	step.target = "password_input";
	step.done = passwordOk;
	step.note = [passwordOk, then](int) { return then(passwordOk()); };
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Password again");
	step.text = tr("Type the same password in the \"Password again\" field, to rule out a typing mistake.");
	step.target = "password2_input";
	step.done = passwordsOk;
	step.note = [password, password2, passwordsOk, then](int)
	{
		if(!password2->text().isEmpty() && password2->text() != password->text())
			return tr("The two passwords are not the same yet.");
		return then(passwordsOk());
	};
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Random data");
	step.text = tr("Move your mouse around until this bar reaches %1%: RetroShare uses the moves as random data "
	               "to create the keys of your profile.").arg(ENTROPY_NEEDED);
	step.target = "entropy_bar";
	step.done = [entropy]() { return entropy->value() >= ENTROPY_NEEDED; };
	step.autoAdvance = true;
	step.skipWhenDone = true;
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Create the profile");
	step.text = tr("Click \"Go!\". RetroShare creates your profile and your node, which takes a few seconds, then "
	               "opens its main window, where the assistant goes on.");
	/* Once the profile is being made, the dialog hides its fields and shows
	 * what it does above a busy bar: point at that bar then. */
	auto creating = [password]() { return !password->isVisible(); };
	step.findTarget = [create, entropy, creating]() -> QWidget* { return creating() ? static_cast<QWidget*>(entropy) : create; };
	step.hideNext = true;
	step.note = [create, creating](int)
	{
		if(creating())
			return tr("RetroShare is creating your profile and your node: the window says how it goes, then the "
			          "main window opens.");

		return create->isVisible() ? QString()
		                           : tr("The \"Go!\" button shows up once every field has a green tick and the bar "
		                                "reaches %1%: go back with Previous.").arg(ENTROPY_NEEDED);
	};
	tour->addStep(step);

	/* The last step has no Next: the guide only ends here when it is closed. */
	sProfileGuideClosed = false;
	QObject::connect(tour, &GuidedTour::finished, qApp, [](bool) { sProfileGuideClosed = true; });

	/* Once per dialog, however many times its button started the guide. */
	if(!dialog->property("firstStartGuideFollows").toBool())
	{
		dialog->setProperty("firstStartGuideFollows", true);
		QObject::connect(dialog, &QDialog::accepted, qApp, []()
		{
			if(!sProfileGuideClosed)
				continueInMainWindow();
		});
	}

	sProfileGuide = tour;
	tour->start();
#endif
}

void FirstStartGuide::startRoomSteps(bool afterProfile)
{
	MainWindow *window = MainWindow::getInstance();
	if(sRoomGuide || !window || RsAccounts::isHiddenNode())
		return;

	WelcomeChatServer *server = WelcomeChatServer::instance();
	const QString host = WelcomeChatServer::serverHost(WelcomeChatServer::serverUrl());
	/* By the page: showWindow(MainWindow::Home) does not switch to it. */
	auto showHome = []() { MainWindow::showWindow(MainWindow::getPage(MainWindow::Home)); };

	std::list<RsPeerId> friends;
	const bool noFriend = rsPeers->getFriendList(friends) && friends.empty();

	GuidedTour *tour = afterProfile ? new GuidedTour(window, PROFILE_STEPS + 1, PROFILE_STEPS + ROOM_STEPS)
	                                : new GuidedTour(window);
	GuidedTour::Step step;

	if(noFriend)
	{
		step.title = afterProfile ? tr("Your profile is ready") : tr("Get connected");
		step.text = tr("Your node has no friend yet, so it cannot talk to anyone. The welcome chat server of %1, run "
		               "by a third party, can be your first friend for a while: in its chat room you can meet people "
		               "and exchange Retroshare IDs with them.").arg(host);
	}
	else
	{
		step.title = tr("Meet new people");
		step.text = tr("The welcome chat server of %1, run by a third party, can be your friend for a while: in its "
		               "chat room you can meet new people and exchange Retroshare IDs with them.").arg(host);
	}
	step.enter = showHome;
	tour->addStep(step);

	/* Done once a join starts after the step is shown: the answer may come
	 * between two checks of the guide, a failure too. */
	auto joinsAtEntry = std::make_shared<int>(0);

	step = GuidedTour::Step();
	step.title = tr("Join the welcome chat room");
	step.text = tr("Click \"Join the welcome chat room\". A window then says what is sent to %1: your Retroshare ID, "
	               "which contains your IP address. Read it, then click \"Join\".").arg(host);
	step.target = "welcomeJoinButton";
	step.enter = [server, joinsAtEntry, showHome]()
	{
		*joinsAtEntry = server->joinCount();
		showHome();
	};
	step.done = [server, joinsAtEntry]() { return server->joinCount() > *joinsAtEntry || server->isServerFriend(); };
	step.autoAdvance = true;
	step.note = [server](int)
	{
		return server->isServerFriend() ? tr("Already done: the chat server is in your friends. Click Next.")
		                                : QString();
	};
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Exchanging Retroshare IDs");
	step.text = tr("RetroShare sends your Retroshare ID to %1. The server adds you as a friend and answers with "
	               "its own Retroshare ID, and RetroShare adds the chat server as a friend. It takes a few "
	               "seconds.").arg(host);
	step.dim = false;
	step.done = [server]() { return !server->isBusy() && server->isServerFriend(); };
	step.autoAdvance = true;
	step.skipWhenDone = true;
	step.note = [server](int) { return server->isBusy() ? server->status() : QString(); };
	step.failure = [server]()
	{
		return server->state() == WelcomeChatServer::State::Failed && !server->isServerFriend() ? server->status()
		                                                                                         : QString();
	};
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Connecting to the chat server");
	step.text = tr("The chat server is in your friends. Your node and the server now connect to each other, "
	               "usually within a minute, sometimes after a few minutes; the server then counts as connected in "
	               "\"Friends\", at the bottom of the window.");
	step.dim = false;
	step.done = [server]() { return server->isServerConnected(); };
	step.autoAdvance = true;
	step.skipWhenDone = true;
	step.note = [](int seconds)
	{
		if(seconds < LONG_WAIT_S)
			return tr("Waiting: %1:%2").arg(seconds / 60).arg(seconds % 60, 2, 10, QChar('0'));

		return tr("Still not connected after %1 minutes. You can close the assistant: RetroShare keeps trying, "
		          "and once the server is connected its chat room shows in \"Chats\".").arg(seconds / 60);
	};
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("Joining the chat room");
	step.text = tr("The chat server is connected. RetroShare asks it for its public chat rooms and joins the one "
	               "it is in, with your default identity for chat rooms.");
	step.dim = false;
	step.enter = [server]() { server->findRoom(); };
	step.done = [server]() { return server->state() == WelcomeChatServer::State::InRoom; };
	step.autoAdvance = true;
	step.skipWhenDone = true;
	step.note = [server](int)
	{
		return server->state() == WelcomeChatServer::State::NoRoom ? server->status() : QString();
	};
	tour->addStep(step);

	step = GuidedTour::Step();
	step.title = tr("You are in the welcome chat room");
	step.text = tr("The chat room is open in \"Chats\". Say hello: type a message in this field and press Enter. To "
	               "make friends, exchange Retroshare IDs with the people you meet and add theirs on the Home page "
	               "(\"Did you receive a Retroshare ID from a friend?\"): the chat server is only a temporary friend, it "
	               "drops its oldest guests.");
	step.dim = false;
	step.enter = [server]()
	{
		if(server->roomId())
			ChatDialog::chatFriend(ChatId(server->roomId()), true);
	};
	step.findTarget = [window]() -> QWidget*
	{
		for(QWidget *widget : window->findChildren<QWidget*>("chatTextEdit"))
			if(widget->isVisible())
				return widget;
		return nullptr;
	};
	tour->addStep(step);

	sRoomGuide = tour;
	tour->start();
}
