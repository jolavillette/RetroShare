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
#include "SimpleWindow.h"

#include "gui/MainWindow.h"
#include "gui/RsGUIEventManager.h"
#include "gui/settings/rsharesettings.h"

static const char *SETTINGS_GROUP = "SimpleUi";
static const char *SETTINGS_KEY   = "Active";

bool SimpleUi::sActive = false;
bool SimpleUi::sToastersWereDisabled = false;
SimpleWindow *SimpleUi::sWindow = nullptr;

bool SimpleUi::active() { return sActive; }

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

	// Nothing of the classic interface must show: window, tray icon, toasters. Chat windows no longer
	// open by themselves either (ChatDialog::chatMessageReceived() checks active()).
	if(MainWindow *w = MainWindow::getInstance())
	{
		w->hide();
		w->setTrayIconVisible(false);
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
		w->show();
		w->raise();
		w->activateWindow();
	}
}
