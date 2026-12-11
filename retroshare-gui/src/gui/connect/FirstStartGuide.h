/*******************************************************************************
 * gui/connect/FirstStartGuide.h                                               *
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

#ifndef FIRSTSTARTGUIDE_H
#define FIRSTSTARTGUIDE_H

#include <QCoreApplication>

class QDialog;

/**
 * The step by step guide of a newcomer, from the profile creation to the
 * welcome chat room (see WelcomeChatServer): first in the profile creation
 * dialog, then in the main window once the profile is made.
 */
class FirstStartGuide
{
	Q_DECLARE_TR_FUNCTIONS(FirstStartGuide)

public:
	/** Guides through the profile creation dialog when it makes the first
	 *  profile of this RetroShare, then goes on in the main window unless the
	 *  user closed the guide. For a further profile only when @p asked (the
	 *  button of the dialog). Does nothing while the guide runs there. */
	static void startProfileSteps(QDialog *dialog, bool asked = false);

	/** In the main window: from the welcome chat room offer of the Home page
	 *  to the chat room. @p afterProfile numbers the steps after those of the
	 *  profile creation. Does nothing on a Tor or I2P node. */
	static void startRoomSteps(bool afterProfile = false);
};

#endif // FIRSTSTARTGUIDE_H
