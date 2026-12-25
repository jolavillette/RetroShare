/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleUi.h                                    *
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

#include <string>
#include "retroshare/rsgxsifacetypes.h"
#include "retroshare/rstypes.h"

class SimpleStart;
class SimpleWindow;
#include <QString>

class QWidget;

/**
 * The simple interface: a window for file sharing only (search, downloads, friends), for newcomers.
 *
 * While it is on, nothing of the classic interface shows: its main window and its tray icon are hidden,
 * its notifications (toasters) are off and chat windows no longer open by themselves. The choice is saved
 * and applies at the next start.
 *
 * RS_SIMPLE_UI: it is in the program. With RS_SIMPLE_FIRST_START it is as above. Without, it is a trial for a node that
 * exists already: it is opened from the classic interface, changes no setting of the node, leaves the tray icon, the
 * notifications and the chat windows as they are, and RetroShare starts in the classic interface again.
 */
#ifdef RS_SIMPLE_UI
class SimpleUi
{
public:
	/// A trial beside the classic interface, see above.
	static constexpr bool trial()
	{
#ifdef RS_SIMPLE_FIRST_START
		return false;
#else
		return true;
#endif
	}

	/// True while the simple interface replaces the classic one. Never during a trial: nothing is turned off then.
	static bool active();

	/// Whether its window is open, trial included.
	static bool isOpen() { return sActive; }

	/// Whether the user chose the simple interface last time (read at startup).
	static bool chosen();

	/// Hide the classic interface and show the simple one.
	static void enter();

	/// Close the simple interface and show the classic one again.
	static void leave();

	/// The profile passphrase that the simple first start generated, kept so that the user never types it.
	/// Stored in the RetroShare folder (simple-ui.ini), readable by whoever can read that folder.
	static void storePassphrase(const RsPeerId& ssl_id, const std::string& passphrase);
	static std::string storedPassphrase(const RsPeerId& ssl_id);

	/// The preferred profile has a kept passphrase: log in with it, without the login window.
	static bool loginWithKeptPassphrase();

	/// A profile made by the simple first start with a password of the user's: the simple password window
	/// instead of the classic login. 1 logged in, 0 not such a profile (or the user asked for the classic
	/// login), -1 the user closed the window.
	static int loginWithPassword();

	/// True while the simple password window opens a profile: the classic passphrase dialog stays closed.
	static bool loggingIn() { return sLoggingIn; }
	static void setLoggingIn(bool on) { sLoggingIn = on; }

	/// Opens a profile, or starts the library, without blocking the window that shows the start.
	/// error: why the profile did not open, empty when it can only be the password.
	static bool loadCertificate(const RsPeerId& ssl_id, bool auto_login, QString& error);
	static bool startLibrary();

	/// Marks a profile as made by the simple first start, with a password of the user's.
	static void storeSimpleProfile(const RsPeerId& ssl_id);

	/// The password of the open profile is kept by the system (keyring, Windows session): the next starts do not
	/// ask for it. On unless the user turned it off. Not possible in a build without RS_AUTOLOGIN.
	enum Remember { NOT_POSSIBLE, ASKED, REMEMBERED, NEXT_TIME, REFUSED };	///< NEXT_TIME: kept once typed again; REFUSED: by the system
	static Remember remembered();
	static void setRemember(bool on);
	static bool remember(const RsPeerId& ssl_id);	///< what the user wants

	/// The profile was made by the simple first start: the simple interface is chosen once settings exist.
	static void chooseAtLogin();

	/// After login, once the profile's settings exist.
	static void afterLogin();

	/// The profile that logs in was just made: its first start goes on until there is something to see.
	static void setNewProfile();

	/// The window that shows how the start goes on, instead of the classic Tor dialog and logo screens.
	/// Centered on place if given. Nothing if it is already there.
	static void showStart(bool new_profile, const QWidget *place);
	static void torReady();

	/// Follows a channel and asks friends for one year of its posts (trial: the usual period). Blocking: not on the GUI thread.
	static void followChannel(const RsGxsGroupId& id);

private:
	static void showWindow();

	static bool sNewProfile;
	static bool sKept;	// the password of the open profile is kept by the system
	static bool sWasAsked;	// the user wanted no kept password when the profile was opened
	static bool sChooseAtLogin;
	static bool sLoggingIn;
	static bool sActive;
	static bool sToastersWereDisabled;
	static SimpleWindow *sWindow;
	static SimpleStart *sStart;
};
#else
/** A build without the simple interface: it is never on. */
class SimpleUi
{
public:
	static bool active() { return false; }
	static bool chosen() { return false; }
	static bool loggingIn() { return false; }
	static bool loginWithKeptPassphrase() { return false; }
	static int loginWithPassword() { return 0; }
	static bool startLibrary() { return false; }
	static void enter() {}
	static void afterLogin() {}
	static void showStart(bool, const QWidget*) {}
	static void torReady() {}
};
#endif
