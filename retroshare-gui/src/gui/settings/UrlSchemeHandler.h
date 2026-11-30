/*******************************************************************************
 * gui/settings/UrlSchemeHandler.h                                             *
 *                                                                             *
 * Copyright (C) 2026 RetroShare Team <retroshare.project@gmail.com>           *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify        *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,             *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of              *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the               *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/

#ifndef URLSCHEMEHANDLER_H
#define URLSCHEMEHANDLER_H

#include <functional>

#include <QString>

class QObject;

/* Which program the operating system starts for retroshare:// links, the ones
 * clicked outside RetroShare (web browser, mail client, file manager). On Linux
 * and Windows that program hands the link to the running RetroShare through the
 * local server; macOS hands it to the running application itself.
 *
 * The registration is made for the current user only and needs no
 * administrator rights:
 *   - Linux:   a desktop file in ~/.local/share/applications, made the default
 *              handler of x-scheme-handler/retroshare with xdg-mime;
 *   - Windows: HKEY_CURRENT_USER\Software\Classes\retroshare;
 *   - macOS:   LaunchServices, through NSWorkspace (macOS 12 or newer).
 *
 * The callbacks run on the GUI thread, and only while the context object is
 * alive. */
namespace UrlSchemeHandler
{
	struct State
	{
		enum Kind
		{
			UNKNOWN,       // the operating system could not be asked; see error
			NONE,          // no program opens the links
			THIS_PROGRAM,  // this RetroShare opens the links
			OTHER_PROGRAM, // another program opens the links
			MISSING        // the registered program does not exist any more
		};

		Kind kind = UNKNOWN;
		QString program; // the registered program, as the operating system names it
		QString details; // where the registration was read, for a tooltip
		QString error;   // why the state is UNKNOWN

		// The registration is one that registerThisProgram() makes for the user
		// (by this program or another RetroShare): unregister() can remove it.
		bool ours = false;

		// THIS_PROGRAM, but some applications or desktops do not start it.
		bool unreliable = false;
	};

	/* The program this RetroShare registers: the executable, the .AppImage
	 * file it runs from, or the .app bundle on macOS. */
	QString thisProgram();

	void query(QObject *context, std::function<void(const State&)> callback);

	/* Makes this RetroShare the program that opens the links. The callback
	 * gets an empty string on success, the reason of the failure otherwise. */
	void registerThisProgram(QObject *context, std::function<void(const QString& error)> callback);

	/* Removes the registration made for the user, if it still is the one of this
	 * program or of one that does not exist any more. Nothing to call on macOS,
	 * where LaunchServices only lets the user choose another application. */
	bool canUnregister();
	void unregister(QObject *context, std::function<void(const QString& error)> callback);

	/* Called once at startup. Keeps the registration that the user made, and makes
	 * none: without one there is nothing to do, so a registration that the user
	 * removed does not come back. It is made again for this RetroShare
	 *   - when its program does not exist any more and no other opens the links;
	 *   - when it names the RetroShare that this profile used before, at the first
	 *     start of this one with this profile: an update whose old file was kept.
	 *     A second RetroShare is no different from an update, and takes the links
	 *     once. A later start never does, so that a choice made in either is kept.
	 * Never takes the links from a program that is not a RetroShare. On Linux it
	 * also writes again the desktop file of this program in a form that every
	 * desktop starts. */
	void renewAtStartup();
}

#endif // URLSCHEMEHANDLER_H
