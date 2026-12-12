/*******************************************************************************
 * gui/settings/UrlSchemeHandler_mac.mm                                        *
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

/* macOS part of UrlSchemeHandler. The scheme is declared in Info.plist
 * (CFBundleURLTypes); LaunchServices chooses which application opens it, and the
 * link reaches RsApplication as a QFileOpenEvent. Every RetroShare bundle has the
 * same identifier, so the application is chosen by its path, not by its
 * identifier. */

#include "UrlSchemeHandler.h"

#include <QCoreApplication>
#include <QFileInfo>

#import <AppKit/AppKit.h>

namespace UrlSchemeHandler
{

struct MacTr { Q_DECLARE_TR_FUNCTIONS(UrlSchemeHandler) };

static QString toQString(NSString *s)
{
	return s ? QString::fromUtf8([s UTF8String]) : QString();
}

QString macThisProgram()
{
	@autoreleasepool
	{
		return toQString([[[NSBundle mainBundle] bundleURL] path]);
	}
}

State macQuery()
{
	State state;

	@autoreleasepool
	{
		NSURL *link = [NSURL URLWithString:@"retroshare://"];
		NSURL *app = [[NSWorkspace sharedWorkspace] URLForApplicationToOpenURL:link];

		if(!app)
		{
			state.kind = State::NONE;
			return state;
		}

		state.program = toQString([app path]);
		state.details = MacTr::tr("Application chosen by LaunchServices for retroshare:// links");

		const QString registered = QFileInfo(state.program).canonicalFilePath();
		const QString own = QFileInfo(macThisProgram()).canonicalFilePath();

		if(registered.isEmpty())
			state.kind = State::MISSING;
		else if(registered == own)
			state.kind = State::THIS_PROGRAM;
		else
			state.kind = State::OTHER_PROGRAM;
	}

	return state;
}

void macRegister(std::function<void(const QString& error)> done)
{
	@autoreleasepool
	{
		if(@available(macOS 12.0, *))
		{
			NSURL *bundle = [[NSBundle mainBundle] bundleURL];

			[[NSWorkspace sharedWorkspace] setDefaultApplicationAtURL:bundle
			                                 toOpenURLsWithScheme:@"retroshare"
			                                    completionHandler:^(NSError *error)
			{
				done(error ? toQString([error localizedDescription]) : QString());
			}];
		}
		else
			done(MacTr::tr("Choosing the application that opens retroshare:// links needs macOS 12 or newer."));
	}
}

} // namespace UrlSchemeHandler
