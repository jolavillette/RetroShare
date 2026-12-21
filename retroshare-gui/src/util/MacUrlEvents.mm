/*******************************************************************************
 * util/MacUrlEvents.mm                                                        *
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

#include <AppKit/AppKit.h>

/* macOS hands a link opened from outside (retroshare://) to the application as
 * a "get URL" Apple Event. Qt installs its handler of that event once per
 * process, when the first application object starts to handle events, and
 * removes it when an application object is destroyed. An application object
 * made after another one that handled events (the splash screen of the start)
 * has the Qt delegate but not the handler: the links are dropped.
 *
 * Installs the handler of the Qt delegate of the current application object
 * again. Returns false when that delegate cannot handle the event. */
bool rsMacInstallUrlEventHandler()
{
    id delegate = [[NSApplication sharedApplication] delegate];
    SEL handler = NSSelectorFromString(@"getUrl:withReplyEvent:");

    if(delegate == nil || ![delegate respondsToSelector:handler])
        return false;

    [[NSAppleEventManager sharedAppleEventManager] setEventHandler:delegate
                                                       andSelector:handler
                                                     forEventClass:kInternetEventClass
                                                        andEventID:kAEGetURL];
    return true;
}
