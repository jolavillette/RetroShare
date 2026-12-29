/*******************************************************************************
 * retroshare-gui/src/util/EmojiImages.h                                       *
 *                                                                             *
 * Copyright (C) 2026, Retroshare Team <retroshare.project@gmail.com>          *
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

#ifndef EMOJIIMAGES_H
#define EMOJIIMAGES_H

#include <QString>

namespace EmojiImages
{
	/**
	 * Replaces the emoji characters that no installed font can draw by the
	 * images of the smiley set, as <img/> tags. The other emojis are left to
	 * the fonts, and the inside of the HTML tags is not changed.
	 * @param[in] html text shown as HTML
	 */
	QString replaceMissing(const QString& html);
}

#endif // EMOJIIMAGES_H
