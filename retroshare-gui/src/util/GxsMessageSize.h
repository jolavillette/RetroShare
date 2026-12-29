/*******************************************************************************
 * util/GxsMessageSize.h                                                       *
 *                                                                             *
 * Copyright (C) 2026  RetroShare Team <retroshare.project@gmail.com>          *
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
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.      *
 *                                                                             *
 *******************************************************************************/

#pragma once

#include <QCoreApplication>
#include <QLabel>
#include <QString>

/// Size of the posts and comments of channels, forums and boards, as they are sent.
namespace GxsMessageSize
{
	/// Same limit as in the library, which refuses a bigger message.
	static const int MAX_SIZE = 199000;

	/// Room for the headers of the message, a little more than they take. The title is not part of this size.
	static const int HEADERS_SIZE = 50;

	/// Room for an attached file besides its name: hash, size and headers.
	static const int FILE_SIZE = 45;

	inline int textSize(const QString& text) { return text.toUtf8().size(); }

	/// Shows in the label the room left for a message of this size, headers not counted.
	/// Returns false if the message is too big.
	inline bool showRoomLeft(int size, QLabel *label)
	{
		const int left = MAX_SIZE - HEADERS_SIZE - size;

		if(left >= 0)
			label->setText(QCoreApplication::translate("GxsMessageSize", "%1 bytes left.").arg(left));
		else
			label->setText(QCoreApplication::translate("GxsMessageSize", "Too big by %1 bytes, pictures included.").arg(-left));

		label->setStyleSheet(left >= 0 ? "" : "QLabel {color: red; font: bold; }");

		return left >= 0;
	}
}
