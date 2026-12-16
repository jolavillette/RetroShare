/*******************************************************************************
 * plugins/VOIP/interface/rsVOIP.h                                             *
 *                                                                             *
 * Copyright 2015 by retroshare team <retroshare.project@gmail.com>            *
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

// The VOIP service is part of libretroshare (option RS_VOIP): this header gives
// it the names the plugin's GUI uses.

#pragma once

#include <retroshare/rsvoip.h>

using RsVOIP = RsVoip;
using RsVOIPDataChunk = RsVoipDataChunk;

inline RsVoip*& rsVOIP = rsVoip;
