/*******************************************************************************
 * util/MacAppNap.h                                                            *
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

#pragma once

/** macOS: keeps the whole process out of App Nap for as long as it runs.
 * App Nap slows down an app whose windows are hidden or covered: its timers
 * fire late and all its threads, the network threads of the core included,
 * get the background CPU and I/O priority. A node has to keep answering its
 * peers while its window is hidden. Idle system sleep stays allowed. */
void macDisableAppNap();
