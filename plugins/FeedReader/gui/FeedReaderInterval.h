/*******************************************************************************
 * plugins/FeedReader/gui/FeedReaderInterval.h                                 *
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
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the                *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/

#ifndef _FEEDREADERINTERVAL_H
#define _FEEDREADERINTERVAL_H

#include <QComboBox>
#include <QCoreApplication>
#include <QSpinBox>

#include <cstdint>
#include <limits>

/* An update interval edited as a number and a unit (minutes, hours, days),
 * stored in seconds. The number is capped so that the seconds fit in an int. */
namespace FeedReaderInterval
{
	constexpr int UNIT_SECONDS[] = { 60, 60 * 60, 60 * 60 * 24 };
	constexpr int UNIT_COUNT = sizeof(UNIT_SECONDS) / sizeof(UNIT_SECONDS[0]);

	inline int unitSeconds(const QComboBox *unitBox)
	{
		int index = unitBox->currentIndex();
		return (index >= 0 && index < UNIT_COUNT) ? UNIT_SECONDS[index] : UNIT_SECONDS[0];
	}

	/* Caps the number so that its conversion to seconds fits in an int */
	inline void updateRange(QSpinBox *spinBox, const QComboBox *unitBox)
	{
		spinBox->setRange(0, std::numeric_limits<int>::max() / unitSeconds(unitBox));
	}

	/* Fills the unit box, minutes first. Changing the unit keeps the number:
	 * 5 minutes become 5 hours. */
	inline void setup(QSpinBox *spinBox, QComboBox *unitBox)
	{
		unitBox->addItem(QCoreApplication::translate("FeedReaderInterval", "minutes"));
		unitBox->addItem(QCoreApplication::translate("FeedReaderInterval", "hours"));
		unitBox->addItem(QCoreApplication::translate("FeedReaderInterval", "days"));
		updateRange(spinBox, unitBox);

		QObject::connect(unitBox, QOverload<int>::of(&QComboBox::currentIndexChanged), spinBox, [spinBox, unitBox]() {
			updateRange(spinBox, unitBox);
		});
	}

	inline uint32_t seconds(const QSpinBox *spinBox, const QComboBox *unitBox)
	{
		return static_cast<uint32_t>(spinBox->value()) * unitSeconds(unitBox);
	}

	/* Shows the interval in the largest unit that divides it: 1440 minutes as 1 day.
	 * A value beyond the range is capped by the spin box. */
	inline void setSeconds(QSpinBox *spinBox, QComboBox *unitBox, uint32_t seconds)
	{
		int index = 0;
		for (int i = UNIT_COUNT - 1; i > 0; --i) {
			if (seconds > 0 && seconds % UNIT_SECONDS[i] == 0) {
				index = i;
				break;
			}
		}

		unitBox->setCurrentIndex(index);
		/* The unit box may have its signals blocked */
		updateRange(spinBox, unitBox);
		spinBox->setValue(static_cast<int>(seconds / UNIT_SECONDS[index]));
	}
}

#endif
