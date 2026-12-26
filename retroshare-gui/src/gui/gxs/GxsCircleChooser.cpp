/*******************************************************************************
 * retroshare-gui/src/gui/gxs/GxsCircleChooser.cpp                             *
 *                                                                             *
 * Copyright 2012-2013 by Robert Fernie   <retroshare.project@gmail.com>       *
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

#include "GxsCircleChooser.h"

#include "util/qtthreadsutils.h"

#include <retroshare/rspeers.h>
#include <util/rsthreads.h>

#include <QPointer>

#include <algorithm>
#include <iostream>
#include <memory>

/** Constructor */
GxsCircleChooser::GxsCircleChooser(QWidget *parent)
    : RSComboBox(parent), mLoadCount(0)
{
	return;
}

void GxsCircleChooser::loadCircles(const RsGxsCircleId &defaultId)
{
	mDefaultCircleId = defaultId;
	loadGxsCircles();
}


// The circles of the node's database, read off the GUI thread. Not the circle service's memory cache
// (getCircleExternalIdList()): it holds only the circles something asked for since the start, so after
// a restart it lacks the user's own circles until another page loads them, and it holds a null id once
// a public group has asked for its circle.
void GxsCircleChooser::loadGxsCircles()
{
	const uint32_t load = ++mLoadCount;
	QPointer<GxsCircleChooser> self(this);

	RsThread::async([self, load]()
	{
		auto circles = std::make_shared<std::list<RsGroupMetaData>>();

		if (!rsGxsCircles->getCirclesSummaries(*circles))
			std::cerr << "GxsCircleChooser::loadGxsCircles() ERROR cannot read the circles" << std::endl;

		RsQThreadUtils::postToObject([self, load, circles]()
		{
			// the chooser may be gone, or asked again since (only the last load fills it)
			if (self && load == self->mLoadCount)
				self->fillCircles(*circles);
		});
	});
}

void GxsCircleChooser::fillCircles(const std::list<RsGroupMetaData>& circles)
{
	std::vector<const RsGroupMetaData*> sorted;
	for (const RsGroupMetaData& c : circles)
		if (c.mCircleType != static_cast<uint32_t>(RsGxsCircleType::LOCAL))
			sorted.push_back(&c);

	std::sort(sorted.begin(), sorted.end(), [](const RsGroupMetaData* a, const RsGroupMetaData* b)
	{
		return QString::fromUtf8(a->mGroupName.c_str()).compare(QString::fromUtf8(b->mGroupName.c_str()), Qt::CaseInsensitive) < 0;
	});

	clear();

	int def = -1;
	for (const RsGroupMetaData* c : sorted)
	{
		const RsGxsCircleId id(c->mGroupId);
		const QString str = QString::fromUtf8(c->mGroupName.c_str()) + " (Ext) ["
		        + QString::fromStdString(id.toStdString().substr(0, 5)) + "...]";

		addItem(str, QString::fromStdString(id.toStdString()));

		if (mDefaultCircleId == id)
			def = count() - 1;
	}

	if (def >= 0)
		setCurrentIndex(def);
}

bool GxsCircleChooser::getChosenCircle(RsGxsCircleId &id)
{
	if (count() < 1)
	{
		return false;
	}

	int idx = currentIndex();

	QVariant var = itemData(idx);
	id = RsGxsCircleId(var.toString().toStdString());

	return true;
}
		
