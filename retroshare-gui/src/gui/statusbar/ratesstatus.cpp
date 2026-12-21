/*******************************************************************************
 * gui/statusbar/ratestatus.cpp                                                *
 *                                                                             *
 * Copyright (c) 2008 Retroshare Team <retroshare.project@gmail.com>           *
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

#include <QActionGroup>
#include <QContextMenuEvent>
#include <QHBoxLayout>
#include <QLabel>
#include <QMenu>
#include <QStringList>

#include "ratesstatus.h"
#include <retroshare/rsconfig.h>
#include <retroshare/rsiface.h>
#include "util/misc.h"
#include "gui/common/FilesDefs.h"

#include <iomanip>

RatesStatus::RatesStatus(QWidget *parent)
 : QWidget(parent)
{
    QHBoxLayout *hbox = new QHBoxLayout(this);
    hbox->setContentsMargins(0, 0, 0, 0);
    hbox->setSpacing(6);
    
    iconLabel = new QLabel( this );
    iconLabel->setPixmap(FilesDefs::getPixmapFromQtResourcePath(":/images/up0down0.png"));
    // iconLabel doesn't change over time, so we didn't need a minimum size
    hbox->addWidget(iconLabel);

    // Shown while a temporary rate limit is in use.
    warningLabel = new QLabel( this );
    const int warningSize = fontMetrics().height();
    warningLabel->setPixmap(FilesDefs::getPixmapFromQtResourcePath(":/icons/warning_yellow_128.png")
                            .scaled(warningSize, warningSize, Qt::KeepAspectRatio, Qt::SmoothTransformation));
    warningLabel->hide();
    hbox->addWidget(warningLabel);
    
    statusRates = new QLabel( tr("<strong>Down:</strong> 0.00 (kB/s) | <strong>Up:</strong> 0.00 (kB/s)")+" ", this );
//    statusPeers->setMinimumSize( statusPeers->frameSize().width() + 0, 0 );
    hbox->addWidget(statusRates);

    _compactMode = false;

    setLayout(hbox);
}

void RatesStatus::getRatesStatus(float downKb, uint64_t down, float upKb, uint64_t upl)
{
    /* set users/friends/network */

    QString normalText = QString("<strong>%1:</strong> %2 kB/s (%3) | <strong>%4:</strong> %5 kB/s (%6)")
                                .arg(tr("Down")).arg(downKb, 0, 'f', 2).arg(misc::friendlyUnit(down))
                                .arg(tr("Up")).arg(upKb, 0, 'f', 2).arg(misc::friendlyUnit(upl));
    QString compactText = QString("%1|%2").arg(downKb, 0, 'f', 2).arg(upKb, 0, 'f', 2);

    if (statusRates) {
        statusRates->setText(_compactMode?compactText:normalText);
        statusRates->setToolTip(normalText + "<br/>" + tr("Right click to set a temporary limit"));
    }

    updateTemporaryLimitWarning();

    QString up = (upKb   > 0)?"1":"0";
    QString dw = (downKb > 0)?"1":"0";
    iconLabel->setPixmap(FilesDefs::getPixmapFromQtResourcePath(QString(":/images/")
                                 + "up"   + up
                                 + "down" + dw
                                 + ".png"));
}

void RatesStatus::contextMenuEvent(QContextMenuEvent *event)
{
    QMenu menu(this);
    fillLimitMenu(menu.addMenu(tr("Temporary download limit")), true);
    fillLimitMenu(menu.addMenu(tr("Temporary upload limit")), false);
    menu.exec(event->globalPos());
}

void RatesStatus::fillLimitMenu(QMenu *menu, bool download)
{
    static const int limits[] = { 10, 25, 50, 100, 250, 500, 1000, 2500, 5000, 10000 };

    int downKb = 0, upKb = 0, downIdleKb = 0, upIdleKb = 0;
    rsConfig->getMaxDataRates(downKb, upKb, downIdleKb, upIdleKb);
    int tempDownKb = 0, tempUpKb = 0;
    rsConfig->getTemporaryMaxDataRates(tempDownKb, tempUpKb);

    const int saved = download ? downKb : upKb;
    const int temporary = download ? tempDownKb : tempUpKb;	// 0: none

    QActionGroup *group = new QActionGroup(menu);

    auto addLimit = [&](const QString& text, int limit)
    {
        QAction *action = menu->addAction(text);
        action->setCheckable(true);
        action->setChecked(limit == temporary);
        group->addAction(action);

        connect(action, &QAction::triggered, this, [this, download, limit]()
        {
            // The other direction is read again: it may have changed since the menu was built.
            int dKb = 0, uKb = 0;
            rsConfig->getTemporaryMaxDataRates(dKb, uKb);

            if (download)
                dKb = limit;
            else
                uKb = limit;

            rsConfig->setTemporaryMaxDataRates(dKb, uKb);
            updateTemporaryLimitWarning();
        });
    };

    // No temporary limit: the limit of the network settings applies.
    addLimit(tr("None: %1 kB/s, as set in the Preferences").arg(saved), 0);
    menu->addSeparator();

    for (int limit : limits)
        addLimit(tr("%1 kB/s").arg(limit), limit);
}

void RatesStatus::updateTemporaryLimitWarning()
{
    int tempDownKb = 0, tempUpKb = 0;
    rsConfig->getTemporaryMaxDataRates(tempDownKb, tempUpKb);

    const bool temporary = tempDownKb > 0 || tempUpKb > 0;
    warningLabel->setVisible(temporary);

    if (!temporary)
        return;

    QStringList lines;
    if (tempDownKb > 0)
        lines << tr("Temporary download limit: %1 kB/s").arg(tempDownKb);
    if (tempUpKb > 0)
        lines << tr("Temporary upload limit: %1 kB/s").arg(tempUpKb);
    lines << tr("It takes the place of the limit of the Preferences until you remove it with a right click here, or until RetroShare stops.");

    warningLabel->setToolTip(lines.join("<br/>"));
}
