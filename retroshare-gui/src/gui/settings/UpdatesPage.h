/*******************************************************************************
 * gui/settings/UpdatesPage.h                                                  *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify       *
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

#pragma once

#include "retroshare-gui/configpage.h"
#include "gui/common/FilesDefs.h"

class QCheckBox;
class QLabel;
class QProgressBar;
class QPushButton;

/* Preferences > Updates: the version of this build, the "Automatic updates"
 * switch (off by default), Check now and Install (see AppUpdater). */
class UpdatesPage : public ConfigPage
{
	Q_OBJECT

public:
	UpdatesPage(QWidget *parent = nullptr, Qt::WindowFlags flags = Qt::WindowFlags());

	void load() override;

	QPixmap iconPixmap() const override { return FilesDefs::getPixmapFromQtResourcePath(":/icons/svg/download.svg"); }
	QString pageName() const override { return tr("Updates"); }
	QString helpText() const override { return QString(); }

private slots:
	void refresh();
	void checkClicked();
	void installClicked();

private:
	QLabel *mVersion;
	QCheckBox *mAutomatic;
	QCheckBox *mWhenIdle;
	QPushButton *mCheck;
	QPushButton *mInstall;
	QLabel *mStatus;
	QProgressBar *mProgress;
	QLabel *mNote;
};
