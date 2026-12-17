/*******************************************************************************
 * gui/settings/UpdatesPage.cpp                                                *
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

#include "UpdatesPage.h"

#include <QCheckBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QMessageBox>
#include <QProgressBar>
#include <QPushButton>
#include <QVBoxLayout>

#include "gui/common/AppUpdater.h"

UpdatesPage::UpdatesPage(QWidget *parent, Qt::WindowFlags flags)
    : ConfigPage(parent, flags)
{
	QVBoxLayout *layout = new QVBoxLayout(this);

	mVersion = new QLabel(this);
	mVersion->setTextInteractionFlags(Qt::TextSelectableByMouse);
	layout->addWidget(mVersion);

	mAutomatic = new QCheckBox(tr("Automatic updates"), this);
	mAutomatic->setToolTip(tr("Looks for a new version after the start, every hour and at "
	                          "each new post of the update channel, and downloads it. "
	                          "Installing always waits for you."));
	layout->addWidget(mAutomatic);

	mWhenIdle = new QCheckBox(tr("Install by itself when this computer has not been used for 10 minutes"), this);
	mWhenIdle->setToolTip(tr("For a computer nobody watches: a downloaded version installs without "
	                         "a click, once nobody has used the keyboard or the mouse for 10 minutes. "
	                         "RetroShare closes and starts again."));
	layout->addWidget(mWhenIdle);

	QHBoxLayout *buttons = new QHBoxLayout;
	mCheck = new QPushButton(tr("Check now"), this);
	mInstall = new QPushButton(tr("Install"), this);
	buttons->addWidget(mCheck);
	buttons->addWidget(mInstall);
	buttons->addStretch();
	layout->addLayout(buttons);

	mStatus = new QLabel(this);
	mStatus->setWordWrap(true);
	mStatus->setTextInteractionFlags(Qt::TextSelectableByMouse);
	layout->addWidget(mStatus);

	mProgress = new QProgressBar(this);
	mProgress->setRange(0, 100);
	layout->addWidget(mProgress);

	mNote = new QLabel(this);
	mNote->setWordWrap(true);
	QString note = tr("New versions come through RetroShare from the update channel, like "
	                  "any file of a channel post; each package is checked against the "
	                  "md5 its post gives before it can be installed. Install closes "
	                  "RetroShare.");
#if defined(Q_OS_WIN)
	if(AppUpdater::packageKind() == "portable")
		note += " " + tr("The program's files are replaced (your profile, in Data, stays), then "
		                 "RetroShare starts again; if the new version does not start, the "
		                 "previous one comes back.");
	else
		note += " " + tr("Windows asks for administrator rights to run the installer.");
#elif defined(Q_OS_MACOS)
	note += " " + tr("The application is replaced, then starts again; if the new version does "
	                 "not start, the previous one comes back. It is not signed: if macOS "
	                 "refuses to open it, open it from the Finder with a right click, Open, or "
	                 "allow it in System Settings, Privacy & Security.");
#elif defined(Q_OS_LINUX)
	note += " " + tr("The AppImage is replaced, then starts again; if the new version does not "
	                 "start, the previous one comes back.");
#endif
	mNote->setText(note);
	layout->addWidget(mNote);
	layout->addStretch();

	AppUpdater *updater = AppUpdater::instance();
	connect(updater, &AppUpdater::changed, this, &UpdatesPage::refresh);
	connect(mAutomatic, &QCheckBox::toggled, updater, &AppUpdater::setAutomatic);
	connect(mWhenIdle, &QCheckBox::toggled, updater, &AppUpdater::setInstallWhenIdle);
	connect(mCheck, &QPushButton::clicked, this, &UpdatesPage::checkClicked);
	connect(mInstall, &QPushButton::clicked, this, &UpdatesPage::installClicked);
}

void UpdatesPage::checkClicked()
{
	AppUpdater *updater = AppUpdater::instance();
	if(updater->state() == AppUpdater::State::Available)
		updater->download();
	else
		updater->check();
}

void UpdatesPage::load()
{
	refresh();
}

void UpdatesPage::refresh()
{
	AppUpdater *updater = AppUpdater::instance();
	mVersion->setText(tr("This version: %1").arg(AppUpdater::ownVersion()));

	const bool blocked = mAutomatic->signalsBlocked();
	mAutomatic->blockSignals(true);
	mAutomatic->setChecked(updater->automatic());
	mAutomatic->blockSignals(blocked);
	mWhenIdle->blockSignals(true);
	mWhenIdle->setChecked(updater->installWhenIdle());
	mWhenIdle->blockSignals(false);
	mWhenIdle->setEnabled(updater->automatic());

	const AppUpdater::State state = updater->state();
	QString status = updater->message();
	if(state == AppUpdater::State::Idle)
		status = tr("Not checked yet.");
	if(state == AppUpdater::State::Available)
		status += " " + tr("Download fetches it.");
	mStatus->setText(status);

	mCheck->setEnabled(state != AppUpdater::State::Checking && state != AppUpdater::State::Downloading
	                   && state != AppUpdater::State::Unsupported);
	mCheck->setText(state == AppUpdater::State::Available ? tr("Download") : tr("Check now"));

	mInstall->setEnabled(state == AppUpdater::State::Ready);
	mProgress->setVisible(state == AppUpdater::State::Downloading);
	if(updater->progress() < 0)
		mProgress->setRange(0, 0); // busy
	else
	{
		mProgress->setRange(0, 100);
		mProgress->setValue(updater->progress());
	}
}

void UpdatesPage::installClicked()
{
	AppUpdater *updater = AppUpdater::instance();
	if(QMessageBox::question(this, tr("Install the update"),
	                         tr("Install version %1? RetroShare closes during the update.")
	                         .arg(updater->availableVersion()),
	                         QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes) != QMessageBox::Yes)
		return;
	updater->install();
}
