/*******************************************************************************
 * gui/settings/GeneralPage.h                                                  *
 *                                                                             *
 * Copyright 2009, Retroshare Team <retroshare.project@gmail.com>              *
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

#include <QGroupBox>
#include <QLabel>
#include <QMessageBox>
#include <QPushButton>
#include <QVBoxLayout>
#include <iostream>
#include <rshare.h>
#include "retroshare/rsinit.h"
#include "retroshare/rsconfig.h"

#include "GeneralPage.h"
#include <util/stringutil.h>
#include <util/misc.h>
#include <QSystemTrayIcon>
#include "rsharesettings.h"
#include "UrlSchemeHandler.h"

/** Constructor */
GeneralPage::GeneralPage(QWidget * parent, Qt::WindowFlags flags) :
    ConfigPage(parent, flags)
{
    /* Invoke the Qt Designer generated object setup routine */
    ui.setupUi(this);

    /* Hide platform specific features */
#ifdef Q_OS_WIN

#ifdef QT_DEBUG
    ui.chkRunRetroshareAtSystemStartup->setEnabled(false);
    ui.chkRunRetroshareAtSystemStartupMinimized->setEnabled(false);
#endif

#else
    ui.chkRunRetroshareAtSystemStartup->setVisible(false);
    ui.chkRunRetroshareAtSystemStartupMinimized->setVisible(false);
#endif

    ui.useLocalServer->setEnabled(true);
#ifdef Q_OS_MACOS
    // The system itself hands the links to the running application.
    ui.useLocalServer->setVisible(false);
#endif

#ifndef RS_AUTOLOGIN
	ui.forgetPassword->setEnabled(false);
	ui.forgetPassword->setToolTip(tr("Your RetroShare build has auto-login disabled."));
#endif // RS_AUTOLOGIN

    ui.checkCloseToTray->setChecked(false) ; // default should be false because some systems to not support this.

    if(!QSystemTrayIcon::isSystemTrayAvailable())
    {
		ui.checkCloseToTray->setChecked(false) ; // default should be false because some systems to not support this.
		ui.checkCloseToTray->setToolTip(tr("No Qt-compatible system tray was found on this system."));
        Settings->setCloseToTray(false);
    }

    /* Connect signals */
    connect(ui.useLocalServer,                              SIGNAL(toggled(bool)),     this,SLOT(updateUseLocalServer())) ;
    connect(ui.idleSpinBox,                                 SIGNAL(valueChanged(int)), this,SLOT(updateMaxTimeBeforeIdle())) ;
    connect(ui.checkStartMinimized,                         SIGNAL(toggled(bool)),     this,SLOT(updateStartMinimized())) ;
    connect(ui.checkQuit,                                   SIGNAL(toggled(bool)),     this,SLOT(updateDoQuit())) ;
    connect(ui.checkCloseToTray,                            SIGNAL(toggled(bool)),     this,SLOT(updateCloseToTray())) ;
    connect(ui.forgetPassword,                              SIGNAL(clicked()),         this,SLOT(forgetPassword())) ;
    connect(ui.chkRunRetroshareAtSystemStartup,             SIGNAL(toggled(bool)),     this,SLOT(updateRunRSOnBoot())) ;
    connect(ui.chkRunRetroshareAtSystemStartupMinimized,    SIGNAL(toggled(bool)),     this,SLOT(updateRunRSOnBoot())) ;
    //connect(ui.runStartWizard_PB,                           SIGNAL(clicked()),         this,SLOT(runStartWizard())) ;
    connect(ui.checkAdvanced,                               SIGNAL(toggled(bool)),     this,SLOT(updateAdvancedMode())) ;
    connect(ui.linksHere, &QCheckBox::clicked, this, [this](bool checked) { if(checked) updateRegisterRSProtocol(); else stopUrlScheme(); });
    connect(ui.useLocalServer, &QCheckBox::toggled, this, [this](bool) { refreshUrlSchemeState(); });

    // Databases: compaction of the GXS databases at next start, see
    // RsInit::compactGxsDatabases(). Added here rather than in the .ui file.
    QGroupBox *dbGBox = new QGroupBox(tr("Databases"), this);
    QVBoxLayout *dbGBoxVLayout = new QVBoxLayout(dbGBox);
    mDbCompactionLabel = new QLabel(dbGBox);
    mDbCompactionLabel->setWordWrap(true);
    mDbCompactionButton = new QPushButton(dbGBox);
    dbGBoxVLayout->addWidget(mDbCompactionLabel);
    dbGBoxVLayout->addWidget(mDbCompactionButton, 0, Qt::AlignLeft);

    // Before the trailing vertical spacer of the page.
    if(QBoxLayout *pageLayout = qobject_cast<QBoxLayout*>(layout()))
        pageLayout->insertWidget(qMax(0, pageLayout->count() - 1), dbGBox);

    connect(mDbCompactionButton, SIGNAL(clicked()), this, SLOT(toggleGxsDatabaseCompaction()));
    updateGxsDatabaseCompaction();

	// hide advanced checkbox, since the option is not used.

	ui.advGBox->hide();
}

void GeneralPage::updateGxsDatabaseCompaction()
{
    const uint64_t size_mb = RsInit::gxsDatabasesSize() / (1024 * 1024);

    QString text = tr("The forums, channels, boards and identities take %1 MB on disk. "
                      "Compacting the databases gives back the space of deleted posts and "
                      "makes them faster to read at startup. It runs at the next start of "
                      "RetroShare, before the main window opens, and can take several "
                      "minutes for large databases.").arg(size_mb);

    if(RsInit::isGxsDatabaseCompactionRequested())
    {
        text += "\n\n" + tr("The databases will be compacted at the next start.");
        mDbCompactionButton->setText(tr("Cancel the compaction"));
    }
    else
        mDbCompactionButton->setText(tr("Compact at next start"));

    mDbCompactionLabel->setText(text);
}

void GeneralPage::toggleGxsDatabaseCompaction()
{
    RsInit::setGxsDatabaseCompactionRequested(!RsInit::isGxsDatabaseCompactionRequested());
    updateGxsDatabaseCompaction();
}

/** Destructor */
GeneralPage::~GeneralPage()
{
}

void GeneralPage::updateAdvancedMode()
{
	if (ui.checkAdvanced->isChecked())
	{
		std::string opt("YES");
		rsConfig->setConfigurationOption(RS_CONFIG_ADVANCED, opt);
	}
	else
	{
		std::string opt("NO");
		rsConfig->setConfigurationOption(RS_CONFIG_ADVANCED, opt);
	}
}

void GeneralPage::updateUseLocalServer()   { Settings->setUseLocalServer(ui.useLocalServer->isChecked()); }
void GeneralPage::updateMaxTimeBeforeIdle(){ Settings->setMaxTimeBeforeIdle(ui.idleSpinBox->value()); }
void GeneralPage::updateStartMinimized()   { Settings->setStartMinimized(ui.checkStartMinimized->isChecked()); }
void GeneralPage::updateDoQuit()           { Settings->setValue("doQuit", ui.checkQuit->isChecked()); }
void GeneralPage::updateCloseToTray()      { Settings->setCloseToTray(ui.checkCloseToTray->isChecked()); }

// The password is saved at login only, with Remember Password in the login
// window: this page can only erase it. Erased at once, and marked so that it
// is not kept when RetroShare closes.
void GeneralPage::forgetPassword()
{
#ifdef RS_AUTOLOGIN
	RsInit::setAutoLogin(false);
	RsInit::RsClearAutoLogin();
#endif // RS_AUTOLOGIN

	updateForgetPassword();
}

void GeneralPage::updateForgetPassword()
{
#ifdef RS_AUTOLOGIN
	bool saved = RsInit::getAutoLogin();

	ui.forgetPassword->setEnabled(saved);

	if(saved)
		ui.forgetPassword->setToolTip(tr("RetroShare starts this node without asking for its password, because Remember Password was ticked in the login window. This button erases the saved password: RetroShare will ask for it at the next start. To save it again, tick Remember Password in the login window."));
	else
		ui.forgetPassword->setToolTip(tr("No password is saved: RetroShare asks for the password of this node at each start. To save it, tick Remember Password in the login window."));
#endif // RS_AUTOLOGIN
}
void GeneralPage::updateRunRSOnBoot()
{
#ifdef Q_OS_WIN
#ifndef QT_DEBUG
  Settings->setRunRetroshareOnBoot(ui.chkRunRetroshareAtSystemStartup->isChecked(), ui.chkRunRetroshareAtSystemStartupMinimized->isChecked());
#endif
#endif
}

/** Makes this RetroShare the program that opens retroshare:// links */
void GeneralPage::updateRegisterRSProtocol()
{
	ui.linksHere->setEnabled(false);

	UrlSchemeHandler::registerThisProgram(this, [this](const QString& error)
	{
		if(!error.isEmpty())
			QMessageBox::critical(this, tr("Error"), tr("Could not make this RetroShare open the retroshare:// links.") + "\n" + error);

		refreshUrlSchemeState(error.isEmpty());
	});
}

void GeneralPage::stopUrlScheme()
{
	ui.linksHere->setEnabled(false);

	UrlSchemeHandler::unregister(this, [this](const QString& error)
	{
		if(!error.isEmpty())
			QMessageBox::critical(this, tr("Error"), error);

		refreshUrlSchemeState();
	});
}

void GeneralPage::showEvent(QShowEvent *event)
{
	ConfigPage::showEvent(event);
	refreshUrlSchemeState();
}

void GeneralPage::refreshUrlSchemeState(bool justRegistered)
{
	ui.linksHere->setEnabled(false);
	ui.linksStateLabel->setStyleSheet(QString());
	ui.linksStateLabel->setText(tr("Checking..."));

	UrlSchemeHandler::query(this, [this, justRegistered](const UrlSchemeHandler::State& state)
	{
		typedef UrlSchemeHandler::State State;

		const bool here = (state.kind == State::THIS_PROGRAM);
		const bool removable = state.ours && UrlSchemeHandler::canUnregister();
		QString text;
		bool problem = false;

#ifdef Q_OS_MACOS
		const bool handedOver = true; // by the system
#else
		const bool handedOver = Settings->getUseLocalServer();
#endif

		switch(state.kind)
		{
		case State::THIS_PROGRAM:
			problem = !handedOver || state.unreliable;
			if(state.unreliable)
				text = tr("YES, but not for every application: untick and tick the box again.");
			else if(!handedOver)
				text = tr("YES, but each link starts another RetroShare: tick the box below.");
			else
				text = tr("YES: a link clicked in a web browser or a mail opens in this RetroShare.");
			if(!removable)
#ifdef Q_OS_MACOS
				text += "\n" + tr("macOS keeps it so until another application takes the links.");
#else
				text += "\n" + tr("Set outside RetroShare: it cannot be removed from here.");
#endif
			break;
		case State::OTHER_PROGRAM:
			text = tr("NO: the links open with another program, %1").arg(state.program);
			break;
		case State::MISSING:
			text = tr("NO: the links open with a program that does not exist any more, %1").arg(state.program);
			break;
		case State::NONE:
			text = tr("NO: no program opens the links.");
			break;
		case State::UNKNOWN:
			problem = true;
			text = tr("Unknown: %1").arg(state.error);
			break;
		}

		if(justRegistered && !here)
		{
			problem = true;
			text += "\n" + tr("The box was ticked, but the system does not choose this RetroShare.");
		}

		ui.linksStateLabel->setText(text);
		ui.linksStateLabel->setToolTip(here ? state.program + "\n" + state.details : state.details);
		ui.linksStateLabel->setStyleSheet(problem ? QString("QLabel { color: red; }") : QString());
		whileBlocking(ui.linksHere)->setChecked(here);
		ui.linksHere->setEnabled(!here || removable);
	});
}

/** Loads the settings for this page */
void GeneralPage::load()
{
#ifdef Q_OS_WIN
  bool minimized;
  ui.chkRunRetroshareAtSystemStartup->setChecked(Settings->runRetroshareOnBoot(minimized));
  ui.chkRunRetroshareAtSystemStartupMinimized->setChecked(minimized);
#endif

  whileBlocking(ui.checkStartMinimized)->setChecked(Settings->getStartMinimized());

  bool advancedmode = false;
  std::string advsetting;
  if (rsConfig->getConfigurationOption(RS_CONFIG_ADVANCED, advsetting) && (advsetting == "YES"))
  {
    advancedmode = true;
  }
  whileBlocking(ui.checkAdvanced)->setChecked(advancedmode);

  whileBlocking(ui.checkQuit)->setChecked(Settings->value("doQuit", false).toBool());
  whileBlocking(ui.checkCloseToTray)->setChecked(Settings->getCloseToTray());
  updateForgetPassword();
  whileBlocking(ui.useLocalServer)->setChecked(Settings->getUseLocalServer());

  whileBlocking(ui.idleSpinBox)->setValue(Settings->getMaxTimeBeforeIdle());
}
