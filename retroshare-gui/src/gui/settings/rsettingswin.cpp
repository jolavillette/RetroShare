/*******************************************************************************
 * gui/settings/rsettingswin.cpp                                               *
 *                                                                             *
 * Copyright (c) 2008, Retroshare Team <retroshare.project@gmail.com>          *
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

#include <QMessageBox>

#include <retroshare/rsplugin.h>
#include <rshare.h>
#include "GeneralPage.h"
#include "ServerPage.h"
#include "NotifyPage.h"
#include "CryptoPage.h"
#include "AppearancePage.h"
#include "FileAssociationsPage.h"
#include "SoundPage.h"
#include "TransferPage.h"
#include "ChatPage.h"
#include "ChannelPage.h"
#include "PeoplePage.h"
#include "MessagePage.h"
#include "ForumPage.h"
#include "AboutPage.h"
#include "UpdatesPage.h"
#include "gui/common/AppUpdater.h"
#include "PostedPage.h"
#include "PluginsPage.h"
#include "ServicePermissionsPage.h"
#include "rsharesettings.h"
#include "gui/RsGUIEventManager.h"
#include "gui/help/browser/helpbrowser.h"
#include "gui/common/RSElidedItemDelegate.h"

#ifdef RS_WEBUI
#	include "WebuiPage.h"
#endif

#ifdef RS_JSONAPI
#	include "JsonApiPage.h"
#endif

#define ITEM_SPACING 2

#include "rsettingswin.h"

//RSettingsWin *RSettingsWin::_instance = NULL;
int SettingsPage::lastPage = 0;

SettingsPage::SettingsPage(QWidget *parent)
    : MainPage(parent, Qt::WindowSystemMenuHint | Qt::WindowTitleHint | Qt::WindowMinMaxButtonsHint | Qt::WindowCloseButtonHint)
{
    ui.setupUi(this);
    setAttribute(Qt::WA_DeleteOnClose, true);

    /* The help button opens the manual on the page displayed */
    ui.helpButton->setCheckable(false);
    ui.helpButton->setToolTip(tr("Open the manual on this page (F1)"));
    connect(ui.helpButton, &QToolButton::clicked, this, [this]() { HelpBrowser::showWindow(HelpBrowser::widgetTopic(this)); });

    /* set initial size the splitter */
    ui.splitter->setStretchFactor(0, 0);
    ui.splitter->setStretchFactor(1, 1);

    QList<int> sizes;
    sizes << 200 << width(); // Qt calculates the right sizes
    ui.splitter->setSizes(sizes);

    /* Add own item delegate to get item width*/
    RSElidedItemDelegate *itemDelegate = new RSElidedItemDelegate(this);
    itemDelegate->setSpacing(QSize(0, ITEM_SPACING));
    ui.listWidget->setItemDelegate(itemDelegate);

    initStackedWidget();

    /* Load window position */
    QByteArray geometry = Settings->valueFromGroup("SettingDialog", "Geometry", QByteArray()).toByteArray();
    if (geometry.isEmpty() == false) {
      restoreGeometry(geometry);
    }
    // state of splitter
    ui.splitter->restoreState(Settings->valueFromGroup("SettingDialog", "Splitter", QByteArray()).toByteArray());

    connect(ui.listWidget, SIGNAL(currentRowChanged(int)), this, SLOT(setNewPage(int)));

    mFontSizeHandler.registerFontSize(ui.listWidget);
}

SettingsPage::~SettingsPage()
{
    /* Save window position */
    Settings->setValueToGroup("SettingDialog", "Geometry", saveGeometry());
    // state of splitter
    Settings->setValueToGroup("SettingDialog", "Splitter", ui.splitter->saveState());
    //lastPage = ui.stackedWidget->currentIndex ();
    //_instance = NULL;
}

//void RSettingsPage::dialogFinished(int result)
//{
//	if (result == Rejected) {
//		/* reaload style sheet */
//		Rshare::loadStyleSheet(::Settings->getSheetName());
//	}
//}

/*static*/ void SettingsPage::showYourself(QWidget */*parent*/, PageType /*page = LastPage*/)
{
#ifdef TODO
    if(_instance == NULL) {
        _instance = new RSettingsPage(parent);
    }

    if (page != LastPage) {
        /* show given page */
        _instance->setNewPage(page);
    } else {
        if (_instance->isHidden()) {
            _instance->setNewPage(lastPage);
        }
    }

    _instance->show();
    _instance->activateWindow();
#else
    std::cerr << "(EE) unimplemented call to RSettingsPage::showYourself" << std::endl;
#endif
}

/*static*/ void SettingsPage::postModDirectories(bool update_local)
{
    //if (_instance == NULL || _instance->isHidden() || _instance->ui.stackedWidget == NULL) {
    if (ui.stackedWidget == NULL) {
       return;
    }

    if (update_local) {
        if (ui.stackedWidget->currentIndex() == Directories) {
            ConfigPage *Page = dynamic_cast<ConfigPage *> (ui.stackedWidget->currentWidget());
            if (Page) {
                Page->load();
            }
        }
    }
}

void
SettingsPage::initStackedWidget()
{
    ui.stackedWidget->setCurrentIndex(-1);
    ui.stackedWidget->removeWidget(ui.stackedWidget->widget(0));

    addPage(new GeneralPage(), "settings.general"); // GENERAL
    addPage(new CryptoPage(), "settings.node"); // NODE
    addPage(new ServerPage(), "settings.network"); // NETWORK
    addPage(new PeoplePage(), "settings.people"); // PEOLPE
    addPage(new ChatPage(), "settings.chat"); // CHAT
    addPage(new MessagePage(), "settings.mail"); //MESSGE RENAME TO MAIL
    addPage(new TransferPage(), "settings.files"); //FILE TRANSFER
    addPage(new ChannelPage(), "settings.channels"); // CHANNELS
    addPage(new ForumPage(), "settings.forums"); // FORUMS
    addPage(new PostedPage(), "settings.boards"); // POSTED RENAME TO LINKS
    addPage(new NotifyPage(), "settings.notify"); // NOTIFY
    addPage(new settings::PluginsPage(), "settings.plugins"); // PLUGINS
    addPage(new AppearancePage(), "settings.appearance"); // APPEARENCE
    addPage(new SoundPage(), "settings.sound"); // SOUND
    addPage(new ServicePermissionsPage(), "settings.permissions"); // PERMISSIONS
#ifdef RS_JSONAPI
    JsonApiPage *jsonapi_p = new JsonApiPage() ;
	addPage(jsonapi_p, "settings.jsonapi");
#ifdef RS_WEBUI
    addPage(new WebuiPage(), "settings.webui");
#endif
#endif

	 // add widgets from plugins
	for(int i=0;i<rsPlugins->nbPlugins();++i)
	{
		RsPlugin *pl = rsPlugins->plugin(i) ;
		if(pl != NULL)
		{
			ConfigPage* cp = pl->qt_config_page();
			if(cp != NULL)
				addPage(cp, "settings.plugins") ;
		}
	}
    addPage(new AboutPage(), "settings.about");

    // Updates: only for a package that can update itself and a build that has an update channel
    if(!AppUpdater::packageKind().isEmpty() && AppUpdater::hasChannel())
        addPage(new UpdatesPage());

	 // make the first page the default.

    setNewPage(General);
}

void SettingsPage::addPage(ConfigPage *page, const QString &helpTopic)
{
	HelpBrowser::setWidgetTopic(page, helpTopic);

	ui.stackedWidget->addWidget(page) ;

	QListWidgetItem *item = new QListWidgetItem(QIcon(page->iconPixmap()),page->pageName());
	ui.listWidget->addItem(item);
}

void
SettingsPage::setNewPage(int page)
{
	ConfigPage *pagew = dynamic_cast<ConfigPage*>(ui.stackedWidget->widget(page)) ;

	if(pagew == NULL)
	{
		std::cerr << "Error in RSettingsPage::setNewPage(): widget is not a ConfigPage!" << std::endl;
		return ;
	}
	ui.pageNameLabel->setText(pagew->pageName());
	ui.pageIconLabel->setPixmap(pagew->iconPixmap()) ;

	ui.stackedWidget->setCurrentIndex(page);
	ui.listWidget->setCurrentRow(page);

	// The help topic of the Preferences page is the one of the page it shows.
	const QString topic = HelpBrowser::widgetTopic(pagew);
	HelpBrowser::setWidgetTopic(this, topic.isEmpty() ? QString("settings") : topic);
}

/** Saves changes made to settings. */
void SettingsPage::notifySettingsChanged()
{
	/* call to RsIface save function.... */
	//rsicontrol -> ConfigSave();

	if (RsGUIEventManager::getInstance())
		RsGUIEventManager::getInstance()->notifySettingsChanged();
}
