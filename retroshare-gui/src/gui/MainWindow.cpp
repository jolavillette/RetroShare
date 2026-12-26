/*******************************************************************************
 * gui/MainWindow.cpp                                                          *
 *                                                                             *
 * Copyright (c) 2006 Crypton          <retroshare.project@gmail.com>          *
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

#include <QClipboard>
#include <QColorDialog>
#include <QDesktopServices>
#include <QHostAddress>
#include <QIcon>
#include <QInputDialog>
#include <QMessageBox>
#include <QMouseEvent>
#include <QPixmap>
#include <QPointer>
#include <QStatusBar>
#include <QString>
#include <QPushButton>
#include <QUrl>
#include <QtDebug>
#include <QApplication>
#include <QElapsedTimer>
#include <QMenuBar>
#include <QActionGroup>
#include <QShortcut>

#include "retroshare/rsplugin.h"
#include "retroshare/rsconfig.h"
#include "retroshare/rsevents.h"
#include "util/qtthreadsutils.h"
#include <QElapsedTimer>
#include <QThread>

#if defined(Q_OS_DARWIN)
#include "gui/common/MacDockIconHandler.h"
#endif

#ifdef MESSENGER_WINDOW
#include "MessengerWindow.h"
#endif

#include "rshare.h"
#include "MainWindow.h"
#include "ui_MainWindow.h"
#include "HomePage.h"
#include "NetworkDialog.h"
#include "gui/FileTransfer/SearchDialog.h"
#include "gui/FileTransfer/SharedFilesDialog.h"
#include "gui/FileTransfer/TransfersDialog.h"
#include "gui/msgs/MessagesDialog.h"
#include "PluginsPage.h"
#include "NewsFeed.h"
#include "ShareManager.h"
#include "NetworkView.h"
#include "FriendsDialog.h"
#include "ChatLobbyWidget.h"
#include "HelpDialog.h"
#include "AboutDialog.h"
#include "gui/statistics/BandwidthGraphWindow.h"
#include "help/browser/helpbrowser.h"
#include "chat/ChatDialog.h"
#include "RetroShareLink.h"
#include "SoundManager.h"
#include "common/UserNotify.h"
#include "gui/ServicePermissionDialog.h"

#ifdef UNFINISHED
#include "unfinished/ApplicationWindow.h"
#endif

#define GETSTARTED_GUI  1
#ifdef GETSTARTED_GUI
#include "gui/GetStartedDialog.h"
#endif

#ifdef RS_USE_CIRCLES
#include "gui/People/PeopleDialog.h"
#endif
#include "idle/idle.h"

#include "statusbar/peerstatus.h"
#include "statusbar/natstatus.h"
#include "statusbar/ratesstatus.h"
#include "statusbar/dhtstatus.h"
#include "statusbar/hashingstatus.h"
#include "statusbar/discstatus.h"
#include "statusbar/OpModeStatus.h"
#include "statusbar/SoundStatus.h"
#include "statusbar/ToasterDisable.h"
#include "statusbar/SysTrayStatus.h"
#include "statusbar/torstatus.h"

#include "retroshare/rsstatus.h"
#include "retroshare/rsiface.h"
#include "retroshare/rspeers.h"
#include "retroshare/rsfiles.h"
#include "retroshare/rsinit.h"

#include "gui/gxschannels/GxsChannelDialog.h"
#include "gui/gxsforums/GxsForumsDialog.h"
#include "gui/Identity/IdDialog.h"
//#ifdef RS_USE_CIRCLES
//#include "gui/Circles/CirclesDialog.h"
//#endif
#ifdef RS_USE_WIKI
#include "gui/WikiPoos/WikiDialog.h"
#endif
#ifdef RS_USE_WIRE
#include "gui/TheWire/WireDialog.h"
#endif
#ifdef RS_USE_PHOTO
#include "gui/PhotoShare/PhotoShare.h"
#endif
#include "gui/Posted/PostedDialog.h"
#include "gui/statistics/StatisticsWindow.h"
#include "gui/common/AppUpdater.h"

#include "gui/connect/ConnectFriendWizard.h"
#include "gui/RsGUIEventManager.h"
#include "gui/simple/SimpleUi.h"
#include "gui/common/RsCollectionDialog.h"
#include "gui/common/RsUrlHandler.h"
#include "settings/rsettingswin.h"
#include "settings/rsharesettings.h"
#include "common/StatusDefs.h"

#ifdef RS_WEBUI
#	include "settings/WebuiPage.h"
#endif

#include <iomanip>
#include <unistd.h>

#define IMAGE_QUIT              ":/icons/png/exit.png"
#define IMAGE_PREFERENCES       ":/icons/png/options2.png"
#define IMAGE_ABOUT             ":/icons/png/info.png"
#define IMAGE_STATS             ":/icons/png/netgraph2.png"
#define IMAGE_CLOSE             ":/icons/png/exit2.png"

#define IMAGE_ADDFRIEND         ":/icons/png/invite.png"
#define IMAGE_RETROSHARE        ":/icons/logo_128.png"
#define IMAGE_NOONLINE          ":/icons/logo_0_connected_128.png"
#define IMAGE_ONEONLINE         ":/icons/logo_1_connected_128.png"
#define IMAGE_TWOONLINE         ":/icons/logo_2_connected_128.png"
#define IMAGE_OVERLAY           ":/icons/star_overlay_128.png"

/* Minimum spacing between two systray balloons. D-Bus trays (xfce4-panel, ...) choke on a burst of
 * showMessage() calls, which a busy chat room used to produce one per message. */
#define SYSTRAY_MSG_INTERVAL_MS 3000

/* updateStatus() runs every second; every TRAY_ICON_REFRESH_TICKS runs it re-sends the tray icon. */
#define TRAY_ICON_REFRESH_TICKS 30

/* updateStatus() puts the current data rates in the tray tooltip every TRAY_TOOLTIP_RATES_TICKS runs. */
#define TRAY_TOOLTIP_RATES_TICKS 10

#define IMAGE_BWGRAPH           ":/icons/png/bandwidth.png"
#define IMAGE_COLOR         	":/images/highlight.png"
#define IMAGE_NEWRSCOLLECTION   ":/images/library.png"
#define IMAGE_ADDSHARE          ":/images/directoryadd_24x24_shadow.png"
#define IMAGE_OPTIONS           ":/images/settings.png"
#define IMAGE_MINIMIZE          ":/icons/fullscreen.png"
#define IMAGE_MAXIMIZE          ":/icons/fullscreen-exit.png"

#define IMAGE_PLUGINS           ":/images/extension_32.png"

/*static*/ bool MainWindow::hiddenmode = false;

/*static*/ MainWindow *MainWindow::_instance = NULL;

/** create main window */
/*static*/ MainWindow *MainWindow::Create ()
{
    if (_instance == NULL) {
        /* _instance is set in constructor */
        new MainWindow ();
    }

    return _instance;
}

/*static*/ MainWindow *MainWindow::getInstance()
{
    return _instance;
}

/** Constructor */
MainWindow::MainWindow(QWidget* parent, Qt::WindowFlags flags)
    : RWindow("MainWindow", parent, flags)
{
    ui = new Ui::MainWindow;
    trayIcon = NULL;

    mTrayIconRefreshTicks = 0;
    mPendingSystrayCount = 0;
    mPendingSystrayMixed = false;
    mSystrayMsgTimer = new QTimer(this);
    mSystrayMsgTimer->setSingleShot(true);
    connect(mSystrayMsgTimer, SIGNAL(timeout()), this, SLOT(flushPendingSystrayMsg()));

	friendsDialog=NULL;
	idDialog=NULL;
	chatLobbyDialog=NULL;
	settingsDialog=NULL;
	transfersDialog=NULL;
	messagesDialog=NULL;
	gxschannelDialog=NULL;
	gxsforumDialog=NULL;
	postedDialog=NULL;
#ifdef RS_USE_WIRE
	wireDialog=NULL;
#endif

    /* Invoke the Qt Designer generated QObject setup routine */
    ui->setupUi(this);

    _instance = this;

    m_bStatusLoadDone = false;
    isIdle = false;
    onlineCount = 0;
    mFriendCountRequestPending = false;
    mFriendCountRequestAgain = false;

    notifyMenu = NULL;

    /* Calculate only once */
    RsPeerDetails pd;
    if (rsPeers->getPeerDetails(rsPeers->getOwnId(), pd)) {
        nameAndLocation = QString("%1 (%2)").arg(QString::fromUtf8(pd.name.c_str())).arg(QString::fromUtf8(pd.location.c_str()));
        if(pd.netMode == RS_NETMODE_HIDDEN)
            hiddenmode = true;
    }

    setWindowTitle(tr("RetroShare %1 a secure decentralized communication platform").arg(RsApplication::retroshareVersion(true)) + " - " + nameAndLocation);
    connect(rApp, SIGNAL(newArgsReceived(QStringList)), this, SLOT(receiveNewArgs(QStringList)));

    /* add url handler for RetroShare links */
    QDesktopServices::setUrlHandler(RSLINK_SCHEME, this, "retroshareLinkActivated");
    QDesktopServices::setUrlHandler("http", this, "externalLinkActivated");
    QDesktopServices::setUrlHandler("https", this, "externalLinkActivated");

    // Setting icons
    this->setWindowIcon(QIcon(QString::fromUtf8(":/icons/logo_128.png")));

    /* Create all the dialogs of which we only want one instance */
    _bandwidthGraph = NULL ;

    #ifdef UNFINISHED
    applicationWindow = new ApplicationWindow();
    applicationWindow->hide();
    #endif

    initStackedPage();

    /* F1 opens the manual on the page currently displayed */
    new QShortcut(QKeySequence(QKeySequence::HelpContents), this, SLOT(showContextHelp()));
    connect(ui->listWidget, SIGNAL(currentRowChanged(int)), this, SLOT(setNewPage(int)));
    connect(ui->stackPages, SIGNAL(currentChanged(int)), this, SLOT(setNewPage(int)));

	int lastpageindex = Settings->getLastPageInMainWindow();
	if(lastpageindex < ui->stackPages->count())	//Do not crash when a page was removed after last run
		setNewPage(lastpageindex);

    ui->splitter->setStretchFactor(0, 0);
    ui->splitter->setStretchFactor(1, 1);

    /* Load listWidget postion */
    QByteArray state = Settings->valueFromGroup("MainWindow", "SplitterState", QByteArray()).toByteArray();
    if (!state.isEmpty()) ui->splitter->restoreState(state);
    state = Settings->valueFromGroup("MainWindow", "State", QByteArray()).toByteArray();
    if (!state.isEmpty()) restoreState(state);

    /** StatusBar section ********/
    statusBar()->setVisible(Settings->valueFromGroup("StatusBar", "ShowStatusBar", QVariant(true)).toBool());

    /* initialize combobox in status bar */
    statusComboBox = new RSComboBox(statusBar());
    statusComboBox->setVisible(Settings->valueFromGroup("StatusBar", "ShowStatus", QVariant(true)).toBool());
    statusComboBox->setFocusPolicy(Qt::ClickFocus);
    /* Never narrower than its text: the other status bar items give way when the window is short of room */
    statusComboBox->setSizePolicy(QSizePolicy::Fixed, statusComboBox->sizePolicy().verticalPolicy());
    initializeStatusObject(statusComboBox, true);

    QWidget *widget = new QWidget();
    widget->setObjectName("trans_statusComboBoxFrame");
    QHBoxLayout *hbox = new QHBoxLayout();
    hbox->setContentsMargins(0, 0, 0, 0);
    hbox->setSpacing(6);
    hbox->addWidget(statusComboBox);
    widget->setLayout(hbox);
    statusBar()->addWidget(widget);

    peerstatus = new PeerStatus(statusBar());
    peerstatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowPeer", QVariant(true)).toBool());
    statusBar()->addWidget(peerstatus);

	if(hiddenmode)
	{
        if(RsAccounts::isHiddenNode())
		{
			torstatus = new TorStatus(statusBar());
			torstatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowTor", QVariant(true)).toBool());
			statusBar()->addWidget(torstatus);
			torstatus->getTorStatus();
		}
        else
			torstatus = NULL ;

		natstatus = NULL ;
		dhtstatus = NULL ;
	}
	else
	{
		torstatus = NULL ;

		natstatus = new NATStatus(statusBar());
		if(hiddenmode) natstatus->setVisible(false);
		else natstatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowNAT", QVariant(true)).toBool());
		statusBar()->addWidget(natstatus);
		natstatus->getNATStatus();

		dhtstatus = new DHTStatus(statusBar());
		if(hiddenmode) dhtstatus->setVisible(false);
		else dhtstatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowDHT", QVariant(true)).toBool());
		statusBar()->addWidget(dhtstatus);
		dhtstatus->getDHTStatus();

		makeClickable(natstatus);
		makeClickable(dhtstatus);
	}

    hashingstatus = new HashingStatus(statusBar());
    hashingstatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowHashing", QVariant(true)).toBool());
    statusBar()->addPermanentWidget(hashingstatus, 1);

    discstatus = new DiscStatus(statusBar());
    discstatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowDisc", QVariant(true)).toBool());
    statusBar()->addPermanentWidget(discstatus);

    ratesstatus = new RatesStatus(statusBar());
    ratesstatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowRate", QVariant(true)).toBool());
    statusBar()->addPermanentWidget(ratesstatus);
    makeClickable(ratesstatus);

    opModeStatus = new OpModeStatus(statusBar());
    opModeStatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowOpMode", QVariant(false)).toBool());
    statusBar()->addPermanentWidget(opModeStatus);

    soundStatus = new SoundStatus(statusBar());
    soundStatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowSound", QVariant(true)).toBool());
    statusBar()->addPermanentWidget(soundStatus);

    toasterDisable = new ToasterDisable(statusBar());
    toasterDisable->setVisible(Settings->valueFromGroup("StatusBar", "ShowToaster", QVariant(true)).toBool());
    statusBar()->addPermanentWidget(toasterDisable);

    sysTrayStatus = new SysTrayStatus(statusBar());
    sysTrayStatus->setVisible(Settings->valueFromGroup("StatusBar", "ShowSysTrayOnStatusBar", QVariant(false)).toBool());
    statusBar()->addPermanentWidget(sysTrayStatus);


    setCompactStatusMode(Settings->valueFromGroup("StatusBar", "CompactMode", QVariant(false)).toBool());

    /** Status Bar end ******/

    /* Creates a tray icon with a context menu and adds it to the system's * notification area. */
    createTrayIcon();

    createNotifyIcons();

    /* intialize friend count */
    updateTrayIcon();

    loadOwnStatus();

    /* Set focus to the current page */
    ui->stackPages->currentWidget()->setFocus();

    idle = new Idle();
    idle->start();
    connect(idle, SIGNAL(secondsIdle(int)), this, SLOT(checkAndSetIdle(int)));

    QTimer *timer = new QTimer(this);
    timer->connect(timer, SIGNAL(timeout()), this, SLOT(updateStatus()));
    timer->start(1000);

    connect(RsGUIEventManager::getInstance(), SIGNAL(settingsChanged()), this, SLOT(settingsChanged()));
    settingsChanged();

    mFontSizeHandler.registerFontSize(ui->listWidget, 1.5f);

    mEventHandlerId_friends = 0;

    rsEvents->registerEventsHandler( [this](std::shared_ptr<const RsEvent> e)
    {
        RsQThreadUtils::postToObject([=]()
        {
            auto fe = dynamic_cast<const RsFriendListEvent*>(e.get());

            if(!fe)
                return;

            updateTrayIcon();
        }
        , this );
    }, mEventHandlerId_friends, RsEventType::FRIEND_LIST );

    /* Updates from the update channel (Preferences > Updates). */
    AppUpdater::instance()->start();
}

/* Shutdown diagnostics (debug/shutdown-step-timings, not for upstream). */
#include <chrono>
#include <memory>
#include "util/rsdebug.h"
#include "util/rsshutdownprobe.h"

/** Destructor. */
MainWindow::~MainWindow()
{
    /* Shutdown diagnostics: one timed line for this body, then two per page.
     * The pages are children of the page stack and are destroyed after this
     * body, by the QWidget part of the destruction, the page shown last at the
     * end. A page emits destroyed() when its own destructors are done and
     * before it deletes its children: "page X destroyed". An object added here
     * as its last child dates the end of its children: "page X children
     * destroyed". Nothing is reordered. */
    struct ShutdownMarks
    {
        std::chrono::steady_clock::time_point last = std::chrono::steady_clock::now();
        RsShutdownMem mem = RsShutdownMem::now();

        void line(const std::string& what)
        {
            const auto now = std::chrono::steady_clock::now();
            const RsShutdownMem memNow = RsShutdownMem::now();
            RsInfo() << "shutdown: " << what << " in "
                     << std::chrono::duration_cast<std::chrono::milliseconds>(now - last).count()
                     << " ms" << memNow.since(mem);
            last = now;
            mem = memNow;
        }
    };
    auto shutdownMarks = std::make_shared<ShutdownMarks>();
    for(int i = 0; i < ui->stackPages->count(); ++i)
    {
        QWidget* page = ui->stackPages->widget(i);
        const MainPage* mainPage = dynamic_cast<const MainPage*>(page);
        const std::string name = mainPage ? mainPage->pageName().toStdString()
                                          : std::string(page->metaObject()->className());
        QObject::connect(page, &QObject::destroyed, [shutdownMarks, name]()
        { shutdownMarks->line("main window page " + name + " destroyed"); });
        QObject* lastChild = new QObject(page);
        QObject::connect(lastChild, &QObject::destroyed, [shutdownMarks, name]()
        { shutdownMarks->line("main window page " + name + " children destroyed"); });
    }

    Settings->setLastPageInMainWindow(ui->stackPages->currentIndex());
    /* Save listWidget position */
    Settings->setValueToGroup("MainWindow", "SplitterState", ui->splitter->saveState());
    Settings->setValueToGroup("MainWindow", "State", saveState());

    rsEvents->unregisterEventsHandler(mEventHandlerId_friends);

    delete statusComboBox;
    delete peerstatus;
    delete natstatus;
    delete dhtstatus;
    delete hashingstatus;
    delete discstatus;
    delete ratesstatus;
    delete opModeStatus;
    delete soundStatus;
    delete toasterDisable;
    delete sysTrayStatus;
    delete trayIcon;
    delete trayMenu;
#if defined(Q_OS_DARWIN)
    delete menuBar;
    delete dockMenu;
    MacDockIconHandler::cleanup();
#endif
//  delete notifyMenu; // already deleted by the deletion of trayMenu
    StatisticsWindow::releaseInstance();

#ifdef MESSENGER_WINDOW
    MessengerWindow::releaseInstance();
#endif
#ifdef UNFINISHED
    delete applicationWindow;
#endif

    delete(ui);

    shutdownMarks->line("main window destructor body (status bar items, tray, windows released) done");
}

/** Initialyse Stacked Page*/
void MainWindow::initStackedPage()
{
  /* WORK OUT IF WE"RE IN ADVANCED MODE OR NOT */
  //bool advancedMode = false;
  //std::string advsetting;
  //if (rsConfig->getConfigurationOption(RS_CONFIG_ADVANCED, advsetting) && (advsetting == "YES")) {
  //    advancedMode = true;
  //}

  QList<QPair<MainPage*, QPair<QAction*, QListWidgetItem*> > > notify;

  /* Create the Main pages and actions */
  QActionGroup *grp = new QActionGroup(this);

  addPage(homePage = new HomePage(ui->stackPages), grp, NULL, "home");

//#ifdef RS_USE_CIRCLES
//  CirclesDialog *circlesDialog = NULL;
//  addPage(circlesDialog = new CirclesDialog(ui->stackPages), grp, &notify);
//#endif
  addPage(friendsDialog = new FriendsDialog(ui->stackPages), grp, &notify, "network");
  addPage(idDialog = new IdDialog(ui->stackPages), grp, &notify, "people");
  addPage(chatLobbyDialog = new ChatLobbyWidget(ui->stackPages), grp, &notify, "chats");
  addPage(messagesDialog = new MessagesDialog(ui->stackPages), grp, &notify, "mail");
  addPage(transfersDialog = new TransfersDialog(ui->stackPages), grp, &notify, "files");
  addPage(gxschannelDialog = new GxsChannelDialog(ui->stackPages), grp, &notify, "channels");
  addPage(gxsforumDialog = new GxsForumsDialog(ui->stackPages), grp, &notify, "forums");
  addPage(postedDialog = new PostedDialog(ui->stackPages), grp, &notify, "boards");

  #ifdef RS_USE_NEW_PEOPLE_DIALOG
  PeopleDialog *peopleDialog = NULL;
  addPage(peopleDialog = new PeopleDialog(ui->stackPages), grp, &notify, "people");
  #endif
#ifdef RS_USE_WIKI
  wikiDialog = NULL;
  addPage(wikiDialog = new WikiDialog(ui->stackPages), grp, &notify, "services");
#endif

#ifdef RS_USE_WIRE
  addPage(wireDialog = new WireDialog(ui->stackPages), grp, &notify, "services");
#endif

#ifdef RS_USE_PHOTO
  PhotoShare *photoDialog = NULL;
  addPage(photoDialog = new PhotoShare(ui->stackPages), grp, &notify, "services");
#endif


 std::cerr << "Looking for interfaces in existing plugins:" << std::endl;
 for(int i = 0;i<rsPlugins->nbPlugins();++i)
 {
	 MainPage *pluginPage = NULL;
	 QIcon icon, *pIcon = NULL;

	 if(rsPlugins->plugin(i) != NULL && (pluginPage = rsPlugins->plugin(i)->qt_page()) != NULL)
	 {
		 if((pIcon = rsPlugins->plugin(i)->qt_icon()) != NULL)
			 icon = *pIcon ;
		 else
			 icon = QIcon(":images/extension_48.png") ;

		 std::cerr << "  Adding widget page for plugin " << rsPlugins->plugin(i)->getPluginName() << std::endl;
		 pluginPage->setIconPixmap(icon);
		 pluginPage->setPageName(QString::fromUtf8(rsPlugins->plugin(i)->getPluginName().c_str()));
		 // A plugin page may give its own help topic; otherwise it gets one
		 // under "plugins", named after the plugin.
		 QString helpTopic = pluginPage->helpTopic();
		 if (helpTopic.isEmpty())
			 helpTopic = "plugins." + pluginPage->pageName().toLower();
		 addPage(pluginPage, grp, &notify, helpTopic);
	 }
	 else if(rsPlugins->plugin(i) == NULL)
		 std::cerr << "  No plugin object !" << std::endl;
	 else
		 std::cerr << "  No plugin page !" << std::endl;

 }

#ifndef RS_RELEASE_VERSION
  addPage(pluginsPage = new gui::PluginsPage(ui->stackPages), grp, NULL, "plugins");
#endif

#undef GETSTARTED_GUI
#ifdef GETSTARTED_GUI
  MainPage *getStartedPage = NULL;

  if (!advancedMode)
  {
      //ui->stackPages->add(getStartedPage = new GetStartedDialog(ui->stackPages),
      //               createPageAction(QIcon(IMG_HELP), tr("Getting Started"), grp));
      addPage(getStartedPage = new GetStartedDialog(ui->stackPages), grp, NULL);
  }
#endif


  addPage(newsFeed = new NewsFeed(ui->stackPages), grp, &notify, "activity");

  //List All notify before Setting was created
  for (auto notifyIt:notify)
  {
      UserNotify *userNotify = notifyIt.first->getUserNotify();
      if (userNotify) {
          userNotify->initialize(ui->toolBarPage, notifyIt.second.first, notifyIt.second.second);
          connect(userNotify, SIGNAL(countChanged()), this, SLOT(updateTrayCombine()));
          userNotifyList.push_back(userNotify);
      }
  }

  addPage(settingsDialog = new SettingsPage(ui->stackPages),grp,&notify);

  /* Create the toolbar */
  ui->toolBarPage->addActions(grp->actions());
  connect(grp, SIGNAL(triggered(QAction *)), ui->stackPages, SLOT(showPage(QAction *)));


#ifdef UNFINISHED
  addAction(new QAction(QIcon(), tr("Unfinished"), ui->toolBar), &MainWindow::showApplWindow, SLOT(showApplWindow()));
  ui->toolBarAction->addSeparator();
  notify += applicationWindow->getNotify();
#endif

  /** Add icon on Action bar */
#ifdef RS_SIMPLE_FIRST_START
  addAction(new QAction(QIcon(), tr("Simple interface"), ui->toolBarAction), &MainWindow::showSimpleUi, SLOT(showSimpleUi()));
#endif
  // I remove add a friend because it's in HOME ghibli
  //addAction(new QAction(QIcon(IMAGE_ADDFRIEND), tr("Add"), ui->toolBarAction), &MainWindow::addFriend, SLOT(addFriend()));
  //addAction(new QAction(QIcon(IMAGE_NEWRSCOLLECTION), tr("New"), ui->toolBarAction), &MainWindow::newRsCollection, SLOT(newRsCollection()));
  //addAction(new QAction(QIcon(IMAGE_PREFERENCES), tr("Options"), ui->toolBarAction), &MainWindow::showSettings, SLOT(showSettings()));

  // Removed About because it's now in options.
  //addAction(new QAction(QIcon(IMAGE_ABOUT), tr("About"), ui->toolBarAction), &MainWindow::showabout, SLOT(showabout()));

  addAction(new QAction(QIcon(IMG_HELP), tr("Manual"), ui->toolBarAction), &MainWindow::showHelpDialog, SLOT(showHelpDialog()));
  addAction(new QAction(QIcon(IMAGE_QUIT), tr("Quit"), ui->toolBarAction), &MainWindow::doQuit, SLOT(doQuit()));

}

/** Creates a new action associated with a config page. */
QAction *MainWindow::createPageAction(const QIcon &icon, const QString &text, QActionGroup *group)
{
    QAction *action = new QAction(icon, text, group);
    action->setCheckable(true);
    return action;
}

/** Adds the given action to the toolbar and hooks its triggered() signal to
 * the specified slot (if given).
 * Have to pass function pointer and slot, because we can't make slot of function pointer */
void MainWindow::addAction(QAction *action, FunctionType actionFunction, const char *slot)
{
    ui->toolBarAction->addAction(action);
    if (slot) connect(action, SIGNAL(triggered()), this, slot);

    QListWidgetItem *item = new QListWidgetItem(action->icon(),action->text()) ;
    item->setData(Qt::UserRole,QString(slot));
    ui->listWidget->addItem(item) ;

    if (slot) _functionList[slot] = actionFunction;
}

/** Add the given page to the stackPage and list. */
void MainWindow::addPage(MainPage *page, QActionGroup *grp, QList<QPair<MainPage*, QPair<QAction*, QListWidgetItem*> > > *notify, const QString &helpTopic)
{
	if (!helpTopic.isEmpty())
		HelpBrowser::setWidgetTopic(page, helpTopic);

	QAction *action;
	ui->stackPages->add(page, action = createPageAction(page->iconPixmap(), page->pageName(), grp));

	QListWidgetItem *item = new QListWidgetItem(QIcon(page->iconPixmap()),page->pageName()) ;
	ui->listWidget->addItem(item) ;

#if defined(Q_OS_DARWIN)
    QFont f = ui->toolBarPage->font();
    action->setFont(f);
#endif

	if (notify)
	{
		QPair<QAction*, QListWidgetItem*> pair = QPair<QAction*, QListWidgetItem*>( action, item);
		notify->push_back(QPair<MainPage*, QPair<QAction*, QListWidgetItem*> >(page, pair));
	}
}

/** Selection page. */
void MainWindow::setNewPage(int page)
{
	MainPage *pagew = dynamic_cast<MainPage*>(ui->stackPages->widget(page)) ;

	if(pagew)
	{
		ui->stackPages->setCurrentIndex(page);
		ui->listWidget->setCurrentRow(page);
	} else {
		QString procName = ui->listWidget->item(page)->data(Qt::UserRole).toString();
		FunctionType function = _functionList[procName];
		if (function) (this->*function)();

		ui->listWidget->setCurrentRow(ui->stackPages->currentIndex());
	}
}

void MainWindow::showSimpleUi()
{
    SimpleUi::enter();
}

void MainWindow::setTrayIconVisible(bool visible)
{
    if(trayIcon)
        trayIcon->setVisible(visible);
}

/** Creates a tray icon with a context menu and adds it to the system
 * notification area. */
void MainWindow::createTrayIcon()
{
    /** Tray icon Menu **/
    trayMenu = new QMenu(this);
    if (sysTrayStatus) sysTrayStatus->trayMenu = trayMenu;
    QObject::connect(trayMenu, SIGNAL(aboutToShow()), this, SLOT(updateMenu()));
    toggleVisibilityAction = trayMenu->addAction(QIcon(IMAGE_RETROSHARE), tr("Show/Hide"), this, SLOT(toggleVisibilitycontextmenu()));
#ifdef RS_SIMPLE_FIRST_START
    trayMenu->addAction(QIcon(), tr("Simple interface"), this, SLOT(showSimpleUi()));
#endif
    if (sysTrayStatus) sysTrayStatus->toggleVisibilityAction = toggleVisibilityAction;

    /* Create status menu */
    QMenu *statusMenu = trayMenu->addMenu(tr("Status"));
    initializeStatusObject(statusMenu, true);

    /* Create notify menu */
    notifyMenu = trayMenu->addMenu(tr("Notify"));
    notifyMenu->menuAction()->setVisible(false);

    trayMenu->addSeparator();
#ifdef MESSENGER_WINDOW
    trayMenu->addAction(QIcon(), tr("Open Messenger"), this, SLOT(showMessengerWindow()));
#endif
    trayMenu->addAction(QIcon(IMAGE_MESSAGES), tr("Open Messages"), this, SLOT(showMess()));
#ifdef RS_JSONAPI
#ifdef RS_WEBUI
    trayMenu->addAction(QIcon(":/images/emblem-web.png"), tr("Show web interface"), this, SLOT(showWebinterface()));
#endif
#endif
    trayMenu->addAction(QIcon(IMAGE_BWGRAPH), tr("Bandwidth Graph"), this, SLOT(showBandwidthGraph()));
    trayMenu->addAction(QIcon(IMAGE_STATS), tr("Statistics"), this, SLOT(showStatisticsWindow()));


#ifdef UNFINISHED
    trayMenu->addAction(QIcon(), tr("Applications"), this, SLOT(showApplWindow()));
#endif
    trayMenu->addAction(QIcon(IMAGE_PREFERENCES), tr("Options"), this, SLOT(showSettings()));
    trayMenu->addAction(QIcon(IMG_HELP), tr("Manual"), this, SLOT(showHelpDialog()));
    trayMenu->addSeparator();
    trayMenu->addAction(QIcon(IMAGE_MINIMIZE), tr("Minimize"), this, SLOT(showMinimized()));
    trayMenu->addAction(QIcon(IMAGE_MAXIMIZE), tr("Maximize"), this, SLOT(showMaximized()));
    trayMenu->addSeparator();
    trayMenu->addAction(QIcon(IMAGE_CLOSE), tr("&Quit"), this, SLOT(doQuit()));
    /** End of Icon Menu **/

    // Create the tray icon
    trayIcon = new QSystemTrayIcon(this);
    trayIcon->setToolTip(tr("RetroShare"));
    trayIcon->setContextMenu(trayMenu);
    trayIcon->setIcon(QIcon(IMAGE_NOONLINE));

#if defined(Q_OS_DARWIN)
    // Note: On macOS, the Dock icon is used to provide the tray's functionality.
    MacDockIconHandler* dockIconHandler = MacDockIconHandler::instance();
    connect(dockIconHandler, &MacDockIconHandler::dockIconClicked, [this] {
        show();
        activateWindow();
    });
#endif

#if defined(Q_OS_DARWIN)
    createMenuBar();
#endif

    connect(trayIcon, SIGNAL(activated(QSystemTrayIcon::ActivationReason)), this, SLOT(toggleVisibility(QSystemTrayIcon::ActivationReason)));
    trayIcon->show();
}

#if defined(Q_OS_DARWIN)
/** Creates a new menubar for macOS */
void MainWindow::createMenuBar()
{
    /* Mac users sure like their shortcuts. */
    actionMinimize = new QAction(tr("Minimize"),this);
    actionMinimize->setShortcutContext(Qt::ApplicationShortcut);
    actionMinimize->setShortcut(QKeySequence(Qt::CTRL + Qt::Key_M));
    actionMinimize->setShortcutVisibleInContextMenu(true);
    connect(actionMinimize,SIGNAL(triggered()),this,SLOT(minimizeWindow())) ; 

    actionCloseWindow = new QAction(tr("Close window"),this);
    actionCloseWindow->setShortcutContext(Qt::ApplicationShortcut);
    actionCloseWindow->setShortcut(QKeySequence::Close);
    actionCloseWindow->setShortcutVisibleInContextMenu(true);
    connect(actionCloseWindow,SIGNAL(triggered()),this,SLOT(closeWindow())) ;

    menuBar = new QMenuBar(this);

    // About, Preferences and Quit are moved by Qt to the application menu, next to the Apple menu.
    QAction *aboutAction = new QAction(tr("About RetroShare"), this);
    aboutAction->setMenuRole(QAction::AboutRole);
    connect(aboutAction, SIGNAL(triggered()), this, SLOT(showabout()));

    QAction *preferencesAction = new QAction(tr("Preferences..."), this);
    preferencesAction->setMenuRole(QAction::PreferencesRole);
    preferencesAction->setShortcut(QKeySequence::Preferences);
    connect(preferencesAction, SIGNAL(triggered()), this, SLOT(showSettings()));

    QAction *quitAction = new QAction(tr("Quit RetroShare"), this);
    quitAction->setMenuRole(QAction::QuitRole);
    quitAction->setShortcut(QKeySequence::Quit);
    connect(quitAction, SIGNAL(triggered()), this, SLOT(doQuit()));

    // The pages of the toolbar, with the toolbar's own actions: their unread counts show here too.
    QMenu *viewMenu = menuBar->addMenu(tr("View"));
    int pageNumber = 0;

    for(QAction *pageAction : ui->toolBarPage->actions())
    {
        if(pageAction->isSeparator() || !pageAction->isCheckable())
            continue;

        if(++pageNumber <= 9)
            pageAction->setShortcut(QKeySequence(Qt::CTRL | Qt::Key(Qt::Key_0 + pageNumber)));

        viewMenu->addAction(pageAction);
    }

    QMenu *toolsMenu = menuBar->addMenu(tr("Tools"));
    toolsMenu->addAction(tr("Statistics"), this, SLOT(showStatisticsWindow()));
    toolsMenu->addAction(preferencesAction);
    toolsMenu->addAction(quitAction);

    QMenu *windowMenu = menuBar->addMenu(tr("Window"));
    windowMenu->addAction(actionMinimize);
    windowMenu->addAction(actionCloseWindow);

    QMenu *helpMenu = menuBar->addMenu(tr("Help"));
    helpMenu->addAction(tr("RetroShare Help"), this, SLOT(showHelpDialog()));
    helpMenu->addAction(aboutAction);

    dockMenu = new QMenu(this);
    dockMenu->setAsDockMenu();
    dockMenu->addAction(tr("Open Messages"), this, SLOT(showMess()));
    dockMenu->addAction(tr("Bandwidth Graph"), this, SLOT(showBandwidthGraph()));
    dockMenu->addAction(tr("Statistics"), this, SLOT(showStatisticsWindow()));
    dockMenu->addAction(tr("Options"), this, SLOT(showSettings()));
    dockMenu->addAction(tr("Manual"), this, SLOT(showHelpDialog()));

    dockMenu->addSeparator();
    QMenu *statusMenu = dockMenu->addMenu(tr("Status"));
    initializeStatusObject(statusMenu, true);

}
#endif

#if defined(Q_OS_DARWIN)
void MainWindow::minimizeWindow()
{
    setWindowState(windowState() | Qt::WindowMinimized);
}
#endif

#if defined(Q_OS_DARWIN)
void MainWindow::closeWindow()
{
    // On macOS window close is basically equivalent to window hide.
    close();
}
#endif

void MainWindow::showBandwidthGraph()
{
	if(_bandwidthGraph == NULL)
		_bandwidthGraph = new BandwidthGraph();

	_bandwidthGraph->showWindow();
}

/** Lets a status bar widget open its window when clicked, see eventFilter() */
void MainWindow::makeClickable(QWidget *widget)
{
    widget->setCursor(Qt::PointingHandCursor);
    widget->installEventFilter(this);
    for (QWidget *child : widget->findChildren<QWidget *>())
        child->installEventFilter(this);
}

bool MainWindow::eventFilter(QObject *obj, QEvent *event)
{
    if (event->type() == QEvent::MouseButtonPress && static_cast<QMouseEvent *>(event)->button() == Qt::LeftButton) {
        QWidget *widget = static_cast<QWidget *>(obj);

        if (widget == ratesstatus || ratesstatus->isAncestorOf(widget))
            showBandwidthGraph();
        else
            showStatisticsWindow();
    }

    return RWindow::eventFilter(obj, event);
}

void MainWindow::createNotifyIcons()
{
    /* create notify icons */
    QList<UserNotify*>::iterator it;
    for (it = userNotifyList.begin(); it != userNotifyList.end(); ++it) {
        UserNotify *userNotify = *it;
        userNotify->createIcons(notifyMenu);
        userNotify->updateIcon();
    }
    updateTrayCombine();
}

const QList<UserNotify*> &MainWindow::getUserNotifyList()
{
    return userNotifyList;
}

/*static*/ void MainWindow::displayLobbySystrayMsg(const QString& title,const QString& msg)
{
    if (_instance == NULL)
        return;

    if(Settings->getDisplayTrayChatLobby())
		 _instance->displaySystrayMsg(title,msg) ;
}


/*static*/ void MainWindow::installGroupChatNotifier()
{
    if (_instance == NULL) {
        // nothing to do
        return;
    }

    if(Settings->getDisplayTrayGroupChat()) {
        QObject::connect(_instance->friendsDialog, SIGNAL(notifyGroupChat(const QString&,const QString&)), _instance, SLOT(displaySystrayMsg(const QString&,const QString&)), Qt::QueuedConnection);
    } else {
        QObject::disconnect(_instance->friendsDialog, SIGNAL(notifyGroupChat(const QString&,const QString&)), _instance, SLOT(displaySystrayMsg(const QString&,const QString&)));
    }
}

/*static*/ void MainWindow::installNotifyIcons()
{
   if (_instance == NULL) {
       // nothing to do
       return;
   }

   _instance->createNotifyIcons();
}

/* debug: on Windows one SYSTRAY-BALLOON line per balloon shown, with the time
 * showMessage() took. Windows shows a balloon as a toast through
 * ShellExperienceHost: the line tells whether one was shown just before another
 * thread waited for the USER lock of win32k. Only lengths are logged. */
#ifdef _WIN32
static constexpr bool TRACE_SYSTRAY_BALLOONS = true;
#else
static constexpr bool TRACE_SYSTRAY_BALLOONS = false;
#endif

static void showSystrayBalloon(QSystemTrayIcon* tray, const QString& title, const QString& msg, int notices)
{
    QElapsedTimer clock;
    clock.start();
    tray->showMessage(title, msg, QSystemTrayIcon::Information, SYSTRAY_MSG_INTERVAL_MS);
    if (TRACE_SYSTRAY_BALLOONS)
        RsWarn() << "SYSTRAY-BALLOON shown in " << clock.nsecsElapsed() / 1e6 << " ms, title of " << title.size()
                 << " characters, message of " << msg.size() << " characters, " << notices << " notice(s)";
}

void MainWindow::displaySystrayMsg(const QString& title,const QString& msg)
{
    if (!trayIcon)
        return;

    if (mSystrayMsgTimer->isActive()) {
        // A balloon is still up: fold this one into the next flush instead of stacking calls.
        if (mPendingSystrayCount == 0)
            mPendingSystrayTitle = title;
        else if (mPendingSystrayTitle != title)
            mPendingSystrayMixed = true;

        mPendingSystrayMsg = msg;
        ++mPendingSystrayCount;
        return;
    }

    showSystrayBalloon(trayIcon, title, msg, 1);
    mSystrayMsgTimer->start(SYSTRAY_MSG_INTERVAL_MS);
}

void MainWindow::flushPendingSystrayMsg()
{
    if (mPendingSystrayCount == 0 || !trayIcon)
        return;

    // Balloons with different titles were folded together: name none of their sources.
    QString title = mPendingSystrayMixed ? QString("RetroShare") : mPendingSystrayTitle;
    QString msg = (mPendingSystrayCount == 1) ? mPendingSystrayMsg : tr("%1 new messages").arg(mPendingSystrayCount);
    const int notices = mPendingSystrayCount;

    mPendingSystrayCount = 0;
    mPendingSystrayMixed = false;
    mPendingSystrayTitle.clear();
    mPendingSystrayMsg.clear();

    showSystrayBalloon(trayIcon, title, msg, notices);
    mSystrayMsgTimer->start(SYSTRAY_MSG_INTERVAL_MS);
}

void MainWindow::updateTrayCombine()
{
    notifyToolTip.clear();

    bool visible = false;

    if (notifyMenu) {
        QList<QAction*> actions = notifyMenu->actions();
        int count = 0;
        QList<QAction*>::iterator actionIt;
        for (actionIt = actions.begin(); actionIt != actions.end(); ++actionIt) {
            if ((*actionIt)->isVisible()) {
                visible = true;

                count += (*actionIt)->data().toInt();
// ToolTip is too long to show all services
//                if (notifyToolTip.isEmpty() == false) {
//                    notifyToolTip += "\r";
//                }
//                notifyToolTip += (*actionIt)->data().toString() + ":" + (*actionIt)->text();
            }
            if (visible) {
                notifyToolTip = ((count == 1) ? tr("%1 new message") : tr("%1 new messages")).arg(count);
            }

        }
    }
    if (notifyMenu)
        notifyMenu->menuAction()->setVisible(visible);

    // Only the overlay of the tray icon follows the new messages: draw it with the last known friend
    // count, which the FRIEND_LIST events and updateStatus() keep current, without asking the core.
    showTrayIcon();
}

void MainWindow::toggleStatusToolTip(bool toggle){
    if(!toggle)return;
    QString tray = "RetroShare\n";
    tray += "\n" + nameAndLocation;
    mLastTrayToolTip = tray;
    trayIcon->setToolTip(tray);
}

void MainWindow::updateStatus()
{
    // This call is essential to remove locks due to QEventLoop re-entrance while asking gpg passwds. Dont' remove it!
    if(RsAutoUpdatePage::eventsLocked())
        return;

    // The tray icon is otherwise only refreshed on FRIEND_LIST events, and updateTrayIcon()
    // drops those while events are locked and skips unchanged icons. Re-send it now and then
    // so that a lost event or an update the tray host dropped does not stick.
    if (++mTrayIconRefreshTicks >= TRAY_ICON_REFRESH_TICKS) {
        mTrayIconRefreshTicks = 0;
        mLastTrayIconKey.clear();
        updateTrayIcon();
    }

    float downKb = 0;
    float upKb = 0;
    rsConfig->GetCurrentDataRates(downKb, upKb);
	uint64_t down = 0;
	uint64_t up = 0;
	rsConfig->GetTrafficSum(down, up);

    if (ratesstatus)
        ratesstatus->getRatesStatus(downKb, down, upKb, up);

    if(torstatus)
        torstatus->getTorStatus();

    if(!hiddenmode)
    {
        if (natstatus)
            natstatus->getNATStatus();

        if (dhtstatus)
            dhtstatus->getDHTStatus();
    }

    if (discstatus) {
        discstatus->update();
    }

    // Each new tray tooltip goes to the tray host, and on Windows the GUI thread waits until
    // explorer.exe has taken it, half a second or more when explorer is busy. The data rates
    // change every second: the tooltip takes them every TRAY_TOOLTIP_RATES_TICKS runs only,
    // and an unchanged tooltip is not sent again.
    if (mTrayRatesTicks == 0) {
        mTrayDownKb = downKb;
        mTrayUpKb = upKb;
    }
    mTrayRatesTicks = (mTrayRatesTicks + 1) % TRAY_TOOLTIP_RATES_TICKS;
    downKb = mTrayDownKb;
    upKb = mTrayUpKb;

    if(!Settings->valueFromGroup("StatusBar", "DisableSysTrayToolTip", QVariant(false)).toBool()) {

    QString tray = "RetroShare\n" + tr("Down: %1 (kB/s)").arg(downKb, 0, 'f', 2) + " | " + tr("Up: %1 (kB/s)").arg(upKb, 0, 'f', 2) + "\n";

    if (onlineCount == 1) {
        tray += tr("%1 friend connected").arg(onlineCount);
    } else {
        tray += tr("%1 friends connected").arg(onlineCount);
    }

    tray += "\n" + nameAndLocation;

    if (!notifyToolTip.isEmpty()) {
        tray += "\n";
        tray += notifyToolTip;
    }
    if (tray != mLastTrayToolTip) {
        mLastTrayToolTip = tray;
        trayIcon->setToolTip(tray);
    }
    }
}

void MainWindow::updateTrayIcon()
{
	if(RsAutoUpdatePage::eventsLocked())
		return ;

    requestFriendCount();
}

void MainWindow::requestFriendCount()
{
    // getPeerCount() reads the PGP keyring, whose mutex can be held for a while by the AuthGPG thread:
    // ask from another thread, and show the result when it comes back.
    // One thread for all the requests: they come at each status refresh and friend list event, and
    // creating a thread for each, from the GUI thread, costs a thread creation each time (on Windows it
    // ends by yielding the processor, which a busy machine may not give back for a second or more).
    // Started at the first request; stopped when the application quits, before the core is.
    static QObject* worker = nullptr;
    if (!worker) {
        QThread* thread = new QThread;
        thread->setObjectName("friend count");
        worker = new QObject;
        worker->moveToThread(thread);
        QObject::connect(qApp, &QCoreApplication::aboutToQuit, [thread]()
        {
            RsInfo() << "shutdown: stopping the friend count worker";
            QElapsedTimer clock;
            clock.start();
            thread->quit();
            thread->wait();
            RsInfo() << "shutdown: friend count worker stopped in " << clock.elapsed() << " ms";
        });
        thread->start();
    }

    if (mFriendCountRequestPending) {
        mFriendCountRequestAgain = true;
        return;
    }
    mFriendCountRequestPending = true;

    QPointer<MainWindow> self(this);

    QMetaObject::invokeMethod(worker, [self]()
    {
        unsigned int friendCount = 0;
        unsigned int online = 0;
        rsPeers->getPeerCount (&friendCount, &online, false);

        RsQThreadUtils::postToObject([self, friendCount, online]()
        {
            if (!self)
                return;

            self->mFriendCountRequestPending = false;
            self->showFriendCount(friendCount, online);

            if (self->mFriendCountRequestAgain) {
                self->mFriendCountRequestAgain = false;
                self->requestFriendCount();
            }
        }, qApp);
    }, Qt::QueuedConnection);
}

void MainWindow::showFriendCount(unsigned int friendCount, unsigned int online)
{
    onlineCount = online;

    if (peerstatus)
        peerstatus->getPeerStatus(friendCount, onlineCount);

    showTrayIcon();
}

// Draws the tray icon from the last known online count, with the overlay while there are new messages
void MainWindow::showTrayIcon()
{
    QString trayIconResource;

    if (onlineCount == 0) {
        trayIconResource = IMAGE_NOONLINE;
    } else if (onlineCount < 2) {
        trayIconResource = IMAGE_ONEONLINE;
    } else if (onlineCount < 3) {
        trayIconResource = IMAGE_TWOONLINE;
    } else {
        trayIconResource = IMAGE_RETROSHARE;
    }

    bool overlay = notifyMenu && notifyMenu->menuAction()->isVisible();

    // Every setIcon() re-sends the pixmap over D-Bus on SNI trays: skip it when nothing changed.
    // The tray host can still drop an update (seen with xfce4-panel and the Windows shell),
    // which would leave it on the grey "0 connected" icon: updateStatus() clears the key
    // every TRAY_ICON_REFRESH_TICKS seconds to force a re-send.
    QString trayIconKey = trayIconResource + (overlay ? "+" : "");
    if (trayIconKey == mLastTrayIconKey)
        return;
    mLastTrayIconKey = trayIconKey;

    QIcon icon;
    if (overlay) {
        QPixmap trayImage(trayIconResource);
        QPixmap overlayImage(IMAGE_OVERLAY);

        QPainter painter(&trayImage);
        painter.drawPixmap(0, 0, overlayImage);

        icon.addPixmap(trayImage);
    } else {
        icon = QIcon(trayIconResource);
    }

    if (trayIcon) trayIcon->setIcon(icon);
    if (sysTrayStatus) sysTrayStatus->setIcon(icon);
}

void MainWindow::postModDirectories(bool /*update_local*/)
{
    //RSettingsPage::postModDirectories(update_local);

#if QT_VERSION < QT_VERSION_CHECK (6, 0, 0)
    QCoreApplication::flush();
#endif
}

#ifdef WINDOWS_SYS
//void SetForegroundWindowInternal(HWND hWnd)
//{
//	if (!::IsWindow(hWnd)) return;

//	// relation time of SetForegroundWindow lock
//	DWORD lockTimeOut = 0;
//	HWND  hCurrWnd = ::GetForegroundWindow();
//	DWORD dwThisTID = ::GetCurrentThreadId(),
//		  dwCurrTID = ::GetWindowThreadProcessId(hCurrWnd,0);

//	// we need to bypass some limitations from Microsoft :)
//	if (dwThisTID != dwCurrTID) {
//		::AttachThreadInput(dwThisTID, dwCurrTID, TRUE);

//		::SystemParametersInfo(SPI_GETFOREGROUNDLOCKTIMEOUT,0,&lockTimeOut,0);
//		::SystemParametersInfo(SPI_SETFOREGROUNDLOCKTIMEOUT,0,0,SPIF_SENDWININICHANGE | SPIF_UPDATEINIFILE);

//		::AllowSetForegroundWindow(ASFW_ANY);
//	}

//	::SetForegroundWindow(hWnd);

//	if(dwThisTID != dwCurrTID) {
//		::SystemParametersInfo(SPI_SETFOREGROUNDLOCKTIMEOUT,0,(PVOID)lockTimeOut,SPIF_SENDWININICHANGE | SPIF_UPDATEINIFILE);
//		::AttachThreadInput(dwThisTID, dwCurrTID, FALSE);
//	}
//}

void SetForegroundWindowInternal(HWND hWnd)
{
	if (!::IsWindow(hWnd)) return;

	BYTE keyState[256] = {0};
	// to unlock SetForegroundWindow we need to imitate Alt pressing
	if (::GetKeyboardState((LPBYTE)&keyState)) {
		if(!(keyState[VK_MENU] & 0x80)) {
			::keybd_event(VK_MENU, 0, KEYEVENTF_EXTENDEDKEY | 0, 0);
		}
	}

	::SetForegroundWindow(hWnd);

	if (::GetKeyboardState((LPBYTE)&keyState)) {
		if(!(keyState[VK_MENU] & 0x80)) {
			::keybd_event(VK_MENU, 0, KEYEVENTF_EXTENDEDKEY | KEYEVENTF_KEYUP, 0);
		}
	}
}
#endif

/*static*/ void MainWindow::raiseWindow()
{
    if (_instance == NULL) {
        return;
    }

    /* Show the dialog. */
    _instance->show();
    _instance->raise();

#ifdef WINDOWS_SYS
    SetForegroundWindowInternal((HWND) _instance->winId());
#endif
}

/** Shows the MainWindow with focus set to the given page. */
/*static*/ void MainWindow::showWindow(Page page)
{
    if (_instance == NULL) {
        return;
    }

    /* Show the dialog. */
    raiseWindow();
    /* Set the focus to the specified page. */
    activatePage (page);
}

/** Shows the MainWindow with focus set to the given page. */
/*static*/ void MainWindow::showWindow(MainPage *page)
{
    if (_instance == NULL) {
        return;
    }

    /* Show the dialog. */
    raiseWindow();

    /* Set the focus to the specified page. */
    _instance->ui->stackPages->setCurrentPage(page);
}

/** Set focus to the given page. */
/*static*/ bool MainWindow::activatePage(Page page)
{
    if (_instance == NULL) {
        return false;
    }

	 switch (page) {
		 case Search:
			 _instance->ui->stackPages->setCurrentPage( _instance->transfersDialog );
			 _instance->transfersDialog->activatePage(TransfersDialog::SearchTab) ;
			 break ;
		 case Network:
			 _instance->ui->stackPages->setCurrentPage( _instance->friendsDialog );
			 _instance->friendsDialog->activatePage(FriendsDialog::NetworkTab) ;
			 break;
		 case Friends:
			 _instance->ui->stackPages->setCurrentPage( _instance->friendsDialog );
			 break;
		 case People:
			 _instance->ui->stackPages->setCurrentPage( _instance->idDialog );
			 break;
		 case ChatLobby:
			 _instance->ui->stackPages->setCurrentPage( _instance->chatLobbyDialog );
			 break;
		 case Transfers:
			 _instance->ui->stackPages->setCurrentPage( _instance->transfersDialog );
			 break;
		 case SharedDirectories:
			 _instance->ui->stackPages->setCurrentPage( _instance->transfersDialog );
			 _instance->transfersDialog->activatePage(TransfersDialog::LocalSharedFilesTab) ;
			 break;
		 case Options:
			 _instance->ui->stackPages->setCurrentPage( _instance->settingsDialog );
			 break;
		 case Messages:
			 _instance->ui->stackPages->setCurrentPage( _instance->messagesDialog );
			 break;
		 case Channels:
                         _instance->ui->stackPages->setCurrentPage( _instance->gxschannelDialog );
			 return true ;
		 case Forums:
                         _instance->ui->stackPages->setCurrentPage( _instance->gxsforumDialog );
                         return true ;
		case Posted:
			_instance->ui->stackPages->setCurrentPage( _instance->postedDialog );
			return true ;
#ifdef RS_USE_WIKI
		case Wiki:
			if (!_instance->wikiDialog)
			{
				std::cerr << "Show page called for Wiki but wikiDialog is not initialized yet."
				          << std::endl;
				return false;
			}
			_instance->ui->stackPages->setCurrentPage( _instance->wikiDialog );
			return true ;
#endif
		 default:
			 std::cerr << "Show page called on value that is not handled yet. Please code it! (value = " << page << ")" << std::endl;
	 }

	 return false ;
}

/** Get the active page. */
/*static*/ MainWindow::Page MainWindow::getActivatePage()
{
   if (_instance == NULL) {
       return Network;
   }

   QWidget *page = _instance->ui->stackPages->currentWidget();

//   if (page == _instance->networkDialog) {
//       return Network;
//   }
   if (page == _instance->friendsDialog) {
       return Friends;
   }
   if (page == _instance->settingsDialog) {
       return Options;
   }
   if (page == _instance->chatLobbyDialog) {
       return ChatLobby;
   }
   if (page == _instance->transfersDialog) {
       return Transfers;
   }
//   if (page == _instance->sharedfilesDialog) {
//       return SharedDirectories;
 //  }
   if (page == _instance->messagesDialog) {
       return Messages;
   }
#ifdef RS_USE_WIRE
   if (page == _instance->wireDialog) {
       return Wire;
   }
#endif
#if 0
   if (page == _instance->channelFeed) {
       return Channels;
   }
   if (page == _instance->forumsDialog) {
       return Forums;
   }
#endif

   return Network;
}

/** get page */
/*static*/ MainPage *MainWindow::getPage (Page page)
{
   if (_instance == NULL) {
       return NULL;
   }

   switch (page)
	{
		case Network:
			return _instance->friendsDialog->networkDialog;
		case Friends:
			return _instance->friendsDialog;
		case People:
			return _instance->idDialog;
		case ChatLobby:
			return _instance->chatLobbyDialog;
		case Options:
			return _instance->settingsDialog;
		case Transfers:
			return _instance->transfersDialog;
		case SharedDirectories:
			return _instance->transfersDialog->localSharedFiles;
		case Search:
			return _instance->transfersDialog->searchDialog;
		case Messages:
			return _instance->messagesDialog;

		case Channels:
			return _instance->gxschannelDialog;
		case Forums:
			return _instance->gxsforumDialog;
		case Posted:
			return _instance->postedDialog;
#ifdef RS_USE_WIKI
		case Wiki:
			return _instance->wikiDialog;
#endif
        case Home:
            return _instance->homePage;
#ifdef RS_USE_WIRE
        case Wire:
            return _instance->wireDialog;
#endif
    }

   return NULL;
}

/***** TOOL BAR FUNCTIONS *****/

/** Add a Friend ShortCut */
void MainWindow::addFriend()
{
    ConnectFriendWizard connwiz (this);

    connwiz.exec ();
}

/** New RSCollection ShortCut */
// void MainWindow::newRsCollection()
// {
//     std::vector <DirDetails> dirVec;
//
//     RsCollection(dirVec).openNewColl(this);
// }

/** Shows Share Manager */
void MainWindow::openShareManager()
{
    ShareManager::showYourself();
}


/** Shows Messages Dialog */
void
MainWindow::showMess()
{
  showWindow(MainWindow::Messages);
}


/** Shows Options */
void MainWindow::showSettings()
{
    showWindow(MainWindow::Options);
}

#ifdef MESSENGER_WINDOW
/** Shows Messenger window */
void MainWindow::showMessengerWindow()
{
    MessengerWindow::showYourself();
}
#endif

/** Shows Statistics window */
void MainWindow::showStatisticsWindow()
{
    StatisticsWindow::showYourself();
}

#ifdef RS_JSONAPI
#ifdef RS_WEBUI
void MainWindow::showWebinterface()
{
    WebuiPage::showWebui();
}
#endif // ENABLE_WEBUI
#endif 

/** Shows Application window */
#ifdef UNFINISHED
void MainWindow::showApplWindow()
{
    applicationWindow->show();
}
#endif

/** If the user attempts to quit the app, a check-warning is issued. This warning can be
    turned off for future quit events.
*/
void MainWindow::doQuit()
{
	if(!Settings->value("doQuit", false).toBool())
	{
	  QString queryWrn;
	  queryWrn.clear();
	  queryWrn.append(tr("Do you really want to exit RetroShare ?"));

		if ((QMessageBox::question(this, tr("Really quit ?"),queryWrn,QMessageBox::Yes|QMessageBox::No, QMessageBox::Yes))!= QMessageBox::Yes)
			return;
	}

	// The other windows are closed first, so that they save their state and ask
	// about unsent messages; one of them can refuse to close and cancel the quit.
	// exit() and not quit(): with Qt 6 quit() closes the windows in no defined
	// order, this one included, and closeEvent() refuses to close it.
	QList<QPointer<QWidget> > windows;
	foreach (QWidget *widget, QApplication::topLevelWidgets())
		if (widget != this && widget->isVisible())
			windows.append(widget);

	foreach (const QPointer<QWidget> &widget, windows)
		if (widget && widget->isVisible() && !widget->close())
			return;

	qApp->exit(0);
}

// This method parses arguments passed by the operating system: the values of -r, -f and -o, and
// rscollection files and rslinks without a switch. -l is the switch that earlier versions put
// before a link when they hand it over to this process.
//
void MainWindow::receiveNewArgs(QStringList args)
{
    RsInfo() << "Received new arguments from operating system call.";

    QString omValues = QString(";full;noturtle;gaming;minimal;");
    QString opModeStr;
    QStringList links_and_files;

    for(int i=0;i<args.size();++i)
    {
        const QString& arg(args[i]);

        if((arg == "-r" || arg == "-l" || arg == "-f" || arg == "-o") && i+1 < args.size())
        {
            ++i;

            if(arg == "-o")
                opModeStr = args[i];
            else
                links_and_files.append(args[i]);
        }
        else
            links_and_files.append(arg);
    }

    if(!opModeStr.isEmpty() && omValues.contains(";"+opModeStr.toLower()+";"))
    {
        QString opmode = opModeStr.toLower();
        //RsApplication::setOpMode(opModeStr.toLower()); // Do we need this??

        RsInfo() << "Setting new operating mode to \"" << opmode.toStdString() << "\"";

        if (opmode == "noturtle")
            opModeStatus->setCurrentIndex(static_cast<typename std::underlying_type<RsOpMode>::type>(RsOpMode::NOTURTLE) - 1);
        else if (opmode == "gaming")
            opModeStatus->setCurrentIndex(static_cast<typename std::underlying_type<RsOpMode>::type>(RsOpMode::GAMING) - 1);
        else if (opmode == "minimal")
            opModeStatus->setCurrentIndex(static_cast<typename std::underlying_type<RsOpMode>::type>(RsOpMode::MINIMAL) - 1);
        else if (opmode != "")
            opModeStatus->setCurrentIndex(static_cast<typename std::underlying_type<RsOpMode>::type>(RsOpMode::FULL) - 1);

        opModeStatus->setOpMode();
    }

    // Sort all collected arguments into rscollection files and retroshare links, accordingly

    QStringList rscollection_files;
    QList<RetroShareLink> rslinks;

    auto sort = [&](QString s) {

        if(s.startsWith("file:"))
            s = QUrl(s).toLocalFile();

        if(QFile(s).exists() && s.endsWith(".rscollection"))
            rscollection_files.append(QFileInfo(s).absoluteFilePath());
        else if(s.startsWith("retroshare://"))
        {
            RetroShareLink link(s);

            if(link.valid())
                rslinks.push_back(link);
        }
    };

    links_and_files.removeDuplicates();

    for(const QString& s:links_and_files)
        sort(s);

    rscollection_files.removeDuplicates();

    // Now handle links and rscollection files.

    for(auto file:rscollection_files)
        if(file.endsWith(".rscollection"))
            openRsCollection(file);

    for(auto link:rslinks)
        retroshareLinkActivated(link.toUrl());
}

void MainWindow::closeEvent(QCloseEvent *e)
{
    e->ignore();

    if (Settings->getCloseToTray())
    {
        if (trayIcon->isVisible()) {
/*****
            static bool firstTime = true;

            if (firstTime)
            {
                QMessageBox::information(this, tr("RetroShare System tray"), tr("Application will continue running. Quit using context menu in the system tray"));
                firstTime = false;
            }
*****/
            hide();
        }
        return;
    }

    doQuit();
}

void MainWindow::updateMenu()
{
    toggleVisibilityAction->setText(isVisible() && !isMinimized() ? tr("Hide") : tr("Show"));
}

void MainWindow::toggleVisibility(QSystemTrayIcon::ActivationReason e)
{
#if defined(Q_OS_DARWIN)
    if (e == QSystemTrayIcon::DoubleClick) {
#else
    if (e == QSystemTrayIcon::Trigger || e == QSystemTrayIcon::DoubleClick) {
#endif
        if (isHidden() || isMinimized()) {
            show();
            if (isMinimized()) {
                if (isMaximized()) {
                    showMaximized();
                }else{
                    showNormal();
                }
            }
            raise();
            activateWindow();
            if(torstatus)
                torstatus->reset();
        } else {
            hide();
        }
    }
}

void MainWindow::toggleVisibilitycontextmenu()
{
    if (isVisible() && !isMinimized())
        hide();
    else
        show();
}

void MainWindow::showabout()
{
    AboutDialog adlg(this);
    adlg.exec();
}

/** Displays the help browser and displays the most recently viewed help
 * topic. */
void MainWindow::showHelpDialog()
{
  showHelpDialog(QString());
}


/**< Shows the help browser and displays the given help <b>topic</b>. */
void MainWindow::showHelpDialog(const QString &topic)
{
  HelpBrowser::showWindow(topic);
}

/** Shows the help browser on the topic of the page currently displayed. */
void MainWindow::showContextHelp()
{
  showHelpDialog(HelpBrowser::widgetTopic(ui->stackPages->currentWidget()));
}

/** Called when the user changes the UI translation. */
void
MainWindow::retranslateUi()
{
  //retranslateUi();
  foreach (MainPage *page, ui->stackPages->pages()) {
    page->retranslateUi();
  }
  foreach (QAction *action, ui->toolBarPage->actions()) {
    action->setText(tr(qPrintable(action->data().toString()), "MainWindow"));
  }
}

/* set status object to status value */
static void setStatusObject(QObject *pObject, RsStatusValue nStatus)
{
    QMenu *pMenu = dynamic_cast<QMenu*>(pObject);
    if (pMenu) {
        /* set action in menu */
        foreach(QObject *pObject, pMenu->children()) {
            QAction *pAction = qobject_cast<QAction*> (pObject);
            if (pAction == NULL) {
                continue;
            }

            if (pAction->data().toInt() == (int)nStatus) {
                pAction->setChecked(true);
                break;
            }
        }
        return;
    }
    RSComboBox *pComboBox = dynamic_cast<RSComboBox*>(pObject);
    if (pComboBox) {
        /* set index of combobox */
        int nIndex = pComboBox->findData((int)nStatus, Qt::UserRole);
        if (nIndex != -1) {
            pComboBox->setCurrentIndex(nIndex);
        }
        return;
    }

    /* add more objects here */
}

/** Load own status Online,Away,Busy **/
void MainWindow::loadOwnStatus()
{
    m_bStatusLoadDone = true;

    StatusInfo statusInfo;
    if (rsStatus->getOwnStatus(statusInfo)) {
        /* send status to all added objects */
        for (std::set <QObject*>::iterator it = m_apStatusObjects.begin(); it != m_apStatusObjects.end(); ++it) {
            setStatusObject(*it, statusInfo.status);
        }
    }
}

void MainWindow::checkAndSetIdle(int idleTime)
{
    int maxTimeBeforeIdle = Settings->getMaxTimeBeforeIdle();
    if (maxTimeBeforeIdle == 0) return; // 0 means never go idle
    if ((idleTime >= maxTimeBeforeIdle) && !isIdle) {
        setIdle(true);
    } else if ((idleTime < maxTimeBeforeIdle) && isIdle) {
        setIdle(false);
    }

    return;
}

void MainWindow::setIdle(bool idle)
{
    isIdle = idle;

    StatusInfo statusInfo;
    if (rsStatus->getOwnStatus(statusInfo)) {
        setStatus(NULL, statusInfo.status);
    }
}

/* add and initialize status object */
void MainWindow::initializeStatusObject(QObject *pObject, bool bConnect)
{
    if (m_apStatusObjects.find(pObject) != m_apStatusObjects.end()) {
        /* already added */
        return;
    }

    m_apStatusObjects.insert(m_apStatusObjects.end(), pObject);

    //std::string statusString;

    QMenu *pMenu = dynamic_cast<QMenu*>(pObject);
    if (pMenu) {
        /* initialize menu */
        QActionGroup *pGroup = new QActionGroup(pMenu);

        QAction *pAction = new QAction(QIcon(StatusDefs::imageStatus(RsStatusValue::RS_STATUS_ONLINE)), StatusDefs::name(RsStatusValue::RS_STATUS_ONLINE), pMenu);
        pAction->setData((int)RsStatusValue::RS_STATUS_ONLINE);
        pAction->setCheckable(true);
        pMenu->addAction(pAction);
        pGroup->addAction(pAction);

        pAction = new QAction(QIcon(StatusDefs::imageStatus(RsStatusValue::RS_STATUS_BUSY)), StatusDefs::name(RsStatusValue::RS_STATUS_BUSY), pMenu);
        pAction->setData((int)RsStatusValue::RS_STATUS_BUSY);
        pAction->setCheckable(true);
        pMenu->addAction(pAction);
        pGroup->addAction(pAction);

        pAction = new QAction(QIcon(StatusDefs::imageStatus(RsStatusValue::RS_STATUS_AWAY)), StatusDefs::name(RsStatusValue::RS_STATUS_AWAY), pMenu);
        pAction->setData((int)RsStatusValue::RS_STATUS_AWAY);
        pAction->setCheckable(true);
        pMenu->addAction(pAction);
        pGroup->addAction(pAction);

        if (bConnect) {
            connect(pMenu, SIGNAL(triggered (QAction*)), this, SLOT(statusChangedMenu(QAction*)));
        }
    } else {
        /* initialize combobox */
        RSComboBox *pComboBox = dynamic_cast<RSComboBox*>(pObject);
        if (pComboBox) {
            pComboBox->addItem(QIcon(StatusDefs::imageStatus(RsStatusValue::RS_STATUS_ONLINE)), StatusDefs::name(RsStatusValue::RS_STATUS_ONLINE), (int)RsStatusValue::RS_STATUS_ONLINE);
            pComboBox->addItem(QIcon(StatusDefs::imageStatus(RsStatusValue::RS_STATUS_BUSY)), StatusDefs::name(RsStatusValue::RS_STATUS_BUSY), (int)RsStatusValue::RS_STATUS_BUSY);
            pComboBox->addItem(QIcon(StatusDefs::imageStatus(RsStatusValue::RS_STATUS_AWAY)), StatusDefs::name(RsStatusValue::RS_STATUS_AWAY), (int)RsStatusValue::RS_STATUS_AWAY);

            if (bConnect) {
                connect(pComboBox, SIGNAL(activated(int)), this, SLOT(statusChangedComboBox(int)));
            }
        }
        /* add more objects here */
    }

    if (m_bStatusLoadDone) {
        /* loadOwnStatus done, set own status directly */
        StatusInfo statusInfo;
        if (rsStatus->getOwnStatus(statusInfo)) {
            setStatusObject(pObject, statusInfo.status);
        }
    }
}

/* remove status object */
void MainWindow::removeStatusObject(QObject *pObject)
{
    m_apStatusObjects.erase(pObject);

    /* disconnect all signals between the object and MainWindow */
    disconnect(pObject, NULL, this, NULL);
}

/** Save own status Online,Away,Busy **/
void MainWindow::setStatus(QObject *pObject, RsStatusValue nStatus)
{
    if (isIdle && nStatus == RsStatusValue::RS_STATUS_ONLINE) {
        /* set idle only when I am online */
        nStatus = RsStatusValue::RS_STATUS_INACTIVE;
    }

    rsStatus->sendStatus(RsPeerId(), nStatus);

    /* set status in all status objects, but the calling one */
    for (std::set <QObject*>::iterator it = m_apStatusObjects.begin(); it != m_apStatusObjects.end(); ++it) {
        if (*it != pObject) {
            setStatusObject(*it, nStatus);
        }
    }
}

/* new status from context menu */
void MainWindow::statusChangedMenu(QAction *pAction)
{
    if (pAction == NULL) {
        return;
    }

    setStatus(pAction->parent(), RsStatusValue(pAction->data().toInt()));
}

/* new status from combobox in statusbar */
void MainWindow::statusChangedComboBox(int index)
{
    if (index < 0) {
        return;
    }

    /* no object known */
    setStatus(NULL, RsStatusValue(statusComboBox->itemData(index, Qt::UserRole).toInt()));
}

/*new setting*/
void MainWindow::settingsChanged()
{
	ui->toolBarPage->setVisible(Settings->getPageButtonLoc());
	ui->toolBarAction->setVisible(Settings->getActionButtonLoc());
	ui->listWidget->setVisible(!Settings->getPageButtonLoc() || !Settings->getActionButtonLoc());
	for(int i = 0; i < ui->listWidget->count(); ++i) {
		if (ui->listWidget->item(i)->data(Qt::UserRole).toString() == "") {
			ui->listWidget->item(i)->setHidden(Settings->getPageButtonLoc());
		} else {
			ui->listWidget->item(i)->setHidden(Settings->getActionButtonLoc());
		}
	}
	int toolSize = Settings->getToolButtonSize();
	ui->toolBarPage->setToolButtonStyle(Settings->getToolButtonStyle());
	ui->toolBarPage->setIconSize(QSize(toolSize,toolSize));
	ui->toolBarAction->setToolButtonStyle(Settings->getToolButtonStyle());
	ui->toolBarAction->setIconSize(QSize(toolSize,toolSize));
	int itemSize = Settings->getListItemIconSize();
	ui->listWidget->setIconSize(QSize(itemSize,itemSize));
}

/// On a Tor or I2P node the browser of the system goes to the site directly and shows it the IP
/// address that the node hides. Asked at every link: there is no "don't ask again" here.
/// @return true when the user wants the link opened anyway
static bool confirmWebLinkFromHiddenNode(QWidget *parent, const QUrl& url)
{
	const QString address = url.toString();

	QMessageBox mb(parent);
	mb.setIcon(QMessageBox::Warning);
	mb.setWindowTitle(MainWindow::tr("This link can reveal your IP address"));
	mb.setTextFormat(Qt::PlainText);
	mb.setText(MainWindow::tr("Your node is hidden, but your web browser may not be: the site would see your real IP address.")
	           + "\n\n" + (address.size() > 300 ? address.left(300) + "..." : address));
	mb.setInformativeText(MainWindow::tr("To stay hidden, copy the link and open it in Tor Browser."));

	QPushButton *copy = mb.addButton(MainWindow::tr("Copy link"), QMessageBox::AcceptRole);
	QPushButton *open = mb.addButton(MainWindow::tr("Open anyway"), QMessageBox::DestructiveRole);
	mb.addButton(QMessageBox::Cancel);
	mb.setDefaultButton(copy);
	mb.exec();

	if(mb.clickedButton() == copy)
		QApplication::clipboard()->setText(url.toString(QUrl::FullyEncoded));

	return mb.clickedButton() == open;
}

/// The web interface of this node, for one: no site sees anything.
static bool isOnThisMachine(const QUrl& url)
{
	return url.host() == "localhost" || QHostAddress(url.host()).isLoopback();
}

void MainWindow::externalLinkActivated(const QUrl &url)
{
	static bool already_warned = false ;
	bool never_ask_me = Settings->value("NeverAskMeForExternalLinkActivated",false).toBool();

	if(RsAccounts::isHiddenNode() && !isOnThisMachine(url))
	{
		if(!confirmWebLinkFromHiddenNode(this, url))
			return;
	}
	else if(!already_warned && !never_ask_me)
	{
		QMessageBox mb(QObject::tr("Confirmation"), QObject::tr("Do you want this link to be handled by your system?")+"<br/><br/>"+ url.toString()+"<br/><br/>"+tr("Make sure this link has not been forged to drag you to a malicious website."), QMessageBox::Question, QMessageBox::Yes,QMessageBox::No, 0);

		QCheckBox *dontAsk_CB = new QCheckBox(tr("Don't ask me again"));
		QCheckBox *neverAsk_CB = new QCheckBox(tr("Never ask me again"));
		dontAsk_CB->setToolTip(tr("This will be saved only for this session."));
		neverAsk_CB->setToolTip(tr("This will be saved permanently. You'll need to clean RetroShare.conf to revert."));
		QGridLayout* layout = qobject_cast<QGridLayout*>(mb.layout());
		if (layout)
		{
			layout->addWidget(dontAsk_CB,layout->rowCount(),0,1, layout->columnCount(), Qt::AlignLeft);
			layout->addWidget(neverAsk_CB,layout->rowCount(),0,1, layout->columnCount(), Qt::AlignLeft);
		} else {
			//Not QGridLayout so add at end
			mb.layout()->addWidget(dontAsk_CB);
			mb.layout()->addWidget(neverAsk_CB);
		}

		int res = mb.exec() ;

		if (res == QMessageBox::No)
			return ;

		if(dontAsk_CB->isChecked())
			already_warned = true ;

		if(neverAsk_CB->isChecked())
			Settings->setValue("NeverAskMeForExternalLinkActivated",true);
	}

	// From inside this handler: the system opens it, not this handler again
	RsUrlHandler::launchWithSystem(url);
}
void MainWindow::retroshareLinkActivated(const QUrl &url)
{
    RetroShareLink link(url);

    if (link.valid() == false) {
        // QUrl can't handle the old RetroShare link format properly
        if (url.host().isEmpty()) {
            QMessageBox mb("RetroShare", tr("It seems to be an old RetroShare link. Please use copy instead."), QMessageBox::Critical, QMessageBox::Ok, 0, 0);
            mb.exec();
            return;
        }

        QMessageBox mb("RetroShare", tr("The file link is malformed."), QMessageBox::Critical, QMessageBox::Ok, 0, 0);
        mb.exec();
        return;
    }

    QList<RetroShareLink> links;
    links.append(link);
    RetroShareLink::process(links);
}

void MainWindow::openRsCollection(const QString &filename)
{
	QFileInfo qinfo(filename);

    if (qinfo.exists() && qinfo.absoluteFilePath().endsWith(RsCollection::ExtensionString))
            RsCollectionDialog::openExistingCollection(qinfo.absoluteFilePath());
}

void MainWindow::switchVisibilityStatus(StatusElement e,bool b)
{
    switch(e)
    {
        case 	StatusGrpStatus   : getInstance()->statusBar()               ->setVisible(b); break ;
        case 	StatusCompactMode : getInstance()->setCompactStatusMode(b) ; break ;
        case 	StatusShowToolTip : getInstance()->toggleStatusToolTip(b) ; break ;
        case 	StatusShowStatus  : getInstance()->statusComboBoxInstance()  ->setVisible(b); break ;
        case 	StatusShowPeer    : getInstance()->peerstatusInstance()      ->setVisible(b); break ;
        case 	StatusShowNAT     : getInstance()->natstatusInstance()       ->setVisible(b); break ;
        case 	StatusShowDHT     : getInstance()->dhtstatusInstance()       ->setVisible(b); break ;
        case 	StatusShowHashing : getInstance()->hashingstatusInstance()   ->setVisible(b); break ;
        case 	StatusShowDisc    : getInstance()->discstatusInstance()      ->setVisible(b); break ;
        case 	StatusShowRate    : getInstance()->ratesstatusInstance()     ->setVisible(b); break ;
        case 	StatusShowOpMode  : getInstance()->opModeStatusInstance()    ->setVisible(b); break ;
        case 	StatusShowSound   : getInstance()->soundStatusInstance()     ->setVisible(b); break ;
        case 	StatusShowToaster : getInstance()->toasterDisableInstance()  ->setVisible(b); break ;
        case 	StatusShowSystray : getInstance()->sysTrayStatusInstance()   ->setVisible(b); break ;

    default:
        std::cerr << "(EE) Unknown object to change visibility of: " << (int)e << std::endl;
    }
}

//void MainWindow::servicePermission()
//{
//    ServicePermissionDialog::showYourself();
//}
RSComboBox *MainWindow::statusComboBoxInstance()
{
	return statusComboBox;
}

PeerStatus *MainWindow::peerstatusInstance()
{
	return peerstatus;
}

NATStatus *MainWindow::natstatusInstance()
{
	return natstatus;
}

void MainWindow::torstatusReset()
{
	if(torstatus != nullptr)
		torstatus->reset();
}
DHTStatus *MainWindow::dhtstatusInstance()
{
	return dhtstatus;
}

HashingStatus *MainWindow::hashingstatusInstance()
{
	return hashingstatus;
}

DiscStatus *MainWindow::discstatusInstance()
{
	return discstatus;
}

RatesStatus *MainWindow::ratesstatusInstance()
{
	return ratesstatus;
}

OpModeStatus *MainWindow::opModeStatusInstance()
{
	return opModeStatus;
}

SoundStatus *MainWindow::soundStatusInstance()
{
	return soundStatus;
}

ToasterDisable *MainWindow::toasterDisableInstance()
{
	return toasterDisable;
}

SysTrayStatus *MainWindow::sysTrayStatusInstance()
{
	return sysTrayStatus;
}

void MainWindow::setCompactStatusMode(bool compact)
{
	//statusComboBox: TODO Show only icon
	peerstatus->setCompactMode(compact);
	updateTrayIcon();
    if(!hiddenmode)
    {
	natstatus->setCompactMode(compact);
	natstatus->getNATStatus();
	dhtstatus->setCompactMode(compact);
	dhtstatus->getDHTStatus();
    }

	if(torstatus)
		torstatus->setCompactMode(compact) ;

	hashingstatus->setCompactMode(compact);
	ratesstatus->setCompactMode(compact);
	//opModeStatus: TODO Show only ???
}

Gui_InputDialogReturn MainWindow::guiInputDialog(const QString& windowTitle, const QString& labelText, QLineEdit::EchoMode textEchoMode, bool modal)
{
	return inputDialog(windowTitle, labelText, textEchoMode, modal);
}

/*static*/ Gui_InputDialogReturn MainWindow::inputDialog(const QString& windowTitle, const QString& labelText, QLineEdit::EchoMode textEchoMode, bool modal)
{
	QWidget *activeModal = qApp->activeModalWidget();
	if (!activeModal) {
		activeModal = qApp->focusWidget();
	}
	if (!activeModal) {
		activeModal = qApp->activeWindow();
	}
	if (!activeModal) {
		activeModal = _instance;	// null before the login: then the dialog has no parent
	}

	QInputDialog dialog(activeModal);
	dialog.setWindowTitle(windowTitle);
	dialog.setLabelText(labelText);
	dialog.setTextEchoMode(textEchoMode);
	dialog.setModal(modal);

	Gui_InputDialogReturn ret;
	ret.execReturn = dialog.exec();
	ret.textValue = dialog.textValue();

	return ret;
}
