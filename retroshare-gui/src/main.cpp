/*******************************************************************************
 * retroshare-gui/src/: main.cpp                                               *
 *                                                                             *
 * libretroshare: retroshare core library                                      *
 *                                                                             *
 * Copyright 2006 by Crypton <retroshare@lunamutt.com>                         *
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

#include "util/stacktrace.h"
#include "util/argstream.h"

CrashStackTrace gCrashStackTrace;

#include <QSettings>
#include <QObject>
#include <QMessageBox>
#include <QProgressDialog>
#include <QSplashScreen>

#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>
#include <QMessageBox>
#include <QBuffer>
#include <QSharedMemory>
#include <QLocalSocket>
#include <QThread>

#include <rshare.h>
#include "gui/common/FilesDefs.h"
#include "gui/FriendsDialog.h"
#include "gui/GenCertDialog.h"
#include "gui/MainWindow.h"
#include "gui/simple/SimpleUi.h"
#include <memory>
#include "gui/simple/SimpleWelcome.h"
#include "gui/NetworkDialog.h"
#include "gui/NetworkView.h"
#include "gui/QuickStartWizard.h"
#include "gui/RetroShareLink.h"
#include "gui/SoundManager.h"
#include "gui/StartDialog.h"
#include "gui/chat/ChatDialog.h"
#include "gui/connect/ConfCertDialog.h"
#include "gui/common/AvatarDialog.h"
#include "gui/common/Emoticons.h"
#include "gui/FileTransfer/SearchDialog.h"
#include "gui/FileTransfer/TransfersDialog.h"
#include "gui/settings/RsharePeerSettings.h"
#include "gui/settings/rsharesettings.h"
#include "gui/settings/UrlSchemeHandler.h"
#include "idle/idle.h"
#include "lang/languagesupport.h"
#include "util/RsGxsUpdateBroadcast.h"
#include "util/rsdir.h"
#include "util/rstime.h"
#include "util/rsdebug.h"
#include "retroshare/rsinit.h"
#include "util/QuitTimeLimit.h"
#include "util/RsQtVersion.h"
#include "util/qtthreadsutils.h"

#ifdef MESSENGER_WINDOW
#include "gui/MessengerWindow.h"
#endif
#ifdef RS_WEBUI
# include "retroshare/rswebui.h"
#	include "gui/settings/WebuiPage.h"
#endif

#ifdef RS_JSONAPI
#	include "gui/settings/JsonApiPage.h"
#endif // RS_JSONAPI

#include "retroshare/rstor.h"
#include "TorControl/TorControlWindow.h"

#include "retroshare/rsidentity.h"
#include "retroshare/rspeers.h"
#include "retroshare/rsevents.h"

#include <QElapsedTimer>
#include <QFileOpenEvent>
#include <QList>
#include <QPainter>
#include <QThread>
#include <QTimer>
#include <QUrl>
#include <QWindow>
#include <memory>

#ifdef SIGFPE_DEBUG
#include <fenv.h>
#endif

#include <QDialog>
#include <QPointer>

#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
#ifdef WINDOWS_SYS
#include <QFileDialog>
#endif
#endif

#include <QDir>
#include <QFileDialog>
#include <QFileInfo>
#include <QPushButton>

#ifdef Q_OS_WIN
#if QT_VERSION >= QT_VERSION_CHECK (5, 7, 0)
// see INSTALL.W32 in openssl
// Needed as workaround for gcc 5.3.0 because the call to GetProcAddress in cryptlib.c finds an function pointer
// to the not existing function _OPENSSL_isservice in the executable running on Windows 7.
extern "C" {
__declspec(dllexport) __cdecl BOOL _OPENSSL_isservice(void)
{
    DWORD sess;
    if (ProcessIdToSessionId(GetCurrentProcessId(),&sess))
        return sess==0;
    return FALSE;
}
}
#endif
#include "util/WinGraphicsWarmUp.h"
#endif

#ifdef WINDOWS_SYS
/* The Windows builds other than Release are console programs (WIN32_EXECUTABLE in
 * retroshare-gui/CMakeLists.txt). Started from Explorer, a browser or a retroshare:// link,
 * such a program gets a console window of its own, which would stay open with the log
 * scrolling: it is closed at once. Started from a terminal or under a debugger, the program
 * shares that console with them and keeps it. */
static void freeOwnConsoleWindow()
{
    DWORD pids[2];
    if(GetConsoleWindow() != nullptr && GetConsoleProcessList(pids, 2) == 1)
        FreeConsole();
}
#endif

#include <util/stringutil.h>
#ifdef __APPLE__
#include "util/MacAppNap.h"
#endif
#include <retroshare/rsinit.h>
#include <retroshare/rsiface.h>
#include "gui/RsGUIEventManager.h"
#include <unistd.h>

/* Shutdown diagnostics (debug/shutdown-step-timings, not for upstream): the
 * duration of a GUI shutdown step and, on Windows, its page faults and working
 * set (see util/rsshutdownprobe.h in libretroshare). */
#include <chrono>
#include <cstdlib>
#include "util/rsshutdownprobe.h"

namespace
{
struct GuiShutdownStep
{
	std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
	RsShutdownMem mem = RsShutdownMem::now();

	/// "N ms" since this step began, then its memory figures
	std::string elapsed() const
	{
		return std::to_string(std::chrono::duration_cast<std::chrono::milliseconds>(
		                          std::chrono::steady_clock::now() - t0).count())
		     + " ms" + RsShutdownMem::now().since(mem);
	}
};

/// Set when main() returns, read by the exit handler
GuiShutdownStep sGuiReturnStep;
}

static void showHelp(const argstream& as)
{
        RsInfo() << "\n" <<
            "+================================================================+\n"
            "|     o---o                                             o        |\n"
            "|      \\ /               - Retroshare GUI -            / \\       |\n"
            "|       o                                             o---o      |\n"
            "+================================================================+"
                 << std::endl ;

        std::cerr << as.usage(false) << std::endl;

        char *argv[1];
        int argc=0;
        QApplication dummyApp (argc, argv); // needed for QMessageBox
        QMessageBox box;
        QString text = QString::fromUtf8(as.usage(false,false).c_str());
        QFont font("Courier New",10,50,false);
        font.setStyleHint(QFont::TypeWriter,QFont::PreferMatch);
        font.setStyle(QFont::StyleNormal);
        font.setBold(true);
        box.setFont(font);
        box.setInformativeText(text);
        box.setWindowTitle(QObject::tr("Retroshare commandline arguments"));

        // now compute the size of text and set the size of the box. For the record, this doesn't work...
        box.setBaseSize( QSize(QFontMetrics_horizontalAdvance(QFontMetricsF(font), text),QFontMetricsF(font).height()*text.count('\n')) );
        box.exec();
}

static bool notifyRunningInstance()
{
    // Connect to the Local Server of the main process to notify it
    // that a new process had been started

    RsInfo() << "Trying to contact running instance through socket \"" << RsApplication::localServerName().toStdString() << "\"";
    QLocalSocket localSocket;
    localSocket.connectToServer(RsApplication::localServerName());
#ifdef DEBUG
    std::cerr << "RsApplication::RsApplication waitForConnected to other instance." << std::endl;
#endif
    if( localSocket.waitForConnected(100) )
    {
#ifdef DEBUG
        std::cerr << "RsApplication::RsApplication Connection etablished. Waiting for disconnection." << std::endl;
#endif
        return true;
    }
    else
    {
#ifdef DEBUG
        std::cerr << "RsApplication::RsApplication failed to connect to other instance." << std::endl;
#endif
        return false;
    }
}

/* The links and collection files of the command line, in the form that
 * MainWindow::receiveNewArgs() takes. Files get an absolute path: the RetroShare
 * that opens them may run in another directory. */
static QStringList externalArgs(const std::string& link, const std::string& file, const std::list<std::string>& links_and_files)
{
    auto absolute = [](const QString& s) { return QFileInfo(s).isFile() ? QFileInfo(s).absoluteFilePath() : s; };
    QStringList args;

    if(!link.empty()) args << "-r" << QString::fromUtf8(link.c_str());
    if(!file.empty()) args << "-f" << absolute(QString::fromUtf8(file.c_str()));

    for(auto s:links_and_files)
        args << absolute(QString::fromUtf8(s.c_str()));

    return args;
}

static void sendArgsToRunningInstance(const QStringList& args)
{
    QString serverName = RsApplication::localServerName();

    switch(RsApplication::sendArgs(args, 60000))
    {
    case RsApplication::SEND_DONE:
        std::cerr << "RsApplication::RsApplication Arguments was sended." << std::endl
              << " To disable it, in Options - General - Misc," << std::endl
              << " uncheck \"Use Local Server to get new Arguments\"." << std::endl;
        ::exit(EXIT_SUCCESS); // Terminate the program using STDLib's exit function

    case RsApplication::SEND_NO_ANSWER:
        std::cerr << "(EE) The running RetroShare did not take the arguments in time." << std::endl;
        ::exit(EXIT_FAILURE);

    case RsApplication::SEND_NOBODY:
        std::cerr << "RsApplication::RsApplication failed to connect to other instance." << std::endl;
        return;

    case RsApplication::SEND_NOT_UNDERSTOOD:
        break; // an earlier version: it takes them from shared memory
    }

    // load into shared memory
    QBuffer buffer;
    buffer.open(QBuffer::ReadWrite);
    QDataStream out(&buffer);
    out << args;
    int size = buffer.size();

    QSharedMemory newArgs;
    newArgs.setKey(serverName + "_newArgs");
    if (newArgs.isAttached()) newArgs.detach();

    // Another process may be handing over its own arguments.
    bool created = newArgs.create(size);

    for(int i=0;i<50 && !created && newArgs.error() == QSharedMemory::AlreadyExists;++i)
    {
        QThread::msleep(100);
        created = newArgs.create(size);
    }

    if (!created) {
        std::cerr << "(EE) RsApplication::RsApplication Unable to create shared memory segment of size:"
              << size << " error:" << newArgs.errorString().toStdString() << "." << std::endl;
#ifdef Q_OS_UNIX
        std::cerr << "Look with `ipcs -m` for nattch==0 segment. And remove it with `ipcrm -m 'shmid'`." << std::endl;
        //No need for windows, as it removes shared segment directly even when crash.
#endif
        newArgs.detach();
        ::exit(EXIT_FAILURE);
    }
    newArgs.lock();
    char *to = (char*)newArgs.data();
    const char *from = buffer.data().data();
    memcpy(to, from, qMin(newArgs.size(), size));
    newArgs.unlock();

    std::cerr << "RsApplication::RsApplication waitForConnected to other instance." << std::endl;
    QLocalSocket localSocket;
    localSocket.connectToServer(serverName);

    if(localSocket.waitForConnected(100))
    {
        localSocket.waitForDisconnected(1000);
        newArgs.detach();
        std::cerr << "RsApplication::RsApplication Arguments was sended." << std::endl
              << " To disable it, in Options - General - Misc," << std::endl
              << " uncheck \"Use Local Server to get new Arguments\"." << std::endl;
        ::exit(EXIT_SUCCESS); // Terminate the program using STDLib's exit function
    }
    else
        std::cerr << "RsApplication::RsApplication failed to connect to other instance." << std::endl;
    newArgs.detach();
}

static bool setLanguage(const std::string& language)
{
    if(!language.empty())
    {
        if(!LanguageSupport::translate(QString::fromStdString(language)))
        {
            RsErr() << "Language \"" << language << "\" is not supported." ;

            QString s;
            for(QString ss:LanguageSupport::languageCodes())
                s += ss + ", " ;

            RsErr() << "Possible choices are: " << s.toStdString();
            return false;
        }
        return true;
    }
    else
    {
        LanguageSupport::translate(LanguageSupport::defaultLanguageCode());
        return true;
    }
}


// Compaction of the GXS databases asked for in the settings (General page).
// It has to run before RsControl::StartupRetroShare() opens the databases,
// takes minutes for large ones, and cannot be split, so it runs on a thread
// while a dialog shows which database is being compacted. Stopping takes
// effect between two databases; an interrupted database stays as it was.
static void compactGxsDatabasesWithProgress()
{
	const uint64_t total = RsInit::gxsDatabasesSize();

	auto db_label = [](const std::string& name) -> QString
	{
		if(name == "gxsid_db")       return QObject::tr("identities");
		if(name == "gxscircles_db")  return QObject::tr("circles");
		if(name == "gxsforums_db")   return QObject::tr("forums");
		if(name == "gxschannels_db") return QObject::tr("channels");
		if(name == "posted_db")      return QObject::tr("boards");
		if(name == "gxstrans_db")    return QObject::tr("distant mail");
		return QString::fromStdString(name);
	};

	QProgressDialog dialog(QObject::tr("Compacting the databases..."), QObject::tr("Stop"), 0, 1000);
	dialog.setWindowTitle(QObject::tr("RetroShare"));
	dialog.setWindowModality(Qt::ApplicationModal);
	dialog.setMinimumDuration(0);
	dialog.setAutoClose(false);
	dialog.setAutoReset(false);
	dialog.setValue(0);
	dialog.show();

	std::mutex mtx;
	std::string current;
	uint64_t done = 0;
	std::atomic<bool> stop(false);
	std::atomic<bool> finished(false);
	bool ok = false;

	std::thread worker([&]()
	{
		ok = RsInit::compactGxsDatabases([&](const std::string& name, uint64_t done_bytes, uint64_t)
		{
			std::lock_guard<std::mutex> lock(mtx);
			current = name;
			done = done_bytes;
			return !stop;
		});
		finished = true;
	});

	while(!finished)
	{
		QCoreApplication::processEvents(QEventLoop::AllEvents, 100);

		if(dialog.wasCanceled() && !stop)
			stop = true;

		std::string name;
		uint64_t done_bytes;
		{
			std::lock_guard<std::mutex> lock(mtx);
			name = current;
			done_bytes = done;
		}

		if(stop)
			dialog.setLabelText(QObject::tr("Stopping after the current database..."));
		else if(!name.empty())
			dialog.setLabelText(QObject::tr("Compacting the %1 database (%2 of %3 MB done).\nThis can take several minutes.")
			                    .arg(db_label(name)).arg(done_bytes / (1024 * 1024)).arg(total / (1024 * 1024)));

		if(total > 0)
			dialog.setValue((int)(done_bytes * 1000 / total));

		std::this_thread::sleep_for(std::chrono::milliseconds(50));
	}

	worker.join();
	dialog.close();

	if(!ok && !stop)
		QMessageBox::warning(nullptr, QObject::tr("RetroShare"),
		                     QObject::tr("Some databases could not be compacted, they were left as they were. "
		                                 "The log tells which ones and why (often: not enough free disk space)."));
}

static void displayWarningAboutDSAKeys()
{
    std::map<std::string,std::vector<std::string> > unsupported_keys;
    RsAccounts::GetUnsupportedKeys(unsupported_keys);

    if(unsupported_keys.empty())
        return ;

    QMessageBox msgBox;

    QString txt = QObject::tr("You appear to have nodes associated to DSA keys:");
    txt += "<UL>" ;
    for(std::map<std::string,std::vector<std::string> >::const_iterator it(unsupported_keys.begin());it!=unsupported_keys.end();++it)
    {
        txt += "<LI>" + QString::fromStdString(it->first) ;
        txt += "<UL>" ;

        for(uint32_t i=0;i<it->second.size();++i)
            txt += "<li>" + QString::fromStdString(it->second[i]) + "</li>" ;

        txt += "</UL>" ;
        txt += "</li>" ;
    }
    txt += "</UL>" ;

    msgBox.setText(txt) ;
    msgBox.setInformativeText(QObject::tr("DSA keys are not yet supported by this version of RetroShare. All these nodes will be unusable. We're very sorry for that."));
    msgBox.setStandardButtons(QMessageBox::Ok);
    msgBox.setDefaultButton(QMessageBox::Ok);
    msgBox.setWindowIcon(FilesDefs::getIconFromQtResourcePath(":/icons/logo_128.png"));

    msgBox.exec();
}

static QString startupStepText(RsStartupStep step)
{
    switch(step)
    {
    case RsStartupStep::LOADING_KEYRING:         return QCoreApplication::translate("SplashScreen", "Loading the PGP keyring");
    case RsStartupStep::READING_ACCOUNTS:        return QCoreApplication::translate("SplashScreen", "Reading the profiles");
    case RsStartupStep::CHECKING_SAVED_PASSWORD: return QCoreApplication::translate("SplashScreen", "Looking for a saved password");
    case RsStartupStep::LOADING_CERTIFICATES:    return QCoreApplication::translate("SplashScreen", "Loading the certificates");
    case RsStartupStep::SETTING_UP_NETWORK:      return QCoreApplication::translate("SplashScreen", "Setting up the network");
    case RsStartupStep::LOADING_PLUGINS:         return QCoreApplication::translate("SplashScreen", "Loading the plugins");
    case RsStartupStep::OPENING_IDENTITIES:      return QCoreApplication::translate("SplashScreen", "Opening identities and circles");
    case RsStartupStep::OPENING_BOARDS:          return QCoreApplication::translate("SplashScreen", "Opening boards");
    case RsStartupStep::OPENING_FORUMS:          return QCoreApplication::translate("SplashScreen", "Opening forums");
    case RsStartupStep::OPENING_CHANNELS:        return QCoreApplication::translate("SplashScreen", "Opening channels");
    case RsStartupStep::OPENING_MAIL:            return QCoreApplication::translate("SplashScreen", "Opening mail and chat");
    case RsStartupStep::OPENING_FILES:           return QCoreApplication::translate("SplashScreen", "Opening shared files");
    case RsStartupStep::LOADING_CONFIGURATION:   return QCoreApplication::translate("SplashScreen", "Loading the configuration");
    case RsStartupStep::STARTING_SERVICES:       return QCoreApplication::translate("SplashScreen", "Starting the services");
    case RsStartupStep::NONE:                    break;
    }
    return QString();
}

/* Shows a text on a splash screen. The picture is transparent around the logo,
 * so a text under it, where QSplashScreen::showMessage() can put it, lies on
 * whatever is behind the window: the text is painted on the white plate of the
 * logo, under the tagline. */
static void showSplashText(QSplashScreen& splash, const QString& text)
{
    QPixmap pixmap(":/images/logo/logo_splash.png");	// not from the FilesDefs cache: see LoginSplash
    {
        // Free part of the plate, measured on the 600x248 picture.
        const QRect area(pixmap.width() * 169 / 600, pixmap.height() * 152 / 248, pixmap.width() * 283 / 600, pixmap.height() * 19 / 248);

        QPainter painter(&pixmap);
        QFont font = painter.font();
        font.setPixelSize(qMax(8, area.height() * 12 / 19));
        painter.setFont(font);
        painter.setPen(QColor(70, 70, 70));
        painter.setRenderHint(QPainter::TextAntialiasing);
        painter.drawText(area, Qt::AlignLeft | Qt::AlignVCenter, painter.fontMetrics().elidedText(text, Qt::ElideRight, area.width()));
    }
    splash.setPixmap(pixmap);
    QCoreApplication::processEvents(QEventLoop::ExcludeUserInputEvents);
}

/* A window is on screen only once the window system has exposed it and shown
 * its first picture, which takes some rounds of the event queue after show().
 * Needed before work that blocks the GUI thread: the splash screen would stay
 * invisible until the end of it. Runs the event queue until the window is
 * exposed, for 150 ms at least, one second at most. */
static void waitForSplashOnScreen(QSplashScreen& splash)
{
    QElapsedTimer timer;
    timer.start();

    splash.raise();

    bool exposed = false;
    qint64 exposedAfter = 0;

    while(timer.elapsed() < 1000)
    {
        QCoreApplication::processEvents(QEventLoop::ExcludeUserInputEvents);

        if(!exposed && splash.windowHandle() && splash.windowHandle()->isExposed())
        {
            exposed = true;
            exposedAfter = timer.elapsed();
            splash.repaint();
        }
        if(exposed && timer.elapsed() >= 150)
            break;

        QThread::msleep(10);
    }

    if(exposed)
        RsInfo() << "Splash screen exposed after " << exposedAfter << " ms" ;
    else
        RsWarn() << "Splash screen not exposed after " << timer.elapsed() << " ms" ;
}

/* Splash screen for the times when no other window is on screen between the
 * splash screen of RsInit::InitRetroShare() and the one of the start of the
 * library: while the login dialog is made, then, after the login, while the
 * certificate is loaded (here with the automatic login, in the login dialog
 * otherwise) and the settings and the style of the node are read. Several
 * seconds on a slow machine. Makes the splash screen if needed. */
/* A profile of the simple interface (feature/simple-ui: its profiles are listed in simple-ui.ini of the
 * RetroShare folder) logs in through the simple windows, which do not close a splash screen: none then. The
 * same at the first start of a build that makes profiles in the simple interface (RS_SIMPLE_FIRST_START). */
static bool simpleStart()
{
	std::list<RsPeerId> ids;
	if(!RsAccounts::GetAccountIds(ids) || ids.empty())
	{
#ifdef RS_SIMPLE_FIRST_START
		return true;
#else
		return false;
#endif
	}
	RsPeerId id;
	if(!RsAccounts::GetPreferredAccountId(id))
		return false;
	QSettings s(QString::fromUtf8(RsAccounts::ConfigDirectory().c_str()) + "/simple-ui.ini", QSettings::IniFormat);
	const QString k = QString::fromStdString(id.toStdString());
	return s.contains("Profiles/" + k) || s.contains("Passphrases/" + k);
}

static void showProfileSplash(std::unique_ptr<QSplashScreen>& splash, const QString& text)
{
	if(simpleStart())
		return;

    if(!splash)
    {
        splash.reset(new QSplashScreen(FilesDefs::getPixmapFromQtResourcePath(":/images/logo/logo_splash.png")));
        splash->show();
        waitForSplashOnScreen(*splash);
    }
    showSplashText(*splash, text);
}

/* Closes a splash screen once a window has painted itself for the first time.
 * A big window is on screen, empty, well before that: the splash screen stays
 * over it meanwhile. Closes it after 20 s in any case, for a window that never
 * paints (shown minimised). Deletes itself. */
class SplashCloser: public QObject
{
public:
    SplashCloser(QSplashScreen& splash, QWidget *window): QObject(window), mSplash(&splash)
    {
        window->installEventFilter(this);
        mSplash->raise();

        QSplashScreen *s = mSplash;
        QTimer::singleShot(20000, s, [s]() { s->close(); });
    }

    bool eventFilter(QObject *watched, QEvent *event) override
    {
        if(event->type() == QEvent::Paint)
        {
            watched->removeEventFilter(this);

            // After the paint in progress, which draws the whole window.
            QSplashScreen *s = mSplash;
            QTimer::singleShot(0, s, [s]() { s->close(); });
            deleteLater();
        }
        return false;
    }

private:
    QSplashScreen *mSplash;
};

/* Shows on a splash screen, for as long as it lives, the steps of the startup
 * that the library announces. The library announces them on the thread that
 * starts it, here the GUI thread, which is busy until the start is over: the
 * splash screen is repainted from the event handler, which runs the event
 * queue of the GUI thread. The events of the library for the GUI must not be
 * handled from there, in the middle of the start: RsGUIEventManager holds
 * them meanwhile. */
class StartupProgress
{
public:
    explicit StartupProgress(QSplashScreen& splash): mSplash(splash), mHandlerId(0)
    {
        RsGUIEventManager::getInstance()->holdEvents();
        if(!mSplash.isVisible())	// no logo screen wanted: the events are held all the same
            return;
        waitForSplashOnScreen(mSplash);

        rsEvents->registerEventsHandler([this](std::shared_ptr<const RsEvent> event)
        {
            const RsSystemEvent *ev = dynamic_cast<const RsSystemEvent*>(event.get());

            if(ev && ev->mEventCode == RsSystemEventCode::STARTUP_PROGRESS && QThread::currentThread() == mSplash.thread())
                show(startupStepText(ev->mStartupStep));
        }, mHandlerId, RsEventType::SYSTEM);
    }
    ~StartupProgress()
    {
        if(mHandlerId)
            rsEvents->unregisterEventsHandler(mHandlerId);
        RsGUIEventManager::getInstance()->releaseEvents();
    }

    void show(const QString& text)
    {
        if(!text.isEmpty())
            showSplashText(mSplash, text);
    }

private:
    QSplashScreen& mSplash;
    RsEventsHandlerId_t mHandlerId;
};

/* Application object of LoginSplash. Keeps what the system asks to open while
 * it lives: on macOS, the link or the file that started RetroShare. */
class SplashApplication: public QApplication
{
public:
    SplashApplication(int& argc, char **argv): QApplication(argc, argv) {}

    const QList<QUrl>& opened() const { return mOpened; }

protected:
    bool event(QEvent *event) override
    {
        if(event->type() == QEvent::FileOpen)
        {
            mOpened.append(static_cast<QFileOpenEvent*>(event)->url());
            return true;
        }
        return QApplication::event(event);
    }

private:
    QList<QUrl> mOpened;
};

/* Splash screen for RsInit::InitRetroShare(), which loads the PGP keyring and
 * reads the profiles: that takes long with many keys, and nothing else is on
 * screen yet. RsApplication needs the base directory that very call finds, so
 * this splash screen has an application object of its own, and must be
 * destroyed before another one is made. */
class LoginSplash
{
public:
    LoginSplash(char *executable, const std::string& language)
        : mArgc(1), mArgv{ executable, nullptr }, mApp(mArgc, mArgv)
    {
        setLanguage(language);

        // Not from the FilesDefs cache, which would keep the pixmap after mApp.
        mSplash.setPixmap(QPixmap(":/images/logo/logo_splash.png"));
        mSplash.show();

        mProgress.reset(new StartupProgress(mSplash));
        mProgress->show(QCoreApplication::translate("SplashScreen", "Starting RetroShare"));
    }

    /* Links and files the system asked to open meanwhile. */
    QList<QUrl> opened() const { return mApp.opened(); }

private:
    int mArgc;
    char *mArgv[2];
    SplashApplication mApp;
    QSplashScreen mSplash;
    std::unique_ptr<StartupProgress> mProgress;
};

#ifdef WINDOWS_SYS
#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0) && QT_VERSION < QT_VERSION_CHECK (5, 3, 0)
QStringList filedialog_open_filenames_hook(QWidget * parent, const QString &caption, const QString &dir, const QString &filter, QString *selectedFilter, QFileDialog::Options options)
{
    return QFileDialog::getOpenFileNames(parent, caption, dir, filter, selectedFilter, options | QFileDialog::DontUseNativeDialog);
}

QString filedialog_open_filename_hook(QWidget * parent, const QString &caption, const QString &dir, const QString &filter, QString *selectedFilter, QFileDialog::Options options)
{
    return QFileDialog::getOpenFileName(parent, caption, dir, filter, selectedFilter, options | QFileDialog::DontUseNativeDialog);
}

QString filedialog_save_filename_hook(QWidget * parent, const QString &caption, const QString &dir, const QString &filter, QString *selectedFilter, QFileDialog::Options options)
{
    return QFileDialog::getSaveFileName(parent, caption, dir, filter, selectedFilter, options | QFileDialog::DontUseNativeDialog);
}

QString filedialog_existing_directory_hook(QWidget *parent, const QString &caption, const QString &dir, QFileDialog::Options options)
{
    return QFileDialog::getExistingDirectory(parent, caption, dir, options | QFileDialog::DontUseNativeDialog);
}
#endif
#endif

/* Explains a Tor problem and offers to pick another tor executable, which is
 * saved for the next start (it then takes precedence over the tor bundled next
 * to RetroShare, which may be too old). Returns true if one was chosen. */
static bool askForTorExecutable(QMessageBox::Icon icon, const QString& title, const QString& text)
{
	QMessageBox box(icon, title, text);
	QPushButton *choose = box.addButton(QObject::tr("Choose a Tor executable..."), QMessageBox::ActionRole);
	// Without an explicit escape button, a box whose other button is Ok (accept
	// role) has none at all: Esc does nothing and the window's close button is
	// ignored, so the only ways out were Ok or choosing a file.
	QAbstractButton *dismiss = box.addButton(icon == QMessageBox::Critical ? QMessageBox::Close : QMessageBox::Ok);
	box.setEscapeButton(dismiss);
	box.exec();

	if(box.clickedButton() != choose)
		return false;

	QString current = QString::fromStdString(RsTor::torExecutablePath());
	QString path = QFileDialog::getOpenFileName(nullptr, QObject::tr("Select the Tor executable"),
	                                            current.isEmpty() ? QString() : QFileInfo(current).absolutePath()
#ifdef WINDOWS_SYS
	                                            , QObject::tr("Tor executable (tor.exe)")
#endif
	                                            );
	if(path.isEmpty())
		return false;

	Settings->setTorExecutablePath(path);
	Settings->sync();

	QMessageBox::information(nullptr, title, QObject::tr("RetroShare will use %1 from its next start. Please restart RetroShare.").arg(QDir::toNativeSeparators(path)));
	return true;
}

int main(int argc, char *argv[])
{
#ifdef WINDOWS_SYS
    freeOwnConsoleWindow();
#endif
    /* On Windows argv[0] does not always contain the full path, so the real
       one is fetched below through QCoreApplication::applicationFilePath(). */
    QString applicationFilePath = QString::fromLocal8Bit(argv[0]);
#ifdef Q_OS_WIN
    /* Qt looks up the graphics adapter when it creates the main window: done
       here first, in the background (see util/WinGraphicsWarmUp.cpp). */
    startWinGraphicsWarmUp();
#endif
#ifdef WINDOWS_SYS
    // The current directory of the application is changed when using the native dialog on Windows
    // This is a quick fix until libretroshare is using a absolute path in the portable Version
#if QT_VERSION >= QT_VERSION_CHECK (5, 3, 0)
    // Do we need a solution in v0.6?
#endif
#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0) && QT_VERSION < QT_VERSION_CHECK (5, 3, 0)
    typedef QStringList (*_qt_filedialog_open_filenames_hook)(QWidget * parent, const QString &caption, const QString &dir, const QString &filter, QString *selectedFilter, QFileDialog::Options options);
    typedef QString (*_qt_filedialog_open_filename_hook)     (QWidget * parent, const QString &caption, const QString &dir, const QString &filter, QString *selectedFilter, QFileDialog::Options options);
    typedef QString (*_qt_filedialog_save_filename_hook)     (QWidget * parent, const QString &caption, const QString &dir, const QString &filter, QString *selectedFilter, QFileDialog::Options options);
    typedef QString (*_qt_filedialog_existing_directory_hook)(QWidget *parent, const QString &caption, const QString &dir, QFileDialog::Options options);

    extern Q_GUI_EXPORT _qt_filedialog_open_filename_hook qt_filedialog_open_filename_hook;
    extern Q_GUI_EXPORT _qt_filedialog_open_filenames_hook qt_filedialog_open_filenames_hook;
    extern Q_GUI_EXPORT _qt_filedialog_save_filename_hook qt_filedialog_save_filename_hook;
    extern Q_GUI_EXPORT _qt_filedialog_existing_directory_hook qt_filedialog_existing_directory_hook;

    qt_filedialog_open_filename_hook = filedialog_open_filename_hook;
    qt_filedialog_open_filenames_hook = filedialog_open_filenames_hook;
    qt_filedialog_save_filename_hook = filedialog_save_filename_hook;
    qt_filedialog_existing_directory_hook = filedialog_existing_directory_hook;
#endif
#if QT_VERSION < QT_VERSION_CHECK (5, 0, 0)
    extern bool Q_GUI_EXPORT qt_use_native_dialogs;
    qt_use_native_dialogs = false;
#endif

    {
        /* Set the current directory to the application dir,
           because the start dir with autostart from the registry run key is not the exe dir */
        QApplication app(argc, argv);
        QDir::setCurrent(QCoreApplication::applicationDirPath());
        applicationFilePath = QCoreApplication::applicationFilePath();
    }
#endif
#ifdef SIGFPE_DEBUG
feenableexcept(FE_INVALID | FE_DIVBYZERO);
#endif

    QStringList args = char_array_to_stringlist(argv+1, argc-1);

    Q_INIT_RESOURCE(images);
    Q_INIT_RESOURCE(icons);

    // This is needed to allocate rsNotify, so that it can be used to ask for PGP passphrase
    //
    RsControl::earlyInitNotificationSystem() ;

    RsGUIEventManager::Create();

    /* Nothing can handle the events before the settings exist: held until then. */
    RsGUIEventManager::getInstance()->holdEvents();
    //rsNotify->registerNotifyClient(notify);

    /* RetroShare Core Objects */
    RsInit::InitRsConfig();

    RsGUIConfigOptions conf;

    std::string rslink,rsfile;
    std::list<std::string> links_and_files;
    std::string loglevel="off";
    std::string logfilename,language,guistyle,guistylesheetfile;

    argstream as(argc,argv);
    as      >> option(   's',"stderr"             ,conf.outStderr                ,"output to stderr instead of log file "                                                      )
            >> option(   'u',"udp"                ,conf.udpListenerOnly          ,"Only listen to UDP "                                                                        )
            >> option(   'R',"reset"              ,conf.optResetParams           ,"reset retroshare parameters "                                                               )
            >> parameter('c',"base-dir"           ,conf.optBaseDir               ,"directory"                             ,"Set base directory "                                  ,false)
            >> parameter('l',"log-file"           ,logfilename                   ,"logfile"                               ,"Set Log filename "                                    ,false)
            >> parameter('d',"debug-level"        ,loglevel                      ,"level (debug,info,notice,warn,error,off)","Set debug level "                                   ,false)
            >> parameter('i',"ip-address"         ,conf.forcedInetAddress        ,"nnn.nnn.nnn.nnn"                       ,"Force IP address "                                    ,false)
            >> parameter('p',"port"               ,conf.forcedPort               ,"port"                                  ,"Set listenning port "                                 ,false)
            >> parameter('o',"opmode"             ,conf.opModeStr                ,"opmode (Full, NoTurtle, Gaming, Minimal)","Set mode" ,false)
            >> parameter('t',"tor"                ,conf.userSuppliedTorExecutable,"path"                                  ,"supply full tor executable path "                     ,false)
            >> parameter('g',"style"              ,guistyle                      ,"style (fusion,windows,gtk2,breeze)"    ,"set GUI style"                                        ,false)
            >> parameter('k',"style"              ,guistylesheetfile             ,"file"                                  ,"gui stylesheet file"                                  ,false)
            >> parameter('L',"lang"               ,language                      ,"langage (fr,cn,...)"                   ,"set language"                                         ,false)
            >> parameter('r',"link"               ,rslink                        ,"retroshare link"                       ,"retroshare link to open (passed to running server)"   ,false)
            >> parameter('f',"rsfile"             ,rsfile                        ,"rsfile"                                ,"rscollection file to open (passed to running server)" ,false);
#ifdef RS_JSONAPI
    as      >> parameter('J', "jsonApiPort"       ,conf.jsonApiPort              ,"jsonApiPort"                           ,"Enable JSON API on the specified port"                ,false)
            >> parameter('P', "jsonApiBindAddress",conf.jsonApiBindAddress       ,"jsonApiBindAddress"                    ,"JSON API Bind Address "                               ,false);
#endif // ifdef RS_JSONAPI

#ifdef LOCALNET_TESTING
    as      >> parameter('R',"restrict-port" ,portRestrictions             ,"port1-port2","Apply port restriction "                   ,false);
#endif // ifdef LOCALNET_TESTING

#ifdef RS_AUTOLOGIN
    as      >> option('a',"auto-login"       ,conf.autoLogin      ,"AutoLogin + StartMinimised");
#endif // ifdef RS_AUTOLOGIN
    as      >> values<std::string>(std::back_inserter(links_and_files),"links and rscollection files")
            >> help('h',"help",QObject::tr("Display this help").toStdString().c_str());

    if(!as.isOk())
    {
        std::cerr << "Incorrect arguments." << std::endl;
        std::cerr << as.usage() << std::endl;
        return 0;
    }
    conf.logFileName       = QString::fromStdString(logfilename);
    conf.logLevel          = QString::fromStdString(loglevel);		      // these will be checked when used in RsApplication
    conf.guiStyle          = QString::fromStdString(guistyle);	      	  // these will be checked when used in RsApplication
    conf.guiStyleSheetFile = QString::fromUtf8(guistylesheetfile.c_str());// these will be checked when used in RsApplication

    if(as.helpRequested())
    {
        showHelp(as);
        return 0;
    }

    /* One local server per profile folder: links and a second start go to the
       RetroShare that runs on this folder, never to another copy or product. */
    RsApplication::setLocalServerName(conf.optBaseDir);

    // Look for parameters to be transmitted to running server

    if((!rslink.empty() || !rsfile.empty() || !links_and_files.empty() || !conf.opModeStr.empty()) && notifyRunningInstance())
    {
        QStringList args = externalArgs(rslink, rsfile, links_and_files);
        RsErr() << "Sending rscollection files, retroshare links and opmode parameters to the runnning retroshare server." ;

        if(!conf.opModeStr.empty()) { args.push_back("-o"); args.push_back(QString::fromStdString(conf.opModeStr)); }

        sendArgsToRunningInstance(args);
        return 0;
    }

#ifdef RS_SIMPLE_FIRST_START
    std::unique_ptr<LoginSplash> loginSplash;	// the simple interface shows no logo screen, and its profiles open fast
#else
    std::unique_ptr<LoginSplash> loginSplash(new LoginSplash(argv[0], language));
#endif

    // Now start RS login system

    /* Friends see "RetroShare <this version>" followed by " lib " and the
       libretroshare version (RsInit::sharedVersion()) */
    conf.appVersion = "RetroShare " + RsApplication::retroshareVersion().toStdString();

    conf.main_executable_path = applicationFilePath.toStdString();

    /* Hand QApplication our argv[0], and only that: RetroShare parses its own options above.
       With argc == 0 Qt has no application name and sets no WM_CLASS on X11 windows, so the
       window list of XFCE (libwnck) shows RetroShare as "Untitled application". */
    conf.argc = 1;
    conf.argv[0] = argv[0];

    int initResult = RsInit::InitRetroShare(conf);
    const QList<QUrl> openedDuringSplash = loginSplash ? loginSplash->opened() : QList<QUrl>();
    loginSplash.reset();

    if(initResult == RS_INIT_NO_KEYRING)	// happens when we already have accounts, but no pgp key. This is when switching to the openpgp-sdk version.
    {
        QApplication dummyApp (argc, argv); // needed for QMessageBox
        /* Translate into the desired language */

        if(!setLanguage(language))
            return 1;

        QMessageBox msgBox;
        msgBox.setText(QObject::tr("This version of RetroShare is using OpenPGP-SDK. As a side effect, it's not using the system shared PGP keyring, but has it's own keyring shared by all RetroShare instances. <br><br>You do not appear to have such a keyring, although PGP keys are mentioned by existing RetroShare accounts, probably because you just changed to this new version of the software."));
        msgBox.setInformativeText(QObject::tr("Choose between:<br><ul><li><b>Ok</b> to copy the existing keyring from gnupg (safest bet), or </li><li><b>Close without saving</b> to start fresh with an empty keyring (you will be asked to create a new PGP key to work with RetroShare, or import a previously saved pgp keypair). </li><li><b>Cancel</b> to quit and forge a keyring by yourself (needs some PGP skills)</li></ul>"));
        msgBox.setStandardButtons(QMessageBox::Ok | QMessageBox::Discard | QMessageBox::Cancel);
        msgBox.setDefaultButton(QMessageBox::Ok);
        msgBox.setWindowIcon(FilesDefs::getIconFromQtResourcePath(":/icons/logo_128.png"));

        int ret = msgBox.exec();

        if(ret == QMessageBox::Cancel)
            return 0 ;
        if(ret == QMessageBox::Ok)
        {
            if(!RsAccounts::CopyGnuPGKeyrings())
                return 0 ;

            initResult = RsInit::InitRetroShare(conf);

            displayWarningAboutDSAKeys() ;

        }
        else
            initResult = RS_INIT_OK ;
    }

    if (initResult < 0) {
        /* Error occured */
        QApplication dummyApp (argc, argv); // needed for QMessageBox
        /* Translate into the desired language */

        if(!setLanguage(language))
            return 1;

        displayWarningAboutDSAKeys();

        QMessageBox mb(QMessageBox::Critical, QObject::tr("RetroShare"), "", QMessageBox::Ok);
        mb.setWindowIcon(FilesDefs::getIconFromQtResourcePath(":/icons/logo_128.png"));

        switch (initResult)
        {
            case RS_INIT_AUTH_FAILED:
                std::cerr << "RsInit::InitRetroShare AuthGPG::InitAuth failed" << std::endl;
                mb.setText(QObject::tr("Initialization failed. Wrong or missing installation of PGP."));
                break;
            default:
                /* Unexpected return code */
                std::cerr << "RsInit::InitRetroShare unexpected return code " << initResult << std::endl;
                mb.setText(QObject::tr("An unexpected error occurred. Please report 'RsInit::InitRetroShare unexpected return code %1'.").arg(initResult));
                break;
        }
        mb.exec();
        return 1;
    }

    /* create global settings object
       path maybe wrong, when no profile exist
       in this case it can be use only for default values */
    RshareSettings::Create ();
    RsGUIEventManager::getInstance()->releaseEvents();

    if(LanguageSupport::isValidLanguageCode(QString::fromStdString(language)))
        conf.language = QString::fromStdString(language);

    /* Setup The GUI Stuff */
    //Rshare rshare(args, argc, argv,  QString::fromUtf8(RsAccounts::ConfigDirectory().c_str()));
    RsApplication rshare(conf);
    rshare.deliverArgs(externalArgs(rslink, rsfile, links_and_files));

    /* RsApplication has set the language: the one of -L when it is valid, else the one
       saved by the last used node, else the one of the system. Only an unknown -L is
       left to report. */
    if(!language.empty() && !setLanguage(language))
        return 1;

#ifdef __APPLE__
    macDisableAppNap();
#endif

    /* Start RetroShare */
    QString sDefaultGXSIdToCreate = "";

    for(const QUrl& url : openedDuringSplash)	// handled as if the system had asked now
        QCoreApplication::postEvent(&rshare, new QFileOpenEvent(url));

    std::unique_ptr<QSplashScreen> profileSplash;
    showProfileSplash(profileSplash, QCoreApplication::translate("SplashScreen", "Starting RetroShare"));
    switch (initResult) {
    case RS_INIT_OK:
        {
            /* Login Dialog */
            /* check for existing Certificate */
            bool genCert = false;
            std::list<RsPeerId> accountIds;

            // A profile made by the simple first start: its kept passphrase (no window), or its password in the
            // simple password window; the classic login window for any other profile.
            const int simpleLogin = SimpleUi::loginWithKeptPassphrase()? 1 : SimpleUi::loginWithPassword();
            if (simpleLogin < 0)
                return 1;
            if (simpleLogin > 0)
                ;
            else if (RsAccounts::GetAccountIds(accountIds) && (accountIds.size() > 0))
            {
                StartDialog sd;
                QTimer::singleShot(0, &sd, [&profileSplash]() { profileSplash.reset(); });	// once the dialog is on screen
                if (sd.exec() == QDialog::Rejected) {
                    return 1;
                }

                /* if we're logged in */
                genCert = sd.requestedNewCert();
            }
            else
            {
                genCert = true;
            }

#ifdef RS_SIMPLE_FIRST_START
            if (genCert && accountIds.empty())
            {
                // First start: a nickname, and the profile is made by itself (Tor, kept passphrase).
                SimpleWelcome sw;

                if (sw.exec() == QDialog::Accepted)
                    genCert = false;
                else if (!sw.wantsClassic())
                    return 1;
            }
#endif

            if (genCert)
            {
                GenCertDialog gd(false);
                QTimer::singleShot(0, &gd, [&profileSplash]() { profileSplash.reset(); });	// once the dialog is on screen

                /* Closed without making a profile: back to the login window
                   when there are profiles, else there is nothing left to do. */
                bool loggedIn = false;
                while (gd.exec () == QDialog::Rejected)
                {
                    StartDialog sd;
                    if (accountIds.empty() || sd.exec() == QDialog::Rejected)
                        return 1;

                    loggedIn = !sd.requestedNewCert();
                    if (loggedIn)
                        break;
                }

                if (!loggedIn)
                    sDefaultGXSIdToCreate = gd.getGXSNickname();
            }

            //splashScreen.show();
        }
        break;
    case RS_INIT_HAVE_ACCOUNT:
        {
            showProfileSplash(profileSplash, QCoreApplication::translate("SplashScreen", "Loading the profile"));

            RsPeerId preferredId;
            RsAccounts::GetPreferredAccountId(preferredId);

            // true: note auto-login is active
            if(!RsApplication::loadCertificate(preferredId, true))
            {
                RsErr() << "Retroshare auto-login startup failed." ;
                return 1;
            }
        }
        break;
    default:
        /* Unexpected return code */
        std::cerr << "RsInit::InitRetroShare unexpected return code " << initResult << std::endl;
        QMessageBox::warning(0, QObject::tr("RetroShare"), QObject::tr("An unexpected error occured. Please report 'RsInit::InitRetroShare unexpected return code %1'.").arg(initResult));
        return 1;
    }

    showProfileSplash(profileSplash, QCoreApplication::translate("SplashScreen", "Loading the profile"));

    /* recreate global settings object, now with correct path, specific to the selected node */
    RshareSettings::Create(true);
    SimpleUi::afterLogin();
    RsApplication::resetLanguageAndStyle();

    SoundManager::create();

    bool is_hidden_node = false;
    bool is_auto_tor = false ;
    bool is_first_time = false ;

    RsAccounts::getCurrentAccountOptions(is_hidden_node,is_auto_tor,is_first_time);

    if(is_auto_tor)
    {
        // Precedence: -t on the command line, then the path saved in the
        // settings, then RetroShare's own lookup (bundled tor first).
        QString saved_tor = Settings->getTorExecutablePath();

        if(!conf.userSuppliedTorExecutable.empty())
            RsTor::setTorExecutablePath(conf.userSuppliedTorExecutable);
        else if(!saved_tor.isEmpty())
        {
            if(QFileInfo(saved_tor).isFile())
                RsTor::setTorExecutablePath(saved_tor.toStdString());
            else
                RsWarn() << "Saved Tor executable " << saved_tor.toStdString() << " not found. Looking for another one." ;
        }

        // Now that we know the Tor service running, and we know the SSL id, we can make sure it provides a viable hidden service

        std::string account_directory = RsAccounts::AccountDirectory();
        std::string tor_hidden_service_dir = account_directory + "/hidden_service/" ;

        RsTor::setTorDataDirectory(account_directory + "/tor/");
        RsTor::setHiddenServiceDirectory(tor_hidden_service_dir);	// re-set it, because now it's changed to the specific location that is run

        RsDirUtil::checkCreateDirectory(std::string(tor_hidden_service_dir)) ;

        //RsTor::setupHiddenService();

        if(! RsTor::start() || RsTor::hasError())
        {
            askForTorExecutable(QMessageBox::Critical,QObject::tr("Cannot start Tor Manager!"),QObject::tr("Tor cannot be started on your system: \n\n")+QString::fromStdString(RsTor::errorMessage())) ;
            return 1 ;
        }

        // The simple interface (feature/simple-ui, its state in the settings group SimpleUi) shows its own Tor
        // window: no logo screen beside it.
        if(Settings->valueFromGroup("SimpleUi", "Active", false).toBool())
            profileSplash.reset();

        {
            TorControlDialog tcd;
            QString error_msg ;

            // The simple interface shows its own start window, nothing of the classic one.
            if(SimpleUi::chosen())
                SimpleUi::showStart(false, nullptr);	// already there after the simple login
            else
                tcd.show();

            while(tcd.checkForTor(error_msg) != TorControlDialog::TOR_STATUS_OK || tcd.checkForHiddenService() != TorControlDialog::HIDDEN_SERVICE_STATUS_OK)	// runs until some status is reached: either tor works, or it fails.
            {
                QCoreApplication::processEvents();
                rstime::rs_usleep(0.2*1000*1000) ;

                if(!error_msg.isNull())
                {
                    tcd.hide();
                    askForTorExecutable(QMessageBox::Critical,QObject::tr("Cannot start Tor"),QObject::tr("Sorry but Tor cannot be started on your system!\n\nThe error reported is:\"")+error_msg+"\"") ;
                    return 1;
                }
            }

            tcd.hide();
            SimpleUi::torReady();

            // Tor works for now, but the Tor network may already condemn it.
            std::string version_warning = RsTor::torVersionWarning();
            // The simple interface (feature/simple-ui, its state in the settings group SimpleUi) shows no window
            // of the classic one: the warning goes to the log there.
            if(!version_warning.empty() && Settings->valueFromGroup("SimpleUi", "Active", false).toBool())
                RsWarn() << "Tor: " << version_warning;
            else if(!version_warning.empty())
                askForTorExecutable(QMessageBox::Warning,QObject::tr("Your Tor is outdated"),QString::fromStdString(version_warning)) ;

            if(tcd.checkForHiddenService() != TorControlDialog::HIDDEN_SERVICE_STATUS_OK)
            {
                QMessageBox::critical(NULL,QObject::tr("Cannot start a hidden tor service!"),QObject::tr("It was not possible to start a hidden service.")) ;
                return 1 ;
            }
        }
    }

    // Before StartupRetroShare(), which opens the GXS databases.
    if(RsInit::isGxsDatabaseCompactionRequested())
        compactGxsDatabasesWithProgress();

    QSplashScreen splashScreen(FilesDefs::getPixmapFromQtResourcePath(":/images/logo/logo_splash.png")/* , Qt::WindowStaysOnTopHint*/);

    // The simple interface has its own start window.
#ifdef RS_SIMPLE_FIRST_START
    const bool noLogo = Settings->valueFromGroup("SimpleUi", "Active", false).toBool();
#else
    const bool noLogo = false;
#endif
    if(!noLogo)
    {
        splashScreen.show();
        showSplashText(splashScreen, rshare.translate("SplashScreen", "Loading the configuration"));
    }

    std::unique_ptr<StartupProgress> startupProgress(new StartupProgress(splashScreen));
    profileSplash.reset();

    QCoreApplication::processEvents();

    /* stop Retroshare if startup fails */
    if (!(SimpleUi::chosen() ? SimpleUi::startLibrary() : RsControl::instance()->StartupRetroShare() != 0))
    {
        std::cerr << "libretroshare failed to startup!" << std::endl;
        return 1;
    }
    startupProgress.reset();

    if(is_auto_tor)
    {
        // Tor works with viable hidden service. Let's use it!

        std::string service_id ;
        std::string onion_address ;
        uint16_t service_port ;
        uint16_t service_target_port ;
        uint16_t proxy_server_port ;
        std::string service_target_address ;
        std::string proxy_server_address ;

        RsTor::getHiddenServiceInfo(service_id,onion_address,service_port,service_target_address,service_target_port);
        RsTor::getProxyServerInfo(proxy_server_address,proxy_server_port) ;

        std::cerr << "Got hidden service info: " << std::endl;
        std::cerr << "  onion address  : " << onion_address << std::endl;
        std::cerr << "  service_id     : " << service_id << std::endl;
        std::cerr << "  service port   : " << service_port << std::endl;
        std::cerr << "  target port    : " << service_target_port << std::endl;
        std::cerr << "  target address : " << service_target_address << std::endl;

        std::cerr << "Setting proxy server to " << service_target_address << ":" << service_target_port << std::endl;

        rsPeers->setLocalAddress(rsPeers->getOwnId(), service_target_address, service_target_port);
        rsPeers->setHiddenNode(rsPeers->getOwnId(), onion_address, service_port);
        rsPeers->setProxyServer(RS_HIDDEN_TYPE_TOR, proxy_server_address,proxy_server_port) ;
    }

    RsApplication::initPlugins();

    if(!noLogo)
        showSplashText(splashScreen, rshare.translate("SplashScreen", "Creating the interface"));
    QCoreApplication::processEvents();	// forces splashscreen to show up

    RsharePeerSettings::Create();

    Emoticons::load();
    AvatarDialog::load();

    if (Settings->value(QString::fromUtf8("FirstRun"), true).toBool()) {
        Settings->setValue(QString::fromUtf8("FirstRun"), false);

        SoundManager::initDefault();

// This is now disabled - as it doesn't add very much.
// Need to make sure that defaults are sensible!
#ifdef ENABLE_QUICKSTART_WIZARD
        splashScreen.hide();

        QuickStartWizard qstartWizard;
        qstartWizard.exec();
#endif

    }

    MainWindow *w = MainWindow::Create ();

    // The longest shutdowns seen take 80 s.
    QObject::connect(&rshare, &QCoreApplication::aboutToQuit, []() { limitQuitTime(std::chrono::seconds(120)); });

    if (!sDefaultGXSIdToCreate.isEmpty()) {
        RsIdentityParameters params;
        params.nickname = sDefaultGXSIdToCreate.toUtf8().constData();
        params.isPgpLinked = true;
        params.mImage.clear();
        uint32_t token = 0;
        rsIdentity->createIdentity(token, params);
    }
    // I'm using a signal to transfer the hashing info to the mainwindow, because Qt schedules signals properly to
    // avoid clashes between infos from threads.
    //

    qRegisterMetaType<RsPeerId>("RsPeerId") ;
#ifdef DEBUG
    std::cerr << "connecting signals and slots" << std::endl ;
#endif
//    QObject::connect(notify,SIGNAL(deferredSignatureHandlingRequested()),notify,SLOT(handleSignatureEvent()),Qt::QueuedConnection) ;
//    QObject::connect(notify,SIGNAL(chatLobbyTimeShift(int)),notify,SLOT(handleChatLobbyTimeShift(int)),Qt::QueuedConnection) ;
//    QObject::connect(notify,SIGNAL(diskFull(int,int))						,w                   		,SLOT(displayDiskSpaceWarning(int,int))) ;
//    QObject::connect(notify,SIGNAL(filesPostModChanged(bool))         ,w                         ,SLOT(postModDirectories(bool)) ,Qt::QueuedConnection        ) ;
//    QObject::connect(notify,SIGNAL(transfersChanged())                ,w->transfersDialog  		,SLOT(insertTransfers()                )) ;
//    QObject::connect(notify,SIGNAL(publicChatChanged(int))            ,w->friendsDialog      		,SLOT(publicChatChanged(int)           ));
//    QObject::connect(notify,SIGNAL(neighboursChanged())               ,w->friendsDialog->networkDialog    		,SLOT(securedUpdateDisplay())) ;

//    QObject::connect(notify,SIGNAL(chatStatusChanged(const QString&,const QString&,bool)),w->friendsDialog,SLOT(updatePeerStatusString(const QString&,const QString&,bool)));
//    QObject::connect(notify,SIGNAL(ownStatusMessageChanged()),w->friendsDialog,SLOT(loadmypersonalstatus()));

//	QObject::connect(notify,SIGNAL(logInfoChanged(const QString&))		,w->friendsDialog->networkDialog,SLOT(setLogInfo(QString))) ;
//  QObject::connect(notify,SIGNAL(discInfoChanged())						,w->friendsDialog->networkView,SLOT(update()),Qt::QueuedConnection) ;
//  QObject::connect(notify,SIGNAL(errorOccurred(int,int,const QString&)),w,SLOT(displayErrorMessage(int,int,const QString&))) ;

    w->installGroupChatNotifier();

    /* Links and collection files: those this process was started with, when no
     * RetroShare was running, and those received since (login dialog, start). */
    rshare.startArgsDelivery();

    /* only show window, if not startMinimized */
    if (SimpleUi::chosen())
    {
        // The simple interface was on when RetroShare stopped: nothing of the classic one shows.
        splashScreen.close();
        SimpleUi::enter();
    }
    else if (RsInit::getStartMinimised() || Settings->getStartMinimized())
    {
        splashScreen.close();
    } else {
        w->show();
        new SplashCloser(splashScreen, w);	// the splash screen stays until the main window is drawn
    }

    /* Keep the retroshare:// links clicked outside RetroShare if the user wants them
     * here. Asynchronous: does not delay the start. */
    UrlSchemeHandler::renewAtStartup();

    /* Startup a Timer to keep the gui's updated */
    //QTimer *timer = new QTimer(w);
    //timer -> connect(timer, SIGNAL(timeout()), notify, SLOT(UpdateGUI()));
    //timer->start(1000);
    //notify->enable() ;	// enable notification system after GUI creation, to avoid data races in Qt.

    // Read webui params in settings. We cannot save them to some webui.cfg because cfg needs the node id and
    // jsonapi is started before node ID selection in retroshare-service.

#ifdef RS_JSONAPI
    /* A JSON API client asking RetroShare to quit (/rsControl/rsGlobalShutDown)
     * leaves the event loop, so the shutdown below runs once, on this thread.
     * exit() and not quit(): with Qt 6 quit() asks every window to close first
     * and gives up when one refuses, which the main window does.
     * The modal dialogs are closed first, as cancelled: exit() ends the event
     * loops of Qt, not the loop of a native dialog (a file dialog on Windows),
     * which would keep the GUI thread, and the shutdown, until the user closes
     * it. done() and not reject(): some dialogs ask before they are rejected.
     * The log line gives the time the request waited for the GUI thread: a
     * frozen GUI thread holds it, and the stop happens when the thread is back. */
    RsControl::instance()->setShutdownRequestHandler([]()
    {
        const auto requested = std::chrono::steady_clock::now();
        RsQThreadUtils::postToObject([requested]()
        {
            QList<QPointer<QDialog> > dialogs;
            foreach (QWidget *widget, QApplication::topLevelWidgets())
                if (QDialog *dialog = qobject_cast<QDialog*>(widget))
                    if (dialog->isVisible() && dialog->isModal())
                        dialogs.append(dialog);

            RsInfo() << "shutdown: request handled on the GUI thread "
                     << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - requested).count()
                     << " ms after it came, " << dialogs.size() << " modal dialog(s) to close";

            foreach (const QPointer<QDialog> &dialog, dialogs)
                if (dialog)
                    dialog->done(QDialog::Rejected);

            qApp->exit(0);
        });
    });

#ifdef RS_WEBUI
    conf.enableWebUI = Settings->getWebinterfaceEnabled();

    if(!Settings->getWebinterfaceFilesDirectory().isNull())
        rsWebUi->setHtmlFilesDirectory(Settings->getWebinterfaceFilesDirectory().toStdString());
#endif
    /* Without -J on the command line, the JSON API page decides whether the
     * JSON API starts, and on which port and address. */
    bool startJsonApi = true;
    if(conf.jsonApiPort < 1024)
    {
        startJsonApi = Settings->getJsonApiEnabled();
        conf.jsonApiPort = Settings->getJsonApiPort();
        conf.jsonApiBindAddress = Settings->getJsonApiListenAddress().toStdString();
    }
    RsInit::startupWebServices(conf, startJsonApi);
#endif

    /* dive into the endless loop */
    int ti = rshare.exec();
    RsInfo() << "shutdown: GUI event loop left, destroying the main window";
    GuiShutdownStep windowStep;
    delete w ;
    RsInfo() << "shutdown: main window destroyed in " << windowStep.elapsed();

#ifdef RS_JSONAPI
    JsonApiPage::checkShutdownJsonApi();
#endif // RS_JSONAPI

    /* cleanup */
    ChatDialog::cleanupChat();
#ifdef RS_ENABLE_GXS
    RsGxsUpdateBroadcast::cleanup();
#endif

    if (is_auto_tor) {
        RsTor::stop();
    }

    RsControl::instance()->rsGlobalShutDown();
    RsInfo() << "shutdown: library stopped, leaving main()";

    {
        GuiShutdownStep s;
        delete(soundManager);
        soundManager = NULL;
        RsInfo() << "shutdown: sound manager deleted in " << s.elapsed();
    }

    {
        GuiShutdownStep s;
        Settings->sync();
        RsInfo() << "shutdown: GUI settings written in " << s.elapsed();
    }
    {
        GuiShutdownStep s;
        delete(Settings);
        RsInfo() << "shutdown: GUI settings object deleted in " << s.elapsed();
    }

    /* What follows the return: the local objects of main(), the RsApplication
     * (QApplication) above all, are destroyed, then exit() runs the handlers
     * registered with atexit() last first. This one is registered last, so it
     * runs first, right after those local objects. The static objects and the
     * unloading of the DLLs come after it and are not timed. */
    sGuiReturnStep = GuiShutdownStep();
    std::atexit([]()
    {
        RsInfo() << "shutdown: main() returned, its local objects (RsApplication) destroyed in "
                 << sGuiReturnStep.elapsed() << "; process exit continues";
    });

    return ti ;
}
