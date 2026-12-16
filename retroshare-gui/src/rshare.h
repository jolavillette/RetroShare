/*******************************************************************************
 * rshare.h                                                                    *
 *                                                                             *
 * Copyright (c) 2006  Crypton                 <retroshare.project@gmail.com>  *
 * Copyright (c) 2006, Matt Edman, Justin Hipple                               *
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

#ifndef _RSHARE_H
#define _RSHARE_H

#if defined(Q_OS_WIN)
#include <windows.h>
#include "util/retroshareWin32.h"
#endif

#include <QApplication>
#include <QKeySequence>
#include <QLocalServer>
#include <QLocalSocket>
#include <QMap>
#include <QString>

#include "util/log.h"

#include "retroshare/rstypes.h"
#include "retroshare/rsinit.h"

/** Pointer to this RetroShare application instance. */
#define rApp  (static_cast<RsApplication *>(qApp))

#define rDebug(fmt)   (rApp->log(Log::Debug, (fmt)))
#define rInfo(fmt)    (rApp->log(Log::Info, (fmt)))
#define rNotice(fmt)  (rApp->log(Log::Notice, (fmt)))
#define rWarn(fmt)    (rApp->log(Log::Warn, (fmt)))
#define rError(fmt)   (rApp->log(Log::Error, (fmt)))

struct RsGUIConfigOptions: public RsConfigOptions
{
    RsGUIConfigOptions()
        : optResetParams(false), logLevel("Off"), argc(0)
    { argv[0] = argv[1] = nullptr; }

    bool optResetParams;		// reset all GUI parameters

    QString dateformat;         // The format for dates in feed items etc.
    QString language;           // The current language.

    QString logFileName;		// output filename for log
    QString logLevel;			// severity threshold for log output

    QString guiStyle;           // CSS Style for the GUI
    QString guiStyleSheetFile;  // CSS Style for the GUI

    int argc ;					// stores argc parameter. Only used by the creator of QApplication
    char *argv[2] ;				// argv[0] and a null terminator. Only used by the creator of QApplication
};

class RsApplication : public QApplication
{
  Q_OBJECT

public:
  /** Constructor. */
  RsApplication(const RsGUIConfigOptions& conf);
  /** Destructor. */
  ~RsApplication();

  /** Version of the GUI: the number of commits since the last version tag and
   * the commit, for example "2190-g6b1b684d1". The tag itself is not shown. */
  static QString retroshareVersion(bool=true);
  /** Version of libretroshare, in the same form */
  static QString libretroshareVersion();
  /** Day of the build as YYYYMMDD */
  static QString buildDate();
  /** The three lines that name a build: "RetroShare Build <day>",
   * "UI <version>" and "libretroshare <version>" */
  static QStringList buildDescription();

  /** Sets the current language. */
  static bool setLanguage(QString languageCode = QString());
  /** Sets the current locale. */
  static bool setLocale(QString languageCode = QString());
  /** Get custom date format (defaultlongformat) */
  static QString customDateFormat();

  /** Sets the current GUI style. */
  static bool setStyle(QString styleKey = QString());
  /** Sets the current GUI stylesheet. */
  static bool setSheet(QString sheet = QString());
  /** Loads stylesheet from external file **/
  static void loadStyleSheet(const QString &sheetName);
  /** get list of available stylesheets **/
  static void getAvailableStyleSheets(QMap<QString, QString> &styleSheets);
  /** Recalculates matching stylesheet for widget **/
  static void refreshStyleSheet(QWidget *widget, bool processChildren);
  /** Tells the user why loading a node failed, as loadCertificate() does;
   *  true for RsInit::OK. For a load made off the GUI thread: call it on it. */
  static bool reportLoadCertificateStatus(RsInit::LoadCertificateStatus status, const std::string& lockFile);
  /** Load certificate */
  static bool loadCertificate(const RsPeerId &accountId, bool autoLogin);
  enum SendResult
  {
    SEND_DONE,           // the running RetroShare has the arguments
    SEND_NOBODY,         // no RetroShare listens
    SEND_NOT_UNDERSTOOD, // it closed the connection: an earlier version
    SEND_NO_ANSWER       // it did not answer in time
  };
  /** Sends arguments to the running RetroShare and waits for its answer. */
  static SendResult sendArgs(const QStringList& args, int timeout_ms);
  /** Start or Stop Local server to get new arguments depends setting */
  static bool updateLocalServer();
  /**
   * Names the local server after the profile folder (the --base-dir given,
   * or the default one when empty). Call it before any other use of the local
   * server: a second start, or a link handed to a new process, then reaches
   * the RetroShare that runs on the same folder, not another copy.
   */
  static void setLocalServerName(const std::string& baseDir);
  /** The name of the local server, also the key of its shared memory. */
  static QString localServerName();

  /**
   * Update Language, Style and StyleSheet.
   * First args are cheked for a style then the settings.
   */
  static void resetLanguageAndStyle();

  /** Initialize plugins. */
  static void initPlugins();

  /** Returns the current GUI style. */
  static QString style() { return options.guiStyle; }
  /** The platform's own style, read at start before RetroShare sets one and a style sheet wraps it: the style in
   * use when the saved one does not exist in this Qt. */
  static QString defaultStyle() { return mDefaultStyle; }
  /** Returns the current GUI stylesheet. */
  static QString stylesheet() { return options.guiStyleSheetFile; }
  /** Returns the current language. */
  static QString language() { return options.language; }

  /** Sets/Returns the operating mode. */
  static void setOpMode(const QString& op ) { options.opModeStr = op.toStdString(); }
  static QString opmode() { return QString::fromStdString(options.opModeStr); }

  /** Hands over arguments received from the operating system (retroshare links,
   * collection files) with newArgsReceived(), or keeps them until
   * startArgsDelivery() is called. */
  void deliverArgs(const QStringList& args);
  /** The main window is ready: hands over the arguments kept so far, from the
   * event loop, then the next ones at once. */
  void startArgsDelivery();

  /** Returns Rshare's application startup time. */
  static QDateTime startupTime();

  /** Writes <b>msg</b> with severity <b>level</b> to RetroShare's log. */
  static Log::LogMessage log(Log::LogLevel level, QString msg);
  
  /** Creates Rshare's data directory, if it doesn't already exist. */
  static bool setConfigDirectory(const QString &dir);
  
  /** Enters the main event loop and waits until exit() is called. The signal
  * running() will be emitted when the event loop has started. */
  static int run();
  
  /** Creates and binds a shortcut such that when <b>key</b> is pressed in
  * <b>sender</b>'s context, <b>receiver</b>'s <b>slot</b> will be called. */
  static void createShortcut(const QKeySequence &key, QWidget *sender,
                             QWidget *receiver, const char *slot);

  /** Get available geometry of primary screen */
  static QRect availablePrimaryScreenGeometry();
  /** Get geometry of primary screen */
  static QRect primaryScreenGeometry();

#ifdef __APPLE__
  /**To process event from Mac system */
  bool event(QEvent *);
#endif

signals:
  /** Emitted when the application is running and the main event loop has
   * started. */ 
  void running();
  /** Signals that the application needs to shutdown now. */
  void shutdown();
  /** Global blink timer */
  void blink(bool on);
  /** Global timer every second */
  void secondTick();
  /** Global timer every minute */
  void minuteTick();
  /** Emitted when other process is connected */
  void newArgsReceived(QStringList args);

private slots:
  /** Called when the application's main event loop has started. This method
   * will emit the running() signal to indicate that the application's event
   * loop is running. */
  void onEventLoopStarted();
  void blinkTimer();
  /**
   * @brief Called when accept new connection from new instance.
   */
  void slotConnectionEstablished();

private:
  /** Calls updateLocalServer() again in one minute. */
  static void scheduleLocalServerRetry();
  /** customize the date format (defaultlongformat) */
  static void customizeDateFormat();

#ifdef TO_REMOVE
  /** Returns true if the specified arguments wants a value. */
  static bool argNeedsValue(const QString &argName);
#endif

  bool mArgsDelivery = false;          // the main window is ready to receive arguments
  QList<QStringList> mPendingArgs;     // arguments received before that
  static QDateTime mStartupTime;       // startup time
  bool mBlink;
  static QLocalServer* localServer;
  static QString _localServerName;
  static RsGUIConfigOptions options;
  static QString mDefaultStyle;
  static Log log_output;

  /** Takes the arguments that another process wrote on the connection, once. */
  void readArgs(QLocalSocket *socket);
  /** Takes the arguments that an earlier version leaves in shared memory. */
  void readSharedArgs();
  /** Hands over arguments sent by another process. */
  void argsReceived(QStringList args);
  static bool decodeArgs(QIODevice *device, QStringList& args);
};

#endif
