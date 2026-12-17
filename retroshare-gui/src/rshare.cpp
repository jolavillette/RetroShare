/*******************************************************************************
 * retroshare-gui/src/: main.cpp                                               *
 *                                                                             *
 * libretroshare: retroshare core library                                      *
 *                                                                             *
 * Copyright 2006-2007 by Crypton <retroshare@lunamutt.com>                    *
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

#include <QBuffer>
#include <QDateTime>
#include <QDir>
#include <QFileOpenEvent>
#include <QLocale>
#include <QLocalSocket>
#include <QRegularExpression>
#include <QSharedMemory>
#include <QShortcut>
#include <QString>
#include <QStyle>
#include <QStyleFactory>
#include <QTextStream>
#include <QTimer>
#include <QScreen>
#ifdef __APPLE__
#include <QUrl>
#endif

#include <iostream>
#include <stdlib.h>
#include <cmath>

#include <QAbstractButton>
#include <QHash>
#include <QIconEngine>
#include <QImage>
#include <QPainter>
#include <QPixmapCache>

#include "gui/common/FilesDefs.h"
#include <gui/common/rshtml.h>
#include <gui/common/vmessagebox.h>
#include <gui/gxs/GxsIdDetails.h>
#include <gui/settings/rsharesettings.h>
#include <lang/languagesupport.h>
#include <util/stringutil.h>

#include <util/argstream.h>
#include <retroshare/rsinit.h>
#include "rsguiversion.h"
#include <retroshare/rsplugin.h>

#include "rshare.h"

#ifdef __APPLE__
QStringList RsApplication::_links;           /**< List of links passed by arguments. */
QStringList RsApplication::_files;           /**< List of files passed by arguments. */
#endif

Log RsApplication::log_output;                     /**< Logs debugging messages to file or stdout. */
RsGUIConfigOptions RsApplication::options;
QDateTime          RsApplication::mStartupTime;
QLocalServer*      RsApplication::localServer;

/** Catches debugging messages from Qt and sends them to RetroShare's logs. If Qt
 * emits a QtFatalMsg, we will write the message to the log and then abort().
 */
#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
void qt_msg_handler(QtMsgType type, const QMessageLogContext &, const QString &msg)
#else
void qt_msg_handler(QtMsgType type, const char *msg)
#endif
{
  switch (type) {
    case QtDebugMsg:
      rDebug(QString("QtDebugMsg: %1").arg(msg));
      break;
    case QtWarningMsg:
      rNotice(QString("QtWarningMsg: %1").arg(msg));
      break;
    case QtCriticalMsg:
      rWarn(QString("QtCriticalMsg: %1").arg(msg));
      break;
    case QtFatalMsg:
      rError(QString("QtFatalMsg: %1").arg(msg));
      break;
#if QT_VERSION >= QT_VERSION_CHECK (5, 5, 0)
    case QtInfoMsg:
      break;
#endif
  }
  if (type == QtFatalMsg) {
    rError("Fatal Qt error. Aborting.");
    abort();
  }
}

/** Constructor. Parses the command-line arguments, resets RsApplication's
 * configuration (if requested), and sets up the GUI style and language
 * translation.
 * the const_cast below is truely horrible, but it allows to hide these unused argc/argv
 * when initing RsApplication
 */

RsApplication::RsApplication(const RsGUIConfigOptions& conf)
: QApplication(const_cast<RsGUIConfigOptions*>(&conf)->argc,const_cast<RsGUIConfigOptions*>(&conf)->argv)
{
    mStartupTime = QDateTime::currentDateTime();
    localServer = NULL;
    options = conf;

    // So we start a Local Server to listen for connections from new process
    localServer= new QLocalServer();
    QObject::connect(localServer, SIGNAL(newConnection()), this, SLOT(slotConnectionEstablished()));
    updateLocalServer();

    // clear out any old arguments (race condition?)
    QSharedMemory newArgs;
    newArgs.setKey(QString(TARGET) + "_newArgs");
    if(newArgs.attach(QSharedMemory::ReadWrite))
        newArgs.detach();

#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
    qInstallMessageHandler(qt_msg_handler);
#else
    qInstallMsgHandler(qt_msg_handler);
#endif

#ifndef __APPLE__

    /* set default window icon */
    setWindowIcon(FilesDefs::getIconFromQtResourcePath(":/icons/logo_128.png"));

#endif

    mBlink = true;
    QTimer *timer = new QTimer(this);
    timer->setInterval(500);
    connect(timer, SIGNAL(timeout()), this, SLOT(blinkTimer()));
    timer->start();

    timer = new QTimer(this);
    timer->setInterval(60000);
    connect(timer, SIGNAL(timeout()), this, SIGNAL(minuteTick()));
    timer->start();

    /* Check if we're supposed to reset our config before proceeding. */
    if (options.optResetParams)
    {
        RsInfo() << "Resetting Retroshare config parameters, as requested (option -R)";
        Settings->reset();
    }

    /* Handle the -loglevel and -logfile options. */
    if (options.logLevel != "Off")
    {
        if (!options.logFileName.isNull())
            log_output.open(options.logFileName);
        else
            log_output.open(stdout);

        log_output.setLogLevel(Log::stringToLogLevel(options.logLevel));
    }

    /** Initialize support for language translations. */
    //LanguageSupport::initialize();

    resetLanguageAndStyle();

    /* Switch off auto shutdown */
    setQuitOnLastWindowClosed ( false );

    /* Initialize GxsIdDetails */
    GxsIdDetails::initialize();
}

/** Destructor */
RsApplication::~RsApplication()
{
	/* Cleanup GxsIdDetails */
	GxsIdDetails::cleanup();
	if (localServer)
	{
		localServer->close();
		delete localServer;
	}
}

/**
 * @brief Executed when new instance connect command is sent to LocalServer
 */
void RsApplication::slotConnectionEstablished()
{
	QSharedMemory newArgs;
	newArgs.setKey(QString(TARGET) + "_newArgs");

	QLocalSocket *socket = localServer->nextPendingConnection();

	if (!newArgs.attach())
	{
		/* this is not an error. It just means we were notified to check
		   newArgs, but none had been set yet.
		   TODO: implement separate ping/take messages
           std::cerr << "(EE) RsApplication::slotConnectionEstablished() Unable to attach to shared memory segment."
		   << newArgs.errorString().toStdString() << std::endl;
		   */
		socket->close();
		delete socket;
		return;
	}

	socket->close();
	delete socket;

    if(newArgs.error())
    {
        RsErr() << "Something when wrong in receiving arguments from operating system: " << newArgs.errorString().toStdString() ;
        return ;
    }
    QBuffer buffer;
    QDataStream in(&buffer);
    QStringList args;

    newArgs.lock();
    buffer.setData((char*)newArgs.constData(), newArgs.size());
    buffer.open(QBuffer::ReadOnly);
    in >> args;
    newArgs.unlock();
    newArgs.detach();

    emit newArgsReceived(args);
    while (!args.empty())
    {
        std::cerr << "RsApplication::slotConnectionEstablished args:" << QString(args.takeFirst()).toStdString() << std::endl;
    }
}

/* The GUI reports its OWN version here (RS_GUI_VERSION, injected from the
 * super-project git describe), independent from libretroshare. libretroshare's
 * version is obtained separately through RsInit::libRetroShareVersion(). */
QString RsApplication::retroshareVersion(bool) { return RS_GUI_HUMAN_READABLE_VERSION; }

/** Enters the main event loop and waits until exit() is called. The signal
 * running() will be emitted when the event loop has started. */
int
RsApplication::run()
{
  QTimer::singleShot(0, rApp, SLOT(onEventLoopStarted()));
  return rApp->exec();
}

QDateTime RsApplication::startupTime()
{
  return mStartupTime;
}

/** Called when the application's main event loop has started. This method
 * will emit the running() signal to indicate that the application's event
 * loop is running. */
void
RsApplication::onEventLoopStarted()
{
  emit running();
}

/* Icons on the Standard_Dark style sheet.
 *
 * The sheet draws buttons on #455364 (#54687A hovered, lighter when checked),
 * and the program's icons are flat pictures in one colour made for
 * light buttons (#039BD5 blue, #878A8C grey, #00B400 green): 2.3:1 to 2.8:1
 * there, under the 3:1 an icon needs to be seen. While that sheet is in force,
 * the icon of a button is drawn lighter: an icon in one colour darker than a
 * given luminance is mixed with white until it reaches it, which gives 3:1 or
 * more on the normal, hovered and checked buttons. Pictures (no transparent
 * margin, or several colours), icons light enough and disabled icons are drawn
 * as they are.
 *
 * Each button's icon is wrapped in an engine that does it when the button is
 * painted: that reaches the icons of the .ui files, those set by the code and
 * those of the actions shown as buttons, also when they change later. */

static bool sDarkSheetIcons = false;

static const char DARK_SHEET_ICON_KEY[] = "rsDarkSheetIconKey";

// Luminance an icon reaches: 3:1 on #54687A (hovered), 4.2:1 on #455364.
static const qreal DARK_SHEET_ICON_LUMINANCE = 0.52;
// The same for a checked button's icon: 3:1 on #60798B.
static const qreal DARK_SHEET_CHECKED_ICON_LUMINANCE = 0.66;

// Relative luminance of a colour (WCAG 2)
static qreal relativeLuminance(QRgb rgb)
{
    auto linear = [](int channel) {
        const qreal value = channel / 255.0;
        return value <= 0.04045 ? value / 12.92 : std::pow((value + 0.055) / 1.055, 2.4);
    };
    return 0.2126 * linear(qRed(rgb)) + 0.7152 * linear(qGreen(rgb)) + 0.0722 * linear(qBlue(rgb));
}

static QRgb mixWithWhite(QRgb rgb, qreal part)
{
    auto mix = [part](int channel) { return qRound(channel + (255 - channel) * part); };
    return qRgba(mix(qRed(rgb)), mix(qGreen(rgb)), mix(qBlue(rgb)), qAlpha(rgb));
}

/* The icon made light enough for the dark sheet (its colour mixed with white up
 * to the luminance given), or a null image when it is drawn as it is: a picture
 * with no transparent margin (a photo, a colour swatch), one whose opaque pixels
 * are not of one colour, or one light enough already. */
static QImage darkSheetIconImage(const QImage &source, qreal luminance)
{
    if (source.width() < 4 || source.height() < 4)
        return QImage();

    QImage image = source.convertToFormat(QImage::Format_ARGB32);
    const int width = image.width();
    const int height = image.height();

    int transparent = 0;
    int opaque = 0;
    QHash<QRgb, int> colours;
    for (int y = 0; y < height; ++y) {
        const QRgb *line = reinterpret_cast<const QRgb *>(image.constScanLine(y));
        for (int x = 0; x < width; ++x) {
            const int alpha = qAlpha(line[x]);
            if (alpha < 32) {
                ++transparent;
            } else if (alpha >= 160) {
                ++opaque;
                ++colours[line[x] | 0xff000000];
            }
        }
    }
    if (transparent * 10 < width * height || opaque < 8)
        return QImage();

    // The icon's colour: the most frequent one; 80 % of the opaque pixels at least are that colour or close to it.
    QRgb ink = 0;
    int inkCount = 0;
    for (auto it = colours.cbegin(); it != colours.cend(); ++it) {
        if (it.value() > inkCount) {
            ink = it.key();
            inkCount = it.value();
        }
    }
    int close = 0;
    for (auto it = colours.cbegin(); it != colours.cend(); ++it) {
        const QRgb c = it.key();
        if (qAbs(qRed(c) - qRed(ink)) <= 40 && qAbs(qGreen(c) - qGreen(ink)) <= 40 && qAbs(qBlue(c) - qBlue(ink)) <= 40)
            close += it.value();
    }
    if (close * 5 < opaque * 4 || relativeLuminance(ink) >= luminance)
        return QImage();

    // The part of white that brings the icon's colour to the luminance wanted
    qreal low = 0.0;
    qreal high = 1.0;
    for (int i = 0; i < 16; ++i) {
        const qreal middle = (low + high) / 2;
        if (relativeLuminance(mixWithWhite(ink, middle)) < luminance)
            low = middle;
        else
            high = middle;
    }

    for (int y = 0; y < height; ++y) {
        QRgb *line = reinterpret_cast<QRgb *>(image.scanLine(y));
        for (int x = 0; x < width; ++x) {
            if (qAlpha(line[x]) > 0)
                line[x] = mixWithWhite(line[x], high);
        }
    }
    return image;
}

/* An icon drawn as the icon it wraps, lighter on the dark sheet (see above). */
class DarkSheetIconEngine : public QIconEngine
{
public:
    explicit DarkSheetIconEngine(const QIcon &icon) : mIcon(icon) {}

    QIconEngine *clone() const override { return new DarkSheetIconEngine(mIcon); }
    QString key() const override { return QStringLiteral("RsDarkSheetIconEngine"); }

    QSize actualSize(const QSize &size, QIcon::Mode mode, QIcon::State state) override
    {
        return mIcon.actualSize(size, mode, state);
    }

    QPixmap pixmap(const QSize &size, QIcon::Mode mode, QIcon::State state) override
    {
        return iconPixmap(size, mode, state, 1.0);
    }

    void paint(QPainter *painter, const QRect &rect, QIcon::Mode mode, QIcon::State state) override
    {
        const qreal scale = painter->device() ? painter->device()->devicePixelRatioF() : 1.0;
        QPixmap pm = iconPixmap(rect.size() * scale, mode, state, scale);
        if (pm.isNull())
            return;

        pm.setDevicePixelRatio(scale);
        const QSize shown = pm.size() / scale;
        painter->drawPixmap(QRect(rect.x() + (rect.width() - shown.width()) / 2,
                                  rect.y() + (rect.height() - shown.height()) / 2,
                                  shown.width(), shown.height()), pm);
    }

#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
    QPixmap scaledPixmap(const QSize &size, QIcon::Mode mode, QIcon::State state, qreal scale) override
    {
        return iconPixmap(size, mode, state, scale);
    }

    QList<QSize> availableSizes(QIcon::Mode mode, QIcon::State state) override
    {
        return mIcon.availableSizes(mode, state);
    }

    QString iconName() override { return mIcon.name(); }
    bool isNull() override { return mIcon.isNull(); }
#else
    QList<QSize> availableSizes(QIcon::Mode mode, QIcon::State state) const override
    {
        return mIcon.availableSizes(mode, state);
    }

    QString iconName() const override { return mIcon.name(); }

    void virtual_hook(int id, void *data) override
    {
        switch (id) {
        case QIconEngine::ScaledPixmapHook: {
            QIconEngine::ScaledPixmapArgument *arg = static_cast<QIconEngine::ScaledPixmapArgument *>(data);
            arg->pixmap = iconPixmap(arg->size, arg->mode, arg->state, arg->scale);
            break;
        }
        case QIconEngine::IsNullHook:
            *static_cast<bool *>(data) = mIcon.isNull();
            break;
        default:
            QIconEngine::virtual_hook(id, data);
        }
    }
#endif

private:
    /* The wrapped icon's pixmap for size (in device pixels), made lighter while
     * the dark sheet is in force. */
    QPixmap iconPixmap(const QSize &size, QIcon::Mode mode, QIcon::State state, qreal scale)
    {
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
        QPixmap pm = mIcon.pixmap((QSizeF(size) / scale).toSize(), scale, mode, state);
#else
        Q_UNUSED(scale)
        // QIcon::pixmap() multiplies the size by the application's ratio when high-DPI pixmaps are on
        const qreal appScale = qApp->testAttribute(Qt::AA_UseHighDpiPixmaps) ? qApp->devicePixelRatio() : 1.0;
        QPixmap pm = mIcon.pixmap((QSizeF(size) / appScale).toSize(), mode, state);
#endif
        if (pm.width() > size.width() || pm.height() > size.height())
            pm = pm.scaled(size, Qt::KeepAspectRatio, Qt::SmoothTransformation);

        if (!sDarkSheetIcons || mode == QIcon::Disabled || pm.isNull())
            return pm;

        const bool checked = (state == QIcon::On);
        const QString cacheKey = QStringLiteral("rs_dark_sheet_icon_%1_%2").arg(pm.cacheKey()).arg(checked ? 1 : 0);
        QPixmap lighter;
        if (QPixmapCache::find(cacheKey, &lighter))
            return lighter;

        const QImage image = darkSheetIconImage(pm.toImage(), checked ? DARK_SHEET_CHECKED_ICON_LUMINANCE : DARK_SHEET_ICON_LUMINANCE);
        if (image.isNull()) {
            lighter = pm;
        } else {
            lighter = QPixmap::fromImage(image);
            lighter.setDevicePixelRatio(pm.devicePixelRatio());
        }
        QPixmapCache::insert(cacheKey, lighter);
        return lighter;
    }

    QIcon mIcon;
};

/* Gives the button an icon of the engine above, unless its icon is one already. */
static void useDarkSheetIcon(QAbstractButton *button)
{
    const QIcon icon = button->icon();
    if (icon.isNull() || button->property(DARK_SHEET_ICON_KEY).toLongLong() == icon.cacheKey())
        return;

    const QIcon wrapped(new DarkSheetIconEngine(icon));
    button->setIcon(wrapped);
    button->setProperty(DARK_SHEET_ICON_KEY, wrapped.cacheKey());
}

/* Wraps the icon of each button painted while the dark sheet is in force. */
class DarkSheetIconFilter : public QObject
{
public:
    explicit DarkSheetIconFilter(QObject *parent) : QObject(parent) {}

protected:
    bool eventFilter(QObject *watched, QEvent *event) override
    {
        if (sDarkSheetIcons && event->type() == QEvent::Paint) {
            if (QAbstractButton *button = qobject_cast<QAbstractButton *>(watched))
                useDarkSheetIcon(button);
        }
        return QObject::eventFilter(watched, event);
    }
};

static void setDarkSheetIcons(bool on)
{
    static DarkSheetIconFilter *filter = nullptr;

    sDarkSheetIcons = on;
    if (on && !filter) {
        filter = new DarkSheetIconFilter(qApp);
        qApp->installEventFilter(filter);
    }
}

/** Sets the translation RetroShare will use. If one was specified on the
 * command-line, we will use that. Otherwise, we'll check to see if one was
 * saved previously. If not, we'll default to one appropriate for the system
 * locale. */
bool
RsApplication::setLanguage(QString languageCode)
{
  /* If the language code is empty, use the previously-saved setting */
  if (languageCode.isEmpty()) {
    languageCode = Settings->getLanguageCode();
  }
  /* Translate into the desired language */
  if (LanguageSupport::translate(languageCode)) {
    options.language = languageCode;
    return true;
  }
  return false;
}

/** Sets the locale RetroShare will use. If a language was specified on the
 * command-line, we will use one according to that. Otherwise, we'll check to see if a language was
 * saved previously. If not, we'll default to the system
 * locale. */
bool
RsApplication::setLocale(QString languageCode)
{
  bool retVal = false;
  /* If the language code is empty, use the previously-saved setting */
  if (languageCode.isEmpty()) {
    languageCode = Settings->getLanguageCode();
  }
  /* Set desired locale as default locale */
  if (LanguageSupport::localize(languageCode)) {
	retVal=true;
  }
  customizeDateFormat();
  return retVal;
}

/** customize date format for feeds etc. */
void RsApplication::customizeDateFormat()
{
  QLocale locale = QLocale(); // set to default locale
  /* get long date format without weekday */
  options.dateformat = locale.dateFormat(QLocale::LongFormat);
  options.dateformat.replace(QRegularExpression("^dddd,*[^ ]* *('[^']+' )*"), "");
  options.dateformat.replace(QRegularExpression(",* *dddd"), "");
  options.dateformat = options.dateformat.trimmed();
}

/** Get custom date format (defaultlongformat) */
QString RsApplication::customDateFormat()
{
    return options.dateformat;
}

/** Sets the GUI style RetroShare will use. If one was specified on the
 * command-line, we will use that. Otherwise, we'll check to see if one was
 * saved previously. If not, we'll default to one appropriate for the
 * operating system. */
bool
RsApplication::setStyle(QString styleKey)
{
  /* If no style was specified, use the previously-saved setting */
  if (styleKey.isEmpty()) {
    styleKey = Settings->getInterfaceStyle();
  }
  /* Apply the specified GUI style */
  if (QApplication::setStyle(styleKey))
  {
    options.guiStyle = styleKey;
    return true;
  }
  return false;
}

bool
RsApplication::setSheet(QString sheet)
{
  /* If no stylesheet was specified, use the previously-saved setting */
  if (sheet.isEmpty()) {
    sheet = Settings->getSheetName();
  }
  /* Apply the specified GUI stylesheet */
    options.guiStyleSheetFile = sheet;

    /* load the StyleSheet*/
    loadStyleSheet(options.guiStyleSheetFile);

    return true;
}

void RsApplication::resetLanguageAndStyle()
{
    /** Translate the GUI to the appropriate language. */
    setLanguage(options.language);

    /** Set the locale appropriately. */
    setLocale(options.language);

   /** Set the GUI style appropriately. */
    setStyle(options.guiStyle);

    /** Set the GUI stylesheet appropriately. */
    setSheet(options.guiStyleSheetFile);
}

// RetroShare:
//   Default:
//     :/qss/stylesheet/default.qss
//     :/qss/stylesheet/<locale>.qss
//   Internal:
//     :/qss/stylesheet/<name>.qss
//   External:
//     <ConfigDirectory|DataDirectory>/qss/<name>.qss
//   Language depended stylesheet
//     <Internal|External>_<locale>.lqss
//
// Plugin:
//   Default:
//     :/qss/stylesheet/<plugin>/<plugin>_default.qss
//     :/qss/stylesheet/<plugin>/<plugin>_<locale>.qss
//   Internal:
//     :/qss/stylesheet/<plugin>/<plugin>_<name>.qss
//   External:
//     <ConfigDirectory|DataDirectory>/qss/<plugin>/<plugin>_<name>.qss
//   Language depended stylesheet
//     <Internal|External>_<locale>.lqss

void RsApplication::loadStyleSheet(const QString &sheetName)
{
    QString locale = QLocale().name();
    QString styleSheet;

    // lighter icons on the dark sheet's buttons, set before its repaint
    setDarkSheetIcons(sheetName == ":Standard_Dark");

    QStringList names;
    names.push_back(""); // RetroShare

    /* Get stylesheet from plugins */
    if (rsPlugins) {
        int count = rsPlugins->nbPlugins();
        for (int iCurs = 0; iCurs < count; ++iCurs) {
            RsPlugin* plugin = rsPlugins->plugin(iCurs);
            if (plugin) {
                QString pluginStyleSheetName = QString::fromUtf8(plugin->qt_stylesheet().c_str());
                if (!pluginStyleSheetName.isEmpty()) {
                    names.push_back(QString("%1/%1_").arg(pluginStyleSheetName));
                }
            }
        }
    }

    foreach (QString name, names) {
        /* load the default stylesheet */
        QFile file(QString(":/qss/stylesheet/%1default.qss").arg(name));
        if (file.open(QFile::ReadOnly)) {
            styleSheet += QLatin1String(file.readAll()) + "\n";
            file.close();
        }

        /* load locale depended default stylesheet */
        file.setFileName(QString(":/qss/stylesheet/%1%2.qss").arg(name, locale));
        if (file.open(QFile::ReadOnly)) {
            styleSheet += QLatin1String(file.readAll()) + "\n";
            file.close();
        }

        if (!sheetName.isEmpty() && (sheetName != ":default")) {
            /* load stylesheet */
            if (sheetName.at(0) == ':') {
                /* internal stylesheet */
                file.setFileName(QString(":/qss/stylesheet/%1%2.qss").arg(name, sheetName.mid(1)));
            } else {
                /* external stylesheet */
                file.setFileName(QString("%1/qss/%2%3.qss").arg(QString::fromUtf8(RsAccounts::ConfigDirectory().c_str()), name, sheetName));
                if (!file.exists()) {
                    file.setFileName(QString("%1/qss/%2%3.qss").arg(QString::fromUtf8(RsAccounts::systemDataDirectory().c_str()), name, sheetName));
                }
            }
            if (file.open(QFile::ReadOnly)) {
                styleSheet += QLatin1String(file.readAll()) + "\n";
                file.close();

                /* load language depended stylesheet */
                QFileInfo fileInfo(file.fileName());
                file.setFileName(fileInfo.path() + "/" + fileInfo.baseName() + "_" + locale + ".lqss");
                if (file.open(QFile::ReadOnly)) {
                    styleSheet += QLatin1String(file.readAll()) + "\n";
                    file.close();
                }

                /* replace %THISPATH% by file path so url can get relative files */
                styleSheet = styleSheet.replace("url(%THISPATH%",QString("url(%1").arg(fileInfo.absolutePath()));
            }
        }
    }

#ifdef Q_OS_WIN
    QSettings settings("HKEY_CURRENT_USER\\Software\\Microsoft\\Windows\\CurrentVersion\\Themes\\Personalize",QSettings::NativeFormat);
    if(/*sheetName == ":default" && */settings.value("AppsUseLightTheme")==0){
        qApp->setStyle(QStyleFactory::create("Fusion"));
        QPalette darkPalette;
        QColor darkColor = QColor(45,45,45);
        QColor disabledColor = QColor(127,127,127);
        darkPalette.setColor(QPalette::Window, darkColor);
        darkPalette.setColor(QPalette::WindowText, Qt::white);
        darkPalette.setColor(QPalette::Base, QColor(18,18,18));
        darkPalette.setColor(QPalette::AlternateBase, darkColor);
        darkPalette.setColor(QPalette::ToolTipBase, Qt::white);
        darkPalette.setColor(QPalette::ToolTipText, Qt::white);
        darkPalette.setColor(QPalette::Text, Qt::white);
        darkPalette.setColor(QPalette::Disabled, QPalette::Text, disabledColor);
        darkPalette.setColor(QPalette::Button, darkColor);
        darkPalette.setColor(QPalette::ButtonText, Qt::white);
        darkPalette.setColor(QPalette::Disabled, QPalette::ButtonText, disabledColor);
        darkPalette.setColor(QPalette::BrightText, Qt::red);
        darkPalette.setColor(QPalette::Link, QColor(42, 130, 218));

        darkPalette.setColor(QPalette::Highlight, QColor(42, 130, 218));
        darkPalette.setColor(QPalette::HighlightedText, Qt::black);
        darkPalette.setColor(QPalette::Disabled, QPalette::HighlightedText, disabledColor);

        qApp->setPalette(darkPalette);

        qApp->setStyleSheet("QToolTip { color: #ffffff; background-color: #2a82da; border: 1px solid white; }");
    } 
#endif
    qApp->setStyleSheet(styleSheet);
}

/** get list of available stylesheets **/
void RsApplication::getAvailableStyleSheets(QMap<QString, QString> &styleSheets)
{
	QFileInfoList fileInfoList = QDir(":/qss/stylesheet/").entryInfoList(QStringList("*.qss"));
	QFileInfo fileInfo;
	foreach (fileInfo, fileInfoList) {
		if (fileInfo.isFile()) {
			QString name = fileInfo.baseName();
			styleSheets.insert(QString(" %1 (%2)").arg(name, tr("built-in")), ":" + name);//Add space to name to get them up because QMap sort by Key.
		}
	}
	fileInfoList = QDir(QString::fromUtf8(RsAccounts::ConfigDirectory().c_str()) + "/qss/").entryInfoList(QStringList("*.qss"));
	foreach (fileInfo, fileInfoList) {
		if (fileInfo.isFile()) {
			QString name = fileInfo.baseName();
			styleSheets.insert(name, name);
		}
	}
	fileInfoList = QDir(QString::fromUtf8(RsAccounts::systemDataDirectory().c_str()) + "/qss/").entryInfoList(QStringList("*.qss"));
	foreach (fileInfo, fileInfoList) {
		if (fileInfo.isFile()) {
			QString name = fileInfo.baseName();
			if (!styleSheets.contains(name)) {
				styleSheets.insert(name, name);
			}
		}
	}
}

void RsApplication::refreshStyleSheet(QWidget *widget, bool processChildren)
{
	if (widget != NULL) {
		// force widget to recalculate valid style
		widget->style()->unpolish(widget);
		widget->style()->polish(widget);
		// widget might need to recalculate properties (like margins) depending on style
		QEvent event(QEvent::StyleChange);
		QApplication::sendEvent(widget, &event);
		// repaint widget
		widget->update();

		if (processChildren == true) {
			// process children recursively
			QObjectList childList =	widget->children ();
			for (QObjectList::Iterator it = childList.begin(); it != childList.end(); ++it) {
				QWidget *child = qobject_cast<QWidget*>(*it);
				if (child != NULL) {
					refreshStyleSheet(child, processChildren);
				}
			}
		}
	}
}

/** Initialize plugins. */
void RsApplication::initPlugins()
{
    loadStyleSheet(options.guiStyleSheetFile);
    LanguageSupport::translatePlugins(options.language);
}

/** Set RsApplication's data directory - externally */
bool RsApplication::setConfigDirectory(const QString& dir)
{
  options.optBaseDir = std::string(dir.toUtf8());
  return true;
}

/** Writes <b>msg</b> with severity <b>level</b> to RetroShare's log. */
Log::LogMessage RsApplication::log(Log::LogLevel level, QString msg)
{
  return log_output.log(level, msg);
}

/** Creates and binds a shortcut such that when <b>key</b> is pressed in
 * <b>sender</b>'s context, <b>receiver</b>'s <b>slot</b> will be called. */
void RsApplication::createShortcut(const QKeySequence &key, QWidget *sender, QWidget *receiver, const char *slot)
{
  QShortcut *s = new QShortcut(key, sender);
  connect(s, SIGNAL(activated()), receiver, slot);
}

#ifdef __APPLE__
bool RsApplication::event(QEvent *event)
{
  switch (event->type()) {
    case QEvent::FileOpen:{
      QFileOpenEvent* fileOE = static_cast<QFileOpenEvent *>(event);
      QStringList args;
      if (! fileOE->file().isEmpty()) {
        _files.append(fileOE->file());
        emit newArgsReceived(QStringList());
        return true;
      } else if (! fileOE->url().isEmpty()) {
        _links.append(fileOE->url().toString());
        emit newArgsReceived(QStringList());
        return true;
      }
    }
    default:
    return QApplication::event(event);
  }
}
#endif

void RsApplication::blinkTimer()
{
    mBlink = !mBlink;
    emit blink(mBlink);

    if (mBlink) {
        /* Tick every second (create an own timer when needed) */
        emit secondTick();
    }
}

bool RsApplication::loadCertificate(const RsPeerId &accountId, bool autoLogin)
{
	if (!RsAccounts::SelectAccount(accountId))
	{
		return false;
	}

	std::string lockFile;
    RsInit::LoadCertificateStatus retVal = RsInit::LockAndLoadCertificates(autoLogin, lockFile);

    switch (retVal)
    {
    case RsInit::OK:
        break;
    case RsInit::ERR_ALREADY_RUNNING:	QMessageBox::warning(	nullptr,
                                                            QObject::tr("Multiple instances"),
                                                            QObject::tr("Another RetroShare using the same profile is "
                                                                        "already running on your system. Please close "
                                                                        "that instance first\n Lock file:\n") +
                                                            QString::fromUtf8(lockFile.c_str()));
        return false;
    case RsInit::ERR_CANT_ACQUIRE_LOCK:	QMessageBox::critical(	nullptr,
                                                            QObject::tr("Multiple instances"),
                                                            QObject::tr("An unexpected error occurred when Retroshare "
                                                                        "tried to acquire the single instance lock\n Lock file:\n") +
                                                            QString::fromUtf8(lockFile.c_str()));
        return false;
    case RsInit::ERR_CERT_CRYPTO_IS_TOO_WEAK: QMessageBox::critical(	nullptr,
                                                            QObject::tr("Old certificate"),
                                                            QObject::tr("This node uses old certificate settings that are considered too "
                                                                        "weak by your current OpenSSL library version. You need to create a new node "
                                                                        "possibly using the same profile."));
        return false;
    case RsInit::ERR_CANNOT_CONFIGURE_TOR: QMessageBox::critical(	nullptr,
                                                            QObject::tr("Tor error"),
                                                            QObject::tr("Cannot run/configure Tor. Make sure it is installed on your system."));
        return false;
        //		case 3: QMessageBox::critical(	0,
        //										QObject::tr("Login Failure"),
        //										QObject::tr("Maybe password is wrong") );
        return false;
    default: std::cerr << "RsApplication::loadCertificate() unexpected switch value " << retVal << std::endl;
        return false;
    }

	return true;
}

bool RsApplication::updateLocalServer()
{
	if (localServer) {
		QString serverName = QString(TARGET);
		if (Settings->getUseLocalServer()) {
			localServer->removeServer(serverName);
			localServer->listen(serverName);
			return true;
		}
		localServer->close();
	}
	return false;
}

/** Get available geometry of primary screen */
QRect RsApplication::availablePrimaryScreenGeometry()
{
	QScreen *primaryScreen = QGuiApplication::primaryScreen();
	if (!primaryScreen) {
		return QRect(0, 0, 0, 0);
	}

	return primaryScreen->availableGeometry();
}

/** Get geometry of primary screen */
QRect RsApplication::primaryScreenGeometry()
{
	QScreen *primaryScreen = QGuiApplication::primaryScreen();
	if (!primaryScreen) {
		return QRect(0, 0, 0, 0);
	}

	return primaryScreen->geometry();
}
