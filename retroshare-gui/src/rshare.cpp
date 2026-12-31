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
#include <QCryptographicHash>
#include <QDateTime>
#include <QDir>
#include <QFileOpenEvent>
#include <QElapsedTimer>
#include <QLocale>
#include <QLocalSocket>
#include <QLabel>
#include <QPalette>
#include <QRegularExpression>
#include <QSharedMemory>
#include <QShortcut>
#include <QString>
#include <QStyle>
#include <QStyleFactory>
#include <QTextStream>
#include <QTimer>
#include <QScreen>
#include <QClipboard>
#include <QKeyEvent>
#include <QMimeData>
#include <QMouseEvent>
#include <QPlainTextEdit>
#include <QTextEdit>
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
#include "util/misc.h"

#include <util/argstream.h>
#include <retroshare/rsinit.h>
#ifndef RSGUI_QMAKE
#include "rsguiversion.h"
#endif
#include <retroshare/rsplugin.h>

#include "rshare.h"

Log RsApplication::log_output;                     /**< Logs debugging messages to file or stdout. */
RsGUIConfigOptions RsApplication::options;
/** Lowest level log_output writes, Off while it is closed (unless -d is given) */
static Log::LogLevel sGuiLogLevel = Log::Off;
QDateTime          RsApplication::mStartupTime;
QLocalServer*      RsApplication::localServer;
QString            RsApplication::_localServerName;

/* The answer to arguments sent by another process. */
static const char ARGS_ACK[] = "RSOK";

/* The largest list, as it is written on the connection. */
static const int ARGS_MAX_SIZE = 1024 * 1024;

/* A list of strings as QDataStream writes it. The number of strings is checked: one
 * that is not a number of strings would make operator>> reserve gigabytes. */
static bool readStringList(QDataStream& in, QStringList& list)
{
	quint32 count = 0;
	in >> count;

	// A string takes four bytes or more.
	if(in.status() != QDataStream::Ok || count > in.device()->bytesAvailable() / 4)
		return false;

	for(quint32 i = 0; i < count; ++i)
	{
		QString string;
		in >> string;

		if(in.status() != QDataStream::Ok)
			return false;

		list.append(string);
	}

	return true;
}

/** Catches debugging messages from Qt and sends them to RetroShare's logs. If Qt
 * emits a QtFatalMsg, we will write the message to the log and then abort().
 */
#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
void qt_msg_handler(QtMsgType type, const QMessageLogContext &context, const QString &msg)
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
      rInfo(QString("QtInfoMsg: %1").arg(msg));
      break;
#endif
  }

  /* Warnings and errors the GUI log does not take go to stderr, as Qt's own
   * handler would write them */
  const Log::LogLevel guiLevel = type == QtWarningMsg  ? Log::Notice
                               : type == QtCriticalMsg ? Log::Warn
                               : type == QtFatalMsg    ? Log::Error
                               :                         Log::Off;
  if (guiLevel != Log::Off && guiLevel < sGuiLogLevel) {
#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
    const std::string category(context.category ? context.category : "");
#else
    const std::string category;
#endif
    const std::string where(category.empty() || category == "default" ? "" : " (" + category + ")");
    const std::string text(QString(msg).toStdString());
    if (type == QtWarningMsg)
      RsWarn() << "Qt warning" << where << ": " << text;
    else
      RsErr() << (type == QtFatalMsg ? "Qt fatal error" : "Qt error") << where << ": " << text;
  }

  if (type == QtFatalMsg) {
    rError("Fatal Qt error. Aborting.");
    abort();
  }
}

namespace {

/* Drops a paste whose data has no format at all before it reaches a text editor.
 * In Qt 6.4, QWidgetTextControl::insertFromMimeData() reads the first format of
 * the pasted data without checking that there is one (QTBUG-111758), so such a
 * paste crashes every QTextEdit and QPlainTextEdit. Some applications
 * (spreadsheets, the X2Go selection bridge) serve clipboard data with no
 * format; there is nothing to insert from it anyway. */
class EmptyPasteFilter : public QObject
{
public:
    explicit EmptyPasteFilter(QObject *parent) : QObject(parent) {}

protected:
    bool eventFilter(QObject *watched, QEvent *event) override
    {
        switch (event->type())
        {
        case QEvent::MouseButtonRelease:
            // A middle click pastes the X11 selection; the click lands on the editor's viewport.
            if (static_cast<QMouseEvent*>(event)->button() == Qt::MiddleButton
                    && isEditorViewport(watched)
                    && QGuiApplication::clipboard()->supportsSelection()
                    && hasNoFormat(QClipboard::Selection))
                return true;
            break;
        case QEvent::KeyPress:
        {
            const QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
            if (keyEvent->matches(QKeySequence::Paste) && isEditor(watched)
                    && hasNoFormat(pasteMode(keyEvent)))
                return true;
            break;
        }
        default:
            break;
        }
        return QObject::eventFilter(watched, event);
    }

private:
    static bool isEditor(const QObject *object)
    {
        if (const QTextEdit *edit = qobject_cast<const QTextEdit*>(object))
            return edit->textInteractionFlags() & Qt::TextEditable;
        if (const QPlainTextEdit *edit = qobject_cast<const QPlainTextEdit*>(object))
            return edit->textInteractionFlags() & Qt::TextEditable;
        return false;
    }

    static bool isEditorViewport(const QObject *object)
    {
        const QWidget *widget = qobject_cast<const QWidget*>(object);
        if (!widget)
            return false;
        const QAbstractScrollArea *area = qobject_cast<const QAbstractScrollArea*>(widget->parentWidget());
        return area && area->viewport() == widget && isEditor(area);
    }

    // The clipboard QWidgetTextControl pastes from for this key event.
    static QClipboard::Mode pasteMode(const QKeyEvent *keyEvent)
    {
        if (QGuiApplication::clipboard()->supportsSelection()
                && keyEvent->modifiers() == (Qt::ControlModifier | Qt::ShiftModifier)
                && keyEvent->key() == Qt::Key_Insert)
            return QClipboard::Selection;
        return QClipboard::Clipboard;
    }

    static bool hasNoFormat(QClipboard::Mode mode)
    {
        const QMimeData *data = QGuiApplication::clipboard()->mimeData(mode);
        return data && data->formats().isEmpty();
    }
};

} // namespace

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

    /* Sets the X11 WM_CLASS class "RetroShare" (the instance is argv[0]'s basename, e.g.
       "retroshare-gui") and, below, the Wayland app id; must be set before the first window
       is created. */
    setApplicationName("RetroShare");
#if QT_VERSION >= QT_VERSION_CHECK (5, 7, 0)
    setDesktopFileName("retroshare");
#endif

    // So we start a Local Server to listen for connections from new process
    localServer= new QLocalServer();
    QObject::connect(localServer, SIGNAL(newConnection()), this, SLOT(slotConnectionEstablished()));
    updateLocalServer();

    // clear out any old arguments (race condition?)
    QSharedMemory newArgs;
    newArgs.setKey(localServerName() + "_newArgs");
    if(newArgs.attach(QSharedMemory::ReadWrite))
        newArgs.detach();

#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
    qInstallMessageHandler(qt_msg_handler);
#else
    qInstallMsgHandler(qt_msg_handler);
#endif

    /* A paste without any format would crash the text editors, see EmptyPasteFilter. */
    installEventFilter(new EmptyPasteFilter(this));

#ifndef __APPLE__

    /* set default window icon */
    setWindowIcon(FilesDefs::getIconFromQtResourcePath(":/icons/logo_128.png"));

#else

    /* An application object made earlier (splash screen, message box) took the
       handler of the links opened from outside with it: see util/MacUrlEvents.mm. */
    extern bool rsMacInstallUrlEventHandler();

    if(!rsMacInstallUrlEventHandler())
        std::cerr << "RsApplication: no handler for the links opened from outside." << std::endl;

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

    /* Handle the -loglevel and -logfile options. The level is given in lower
     * case ("off" by default); with no -l the file name is empty, not null. */
    if (Log::stringToLogLevel(options.logLevel) != Log::Off)
    {
        if (!options.logFileName.isEmpty())
            log_output.open(options.logFileName);
        else
            log_output.open(stdout);

        log_output.setLogLevel(Log::stringToLogLevel(options.logLevel));
    }
    {
        const Log::LogLevel level = Log::stringToLogLevel(options.logLevel);
        sGuiLogLevel = (log_output.isOpen() && level < Log::Off) ? level : Log::Off;
    }

    /** Initialize support for language translations. */
    //LanguageSupport::initialize();

    /* The platform's own style, before resetLanguageAndStyle() sets RetroShare's and a style sheet wraps it (the
     * wrapper has no name) */
    if (QStyle *s = QApplication::style())
#if QT_VERSION >= QT_VERSION_CHECK(6, 1, 0)
        mDefaultStyle = s->name();
#else
        mDefaultStyle = s->objectName();
#endif
    resetLanguageAndStyle();

    /* Switch off auto shutdown */
    setQuitOnLastWindowClosed ( false );

    /* Initialize GxsIdDetails */
    GxsIdDetails::initialize();

    misc::useFileTypesFromNames(this);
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
		localServer = NULL;
	}
}

void RsApplication::deliverArgs(const QStringList& args)
{
    if(args.empty())
        return;

    if(mArgsDelivery)
        emit newArgsReceived(args);
    else
        mPendingArgs.append(args);
}

void RsApplication::startArgsDelivery()
{
    mArgsDelivery = true;

    // All together, for the receiver to see the same link twice.
    QStringList args;

    for(const QStringList& pending : mPendingArgs)
        args += pending;

    mPendingArgs.clear();

    // Opening a link can show a modal dialog: not before the event loop runs.
    if(!args.empty())
        QTimer::singleShot(0, this, [this, args]() { emit newArgsReceived(args); });
}

/**
 * @brief Executed when new instance connect command is sent to LocalServer
 */
void RsApplication::slotConnectionEstablished()
{
	while(QLocalSocket *socket = localServer->nextPendingConnection())
	{
		socket->setReadBufferSize(ARGS_MAX_SIZE);

		connect(socket, &QLocalSocket::readyRead, this, [this, socket]() { readArgs(socket); });
		connect(socket, &QLocalSocket::disconnected, this, [this, socket]() { readArgs(socket); socket->deleteLater(); });

		// An earlier version writes nothing: it leaves its arguments in a shared
		// memory segment until this process closes the connection.
		QTimer::singleShot(200, socket, [this, socket]()
		{
			// After a stall, what the sender wrote may not be read yet.
			if(socket->state() == QLocalSocket::ConnectedState && socket->bytesAvailable() == 0)
				socket->waitForReadyRead(0);

			if(socket->state() != QLocalSocket::ConnectedState || socket->property("answered").toBool() || socket->bytesAvailable() > 0)
				return;

			readSharedArgs();
			socket->disconnectFromServer();
		});

		// Neither a list nor an earlier version.
		QTimer::singleShot(5000, socket, [socket]() { socket->abort(); });

		// The sender may have written, and even left, before the signals were connected.
		readArgs(socket);

		if(socket->state() == QLocalSocket::UnconnectedState)
			socket->deleteLater();
	}
}

void RsApplication::readArgs(QLocalSocket *socket)
{
	QStringList args;

	if(socket->property("answered").toBool() || !decodeArgs(socket, args))
		return;

	socket->setProperty("answered", true);
	socket->write(ARGS_ACK);
	socket->flush();

	// Opening a link can show a modal dialog, with its own event loop: the answer
	// goes first, and this slot returns.
	QTimer::singleShot(0, this, [this, args]() { argsReceived(args); });
}

void RsApplication::readSharedArgs()
{
	QSharedMemory newArgs;
	newArgs.setKey(localServerName() + "_newArgs");

	// Nothing there: the sender only checks that this process runs.
	if(!newArgs.attach())
		return;

	QBuffer buffer;
	QDataStream in(&buffer);
	QStringList args;

	newArgs.lock();
	buffer.setData((char*)newArgs.constData(), newArgs.size());
	buffer.open(QBuffer::ReadOnly);
	const bool ok = readStringList(in, args);
	newArgs.unlock();
	newArgs.detach();

	if(ok && !args.empty())
		QTimer::singleShot(0, this, [this, args]() { argsReceived(args); });
}

void RsApplication::argsReceived(QStringList args)
{
	RsInfo() << "Received " << args.size() << " arguments from another process.";

    deliverArgs(args);
    while (!args.empty())
    {
        std::cerr << "RsApplication::slotConnectionEstablished args:" << QString(args.takeFirst()).toStdString() << std::endl;
    }
}

/* `git describe` gives "v0.6.7.3-2190-g6b1b684d1": keep the commit count and
 * the commit. A string of another form (an exact tag, no version available) is
 * returned as it is. */
static QString withoutVersionTag(QString version)
{
	static const QRegularExpression tag("^v?[0-9]+(\\.[0-9]+)*-(?=[0-9]+-g)");
	return version.remove(tag);
}

/* The GUI reports its OWN version here (RS_GUI_VERSION, injected from the
 * super-project git describe), independent from libretroshare. libretroshare's
 * version is obtained separately through RsInit::libRetroShareVersion(). */
QString RsApplication::retroshareVersion(bool) { return withoutVersionTag(QString(RSGUI_VERSION_FULL)); }

QString RsApplication::libretroshareVersion()
{
	return withoutVersionTag(QString::fromUtf8(RsInit::libRetroShareVersion()));
}

QString RsApplication::buildDate()
{
	/* __DATE__ is "Nov 26 2026", or "Nov  6 2026" before the 10th */
	const QDate date = QLocale::c().toDate(QString(__DATE__).simplified(), "MMM d yyyy");
	return date.toString("yyyyMMdd");
}

QDateTime RsApplication::buildTime()
{
	return QLocale::c().toDateTime(QString(__DATE__ " " __TIME__).simplified(), "MMM d yyyy hh:mm:ss");
}

QStringList RsApplication::buildDescription()
{
	return { tr("RetroShare Build %1").arg(buildDate()),
	         QString("UI %1").arg(retroshareVersion()),
	         QString("libretroshare %1").arg(libretroshareVersion()) };
}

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

#include <QElapsedTimer>
#include <QHash>
#include <QMetaEnum>
#include <QPlainTextEdit>
#include <QTextDocument>
#include <QTextEdit>
#include <QAbstractItemView>
#include <QAbstractItemModel>

#include <algorithm>
#include <string>

/* Timings of a style sheet switch (bugs.md #59), logged as "STYLE-SWITCH" lines. A switch is a rare user
 * action: two lines each time, no variable needed. loadStyleSheet() logs its own steps, then starts this
 * probe. For WINDOW_MS, an application event filter notes when each event starts, and the time until the
 * next event starts is charged to it, by receiver class and event type: the time of nested events goes to
 * them, and what an event does after its last nested one goes to that one. A timer of the probe beats every
 * BEAT_MS: the time charged to the beats is time the event loop was free, and the first beat followed by
 * one on time marks the end of the work queued by the switch.
 * The probe is started before the old sheet is removed, so the events sent while the sheets are removed and
 * set are charged the same way and logged by switchDone() as "STYLE-SWITCH during"; work that is not an
 * event (a style polishing a widget) goes to the event before it. A FontChange makes a text view lay out its
 * whole document again, so those are counted per view with the size of the document. The StyleChange of an
 * item view lays its items out again: the time charged to each one is kept per view, with its row count. */
class StyleSwitchProbe : public QObject
{
public:
	static StyleSwitchProbe *start() { return new StyleSwitchProbe; }	// deletes itself

	// Logs the events of the switch itself, then measures the WINDOW_MS after it.
	void switchDone()
	{
		charge(mClock.nsecsElapsed() / 1000 - mLastStart);	// what the switch did after its last event

		RsInfo() << "STYLE-SWITCH during: " << mEvents << " events, time by receiver/event: " << largestCosts()
		         << "; " << textViewFontChanges() << "; " << itemViewStyleChanges();

		mDuringSwitch = false;
		mCosts.clear();
		mEvents = 0;
		mLastKey = Key(nullptr, HANDLER);
		mClock.restart();
		mLastStart = 0;
		mLastBeat = 0;
	}

protected:
	bool eventFilter(QObject *obj, QEvent *event) override
	{
		const qint64 now = mClock.nsecsElapsed() / 1000;

		charge(now - mLastStart);

		mLastKey = (obj == this) ? Key(nullptr, BEAT) : Key(obj->metaObject(), event->type());
		mLastStart = now;
		++mCosts[mLastKey].count;
		++mEvents;

		if (mDuringSwitch && event->type() == QEvent::FontChange)
			noteFontChange(obj);
		if (mDuringSwitch && event->type() == QEvent::StyleChange)
			noteStyleChange(obj);

		return false;
	}

	void timerEvent(QTimerEvent *) override
	{
		const qint64 now = mClock.nsecsElapsed() / 1000;

		if (mLoopFreeAt < 0 && now - mLastBeat <= BEAT_MS * 1500)
			mLoopFreeAt = mLastBeat;
		mLastBeat = now;

		if (now >= WINDOW_MS * 1000 && !mDone)
			finish();
	}

private:
	typedef QPair<const QMetaObject*, int> Key;
	struct Cost { qint64 us = 0; int count = 0; };
	struct TextView { std::string name; int characters = 0; int count = 0; bool visible = false; };
	struct ItemView { std::string name; int rows = 0; int count = 0; bool visible = false; qint64 us = 0; };

	static const int BEAT_MS = 20;
	static const int WINDOW_MS = 5000;
	static const int BEAT = -1;		// event type of the probe's own beats
	static const int HANDLER = -2;		// before the first event: the end of the handler that switched
	static const int SWITCH_START = -3;	// the switch before its first event

	StyleSwitchProbe() : mLastKey(nullptr, SWITCH_START)
	{
		mClock.start();
		qApp->installEventFilter(this);
		startTimer(BEAT_MS);
	}

	void noteFontChange(QObject *obj)
	{
		++mFontChanges;

		const QTextDocument *doc = nullptr;
		if (QTextEdit *edit = qobject_cast<QTextEdit*>(obj))
			doc = edit->document();
		else if (QPlainTextEdit *plain = qobject_cast<QPlainTextEdit*>(obj))
			doc = plain->document();
		if (!doc)
			return;

		TextView& view = mTextViews[obj];
		if (view.count == 0)
			view.name = std::string(obj->metaObject()->className()) + "/" + obj->objectName().toStdString();
		view.characters = doc->characterCount();
		view.visible = static_cast<QWidget*>(obj)->isVisible();
		++view.count;
	}

	// Charges the time since the last event started to that event, and to the item view it restyled if any.
	void charge(qint64 us)
	{
		mCosts[mLastKey].us += us;
		if (mLastItemView) {
			mItemViews[mLastItemView].us += us;
			mLastItemView = nullptr;
		}
	}

	void noteStyleChange(QObject *obj)
	{
		QAbstractItemView *view = qobject_cast<QAbstractItemView*>(obj);
		if (!view)
			return;

		ItemView& entry = mItemViews[obj];
		if (entry.count == 0)
			entry.name = std::string(obj->metaObject()->className()) + "/" + obj->objectName().toStdString();
		entry.rows = view->model() ? view->model()->rowCount() : 0;
		entry.visible = view->isVisible();
		++entry.count;
		mLastItemView = obj;
	}

	std::string itemViewStyleChanges() const
	{
		QList<ItemView> views = mItemViews.values();
		qint64 us = 0;
		for (const ItemView& view : views)
			us += view.us;
		std::sort(views.begin(), views.end(), [](const ItemView& a, const ItemView& b) { return a.us > b.us; });

		std::string largest;
		for (int i = 0; i < views.size() && i < 10; ++i)
			largest += (i ? ", " : "") + views[i].name + " " + std::to_string(views[i].rows) + " rows x" + std::to_string(views[i].count)
			        + (views[i].visible ? " shown " : " hidden ") + std::to_string(views[i].us / 1000) + " ms";

		return "item views on StyleChange: " + std::to_string(views.size()) + ", " + std::to_string(us / 1000) + " ms"
		        + (largest.empty() ? std::string() : "; largest: " + largest);
	}

	std::string textViewFontChanges() const
	{
		QList<TextView> views = mTextViews.values();
		qint64 changes = 0, characters = 0;
		for (const TextView& view : views) {
			changes += view.count;
			characters += qint64(view.characters) * view.count;
		}
		std::sort(views.begin(), views.end(), [](const TextView& a, const TextView& b) { return qint64(a.characters) * a.count > qint64(b.characters) * b.count; });

		std::string largest;
		for (int i = 0; i < views.size() && i < 5; ++i)
			largest += (i ? ", " : "") + views[i].name + " " + std::to_string(views[i].characters) + " chars x" + std::to_string(views[i].count) + (views[i].visible ? " shown" : " hidden");

		return std::to_string(mFontChanges) + " font changes, " + std::to_string(changes) + " of them on " + std::to_string(views.size())
		        + " text views, " + std::to_string(characters) + " characters laid out again" + (largest.empty() ? std::string() : "; largest: " + largest);
	}

	std::string largestCosts()
	{
		QList<QPair<qint64, Key> > costs;
		for (auto it = mCosts.constBegin(); it != mCosts.constEnd(); ++it)
			costs.append(qMakePair(it.value().us, it.key()));
		std::sort(costs.begin(), costs.end(), [](const QPair<qint64, Key>& a, const QPair<qint64, Key>& b) { return a.first > b.first; });

		std::string largest;
		for (int i = 0; i < costs.size() && i < 10; ++i)
			largest += (i ? ", " : "") + name(costs[i].second) + " " + std::to_string(costs[i].first / 1000) + " ms (" + std::to_string(mCosts[costs[i].second].count) + ")";
		return largest;
	}

	static std::string name(const Key& key)
	{
		if (key.second == BEAT) return "free (probe beats)";
		if (key.second == HANDLER) return "end of the switch handler";
		if (key.second == SWITCH_START) return "switch before its first event";

		const char *type = QMetaEnum::fromType<QEvent::Type>().valueToKey(key.second);
		return std::string(key.first->className()) + "/" + (type ? std::string(type) : std::to_string(key.second));
	}

	void finish()
	{
		mDone = true;
		qApp->removeEventFilter(this);

		RsInfo() << "STYLE-SWITCH after: event loop busy for " << (mLoopFreeAt < 0 ? std::string("the whole window") : std::to_string(mLoopFreeAt / 1000) + " ms")
		         << ", " << mEvents << " events in " << WINDOW_MS << " ms; time by receiver/event: " << largestCosts();
		deleteLater();
	}

	QElapsedTimer mClock;
	QHash<Key, Cost> mCosts;
	Key mLastKey;
	qint64 mLastStart = 0;
	qint64 mLastBeat = 0;
	qint64 mLoopFreeAt = -1;
	int mEvents = 0;
	bool mDone = false;
	bool mDuringSwitch = true;
	int mFontChanges = 0;
	QHash<QObject*, TextView> mTextViews;	// the keys are never dereferenced
	QHash<QObject*, ItemView> mItemViews;	// the keys are never dereferenced
	QObject *mLastItemView = nullptr;	// the item view of the last event when it was its StyleChange
};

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

QString RsApplication::mDefaultStyle;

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

/* Applies the language and style given on the command line, else those of the current
 * settings. Called again after the login, it applies those of the node that was opened. */
void RsApplication::resetLanguageAndStyle()
{
    /* The first call comes from the constructor: options still holds the values of the
     * command line, empty when not given. The setters below replace them with the values
     * in use, which may be those of the node shown by default before the login. */
    static const QString commandLineLanguage = options.language;
    static const QString commandLineStyle = options.guiStyle;
    static const QString commandLineStyleSheet = options.guiStyleSheetFile;

    /** Translate the GUI to the appropriate language. */
    setLanguage(commandLineLanguage);

    /** Set the locale appropriately. */
    setLocale(commandLineLanguage);

   /** Set the GUI style appropriately. */
    setStyle(commandLineStyle);

    /** Set the GUI stylesheet appropriately. */
    setSheet(commandLineStyleSheet);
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

/* Qt gives a link its colour when it parses the text: a label built before the
 * link colours change (the Preferences pages, built at start-up, where the style
 * sheet is chosen) would keep the old colour, so its text is parsed again.
 * Documents already shown (chat history, posts) keep theirs until they are loaded
 * again. */
static void reparseLabelLinks()
{
    for (QWidget *widget : QApplication::allWidgets()) {
        QLabel *label = qobject_cast<QLabel *>(widget);
        if (!label || label->textFormat() == Qt::PlainText)
            continue;

        const QString text = label->text();
        if (!text.contains("<a ", Qt::CaseInsensitive))
            continue;

        label->clear();
        label->setText(text);
    }
}

/* Rich-text links (<a href> in QLabel, QTextBrowser, chat and post bodies) take
 * their colour from QPalette::Link when the HTML is parsed; a stylesheet cannot
 * override it. The platform default (pure blue) is nearly invisible on the dark
 * sheet's #19232D background, so give that sheet a readable link colour and put
 * the platform colours back for any other sheet. */
static void applyLinkPalette(const QString &sheetName)
{
    static const QColor platformLink = qApp->palette().color(QPalette::Link);
    static const QColor platformLinkVisited = qApp->palette().color(QPalette::LinkVisited);

    QPalette palette = qApp->palette();
    if (sheetName == ":Standard_Dark") {
        palette.setColor(QPalette::Link, QColor(0x25, 0x9A, 0xE9)); // the sheet's accent colour
        palette.setColor(QPalette::LinkVisited, QColor(0xA9, 0x8B, 0xDD));
    } else {
        palette.setColor(QPalette::Link, platformLink);
        palette.setColor(QPalette::LinkVisited, platformLinkVisited);
    }

    if (palette != qApp->palette()) {
        qApp->setPalette(palette);
        reparseLabelLinks();
    }
}

void RsApplication::loadStyleSheet(const QString &sheetName)
{
    QElapsedTimer switchClock;	// STYLE-SWITCH timings (bugs.md #59)
    switchClock.start();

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

    // Applying a style sheet re-polishes every widget of the application, which takes seconds. Nothing to do
    // when the sheet is the one already in force (the preferences call this on a mere click on the list).
    if (styleSheet == qApp->styleSheet())
        return;

    const qint64 builtMs = switchClock.elapsed();
    const bool switching = !qApp->styleSheet().isEmpty();
    StyleSwitchProbe *probe = switching ? StyleSwitchProbe::start() : nullptr;

    // A sheet that replaces another in place (QStyleSheetStyle::repolish) is applied to every widget once per
    // ancestor, since each widget it polishes has all its children polished again: 7 to 15 s with the widgets
    // of a running node. Removing the sheet first, then setting the new one, polishes each widget once per
    // step, for the same result.
    if (!qApp->styleSheet().isEmpty())
        qApp->setStyleSheet(QString());

    const qint64 removedMs = switchClock.elapsed();
    qint64 windowsMs = -1;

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
        darkPalette.setColor(QPalette::ToolTipBase, QColor(42, 130, 218));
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
        windowsMs = switchClock.elapsed() - removedMs;

        // No style sheet here: the one set below would replace it in place.
    } 
#endif
    applyLinkPalette(sheetName);
    qApp->setStyleSheet(styleSheet);

    RsInfo() << "STYLE-SWITCH to \"" << sheetName.toStdString() << "\": sheet built in " << builtMs << " ms, old sheet removed in "
             << removedMs - builtMs << " ms, " << (windowsMs >= 0 ? "Windows dark style and palette in " + std::to_string(windowsMs) + " ms, " : std::string())
             << "new sheet set in " << switchClock.elapsed() - removedMs - std::max<qint64>(windowsMs, 0) << " ms, total "
             << switchClock.elapsed() << " ms, " << QApplication::allWidgets().size() << " widgets";
    if (probe)
        probe->switchDone();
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
      if (! fileOE->file().isEmpty()) {
        deliverArgs(QStringList() << "-f" << fileOE->file());
        return true;
      } else if (! fileOE->url().isEmpty()) {
        deliverArgs(QStringList() << "-r" << QString::fromLatin1(fileOE->url().toEncoded()));
        return true;
      }
      break;
    }
    default:
      break;
  }
  return QApplication::event(event);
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

/* Arguments sent to the running RetroShare: a marker, then the list. The version of
 * the data stream is fixed, the two processes may use different versions of Qt. */
static const quint32 ARGS_MARKER = 0x52534c31;

static QByteArray encodeArgs(const QStringList& args)
{
	QByteArray data;
	QDataStream out(&data, QIODevice::WriteOnly);
	out.setVersion(QDataStream::Qt_5_6);
	out << ARGS_MARKER << args;
	return data;
}

/* False until the whole list has been received, and if it is not such a list. */
bool RsApplication::decodeArgs(QIODevice *device, QStringList& args)
{
	const QByteArray data = device->peek(ARGS_MAX_SIZE);
	QDataStream in(data);
	in.setVersion(QDataStream::Qt_5_6);

	quint32 marker = 0;
	in >> marker;

	return in.status() == QDataStream::Ok && marker == ARGS_MARKER && readStringList(in, args);
}

void RsApplication::setLocalServerName(const std::string& baseDir)
{
	QString dir = QString::fromUtf8((baseDir.empty() ? RsAccounts::ConfigDirectory() : baseDir).c_str());
	dir = QDir::cleanPath(QDir(dir).absolutePath());
#ifdef Q_OS_WIN
	dir = dir.toLower();	// the same folder, however its name is written
#endif
	_localServerName = QString(TARGET) + "-"
	        + QString::fromLatin1(QCryptographicHash::hash(dir.toUtf8(), QCryptographicHash::Sha1).toHex().left(12));
}

QString RsApplication::localServerName()
{
	return _localServerName.isEmpty() ? QString(TARGET) : _localServerName;
}

RsApplication::SendResult RsApplication::sendArgs(const QStringList& args, int timeout_ms)
{
	QLocalSocket socket;
	socket.connectToServer(localServerName());

	if(!socket.waitForConnected(1000))
		return SEND_NOBODY;

	socket.write(encodeArgs(args));
	socket.flush();

	// The other process answers when it runs its event loop: it can be starting.
	QElapsedTimer timer;
	timer.start();

	while(!timer.hasExpired(timeout_ms))
	{
		if(socket.bytesAvailable() >= qint64(strlen(ARGS_ACK)))
			return SEND_DONE;

		if(socket.state() != QLocalSocket::ConnectedState)
			return SEND_NOT_UNDERSTOOD;

		socket.waitForReadyRead(200);
	}

	return SEND_NO_ANSWER;
}

bool RsApplication::loadCertificate(const RsPeerId &accountId, bool autoLogin)
{
	if (!RsAccounts::SelectAccount(accountId))
	{
		return false;
	}

	std::string lockFile;
    RsInit::LoadCertificateStatus retVal = RsInit::LockAndLoadCertificates(autoLogin, lockFile);

    return reportLoadCertificateStatus(retVal, lockFile);
}

bool RsApplication::reportLoadCertificateStatus(RsInit::LoadCertificateStatus status, const std::string& lockFile)
{
    switch (status)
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
    default: std::cerr << "RsApplication::loadCertificate() unexpected switch value " << status << std::endl;
        return false;
    }

	return true;
}

bool RsApplication::updateLocalServer()
{
	if (localServer) {
		QString serverName = localServerName();
		if (Settings->getUseLocalServer()) {
			if (localServer->isListening())
				return true;

			// Another RetroShare listens: leave it its socket, removeServer() would
			// make it unreachable. Try again later, it may stop before this one.
			QLocalSocket other;
			other.connectToServer(serverName);

			if (other.waitForConnected(100)) {
				other.abort();
				scheduleLocalServerRetry();
				return false;
			}

#ifndef Q_OS_WIN
			// Any other failure can come from a RetroShare that runs but does not
			// accept connections at the moment, stopped in a debugger for instance.
			if (other.error() != QLocalSocket::ConnectionRefusedError
			        && other.error() != QLocalSocket::ServerNotFoundError) {
				scheduleLocalServerRetry();
				return false;
			}
#endif

			// Only the file left by a RetroShare that crashed, if any.
			localServer->removeServer(serverName);

			if (localServer->listen(serverName))
				return true;

			scheduleLocalServerRetry();
			return false;
		}
		localServer->close();
	}
	return false;
}

void RsApplication::scheduleLocalServerRetry()
{
	static bool scheduled = false;

	if (scheduled || !qApp)
		return;

	scheduled = true;
	QTimer::singleShot(60000, qApp, []() { scheduled = false; updateLocalServer(); });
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
