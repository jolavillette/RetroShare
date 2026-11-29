/*******************************************************************************
 * gui/settings/UrlSchemeHandler.cpp                                           *
 *                                                                             *
 * Copyright (C) 2026 RetroShare Team <retroshare.project@gmail.com>           *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify        *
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

#include "UrlSchemeHandler.h"

#include <QCoreApplication>
#include <QDir>
#include <QFileInfo>
#include <QMetaObject>
#include <QPointer>

#if defined(Q_OS_LINUX)
#	include <QDirIterator>
#	include <QFile>
#	include <QProcess>
#	include <QSaveFile>
#	include <QStandardPaths>
#	include <QTimer>
#elif defined(Q_OS_WIN)
#	include <QSettings>
#endif

#include "util/rsdebug.h"

#include "rsharesettings.h"

#define URL_SCHEME "retroshare"

namespace UrlSchemeHandler
{

#if defined(Q_OS_MACOS)
/* Implemented in UrlSchemeHandler_mac.mm. The callback of macRegister() may run
 * on any thread. */
QString macThisProgram();
State macQuery();
void macRegister(std::function<void(const QString& error)> done);
#endif

struct Tr { Q_DECLARE_TR_FUNCTIONS(UrlSchemeHandler) };

/* Runs f on the GUI thread, later, if the context object still exists then.
 * Safe to call from any thread. */
static void deliver(const QPointer<QObject>& context, std::function<void()> f)
{
	QPointer<QObject> ctx(context);
	QMetaObject::invokeMethod(qApp, [ctx, f]() { if(ctx) f(); }, Qt::QueuedConnection);
}

#if defined(Q_OS_LINUX) || defined(Q_OS_WIN)
static bool sameFile(const QString& a, const QString& b)
{
	const QString ca = QFileInfo(a).canonicalFilePath();
	const QString cb = QFileInfo(b).canonicalFilePath();

#ifdef Q_OS_WIN
	return !ca.isEmpty() && ca.compare(cb, Qt::CaseInsensitive) == 0;
#else
	return !ca.isEmpty() && ca == cb;
#endif
}
#endif

#if defined(Q_OS_LINUX)

static const char DESKTOP_FILE_ID[] = "retroshare-links.desktop";
static const char MIME_TYPE[] = "x-scheme-handler/" URL_SCHEME;

/* Runs xdg-mime with args. done gets whether it started, its exit code and its
 * output. */
static void runXdgMime(QObject *context, const QStringList& args,
                       std::function<void(bool started, int exitCode, const QString& out, const QString& err)> done)
{
	QProcess *process = new QProcess;
	QPointer<QObject> ctx(context);

	QObject::connect(process, QOverload<int, QProcess::ExitStatus>::of(&QProcess::finished), qApp,
	                 [process, ctx, done](int exitCode, QProcess::ExitStatus status)
	{
		const QString out = QString::fromLocal8Bit(process->readAllStandardOutput());
		const QString err = QString::fromLocal8Bit(process->readAllStandardError());
		process->deleteLater();

		if(ctx)
			done(true, status == QProcess::NormalExit ? exitCode : -1, out, err);
	});

	QObject::connect(process, &QProcess::errorOccurred, qApp, [process, ctx, done](QProcess::ProcessError error)
	{
		// A crash or a kill also ends with finished(), handled above.
		if(error != QProcess::FailedToStart)
			return;

		process->deleteLater();

		if(ctx)
			done(false, -1, QString(), QString());
	});

	// xdg-mime is a shell script that may ask the desktop environment: do not
	// wait forever for it.
	QTimer::singleShot(10000, process, [process]() { process->kill(); });

	process->start("xdg-mime", args);
}

/* The desktop file with this ID, searched in ~/.local/share/applications then
 * in the system directories. A file in a subdirectory has an ID with '-' in
 * place of each '/'. */
static QString findDesktopFile(const QString& id)
{
	for(const QString& dir : QStandardPaths::standardLocations(QStandardPaths::ApplicationsLocation))
	{
		const QString direct = dir + "/" + id;

		if(QFileInfo(direct).isFile())
			return direct;

		QDirIterator it(dir, QStringList() << "*.desktop", QDir::Files, QDirIterator::Subdirectories);

		while(it.hasNext())
		{
			const QString path = it.next();

			if(QDir(dir).relativeFilePath(path).replace('/', '-') == id)
				return path;
		}
	}

	return QString();
}

/* The Exec value of the [Desktop Entry] group, with the string escapes of the
 * Desktop Entry Specification undone. */
static QString desktopEntryExec(const QString& path)
{
	QFile file(path);

	if(!file.open(QIODevice::ReadOnly | QIODevice::Text))
		return QString();

	bool inDesktopEntry = false;

	while(!file.atEnd())
	{
		const QString line = QString::fromUtf8(file.readLine()).trimmed();

		if(line.startsWith('['))
		{
			inDesktopEntry = (line == "[Desktop Entry]");
			continue;
		}

		const int eq = line.indexOf('=');

		if(!inDesktopEntry || eq < 0 || line.left(eq).trimmed() != "Exec")
			continue;

		const QString value = line.mid(eq + 1).trimmed();
		QString unescaped;

		for(int i = 0; i < value.size(); ++i)
		{
			if(value[i] != '\\' || i + 1 == value.size())
			{
				unescaped += value[i];
				continue;
			}

			const QChar c = value[++i];

			if(c == 's')       unescaped += ' ';
			else if(c == 'n') unescaped += '\n';
			else if(c == 't') unescaped += '\t';
			else if(c == 'r') unescaped += '\r';
			else if(c == '\\') unescaped += '\\';
			else              unescaped += QString('\\') + c;
		}

		return unescaped;
	}

	return QString();
}

/* The first argument of an Exec value: the program. */
static QString firstExecArgument(const QString& exec)
{
	QString arg;
	int i = 0;

	while(i < exec.size() && exec[i].isSpace())
		++i;

	if(i < exec.size() && exec[i] == '"')
	{
		for(++i; i < exec.size() && exec[i] != '"'; ++i)
		{
			if(exec[i] == '\\' && i + 1 < exec.size())
				++i;

			arg += exec[i];
		}
	}
	else
	{
		for(; i < exec.size() && !exec[i].isSpace(); ++i)
			arg += exec[i];
	}

	return arg;
}

/* An Exec argument quoted as the Desktop Entry Specification wants it: inside
 * double quotes '"', '`', '$' and '\' take a backslash, then the string escape
 * doubles every backslash, and a literal '%' is written "%%". */
static QString quoteExecArgument(const QString& arg)
{
	QString quoted = "\"";

	for(const QChar c : arg)
	{
		if(c == '"' || c == '`' || c == '$' || c == '\\')
			quoted += '\\';

		quoted += c;
	}

	quoted += '"';

	return quoted.replace("\\", "\\\\").replace("%", "%%");
}

static State linuxState(const QString& desktopId)
{
	State state;

	if(desktopId.isEmpty())
	{
		state.kind = State::NONE;
		return state;
	}

	const QString desktopFile = findDesktopFile(desktopId);

	if(desktopFile.isEmpty())
	{
		state.kind = State::MISSING;
		state.program = desktopId;
		state.details = Tr::tr("The desktop file %1 is registered, but it does not exist.").arg(desktopId);
		return state;
	}

	const QString exec = desktopEntryExec(desktopFile);
	QString program = firstExecArgument(exec);

	if(!program.isEmpty() && !program.contains('/'))
	{
		const QString found = QStandardPaths::findExecutable(program);

		if(!found.isEmpty())
			program = found;
	}

	state.program = program.isEmpty() ? desktopFile : program;
	state.details = desktopFile + "\nExec=" + exec;

	if(!program.contains('/') || !QFileInfo(program).isFile())
		state.kind = State::MISSING;
	else if(sameFile(program, thisProgram()))
		state.kind = State::THIS_PROGRAM;
	else
		state.kind = State::OTHER_PROGRAM;

	return state;
}

#elif defined(Q_OS_WIN)

static const char CLASSES_KEY[] = "HKEY_CURRENT_USER\\Software\\Classes\\" URL_SCHEME;

static QString windowsCommand()
{
	return "\"" + QDir::toNativeSeparators(thisProgram()) + "\" -r \"%1\"";
}

static State windowsState()
{
	State state;

	// HKEY_CLASSES_ROOT is the view Windows uses to open the links: the
	// registration of the user over the one of the machine.
	QSettings command("HKEY_CLASSES_ROOT\\" URL_SCHEME "\\shell\\open\\command", QSettings::NativeFormat);
	const QString value = command.value("Default").toString().trimmed();

	if(value.isEmpty())
	{
		state.kind = State::NONE;
		return state;
	}

	QString program;

	if(value.startsWith('"'))
		program = value.mid(1, value.indexOf('"', 1) - 1);
	else
		program = value.section(' ', 0, 0);

	state.program = QDir::toNativeSeparators(program);
	state.details = "HKEY_CLASSES_ROOT\\" URL_SCHEME "\\shell\\open\\command\n" + value;

	if(!QFileInfo(program).isFile())
		state.kind = State::MISSING;
	else if(sameFile(program, thisProgram()))
		state.kind = State::THIS_PROGRAM;
	else
		state.kind = State::OTHER_PROGRAM;

	return state;
}

static QString windowsRegister()
{
	QSettings scheme(CLASSES_KEY, QSettings::NativeFormat);
	scheme.setValue("Default", "URL:RetroShare protocol");
	scheme.setValue("URL Protocol", "");
	scheme.sync();

	QSettings icon(QString(CLASSES_KEY) + "\\DefaultIcon", QSettings::NativeFormat);
	icon.setValue("Default", "\"" + QDir::toNativeSeparators(thisProgram()) + "\",0");
	icon.sync();

	QSettings command(QString(CLASSES_KEY) + "\\shell\\open\\command", QSettings::NativeFormat);
	command.setValue("Default", windowsCommand());
	command.sync();

	if(scheme.status() != QSettings::NoError || icon.status() != QSettings::NoError
	        || command.status() != QSettings::NoError)
		return Tr::tr("Could not write the registry key %1.").arg(CLASSES_KEY);

	return QString();
}

#endif

QString thisProgram()
{
#if defined(Q_OS_MACOS)
	return macThisProgram();
#elif defined(Q_OS_LINUX)
	// An AppImage runs from a mount point that disappears when it stops: the
	// program to register is the .AppImage file itself.
	const QString appImage = qEnvironmentVariable("APPIMAGE");

	if(!appImage.isEmpty() && QFileInfo(appImage).isFile())
		return appImage;

	return QCoreApplication::applicationFilePath();
#else
	return QCoreApplication::applicationFilePath();
#endif
}

void query(QObject *context, std::function<void(const State&)> callback)
{
#if defined(Q_OS_LINUX)
	runXdgMime(context, QStringList() << "query" << "default" << MIME_TYPE,
	           [callback](bool started, int exitCode, const QString& out, const QString& err)
	{
		State state;

		if(!started)
			state.error = Tr::tr("xdg-mime is not installed (package xdg-utils).");
		else if(exitCode != 0)
			state.error = Tr::tr("xdg-mime failed: %1").arg(err.trimmed());
		else
			state = linuxState(out.section('\n', 0, 0).trimmed());

		callback(state);
	});
#elif defined(Q_OS_WIN)
	const State state = windowsState();
	deliver(context, [callback, state]() { callback(state); });
#elif defined(Q_OS_MACOS)
	const State state = macQuery();
	deliver(context, [callback, state]() { callback(state); });
#else
	State state;
	state.error = Tr::tr("Not supported on this system.");
	deliver(context, [callback, state]() { callback(state); });
#endif
}

void registerThisProgram(QObject *context, std::function<void(const QString& error)> callback)
{
#if defined(Q_OS_LINUX)
	const QString dir = QStandardPaths::writableLocation(QStandardPaths::ApplicationsLocation);

	if(dir.isEmpty() || !QDir().mkpath(dir))
	{
		const QString error = Tr::tr("Could not create the directory %1.").arg(dir);
		deliver(context, [callback, error]() { callback(error); });
		return;
	}

	QSaveFile file(dir + "/" + DESKTOP_FILE_ID);

	const QString content =
	        "[Desktop Entry]\n"
	        "Type=Application\n"
	        "Name=RetroShare links\n"
	        "Comment=Opens " URL_SCHEME ":// links in RetroShare\n"
	        "Exec=" + quoteExecArgument(thisProgram()) + " %U\n"
	        "MimeType=" + QString(MIME_TYPE) + ";\n"
	        "NoDisplay=true\n"
	        "Terminal=false\n";

	if(!file.open(QIODevice::WriteOnly | QIODevice::Text) || file.write(content.toUtf8()) < 0 || !file.commit())
	{
		const QString error = Tr::tr("Could not write %1: %2").arg(file.fileName(), file.errorString());
		deliver(context, [callback, error]() { callback(error); });
		return;
	}

	runXdgMime(context, QStringList() << "default" << DESKTOP_FILE_ID << MIME_TYPE,
	           [callback](bool started, int exitCode, const QString&, const QString& err)
	{
		if(!started)
			callback(Tr::tr("xdg-mime is not installed (package xdg-utils)."));
		else if(exitCode != 0)
			callback(Tr::tr("xdg-mime failed: %1").arg(err.trimmed()));
		else
			callback(QString());
	});
#elif defined(Q_OS_WIN)
	const QString error = windowsRegister();
	deliver(context, [callback, error]() { callback(error); });
#elif defined(Q_OS_MACOS)
	// The QPointer is taken here, on the GUI thread: macRegister() may call back
	// from another thread, when the context object may be gone.
	const QPointer<QObject> ctx(context);

	macRegister([ctx, callback](const QString& error)
	{
		deliver(ctx, [callback, error]() { callback(error); });
	});
#else
	const QString error = Tr::tr("Not supported on this system.");
	deliver(context, [callback, error]() { callback(error); });
#endif
}

void registerAtStartupIfUnclaimed()
{
	if(!autoRegisterEnabled())
		return;

	query(qApp, [](const State& state)
	{
		if(state.kind != State::NONE && state.kind != State::MISSING)
			return;

		registerThisProgram(qApp, [](const QString& error)
		{
			if(error.isEmpty())
				RsInfo() << "Registered " << thisProgram().toStdString()
				         << " to open " URL_SCHEME ":// links";
			else
				RsWarn() << "Could not register " << thisProgram().toStdString()
				         << " to open " URL_SCHEME ":// links: " << error.toStdString();
		});
	});
}

bool autoRegisterEnabled()
{
	return Settings->value("UrlSchemeAutoRegister", true).toBool();
}

void setAutoRegisterEnabled(bool enabled)
{
	Settings->setValue("UrlSchemeAutoRegister", enabled);
}

} // namespace UrlSchemeHandler
