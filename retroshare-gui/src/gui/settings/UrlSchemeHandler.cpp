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
#	include <QThreadPool>
#elif defined(Q_OS_WIN)
#	include <QRegularExpression>
#	include <QSettings>
#endif

#include "util/rsdebug.h"

#include "rsharesettings.h"

#define URL_SCHEME "retroshare"

/* The program that last had the links with this profile: registered with it, or
 * started with it while registered. */
#define LAST_PROGRAM_KEY "UrlSchemeRegisteredProgram"

/* The programs started with this profile, the latest ones. */
#define STARTED_PROGRAMS_KEY "UrlSchemeStartedPrograms"
#define STARTED_PROGRAMS_MAX 20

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

#if defined(Q_OS_LINUX)

static const char DESKTOP_FILE_ID[] = "retroshare-links.desktop";
static const char MIME_TYPE[] = "x-scheme-handler/" URL_SCHEME;

/* The desktop file that registerThisProgram() writes. */
static QString ownDesktopFile()
{
	return QStandardPaths::writableLocation(QStandardPaths::ApplicationsLocation) + "/" + DESKTOP_FILE_ID;
}

/* The symbolic link to the program, for a program whose path cannot be written
 * as it is in a desktop file. */
static QString ownProgramLink()
{
	return QStandardPaths::writableLocation(QStandardPaths::GenericDataLocation) + "/retroshare/link-handler";
}

/* True when the path can be the Exec of a desktop file without any quoting.
 * xdg-open and xdg-mime (xdg-utils) take the first word of Exec as it is: a
 * quoted path starts nothing on the desktops they serve themselves (sway, i3,
 * LXDE...) and xdg-mime does not see the registration. */
static bool isPlainPath(const QString& path)
{
	for(const QChar c : path)
		if(!c.isLetterOrNumber() && !QString("/._+-@,:").contains(c))
			return false;

	return path.startsWith('/');
}

/* Runs xdg-mime with args. done gets whether it started, its exit code and its
 * output. */
static void runXdgMime(QObject *context, const QStringList& args,
                       std::function<void(bool started, int exitCode, const QString& out, const QString& err)> done)
{
	// Starting a process makes the calling thread wait until the child runs the
	// program: on a cold or busy disk, loading the xdg-mime shell script and its
	// interpreter froze the GUI thread for seconds each time Preferences > General
	// was shown. xdg-mime is started and waited for on a pool thread, and the
	// result is handed to the GUI thread. The global pool is waited for when the
	// application ends.
	QPointer<QObject> ctx(context);

	QThreadPool::globalInstance()->start([ctx, args, done]()
	{
		QProcess process;
		process.start("xdg-mime", args);

		const bool started = process.waitForStarted(10000);
		int exitCode = -1;
		QString out, err;

		if(started)
		{
			// xdg-mime is a shell script that may ask the desktop environment:
			// do not wait forever for it.
			if(!process.waitForFinished(10000))
			{
				process.kill();
				process.waitForFinished(1000);
			}

			exitCode = (process.exitStatus() == QProcess::NormalExit) ? process.exitCode() : -1;
			out = QString::fromLocal8Bit(process.readAllStandardOutput());
			err = QString::fromLocal8Bit(process.readAllStandardError());
		}

		deliver(ctx, [done, started, exitCode, out, err]() { done(started, exitCode, out, err); });
	});
}

/* The desktop file with this ID, searched in ~/.local/share/applications then
 * in the system directories. A file in a subdirectory has an ID with '-' in
 * place of each '/'. */
static QString findDesktopFile(const QString& id)
{
	QString byName;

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

			// xdg-mime may give the name of such a file without its directory.
			if(byName.isEmpty() && it.fileName() == id)
				byName = path;
		}
	}

	return byName;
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

/* The first argument of an Exec value, the program, unquoted. */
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

	return arg.replace("%%", "%");
}

/* True when the lists of the user name this desktop file for the links: the list of
 * the desktop, then the common one. xdg-mime passes over a name whose file is gone,
 * and finds a program that no list names; other programs do not. */
static bool isFirstChoice(const QString& desktopId)
{
	const QString key = QString(MIME_TYPE) + "=";
	QStringList names;

	for(const QString& desktop : qEnvironmentVariable("XDG_CURRENT_DESKTOP").toLower().split(':'))
		if(!desktop.isEmpty() && !desktop.contains('/'))
			names.append(desktop + "-mimeapps.list");

	names.append("mimeapps.list");

	for(const QString& name : names)
	{
		QFile file(QStandardPaths::writableLocation(QStandardPaths::GenericConfigLocation) + "/" + name);

		if(!file.open(QIODevice::ReadOnly | QIODevice::Text))
			continue;

		bool inDefaults = false;

		while(!file.atEnd())
		{
			const QString line = QString::fromUtf8(file.readLine()).trimmed();

			if(line.startsWith('['))
				inDefaults = (line == "[Default Applications]");
			else if(inDefaults && line.startsWith(key))
				return line.mid(key.size()).section(';', 0, 0).trimmed() == desktopId;
		}
	}

	return false;
}

/* The program of the registration made for the user, empty if there is none.
 * quoted: in the form that some desktops do not start. */
static QString registeredProgram(bool *quoted)
{
	const QString exec = desktopEntryExec(ownDesktopFile());
	const QString program = firstExecArgument(exec);

	*quoted = exec.startsWith('"');

	if(program == ownProgramLink())
		return QFileInfo(program).symLinkTarget();

	return program;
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
		// Not MISSING: another process may see more directories than this one.
		state.error = Tr::tr("the desktop file %1 was not found").arg(desktopId);
		return state;
	}

	const QString exec = desktopEntryExec(desktopFile);
	QString program = firstExecArgument(exec);

	state.details = desktopFile + "\nExec=" + exec;
	state.ours = (desktopFile == ownDesktopFile());

	if(program.isEmpty())
	{
		// Started by D-Bus activation.
		state.kind = State::OTHER_PROGRAM;
		state.program = desktopFile;
		return state;
	}

	if(!program.contains('/'))
	{
		const QString found = QStandardPaths::findExecutable(program);

		if(!found.isEmpty())
			program = found;
	}

	const bool exists = program.contains('/') && QFileInfo(program).isFile();

	if(!exists)
		state.kind = State::MISSING;
	else if(sameFile(program, thisProgram()))
		state.kind = State::THIS_PROGRAM;
	else
		state.kind = State::OTHER_PROGRAM;

	state.unreliable = state.ours && (exec.startsWith('"') || !isFirstChoice(DESKTOP_FILE_ID));
	state.program = (program == ownProgramLink()) ? QFileInfo(program).symLinkTarget() : program;

	return state;
}

/* Writes the desktop file that runs this program. Returns the error. */
static QString writeDesktopFile()
{
	const QString program = thisProgram();
	const QString link = ownProgramLink();
	const bool plain = isPlainPath(program);

	if(!plain && !isPlainPath(link))
		return Tr::tr("The path %1 has characters that a desktop file cannot hold.").arg(link);

	if(QFileInfo(link).isSymLink() && !QFile::remove(link))
		return Tr::tr("Could not write %1.").arg(link);

	if(!plain && (!QDir().mkpath(QFileInfo(link).path()) || !QFile::link(program, link)))
		return Tr::tr("Could not write %1.").arg(link);

	const QString path = ownDesktopFile();

	if(!QDir().mkpath(QFileInfo(path).path()))
		return Tr::tr("Could not write %1.").arg(path);

	QSaveFile file(path);

	const QString content =
	        "[Desktop Entry]\n"
	        "Type=Application\n"
	        "Name=RetroShare links\n"
	        "Comment=Opens " URL_SCHEME ":// links in RetroShare\n"
	        "Exec=" + (plain ? program : link) + " %U\n"
	        "MimeType=" + QString(MIME_TYPE) + ";\n"
	        "NoDisplay=true\n"
	        "Terminal=false\n";

	if(!file.open(QIODevice::WriteOnly | QIODevice::Text) || file.write(content.toUtf8()) < 0 || !file.commit())
		return Tr::tr("Could not write %1.").arg(path) + " " + file.errorString();

	return QString();
}

static QString removeDesktopFile()
{
	const QString path = ownDesktopFile();
	const QString link = ownProgramLink();

	if(QFile::exists(path) && !QFile::remove(path))
		return Tr::tr("Could not remove %1.").arg(path);

	if(QFileInfo(link).isSymLink())
		QFile::remove(link);

	return QString();
}

static QString xdgMimeError(bool started, int exitCode, const QString& err)
{
	if(!started)
		return Tr::tr("xdg-mime is not installed (package xdg-utils).");

	if(exitCode < 0)
		return Tr::tr("xdg-mime did not answer.");

	return Tr::tr("xdg-mime failed: %1").arg(err.trimmed().isEmpty() ? QString::number(exitCode) : err.trimmed());
}

#elif defined(Q_OS_WIN)

static const char CLASSES_KEY[] = "HKEY_CURRENT_USER\\Software\\Classes\\" URL_SCHEME;

static QString windowsCommand()
{
	return "\"" + QDir::toNativeSeparators(thisProgram()) + "\" -r \"%1\"";
}

static bool isOwnCommand(const QString& command)
{
	return QRegularExpression("^\"[^\"%]+\" -r \"%1\"$").match(command).hasMatch();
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

	state.details = "HKEY_CLASSES_ROOT\\" URL_SCHEME "\\shell\\open\\command\n" + value;

	QSettings userCommand(QString(CLASSES_KEY) + "\\shell\\open\\command", QSettings::NativeFormat);
	state.ours = isOwnCommand(userCommand.value("Default").toString().trimmed());

	// Only a quoted absolute path names its program for sure: the others (path
	// cut at a space, environment variable, rundll32...) are not looked up.
	const QString program = value.startsWith('"') ? value.mid(1, value.indexOf('"', 1) - 1) : QString();

	if(program.isEmpty() || program.contains('%') || !QFileInfo(program).isAbsolute())
	{
		state.kind = State::OTHER_PROGRAM;
		state.program = value;
		return state;
	}

	state.program = QDir::toNativeSeparators(program);

	if(!QFileInfo(program).isFile())
		state.kind = State::MISSING;
	else if(sameFile(program, thisProgram()))
		state.kind = State::THIS_PROGRAM;
	else
		state.kind = State::OTHER_PROGRAM;

	return state;
}

/* The program of the registration made for the user, empty if there is none in
 * the form that windowsRegister() writes. */
static QString registeredProgram(bool *quoted)
{
	*quoted = false;

	QSettings command(QString(CLASSES_KEY) + "\\shell\\open\\command", QSettings::NativeFormat);
	const QString value = command.value("Default").toString().trimmed();

	if(!isOwnCommand(value))
		return QString();

	return QDir::fromNativeSeparators(value.mid(1, value.indexOf('"', 1) - 1));
}

static QString windowsRegister()
{
	// Windows would read it as an environment variable.
	if(thisProgram().contains('%'))
		return Tr::tr("The path %1 has characters that the registry cannot hold.").arg(thisProgram());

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

static QString windowsUnregister()
{
	QSettings classes("HKEY_CURRENT_USER\\Software\\Classes", QSettings::NativeFormat);
	classes.remove(URL_SCHEME);
	classes.sync();

	if(classes.status() != QSettings::NoError)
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
	// program to register is the .AppImage file itself. The variables are also
	// inherited from another AppImage (an IDE, a terminal) that starts this
	// program, so APPIMAGE is ours only when this program runs under APPDIR.
	const QString appImage = qEnvironmentVariable("APPIMAGE");
	const QString appDir = qEnvironmentVariable("APPDIR");
	const QString mount = appDir.isEmpty() ? QString() : QFileInfo(appDir).canonicalFilePath();
	const QString program = QFileInfo(QCoreApplication::applicationFilePath()).canonicalFilePath();

	if(!mount.isEmpty() && program.startsWith(mount + "/") && QFileInfo(appImage).isFile())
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

		// On Plasma 5 xdg-mime exits with 4 and prints nothing when no program
		// is registered.
		const bool none = (exitCode == 4 && out.trimmed().isEmpty() && err.trimmed().isEmpty());

		if(started && (exitCode == 0 || none))
			state = linuxState(out.section('\n', 0, 0).trimmed());
		else
			state.error = xdgMimeError(started, exitCode, err);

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

void registerThisProgram(QObject *context, std::function<void(const QString& error)> done)
{
	const std::function<void(const QString&)> callback = [done](const QString& error)
	{
		if(error.isEmpty())
			Settings->setValue(LAST_PROGRAM_KEY, thisProgram());

		done(error);
	};

#if defined(Q_OS_LINUX)
	// xdg-mime replaces the file: one that another tool manages would be lost.
	const QFileInfo list(QStandardPaths::writableLocation(QStandardPaths::GenericConfigLocation) + "/mimeapps.list");

	if(list.isSymLink() || (list.exists() && !list.isWritable()))
	{
		const QString error = Tr::tr("%1 is a symbolic link or is read-only: another tool manages it.").arg(list.filePath());
		deliver(context, [callback, error]() { callback(error); });
		return;
	}

	const bool existed = QFile::exists(ownDesktopFile());
	const QString error = writeDesktopFile();

	if(!error.isEmpty())
	{
		deliver(context, [callback, error]() { callback(error); });
		return;
	}

	runXdgMime(context, QStringList() << "default" << DESKTOP_FILE_ID << MIME_TYPE,
	           [callback, existed](bool started, int exitCode, const QString&, const QString& err)
	{
		if(started && exitCode == 0)
		{
			callback(QString());
			return;
		}

		// Left in place, the new file would still be a candidate.
		if(!existed)
			removeDesktopFile();

		callback(xdgMimeError(started, exitCode, err));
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

bool canUnregister()
{
#if defined(Q_OS_LINUX) || defined(Q_OS_WIN)
	return true;
#else
	return false;
#endif
}

void unregister(QObject *context, std::function<void(const QString& error)> callback)
{
#if defined(Q_OS_LINUX) || defined(Q_OS_WIN)
	bool quoted;
	const QString program = registeredProgram(&quoted);
	QString error;

	if(QFileInfo(program).isFile() && !sameFile(program, thisProgram()))
		error = Tr::tr("The links now open with another RetroShare, %1").arg(program);
	else
#	if defined(Q_OS_LINUX)
		error = removeDesktopFile();
#	else
		error = windowsUnregister();
#	endif
#else
	const QString error = Tr::tr("Not supported on this system.");
#endif
	deliver(context, [callback, error]() { callback(error); });
}

static void renew()
{
	registerThisProgram(qApp, [](const QString& error)
	{
		if(error.isEmpty())
			RsInfo() << "Registered " << thisProgram().toStdString()
			         << " to open " URL_SCHEME ":// links";
		else
			RsWarn() << "Could not register " << thisProgram().toStdString()
			         << " to open " URL_SCHEME ":// links: " << error.toStdString();
	});
}

/* True the first time that this program is started with this profile. */
static bool isFirstStart()
{
	const QString program = thisProgram();
	QStringList started = Settings->value(STARTED_PROGRAMS_KEY, QStringList()).toStringList();

	if(!started.isEmpty() && started.last() == program)
		return false;

	const bool first = (started.removeAll(program) == 0);

	started.append(program);

	while(started.size() > STARTED_PROGRAMS_MAX)
		started.removeFirst();

	Settings->setValue(STARTED_PROGRAMS_KEY, started);

	return first;
}

void renewAtStartup()
{
	const bool first = isFirstStart();
	const QString last = Settings->value(LAST_PROGRAM_KEY, QString()).toString();

#if defined(Q_OS_LINUX) || defined(Q_OS_WIN)
	bool quoted = false;
	const QString program = registeredProgram(&quoted);

	if(program.isEmpty())
		return;

	if(sameFile(program, thisProgram()))
	{
#	if defined(Q_OS_LINUX)
		// The choice of the user does not change, only the form of the file.
		if(quoted)
			writeDesktopFile();
#	endif
		if(last != thisProgram())
			Settings->setValue(LAST_PROGRAM_KEY, thisProgram());

		return;
	}

	// Without the local server a link would start a second RetroShare.
	if(!Settings->getUseLocalServer())
		return;

	const bool gone = !QFileInfo(program).isFile();

	if(!gone && (!first || !sameFile(program, last)))
		return;

#	if defined(Q_OS_LINUX)
	// xdg-mime also answers "none" when it fails, or cannot see the program.
	if(gone && !isFirstChoice(DESKTOP_FILE_ID))
		return;
#	endif

	query(qApp, [gone, program](const State& state)
	{
		if(gone ? (state.kind == State::NONE || (state.kind == State::MISSING && state.ours))
		        : (state.kind == State::OTHER_PROGRAM && state.ours && sameFile(state.program, program)))
			renew();
	});
#else
	if(!first || last.isEmpty() || sameFile(last, thisProgram()))
		return;

	// Started from a disk image, or from a copy that macOS made: this path does not last.
	if(thisProgram().startsWith("/Volumes/") || thisProgram().contains("/AppTranslocation/"))
		return;

	query(qApp, [last](const State& state)
	{
		if(state.kind == State::OTHER_PROGRAM && sameFile(state.program, last))
			renew();
	});
#endif
}

} // namespace UrlSchemeHandler
