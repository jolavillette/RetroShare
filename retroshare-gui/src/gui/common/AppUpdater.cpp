/*******************************************************************************
 * gui/common/AppUpdater.cpp                                                   *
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

#include "AppUpdater.h"

#include <QApplication>
#include <QCryptographicHash>
#include <QDesktopServices>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QPointer>
#include <QProcess>
#include <QRegularExpression>
#include <QSysInfo>
#include <QTextDocument>
#include <QTimer>
#include <QUrl>
#include <QVariantMap>
#include <QWidget>

#include <algorithm>
#include <cstdio>
#include <set>

#if defined(Q_OS_LINUX) || defined(Q_OS_MACOS)
#	include <fcntl.h>
#	include <unistd.h>
#endif

#include "gui/MainWindow.h"
#include "gui/settings/rsharesettings.h"
#include "idle/idle.h"
#include "rshare.h"
#include "util/misc.h"
#include "util/qtthreadsutils.h"
#include "util/rsthreads.h"
#include "util/rsdebug.h"

#include "retroshare/rsfiles.h"
#include "retroshare/rsgxschannels.h"
#include "retroshare/rsgxsflags.h"
#include "retroshare/rsinit.h"

// The update channel of the application, and how many of its newest posts
// are looked at: it also holds the packages of the other platforms.
/* The channel this build updates itself from: CMake's RS_UPDATE_CHANNEL
 * (-DRS_UPDATE_CHANNEL=<channel id>). Without it the build does not update
 * itself. */
#ifndef RS_UPDATE_CHANNEL
#	define RS_UPDATE_CHANNEL ""
#endif
static const char UPDATE_CHANNEL[] = RS_UPDATE_CHANNEL;

bool AppUpdater::hasChannel() { return UPDATE_CHANNEL[0] != '\0'; }
// Each version posts a package per platform: a platform that gets one now and
// then (Windows 8.1) is still found some versions later.
static const int POSTS_LOOKED_AT = 60;

static const char SETTINGS_GROUP[] = "Updates";
static const char SETTINGS_AUTOMATIC[] = "Automatic";
static const char SETTINGS_WHEN_IDLE[] = "InstallWhenIdle";
// The version whose installation failed last: no longer installed by itself.
static const char SETTINGS_FAILED[] = "FailedVersion";
static const int IDLE_BEFORE_INSTALL_S = 10 * 60;

static const int FIRST_CHECK_MS = 2 * 60 * 1000;
static const int CHECK_EVERY_MS = 60 * 60 * 1000;
static const int AFTER_NEW_POST_MS = 30 * 1000;

AppUpdater *AppUpdater::instance()
{
	static AppUpdater *updater = new AppUpdater(qApp);
	return updater;
}

AppUpdater::AppUpdater(QObject *parent)
    : QObject(parent), mState(State::Idle), mProgress(-1), mSize(0),
      mBusy(false), mStarted(false), mIdle(nullptr), mEventHandlerId(0)
{
	mHourly = new QTimer(this);
	mHourly->setInterval(CHECK_EVERY_MS);
	connect(mHourly, &QTimer::timeout, this, &AppUpdater::check);

	mPoll = new QTimer(this);
	mPoll->setInterval(2000);
	connect(mPoll, &QTimer::timeout, this, &AppUpdater::pollDownload);

	if(packageKind().isEmpty())
		mState = State::Unsupported;
}

AppUpdater::~AppUpdater()
{
	if(mEventHandlerId)
		rsEvents->unregisterEventsHandler(mEventHandlerId);
	delete mIdle;
}

void AppUpdater::start()
{
	if(mStarted)
		return;
	mStarted = true;
	reportPreviousUpdate();
	if(packageKind().isEmpty() || !hasChannel())
		return;

	// A new post in the update channel: look at it a little later, once its
	// content is stored.
	rsEvents->registerEventsHandler(
	            [this](std::shared_ptr<const RsEvent> event)
	{
		RsQThreadUtils::postToObject([=]() { handleEvent(event); }, this);
	}, mEventHandlerId, RsEventType::GXS_CHANNELS);

	// A first look after the start, automatic updates on or not: it follows
	// the channel, so that its new posts come to this node, and says whether
	// a newer version is there. Only the automatic updates look every hour.
	QTimer::singleShot(FIRST_CHECK_MS, this, &AppUpdater::check);
	if(automatic())
		mHourly->start();
}

void AppUpdater::handleEvent(std::shared_ptr<const RsEvent> event)
{
	// Looked at with the automatic updates off too: a look costs nothing, and
	// waiting for the user to open Updates made a new version look missing.
	const RsGxsChannelEvent *e = dynamic_cast<const RsGxsChannelEvent*>(event.get());
	if(!e)
		return;
	if(e->mChannelGroupId != RsGxsGroupId(std::string(UPDATE_CHANNEL)))
		return;
	if(e->mChannelEventCode == RsChannelEventCode::NEW_MESSAGE)
		QTimer::singleShot(AFTER_NEW_POST_MS, this, &AppUpdater::check);
}

bool AppUpdater::automatic() const
{
	return Settings->valueFromGroup(SETTINGS_GROUP, SETTINGS_AUTOMATIC, false).toBool();
}

void AppUpdater::setAutomatic(bool on)
{
	Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_AUTOMATIC, on);
	if(on && !packageKind().isEmpty())
	{
		mHourly->start();
		check();
	}
	else
		mHourly->stop();
	watchIdle();
	emit changed();
}

static bool failedBefore(const QString& version)
{
	return Settings->valueFromGroup(SETTINGS_GROUP, SETTINGS_FAILED, QString()).toString() == version;
}

bool AppUpdater::installWhenIdle() const
{
	return Settings->valueFromGroup(SETTINGS_GROUP, SETTINGS_WHEN_IDLE, false).toBool();
}

void AppUpdater::setInstallWhenIdle(bool on)
{
	Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_WHEN_IDLE, on);
	watchIdle();
	emit changed();
}

/* A downloaded version, both switches on: watch how long nobody has used
 * this computer, and install once it is 10 minutes. A version whose
 * installation failed waits for the user: tried again by itself, it would
 * stop the node each time. */
void AppUpdater::watchIdle()
{
	const bool wanted = mState == State::Ready && automatic() && installWhenIdle()
	                    && !failedBefore(mVersion);
	if(!wanted)
	{
		if(mIdle)
			mIdle->stop();
		return;
	}
	if(!mIdle)
	{
		mIdle = new Idle();
		connect(mIdle, qOverload<int>(&Idle::secondsIdle), this, &AppUpdater::idleFor);
	}
	if(!mIdle->isActive())
		mIdle->start();
}

void AppUpdater::idleFor(int seconds)
{
	if(seconds < IDLE_BEFORE_INSTALL_S || mState != State::Ready || !automatic() || !installWhenIdle())
		return;
	mIdle->stop();
	RsInfo() << "Updates: nobody used this computer for " << seconds << " s, installing "
	         << mVersion.toStdString();
	install();
}

void AppUpdater::setState(State state, const QString& message)
{
	mState = state;
	mMessage = message;
	emit changed();
}

QString AppUpdater::ownVersion()
{
	return RsApplication::retroshareVersion() + " lib " + RsApplication::libretroshareVersion();
}

QString AppUpdater::platformName()
{
#if defined(Q_OS_WIN)
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
	// Qt6 needs Windows 10: a Qt5 build (Windows 8.1) takes the Qt5 packages
	// only, and the other Windows builds never take them.
	return "windows-qt5";
#else
	return "windows";
#endif
#elif defined(Q_OS_MACOS)
	return "macos";
#elif defined(Q_OS_LINUX)
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
	// The Qt5 AppImage is the one for older systems: the Qt6 one needs a newer
	// glibc and would not start there.
	return "linux-qt5";
#else
	return "linux";
#endif
#else
	return QString();
#endif
}

QString AppUpdater::packageKind()
{
#if defined(Q_OS_WIN)
	// A portable copy keeps its profile in its own folder (Data): it takes the
	// portable package, unpacked over its folder. The installer would make
	// another installation, with another profile.
	return RsInit::isPortable() ? QString("portable") : QString("installer");
#elif defined(Q_OS_MACOS)
	return "dmg";
#elif defined(Q_OS_LINUX)
	// Only an AppImage updates itself: a build installed in a folder is
	// updated by its build cycle.
	return qEnvironmentVariableIsEmpty("APPIMAGE") ? QString() : QString("appimage");
#else
	return QString();
#endif
}

QString AppUpdater::abiName()
{
	const QString cpu = QSysInfo::currentCpuArchitecture();
	if(cpu == "x86_64" || cpu == "amd64")
		return "x86_64";
	if(cpu == "arm64" || cpu == "aarch64")
		return "arm64";
	return cpu;
}

/* The application bundle this process runs from (macOS), or empty. */
static QString runningBundle()
{
	QDir dir(QCoreApplication::applicationDirPath()); // <bundle>.app/Contents/MacOS
	if(!dir.cdUp() || !dir.cdUp())
		return QString();
	const QString bundle = dir.absolutePath();
	return bundle.endsWith(".app") ? bundle : QString();
}

QString AppUpdater::installBlocker()
{
	if(packageKind().isEmpty())
		return tr("This copy does not update itself: its build cycle updates it.");
#if defined(Q_OS_WIN)
	if(RsInit::isPortable() && !QFileInfo(QCoreApplication::applicationDirPath()).isWritable())
		return tr("The folder of RetroShare (%1) cannot be written by your account.")
		        .arg(QCoreApplication::applicationDirPath());
#elif defined(Q_OS_LINUX)
	const QString appImage = qEnvironmentVariable("APPIMAGE");
	if(!QFileInfo(QFileInfo(appImage).absolutePath()).isWritable())
		return tr("The folder of the AppImage (%1) cannot be written by your account.")
		        .arg(QFileInfo(appImage).absolutePath());
#elif defined(Q_OS_MACOS)
	const QString bundle = runningBundle();
	if(bundle.isEmpty())
		return tr("This build does not run from an application bundle.");
	if(!QFileInfo(QFileInfo(bundle).absolutePath()).isWritable())
		return tr("The folder of the application (%1) cannot be written by your account.")
		        .arg(QFileInfo(bundle).absolutePath());
#endif
	return QString();
}

/* The "key: value" lines at the head of a post. A post written with the
 * desktop is HTML: its text is read first. */
static QMap<QString, QString> postHeader(const QString& message)
{
	QString text = message;
	if(Qt::mightBeRichText(message))
	{
		QTextDocument document;
		document.setHtml(message);
		text = document.toPlainText();
	}
	static const QRegularExpression line("^\\s*([a-z0-9]+):\\s*(.*\\S)\\s*$");
	QMap<QString, QString> header;
	for(const QString& l : text.split('\n'))
	{
		if(l.trimmed().isEmpty())
		{
			if(header.isEmpty())
				continue;
			break;
		}
		const QRegularExpressionMatch m = line.match(l);
		if(!m.hasMatch())
			break;
		header.insert(m.captured(1), m.captured(2));
	}
	return header;
}

static QString packageSuffix(const QString& kind)
{
	if(kind == "appimage") return ".appimage";
	if(kind == "installer") return ".exe";
	if(kind == "portable") return ".zip";
	if(kind == "dmg") return ".dmg";
	return QString();
}

void AppUpdater::check()
{
	if(mBusy || packageKind().isEmpty())
		return;
	if(mState == State::Downloading || mState == State::Ready)
		return; // what was found is on its way, or waits for Install

	mBusy = true;
	setState(State::Checking, tr("Looking at the update channel..."));

	// Blocking calls of the channel service: off the GUI thread.
	QPointer<AppUpdater> self(this);
	RsThread::async([self]()
	{
		const RsGxsGroupId channelId = RsGxsGroupId(std::string(UPDATE_CHANNEL));
		bool known = false;
		QList<QVariantMap> posts;

		std::vector<RsGxsChannelGroup> groups;
		if(rsGxsChannels->getChannelsInfo({channelId}, groups) && !groups.empty())
		{
			known = true;
			// Followed, so that it keeps coming to this node.
			if(!IS_GROUP_SUBSCRIBED(groups.front().mMeta.mSubscribeFlags))
				rsGxsChannels->subscribeToChannel(channelId, true);

			std::vector<RsMsgMetaData> metas;
			rsGxsChannels->getContentSummaries(channelId, metas);
			std::sort(metas.begin(), metas.end(), [](const RsMsgMetaData& a, const RsMsgMetaData& b)
			{ return a.mPublishTs > b.mPublishTs; });

			std::set<RsGxsMessageId> ids;
			for(const RsMsgMetaData& m : metas)
			{
				if((int)ids.size() >= POSTS_LOOKED_AT)
					break;
				ids.insert(m.mMsgId);
			}

			std::vector<RsGxsChannelPost> found;
			std::vector<RsGxsComment> comments;
			std::vector<RsGxsVote> votes;
			if(!ids.empty() && rsGxsChannels->getChannelContent(channelId, ids, found, comments, votes))
			{
				std::sort(found.begin(), found.end(), [](const RsGxsChannelPost& a, const RsGxsChannelPost& b)
				{ return a.mMeta.mPublishTs > b.mMeta.mPublishTs; });
				for(const RsGxsChannelPost& p : found)
				{
					QVariantList files;
					for(const RsGxsFile& f : p.mFiles)
					{
						QVariantMap file;
						file["name"] = QString::fromUtf8(f.mName.c_str());
						file["hash"] = QString::fromStdString(f.mHash.toStdString());
						file["size"] = (qulonglong)f.mSize;
						files << file;
					}
					QVariantMap post;
					post["text"] = QString::fromUtf8(p.mMsg.c_str());
					post["files"] = files;
					post["published"] = (qlonglong)p.mMeta.mPublishTs;
					posts << post;
				}
			}
		}

		RsQThreadUtils::postToObject([self, known, posts]()
		{
			if(self)
				self->checked(known, posts);
		}, qApp);
	});
}

void AppUpdater::checked(bool channelKnown, const QList<QVariantMap>& posts)
{
	mBusy = false;
	if(!channelKnown)
	{
		setState(State::Failed, tr("The update channel is not on this node yet: it comes "
		                           "from your friends. Try again later."));
		return;
	}

	struct Package { QString version, name, hash, md5; quint64 size; qint64 published; };
	QList<Package> mine; // newest post first

	const QString suffix = packageSuffix(packageKind());
	for(const QVariantMap& post : posts)
	{
		const QMap<QString, QString> header = postHeader(post["text"].toString());
		if(header.value("platform") != platformName() || header.value("package") != packageKind()
		        || header.value("abi") != abiName() || header.value("version").isEmpty())
			continue;

		for(const QVariant& v : post["files"].toList())
		{
			const QVariantMap file = v.toMap();
			if(!file["name"].toString().toLower().endsWith(suffix))
				continue;
			mine << Package { header.value("version"), file["name"].toString(),
			                  file["hash"].toString(), header.value("md5").toLower(),
			                  file["size"].toULongLong(), post["published"].toLongLong() };
			break;
		}
	}

	const QString own = ownVersion();
	if(mine.isEmpty())
	{
		setState(State::UpToDate, tr("No version for this system in the update channel yet."));
		return;
	}

	// The newest one is an update unless it is this very version. When this
	// version is in the channel, what was posted after it is newer; when it is
	// not (a build not posted, or posted long ago), a package posted after this
	// program was built is newer. The commit counts say nothing: they can
	// start again from a small number.
	const Package& newest = mine.first();
	bool newer;
	if(newest.version == own)
		newer = false;
	else if(std::any_of(mine.begin(), mine.end(), [&own](const Package& p) { return p.version == own; }))
		newer = true;
	else
		newer = newest.published > RsApplication::buildTime().toSecsSinceEpoch();

	if(!newer)
	{
		setState(State::UpToDate, tr("This is the latest version (%1).").arg(own));
		return;
	}

	mVersion = newest.version;
	mFileName = newest.name;
	mHash = newest.hash;
	mMd5 = newest.md5;
	mSize = newest.size;
	mPath.clear();
	setState(State::Available, tr("Version %1 is available (%2).")
	         .arg(mVersion, misc::friendlyUnit(mSize)));

	if(automatic())
		download();
	else if(mAnnounced != mVersion && MainWindow::getInstance())
	{
		// Only said, once per version: Preferences, Updates downloads and
		// installs it.
		mAnnounced = mVersion;
		QMetaObject::invokeMethod(MainWindow::getInstance(), "displaySystrayMsg",
		                          Q_ARG(QString, tr("Update available")),
		                          Q_ARG(QString, tr("Version %1 is in the update channel: download and "
		                                            "install it in Preferences, Updates.").arg(mVersion)));
	}
}

/* The full path of a file the core has: a complete download may give its
 * directory or the file itself. */
static QString filePath(const FileInfo& info)
{
	const QString path = QString::fromUtf8(info.path.c_str());
	if(QFileInfo(path).isDir())
		return QDir(path).filePath(QString::fromUtf8(info.fname.c_str()));
	return path;
}

void AppUpdater::download()
{
	if(mHash.isEmpty() || mState == State::Downloading || mState == State::Ready)
		return;

	const RsFileHash hash(mHash.toStdString());
	FileInfo info;
	if(rsFiles->alreadyHaveFile(hash, info))
	{
		downloaded(filePath(info));
		return;
	}
	// Asking again for a file the core already downloads continues it.
	rsFiles->FileRequest(mFileName.toUtf8().constData(), hash, mSize, "",
	                     RS_FILE_REQ_ANONYMOUS_ROUTING, std::list<RsPeerId>());
	mProgress = -1;
	setState(State::Downloading, tr("Downloading version %1...").arg(mVersion));
	mPoll->start();
}

void AppUpdater::pollDownload()
{
	const RsFileHash hash(mHash.toStdString());
	FileInfo info;
	if(rsFiles->alreadyHaveFile(hash, info))
	{
		mPoll->stop();
		downloaded(filePath(info));
		return;
	}
	if(!rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
		return; // not known yet
	if(info.downloadStatus == FT_STATE_COMPLETE)
	{
		mPoll->stop();
		downloaded(filePath(info));
		return;
	}
	const int progress = info.size ? int(info.transfered * 100 / info.size) : -1;
	if(progress != mProgress)
	{
		mProgress = progress;
		emit changed();
	}
}

void AppUpdater::downloaded(const QString& path)
{
	if(mMd5.isEmpty())
	{
		setState(State::Failed, tr("The post of version %1 gives no md5: the package "
		                           "cannot be checked, it is not installed.").arg(mVersion));
		return;
	}
	mProgress = 100;
	setState(State::Downloading, tr("Checking the package..."));

	QPointer<AppUpdater> self(this);
	const QString md5 = mMd5;
	RsThread::async([self, path, md5]()
	{
		QFile file(path);
		QCryptographicHash hash(QCryptographicHash::Md5);
		const bool read = file.open(QIODevice::ReadOnly) && hash.addData(&file);
		const bool ok = read && QString::fromLatin1(hash.result().toHex()) == md5;

		RsQThreadUtils::postToObject([self, path, read, ok]()
		{
			if(!self)
				return;
			if(!read)
				self->setState(State::Failed, tr("Cannot read the downloaded package %1.").arg(path));
			else if(!ok)
				self->setState(State::Failed, tr("The downloaded package does not match its md5: "
				                                 "it is not installed."));
			else
				self->ready(path);
		}, qApp);
	});
}

void AppUpdater::ready(const QString& path)
{
	mPath = path;
	setState(State::Ready, tr("Version %1 is downloaded and checked.").arg(mVersion)
	         + (automatic() && installWhenIdle() && !failedBefore(mVersion)
	            ? " " + tr("It installs by itself once nobody has used this computer for 10 minutes.")
	            : QString()));
	watchIdle();

	// Announced once per version; installing waits for the user.
	if(automatic() && mNotified != mVersion && MainWindow::getInstance())
	{
		mNotified = mVersion;
		QMetaObject::invokeMethod(MainWindow::getInstance(), "displaySystrayMsg",
		                          Q_ARG(QString, tr("Update ready")),
		                          Q_ARG(QString, tr("Version %1 is ready: install it in "
		                                            "Preferences, Updates.").arg(mVersion)));
	}
}

/* The state of an update across the restart, in the profile's folder (Data
 * for a portable copy): "state=pending" with from=, to= and backup= written
 * before the update; the script that replaces the application writes
 * "state=failed" and reason= when it had to put the previous version back;
 * the new version removes the file once it has started. */
static QString stateFile()
{
	return QDir(QString::fromUtf8(RsAccounts::ConfigDirectory().c_str())).filePath("update-state.txt");
}

static QString logFile()
{
	return QDir(QString::fromUtf8(RsAccounts::ConfigDirectory().c_str())).filePath("update.log");
}

static QMap<QString, QString> readState()
{
	QMap<QString, QString> state;
	QFile file(stateFile());
	if(!file.open(QIODevice::ReadOnly | QIODevice::Text))
		return state;
	for(const QString& line : QString::fromUtf8(file.readAll()).split('\n'))
	{
		const int equal = line.indexOf('=');
		if(equal > 0)
			state.insert(line.left(equal).trimmed(), line.mid(equal + 1).trimmed());
	}
	return state;
}

void AppUpdater::reportPreviousUpdate()
{
	const QMap<QString, QString> state = readState();
	if(state.isEmpty())
		return;
	QFile::remove(stateFile());

	const QString from = state.value("from"), to = state.value("to");
	if(state.value("state") == "pending" && to == ownVersion())
	{
		// Started: the copy of the previous version is not needed any more.
		const QString backup = state.value("backup");
		if(!backup.isEmpty())
		{
			if(QFileInfo(backup).isDir())
				QDir(backup).removeRecursively();
			else
				QFile::remove(backup);
		}
		setState(State::UpToDate, tr("Updated from %1 to %2.").arg(from, to));
		return;
	}
	Settings->setValueToGroup(SETTINGS_GROUP, SETTINGS_FAILED, to);
	const QString reason = state.value("reason", tr("the new version did not start"));
	setState(State::Failed, tr("The update to %1 failed (%2): this is %3 again. Details in %4.")
	         .arg(to, reason, ownVersion(), logFile()));
	if(MainWindow::getInstance())
		QMetaObject::invokeMethod(MainWindow::getInstance(), "displaySystrayMsg",
		                          Q_ARG(QString, tr("Update failed")), Q_ARG(QString, mMessage));
}

static bool writeState(const QString& from, const QString& to, const QString& backup)
{
	QFile file(stateFile());
	if(!file.open(QIODevice::WriteOnly | QIODevice::Truncate | QIODevice::Text))
		return false;
	file.write(QString("state=pending\nfrom=%1\nto=%2\nbackup=%3\n").arg(from, to, backup).toUtf8());
	return true;
}

#if defined(Q_OS_LINUX) || defined(Q_OS_MACOS)
/* Shell part shared by Linux and macOS: once the old process is gone and the
 * new version started, wait until it has started (the state file no longer
 * says pending), or put the previous version back if it stopped before.
 * Uses $STATE, $FROM, $TO, $NEWPID or $MATCH, and restore() / relaunch(). */
static const char SH_FAIL[] = R"SH(
fail() {
	echo "failed: $1"
	printf 'state=failed\nfrom=%s\nto=%s\nreason=%s\n' "$FROM" "$TO" "$1" > "$STATE"
}
watch() {
	n=0
	while [ $n -lt 300 ]; do
		sleep 2; n=$((n+1))
		grep -q '^state=pending' "$STATE" 2>/dev/null || { echo "started"; exit 0; }
		if [ $n -gt 10 ] && ! alive; then
			echo "the new version stopped before it started: back to the previous one"
			restore
			fail "the new version stopped before it started"
			relaunch
			exit 1
		fi
	done
	echo "still starting after 10 minutes: left as it is"
}
)SH";

/* The script outlives this process: without this it would keep the ports and
 * the lock file of this node open while the new version starts. */
static void closeFilesInChildren()
{
	const long limit = sysconf(_SC_OPEN_MAX);
	const int count = limit < 0 || limit > 65536 ? 65536 : int(limit);
	for(int fd = 3; fd < count; ++fd)
	{
		const int flags = fcntl(fd, F_GETFD);
		if(flags >= 0)
			fcntl(fd, F_SETFD, flags | FD_CLOEXEC);
	}
}
#endif

bool AppUpdater::launchInstaller(QString& error)
{
	const QString from = ownVersion();
	const qint64 pid = QCoreApplication::applicationPid();
#if defined(Q_OS_LINUX)
	// The new AppImage waits beside the running one; once this process is
	// gone the script keeps a copy of the running one (.previous), puts the
	// new one in its place and starts it.
	const QString appImage = qEnvironmentVariable("APPIMAGE");
	const QString next = appImage + ".update";
	QFile::remove(next);
	if(!QFile::copy(mPath, next))
	{
		error = tr("Cannot write %1.").arg(next);
		return false;
	}
	QFile::setPermissions(next, QFile::permissions(next) | QFileDevice::ExeOwner
	                      | QFileDevice::ExeGroup | QFileDevice::ExeOther);
	if(!writeState(from, mVersion, appImage + ".previous"))
	{
		QFile::remove(next);
		error = tr("Cannot write %1.").arg(stateFile());
		return false;
	}
	// The AppImage's runtime variables of this process must not reach the
	// new one.
	const QString script = QString(
	            "T=\"$0\"; PID=\"$1\"; STATE=\"$2\"; FROM=\"$4\"; TO=\"$5\"\n"
	            "exec >>\"$3\" 2>&1\n"
	            "echo \"$(date) update of $T from $FROM to $TO\"\n")
	        + SH_FAIL + QString(
	            "start() { env -u APPDIR -u APPIMAGE -u ARGV0 -u OWD -u LD_LIBRARY_PATH -u QT_PLUGIN_PATH \"$T\" & NEWPID=$!; }\n"
	            "alive() { kill -0 \"$NEWPID\" 2>/dev/null; }\n"
	            "restore() { mv -f \"$T.previous\" \"$T\"; }\n"
	            "relaunch() { start; }\n"
	            "while kill -0 \"$PID\" 2>/dev/null; do sleep 1; done\n"
	            "if ! cp -f \"$T\" \"$T.previous\"; then rm -f \"$T.update\"; fail \"cannot keep a copy of the running version\"; start; exit 1; fi\n"
	            "if ! mv -f \"$T.update\" \"$T\"; then fail \"cannot put the new version in place\"; start; exit 1; fi\n"
	            "start\n"
	            "watch\n");
	closeFilesInChildren();
	if(!QProcess::startDetached("/bin/sh", { "-c", script, appImage, QString::number(pid),
	                                         stateFile(), logFile(), from, mVersion }))
	{
		QFile::remove(stateFile());
		QFile::remove(next);
		error = tr("Cannot start the update.");
		return false;
	}
	return true;
#elif defined(Q_OS_WIN)
	if(!RsInit::isPortable())
	{
		// The installer asks for administrator rights and handles its own
		// failures; the application quits so that it can replace its files.
		if(!QDesktopServices::openUrl(QUrl::fromLocalFile(mPath)))
		{
			error = tr("Windows did not start the installer %1.").arg(mPath);
			return false;
		}
		return true;
	}
	// A portable copy: once this process is gone, the package is unpacked
	// aside, the files it replaces are copied into .update-old, its files are
	// written over them, and the new version is started. Nothing else in the
	// folder is touched: it can hold the user's own files. The package gives
	// nothing to the profile (Data) but its plugins, in Data\extensions6, the
	// only folder a portable copy loads them from.
	// Any failure copies the previous files back from .update-old, which is
	// removed only once all of them are back, and starts them again. A file
	// in use is tried again for 12 s; before each start, a missing program,
	// zlib1.dll or Qt DLL is logged and copied back when a copy of it is
	// there.
	const QString dir = QDir::toNativeSeparators(QCoreApplication::applicationDirPath());
	const QString backup = dir + "\\.update-old";
	if(!writeState(from, mVersion, backup))
	{
		error = tr("Cannot write %1.").arg(stateFile());
		return false;
	}
	static const char PS1[] = R"PS(param([string]$Exe, [string]$Zip, [int]$ProcId, [string]$State, [string]$Log, [string]$From, [string]$To)
$ErrorActionPreference = 'Stop'
function Say($t) {
	$line = (Get-Date -Format s) + ' ' + $t
	for ($n = 0; $n -lt 5; $n++) {
		try { Add-Content -LiteralPath $Log -Value $line; return } catch { Start-Sleep -Milliseconds 500 }
	}
}
function Fail($why) {
	Say "failed: $why"
	try { Set-Content -LiteralPath $State -Value @('state=failed', "from=$From", "to=$To", "reason=$why") }
	catch { Say "cannot write $State ($_)" }
}
$Dir = Split-Path -Parent $Exe
$Name = Split-Path -Leaf $Exe
$Backup = Join-Path $Dir '.update-old'
# Never taken from a package: the profile (Data), the runtime logs (log), the
# portable mark and the copy of the previous version.
$Keep = @('Data', 'log', 'portable', '.update-old', 'rs-relaunch.cmd')
# The program's files under $Root, as paths relative to it.
function Files($Root) {
	$Cut = $Root.TrimEnd('\').Length + 1
	foreach ($i in (Get-ChildItem -LiteralPath $Root -Force | Where-Object { $Keep -notcontains $_.Name })) {
		if ($i.PSIsContainer) { Get-ChildItem -LiteralPath $i.FullName -Recurse -Force -File | ForEach-Object { $_.FullName.Substring($Cut) } }
		else { $i.Name }
	}
}
# The plugins under $Root\Data\extensions6, as paths relative to $Root: a
# portable copy loads its plugins only from there. Those of the package are
# program files, written over the previous ones; a plugin the package does
# not have is left alone.
$Plugins = 'Data\extensions6'
function PluginFiles($Root) {
	$d = Join-Path $Root $Plugins
	if (Test-Path -LiteralPath $d -PathType Container) {
		Get-ChildItem -LiteralPath $d -Force -File | ForEach-Object { Join-Path $Plugins $_.Name }
	}
}
# Both files are there, with the same content.
function Same($a, $b) {
	try {
		if (-not (Test-Path -LiteralPath $b -PathType Leaf)) { return $false }
		if ((Get-Item -LiteralPath $a -Force).Length -ne (Get-Item -LiteralPath $b -Force).Length) { return $false }
		return (Get-FileHash -LiteralPath $a -Algorithm SHA256).Hash -eq (Get-FileHash -LiteralPath $b -Algorithm SHA256).Hash
	} catch { return $false }
}
# A file in use (a virus scan, a window on the folder) is tried 5 times, 3 s apart.
function PutFile($Src, $Dst) {
	for ($n = 1; $n -le 5; $n++) {
		try {
			[void][System.IO.Directory]::CreateDirectory((Split-Path -Parent $Dst))
			Copy-Item -LiteralPath $Src -Destination $Dst -Force
			return $true
		} catch {
			Say "cannot copy $Src to $Dst, try $n of 5 ($_)"
			if ($n -lt 5) { Start-Sleep -Seconds 3 }
		}
	}
	return $false
}
function DropItem($Item) {
	for ($n = 1; $n -le 5; $n++) {
		try {
			if (Test-Path -LiteralPath $Item) { Remove-Item -LiteralPath $Item -Recurse -Force }
			return $true
		} catch {
			Say "cannot remove $Item, try $n of 5 ($_)"
			if ($n -lt 5) { Start-Sleep -Seconds 3 }
		}
	}
	return $false
}
# The processes run from the folder (the program, its helpers: tor...) are
# gone, or 30 s have passed.
function WaitGone {
	for ($n = 0; $n -lt 30; $n++) {
		$Running = @(Get-Process -ErrorAction SilentlyContinue | Where-Object { $_.Path -and $_.Path.StartsWith($Dir + '\', [StringComparison]::OrdinalIgnoreCase) })
		if ($Running.Count -eq 0) { return }
		Start-Sleep -Seconds 1
	}
	Say ('still running from the folder after 30 s: ' + (($Running | ForEach-Object { $_.Path }) -join ', '))
}
# The files without which the version in $Src does not start: the program,
# zlib1.dll and the Qt DLLs.
function Needed($Src) {
	@($Name) + @(Get-ChildItem -LiteralPath $Src -Force -File | Where-Object { $_.Name -eq 'zlib1.dll' -or $_.Name -like 'Qt*.dll' } | ForEach-Object { $_.Name })
}
# Starts the program; a file of $Need missing from the folder is logged, and
# copied from $Src when it is there.
function Launch($Need, $Src) {
	foreach ($f in $Need) {
		$Dst = Join-Path $Dir $f
		if (Test-Path -LiteralPath $Dst -PathType Leaf) { continue }
		$Copy = Join-Path $Src $f
		if ((Test-Path -LiteralPath $Copy -PathType Leaf) -and (PutFile $Copy $Dst)) { Say "$f was missing, copied from $Src" }
		else { Say "$f is missing, and cannot be copied from $Src" }
	}
	# A computer that starts the program its own way (under a debugger, its
	# output kept in a file) puts rs-relaunch.cmd beside it: the program is
	# started through that file, and found by its path for the checks below.
	$Hook = Join-Path $Dir 'rs-relaunch.cmd'
	if (Test-Path -LiteralPath $Hook -PathType Leaf) {
		try {
			Start-Process -FilePath $env:ComSpec -ArgumentList '/c', ('"' + $Hook + '"') -WorkingDirectory $Dir | Out-Null
			for ($i = 0; $i -lt 60; $i++) {
				Start-Sleep -Seconds 1
				$q = Get-Process -ErrorAction SilentlyContinue | Where-Object { $_.Path -and $_.Path -eq $Exe } | Select-Object -First 1
				if ($q) { Say "started through $Hook"; return $q }
			}
			Say "$Hook started nothing in 60 s: the program is started directly"
		} catch { Say "cannot run $Hook ($_): the program is started directly" }
	}
	try { Start-Process -FilePath $Exe -WorkingDirectory $Dir -PassThru }
	catch { Say "cannot start $Exe ($_)"; $null }
}
# The previous version back from .update-old: the files the update added are
# removed, the ones it changed copied back. .update-old is removed only once
# every file of it is back; the ones that are not are logged.
function Restore {
	try {
		$Old = @(Files $Backup) + @(PluginFiles $Backup)
		if ($Old.Count -eq 0) { Say "$Backup holds no file: nothing put back"; return $false }
		foreach ($f in $Added) { DropItem (Join-Path $Dir $f) | Out-Null }
		$Left = @()
		foreach ($f in $Old) {
			$Copy = Join-Path $Backup $f
			$Dst = Join-Path $Dir $f
			if (-not ((Same $Copy $Dst) -or ((PutFile $Copy $Dst) -and (Same $Copy $Dst)))) { $Left += $f }
		}
		if ($Left.Count -gt 0) {
			Say ('not back, kept in ' + $Backup + ': ' + ($Left -join ', '))
			return $false
		}
		if (-not (DropItem $Backup)) { Say "$Backup could not be removed" }
		Say 'the previous version is back'
		return $true
	} catch {
		Say "cannot put the previous version back, $Backup is kept ($_)"
		return $false
	}
}
Say "update of $Dir from $From to $To"
Wait-Process -Id $ProcId -ErrorAction SilentlyContinue
# Its helpers (tor...) quit a moment later.
WaitGone
$OldNeed = Needed $Dir
$Temp = Join-Path $env:TEMP ('rs-update-' + [guid]::NewGuid())
try { Expand-Archive -LiteralPath $Zip -DestinationPath $Temp -Force }
catch { Fail "cannot unpack the package: $_"; DropItem $Temp | Out-Null; Launch $OldNeed $Backup | Out-Null; exit 1 }
$Found = Get-ChildItem -LiteralPath $Temp -Recurse -Filter $Name | Select-Object -First 1
if (-not $Found) { DropItem $Temp | Out-Null; Fail "the package has no $Name"; Launch $OldNeed $Backup | Out-Null; exit 1 }
$New = $Found.DirectoryName
$NewNeed = Needed $New
$NewFiles = @(Files $New) + @(PluginFiles $New)
$Replaced = @($NewFiles | Where-Object { Test-Path -LiteralPath (Join-Path $Dir $_) -PathType Leaf })
$Added = @($NewFiles | Where-Object { $Replaced -notcontains $_ })
# The files the package replaces are copied into .update-old, not moved: they
# stay in place until the new ones are written over them.
try {
	if (Test-Path -LiteralPath $Backup) {
		Say 'removing the .update-old of an earlier update'
		if (-not (DropItem $Backup)) { throw 'cannot remove the .update-old of an earlier update' }
	}
	foreach ($f in $Replaced) {
		if (-not (PutFile (Join-Path $Dir $f) (Join-Path $Backup $f))) { throw "cannot copy $f" }
	}
} catch {
	$why = "$_"
	DropItem $Backup | Out-Null
	DropItem $Temp | Out-Null
	Fail "cannot keep a copy of the previous version: $why"
	Launch $OldNeed $Backup | Out-Null
	exit 1
}
Say "previous version copied into $Backup"
try {
	foreach ($f in $NewFiles) {
		if (-not (PutFile (Join-Path $New $f) (Join-Path $Dir $f))) { throw "cannot write $f" }
	}
} catch {
	$why = "$_"
	Say 'back to the previous version'
	if (-not (Restore)) { $why += '; files of the previous version are left in .update-old' }
	DropItem $Temp | Out-Null
	Fail "cannot put the new version in place: $why"
	Launch $OldNeed $Backup | Out-Null
	exit 1
}
Say 'new version in place'
$p = Launch $NewNeed $New
DropItem $Temp | Out-Null
for ($n = 0; $n -lt 300; $n++) {
	Start-Sleep -Seconds 2
	if (-not (Select-String -LiteralPath $State -Pattern '^state=pending' -Quiet -ErrorAction SilentlyContinue)) { Say 'started'; exit 0 }
	if (-not $p -or $p.HasExited) {
		Say 'the new version stopped before it started: back to the previous one'
		WaitGone
		$why = 'the new version stopped before it started'
		if (-not (Restore)) { $why += '; files of the previous version are left in .update-old' }
		Fail $why
		Launch $OldNeed $Backup | Out-Null
		exit 1
	}
}
Say 'still starting after 10 minutes: left as it is'
)PS";
	const QString ps1 = QDir::temp().filePath("rs-update.ps1");
	QFile file(ps1);
	if(!file.open(QIODevice::WriteOnly | QIODevice::Truncate)
	        || file.write("\xEF\xBB\xBF") < 0 || file.write(PS1) < 0)
	{
		QFile::remove(stateFile());
		error = tr("Cannot write %1.").arg(ps1);
		return false;
	}
	file.close();
	if(!QProcess::startDetached("powershell.exe", { "-NoProfile", "-ExecutionPolicy", "Bypass",
	                                                "-WindowStyle", "Hidden", "-File", QDir::toNativeSeparators(ps1),
	                                                "-Exe", QDir::toNativeSeparators(QCoreApplication::applicationFilePath()),
	                                                "-Zip", QDir::toNativeSeparators(mPath),
	                                                "-ProcId", QString::number(pid),
	                                                "-State", QDir::toNativeSeparators(stateFile()),
	                                                "-Log", QDir::toNativeSeparators(logFile()),
	                                                "-From", from, "-To", mVersion }))
	{
		QFile::remove(stateFile());
		error = tr("Cannot start the update.");
		return false;
	}
	return true;
#elif defined(Q_OS_MACOS)
	// Once this process is gone: mount the .dmg, move the running bundle
	// aside (.old), copy the new application in its place and start it; the
	// old one comes back if the copy fails or the new one stops before it
	// has started. Each step has a time limit: macOS can hold one until a
	// permission question is answered, with nobody at the screen.
	const QString bundle = runningBundle();
	if(!writeState(from, mVersion, bundle + ".old"))
	{
		error = tr("Cannot write %1.").arg(stateFile());
		return false;
	}
	const QString script = QString(
	            "B=\"$0\"; DMG=\"$1\"; PID=\"$2\"; STATE=\"$3\"; FROM=\"$5\"; TO=\"$6\"\n"
	            "exec >>\"$4\" 2>&1\n"
	            "echo \"$(date) update of $B from $FROM to $TO\"\n")
	        + SH_FAIL + QString(
	            "alive() { pgrep -f \"$B/Contents/MacOS/\" >/dev/null; }\n"
	            // limit <seconds> <command>: fails when the command takes longer.
	            "limit() {\n"
	            "\ts=\"$1\"; shift\n"
	            "\t\"$@\" & c=$!; i=0\n"
	            "\twhile kill -0 \"$c\" 2>/dev/null; do\n"
	            "\t\tif [ \"$i\" -ge \"$s\" ]; then\n"
	            "\t\t\techo \"stopped after $s s: $*\"\n"
	            "\t\t\tkill \"$c\" 2>/dev/null; sleep 2; kill -9 \"$c\" 2>/dev/null\n"
	            "\t\t\treturn 1\n"
	            "\t\tfi\n"
	            "\t\tsleep 1; i=$((i+1))\n"
	            "\tdone\n"
	            "\twait \"$c\"\n"
	            "}\n"
	            // The new bundle goes aside before the previous one comes
	            // back: mv onto a folder still there would put the previous
	            // bundle inside it. What cannot be moved stays, logged.
	            "restore() {\n"
	            "\tlimit 120 rm -rf \"$B.failed\"\n"
	            "\tif [ -e \"$B\" ] && { [ -e \"$B.failed\" ] || ! limit 120 mv \"$B\" \"$B.failed\"; }; then echo \"cannot move $B aside: the previous version stays in $B.old\"; return 1; fi\n"
	            "\tlimit 120 mv \"$B.old\" \"$B\" || { echo \"cannot move $B.old back: it stays there\"; return 1; }\n"
	            "\tlimit 120 rm -rf \"$B.failed\"\n"
	            "\techo \"the previous version is back\"\n"
	            "}\n"
	            "relaunch() { limit 60 open \"$B\"; }\n"
	            "while kill -0 \"$PID\" 2>/dev/null; do sleep 1; done\n"
	            "mnt=$(mktemp -d /tmp/rs-update.XXXXXX) || { fail \"no temporary folder\"; relaunch; exit 1; }\n"
	            "limit 600 hdiutil attach -nobrowse -readonly -mountpoint \"$mnt\" \"$DMG\" || { fail \"cannot open the disk image\"; relaunch; exit 1; }\n"
	            "app=$(ls -d \"$mnt\"/*.app | head -n 1)\n"
	            "[ -n \"$app\" ] || { limit 60 hdiutil detach \"$mnt\"; fail \"no application in the disk image\"; relaunch; exit 1; }\n"
	            "limit 120 rm -rf \"$B.old\"\n"
	            "[ ! -e \"$B.old\" ] || { limit 60 hdiutil detach \"$mnt\"; fail \"cannot remove $B.old\"; relaunch; exit 1; }\n"
	            "limit 300 mv \"$B\" \"$B.old\" || { [ -e \"$B\" ] || restore; limit 60 hdiutil detach \"$mnt\"; fail \"cannot move the running application aside\"; relaunch; exit 1; }\n"
	            "if ! limit 600 ditto \"$app\" \"$B\"; then restore; limit 60 hdiutil detach \"$mnt\"; fail \"cannot copy the new version\"; relaunch; exit 1; fi\n"
	            "limit 60 hdiutil detach \"$mnt\"\n"
	            "limit 60 xattr -dr com.apple.quarantine \"$B\"\n"
	            "relaunch\n"
	            "watch\n");
	closeFilesInChildren();
	if(!QProcess::startDetached("/bin/sh", { "-c", script, bundle, mPath, QString::number(pid),
	                                         stateFile(), logFile(), from, mVersion }))
	{
		QFile::remove(stateFile());
		error = tr("Cannot start the update of %1.").arg(bundle);
		return false;
	}
	return true;
#else
	Q_UNUSED(from);
	Q_UNUSED(pid);
	error = tr("This system cannot install updates.");
	return false;
#endif
}

void AppUpdater::install()
{
	if(mState != State::Ready || mPath.isEmpty())
		return;
	const QString blocker = installBlocker();
	if(!blocker.isEmpty())
	{
		setState(State::Failed, blocker);
		return;
	}
	QString error;
	if(!launchInstaller(error))
	{
		setState(State::Failed, error);
		return;
	}

	// Quit as Quit does, without its question: the other windows close first
	// (they save their state, and one can refuse).
	QList<QPointer<QWidget> > windows;
	for(QWidget *widget : QApplication::topLevelWidgets())
		if(widget != MainWindow::getInstance() && widget->isVisible())
			windows.append(widget);
	for(const QPointer<QWidget>& widget : windows)
		if(widget && widget->isVisible() && !widget->close())
		{
			setState(State::Ready, tr("The update waits for RetroShare to quit."));
			return;
		}
	qApp->exit(0);
}
