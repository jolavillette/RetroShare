/*******************************************************************************
 * gui/common/AppUpdater.h                                                     *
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

#pragma once

#include <QList>
#include <QObject>
#include <QString>
#include <QVariantMap>

#include "retroshare/rsevents.h"

class QTimer;
class Idle;

/* The application updates itself from a RetroShare channel, as the Android
 * app does. Each new package is posted in the update channel with a text that
 * starts with "key: value" lines:
 *   platform: linux | linux-qt5 | windows | windows-qt5 | macos
 *   package:  appimage | installer | portable | dmg
 *   abi:      x86_64 | arm64
 *   version:  <commits>-g<commit> lib <commits>-g<commit>
 *   md5:      <md5 of the package>
 * and carries the package. Posts of other platforms, packages or processors
 * are ignored. windows-qt5 and linux-qt5 are the platforms of the Qt5 builds
 * (Windows 8.1, which has no Qt6, and the AppImage for an older glibc): a Qt5
 * build takes those only, the others never do.
 *
 * Check looks at the newest posts. A newer package is downloaded through
 * RetroShare like any file of a channel post, its md5 checked, then Install
 * hands it over: the AppImage replaces the running one, the Windows installer
 * runs (it asks for administrator rights), a portable Windows copy takes the
 * portable .zip over its folder (its profile, Data, stays), the .dmg
 * replaces the running application bundle; the application quits and,
 * except with the installer, starts again. If the new version stops before
 * it has started, the previous one is put back (update-state.txt in the
 * profile's folder carries the state across the restart, update.log what
 * happened). A check runs alone after the start and at each new post of the
 * channel, "Automatic updates" on or not; with them off a newer version is only
 * announced (once, in the tray). With "Automatic updates" on, the check also
 * runs every hour and the download follows it; installing
 * waits for the user, unless the option "install when unused" is on: then a
 * downloaded version installs by itself once nobody has used the keyboard or
 * the mouse for 10 minutes (meant for unattended nodes). */
class AppUpdater : public QObject
{
	Q_OBJECT

public:
	enum class State
	{
		Idle,        // nothing checked yet
		Unsupported, // no package kind for this platform
		Checking,
		UpToDate,
		Available,   // a newer package is in the channel
		Downloading,
		Ready,       // downloaded and checked: Install can run
		Failed
	};

	static AppUpdater *instance();

	/** Arms the automatic checks when they are on. Called once the main
	 *  window exists. */
	void start();

	bool automatic() const;
	void setAutomatic(bool on);

	/** Install a downloaded version by itself after 10 minutes without use
	 *  of this computer (off by default). */
	bool installWhenIdle() const;
	void setInstallWhenIdle(bool on);

	State state() const { return mState; }
	/** What the state means, in a sentence for the user. */
	QString message() const { return mMessage; }
	/** Download progress, 0 to 100, or -1 when unknown. */
	int progress() const { return mProgress; }

	/** This build: "<commits>-g<commit> lib <commits>-g<commit>". */
	static QString ownVersion();
	QString availableVersion() const { return mVersion; }

	/** The kind of package this build takes ("appimage", "installer",
	 *  "portable", "dmg"), or empty when it does not update itself (a Linux
	 *  build that is not an AppImage: its build cycle updates it). */
	static QString packageKind();
	/** Whether this build has an update channel (CMake's RS_UPDATE_CHANNEL). */
	static bool hasChannel();
	static QString platformName();
	static QString abiName();

	/** Why Install cannot run here, or empty. */
	static QString installBlocker();

public slots:
	void check();
	void download();
	void install();

signals:
	void changed();

private:
	explicit AppUpdater(QObject *parent = nullptr);
	~AppUpdater() override;

	void setState(State state, const QString& message);
	void checked(bool channelKnown, const QList<QVariantMap>& posts);
	void pollDownload();
	void downloaded(const QString& path);
	void ready(const QString& path);
	void reportPreviousUpdate();
	void watchIdle();
	void idleFor(int seconds);
	void handleEvent(std::shared_ptr<const RsEvent> event);
	bool launchInstaller(QString& error);

	State mState;
	QString mMessage;
	int mProgress;

	// The newest package of this platform in the channel.
	QString mVersion;
	QString mFileName;
	QString mHash;
	QString mMd5;
	quint64 mSize;
	QString mPath; // the downloaded package, once checked

	bool mBusy;
	bool mStarted;
	QString mNotified; // version already announced in the tray as ready
	QString mAnnounced; // version already announced as available (automatic updates off)
	QTimer *mHourly;
	QTimer *mPoll;
	Idle *mIdle;
	RsEventsHandlerId_t mEventHandlerId;
};
