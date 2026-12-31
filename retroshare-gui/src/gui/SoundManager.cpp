/*******************************************************************************
 * gui/SoundManager.cpp                                                        *
 *                                                                             *
 * Copyright (c) 2012 Retroshare Team  <retroshare.project@gmail.com>          *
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

#include <QApplication>
#include <QFile>
#include <QProcess>
#include <QThread>
#include <QDir>
#include <atomic>

#if QT_VERSION >= QT_VERSION_CHECK (6, 0, 0)
#include <QAudioDevice>
#include <QMediaDevices>
#include <QUrl>
#elif QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
#include <QAudioDeviceInfo>
#endif

#if QT_VERSION < QT_VERSION_CHECK (6, 0, 0)
#include <QSound>
#endif

#if QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
#include <QAudio>
#endif

// #ifdef QMEDIAPLAYER
// #nclude <QMediaPlayer>
// #endif

#include "SoundManager.h"
#include "gui/chat/ChatTiming.h"
#include "settings/rsharesettings.h"
#include "retroshare/rsinit.h"
#include <retroshare/rsplugin.h>
#include "util/rsdebug.h"

#define GROUP_MAIN      "Sound"
#define GROUP_ENABLE    "Enable"
#define GROUP_SOUNDFILE "SoundFilePath"

SoundManager *soundManager = NULL;

/* The data directory, looked up once: RsAccounts::systemDataDirectory() reads
 * the file system and writes to the log at each call, and realFilename() needs
 * the directory at every sound played, on the GUI thread. */
static const QString &dataDirectory()
{
	static const QString directory = QString::fromUtf8(RsAccounts::systemDataDirectory().c_str());
	return directory;
}

SoundEvents::SoundEvents()
{
}

void SoundEvents::addEvent(const QString &groupName, const QString &eventName, const QString &event, const QString &defaultFilename)
{
	if (event.isEmpty()) {
		return;
	}

	SoundEventInfo info;
	info.mGroupName = groupName;
	info.mEventName = eventName;
	info.mDefaultFilename = defaultFilename;

	mEventInfos[event] = info;
}

void SoundManager::create()
{
	if (soundManager == NULL) {
		/* The QSoundEffect of the manager starts Qt Multimedia, whose FFmpeg
		 * backend opens every hardware video device it knows of to list them,
		 * CUDA included: on an NVIDIA machine that loads the CUDA and GL drivers
		 * and their threads, for sounds only, and a fault in one of these threads
		 * crashes the program. No hardware video devices unless the user names
		 * some: "," is a list without names (an empty value removes the variable
		 * on Windows). */
		if (!qEnvironmentVariableIsSet("QT_FFMPEG_DECODING_HW_DEVICE_TYPES"))
			qputenv("QT_FFMPEG_DECODING_HW_DEVICE_TYPES", ",");
		if (!qEnvironmentVariableIsSet("QT_FFMPEG_ENCODING_HW_DEVICE_TYPES"))
			qputenv("QT_FFMPEG_ENCODING_HW_DEVICE_TYPES", ",");

		soundManager = new SoundManager;
	}
}

#ifdef SOUND_ON_OWN_THREAD
/* Plays the sounds on the sound thread. It does not use the SoundManager, which
 * may be deleted while this thread still waits for the sound server. */
class SoundPlayer : public QObject
{
public:
	void play(const QString &filename)
	{
		// One sound waits at most: none pile up while the sound server does not answer
		if (mPending.exchange(true))
			return;

		QMetaObject::invokeMethod(this, [this, filename]() {
			if (QMediaDevices::audioOutputs().isEmpty()) {
				SoundManager::playExternal(filename);
			} else {
				if (!mSoundEffect)
					mSoundEffect = new QSoundEffect(this);
				mSoundEffect->setSource(QUrl::fromLocalFile(filename));
				mSoundEffect->play();
			}
			mPending = false;
		}, Qt::QueuedConnection);
	}

private:
	QSoundEffect *mSoundEffect = nullptr; // made and used on the sound thread only
	std::atomic<bool> mPending{false};
};
#endif

SoundManager::SoundManager() : QObject()
{
#ifdef SOUND_ON_OWN_THREAD
	/* Qt Multimedia waits without a time limit for the answers of the sound
	 * server, also from a timer of its own that connects again after the server
	 * went away. A sound server that does not answer would freeze the window for
	 * good. That timer runs on the thread that uses Qt Multimedia first: here,
	 * and only here, everything is done on a thread of the sound manager.
	 * Linux only: on macOS the audio engine has to start on the GUI thread. */
	mSoundThread = new QThread;
	mSoundThread->setObjectName("RS sound");
	mSoundPlayer = new SoundPlayer;
	mSoundPlayer->moveToThread(mSoundThread);
	connect(mSoundThread, &QThread::finished, mSoundPlayer, &QObject::deleteLater);
	mSoundThread->start();
#elif QT_VERSION >= QT_VERSION_CHECK (6, 0, 0)
	mSoundEffectRelease.setSingleShot(true);
	mSoundEffectRelease.setInterval(10 * 1000);
	connect(&mSoundEffectRelease, &QTimer::timeout, this, &SoundManager::releaseIdleSoundEffect);

	/* Probe (bugs.md #130): one line per audio device change notification of Qt Multimedia, to set against
	 * the steps of registry handles on Windows. A connected QMediaDevices only forwards the notification, it
	 * lists no devices; connecting starts Qt Multimedia's audio device tracking at startup. */
	QMediaDevices *devices = new QMediaDevices(this);
	connect(devices, &QMediaDevices::audioOutputsChanged, this, []() { RsInfo() << "AUDIO-DEVICES audio outputs changed"; });
	connect(devices, &QMediaDevices::audioInputsChanged, this, []() { RsInfo() << "AUDIO-DEVICES audio inputs changed"; });
#endif
}

SoundManager::~SoundManager()
{
#ifdef SOUND_ON_OWN_THREAD
	mSoundThread->quit();
	if (mSoundThread->wait(2000)) {
		delete mSoundThread;
	} else {
		/* Still waiting for the sound server. A running QThread must not be
		 * deleted: leave it to the end of the process. */
		RsWarn() << "SoundManager: the sound server does not answer, sound thread left running";
	}
#endif
}

#if QT_VERSION >= QT_VERSION_CHECK (6, 0, 0) && !defined(SOUND_ON_OWN_THREAD)
/* The sound effect exists only while sounds play, and for ten seconds after the last one. A QSoundEffect
 * follows the default audio output: at each change notification of the audio devices it lists the outputs
 * again, on the GUI thread. Windows notifies a change for any property of any audio device, which remote
 * desktop audio does many times an hour, and each listing waits for the Windows audio service and reads the
 * registry (GUI stalls of 0.5 to 1.6 s on a busy machine, and registry and event handles that pile up). */
QSoundEffect *SoundManager::soundEffect()
{
	if (!mSoundEffect)
		mSoundEffect = new QSoundEffect(this);

	mSoundEffectRelease.start();
	return mSoundEffect;
}

void SoundManager::releaseIdleSoundEffect()
{
	if (!mSoundEffect)
		return;

	if (mSoundEffect->isPlaying()) {	// a long sound: look again later
		mSoundEffectRelease.start();
		return;
	}

	mSoundEffect->deleteLater();
	mSoundEffect = nullptr;
}
#endif

void SoundManager::soundEvents(SoundEvents &events)
{
	QDir baseDir = QDir(dataDirectory() + "/sounds");

	events.mDefaultPath = baseDir.absolutePath();

	/* add standard events */
	events.addEvent(tr("Friend"), tr("Go Online"), SOUND_USER_ONLINE, QFileInfo(baseDir, "online1.wav").absoluteFilePath());
	events.addEvent(tr("Chatmessage"), tr("New Msg"), SOUND_NEW_CHAT_MESSAGE, QFileInfo(baseDir, "incomingchat.wav").absoluteFilePath());
	events.addEvent(tr("Message"), tr("Message arrived"), SOUND_MESSAGE_ARRIVED, QFileInfo(baseDir, "receive.wav").absoluteFilePath());
	events.addEvent(tr("Download"), tr("Download complete"), SOUND_DOWNLOAD_COMPLETE, QFileInfo(baseDir, "ft_complete.wav").absoluteFilePath());
    events.addEvent(tr("Lobby"), tr("Message arrived"), SOUND_NEW_LOBBY_MESSAGE, QFileInfo(baseDir, "incomingchat.wav").absoluteFilePath());

	/* add plugin events */
	int pluginCount = rsPlugins->nbPlugins();
	for (int i = 0; i < pluginCount; ++i) {
		RsPlugin *plugin = rsPlugins->plugin(i);

		if (plugin) {
			plugin->qt_sound_events(events);
		}
	}
}

QString SoundManager::defaultFilename(const QString &event, bool check)
{
	SoundEvents events;
	soundEvents(events);

	QMap<QString, SoundEvents::SoundEventInfo>::iterator eventIt = events.mEventInfos.find(event);
	if (eventIt == events.mEventInfos.end()) {
		return "";
	}

	QString filename = eventIt.value().mDefaultFilename;
	if (filename.isEmpty()) {
		return "";
	}

	if (!check) {
		return convertFilename(filename);
	}

	if (QFileInfo(filename).exists()) {
		return convertFilename(filename);
	}

	return "";
}

void SoundManager::initDefault()
{
	SoundEvents events;
	soundEvents(events);

	QString event;
	foreach (event, events.mEventInfos.keys()) {
		SoundEvents::SoundEventInfo &eventInfo = events.mEventInfos[event];

		if (QFileInfo(eventInfo.mDefaultFilename).exists()) {
			setEventFilename(event, convertFilename(eventInfo.mDefaultFilename));
			setEventEnabled(event, true);
		}
	}
}

void SoundManager::setMute(bool m)
{
	Settings->beginGroup(GROUP_MAIN);
	Settings->setValue("mute", m);
	Settings->endGroup();

	emit mute(m);
}

bool SoundManager::isMute()
{
	Settings->beginGroup(GROUP_MAIN);
	bool mute = Settings->value("mute", false).toBool();
	Settings->endGroup();

	return mute;
}

bool SoundManager::eventEnabled(const QString &event)
{
	Settings->beginGroup(GROUP_MAIN);
	Settings->beginGroup(GROUP_ENABLE);
	/* initDefault() runs at the first start of a profile only: an event added
	 * later, such as the sounds of a plugin loaded after that start, is on when
	 * its default file exists, as initDefault() would have set it. */
	bool enabled = Settings->contains(event) ? Settings->value(event, false).toBool()
	                                         : !defaultFilename(event, true).isEmpty();
	Settings->endGroup();
	Settings->endGroup();

	return enabled;
}

void SoundManager::setEventEnabled(const QString &event, bool enabled)
{
	Settings->beginGroup(GROUP_MAIN);
	Settings->beginGroup(GROUP_ENABLE);
	Settings->setValue(event, enabled);
	Settings->endGroup();
	Settings->endGroup();
}

QString SoundManager::eventFilename(const QString &event)
{
	Settings->beginGroup(GROUP_MAIN);
	Settings->beginGroup(GROUP_SOUNDFILE);
	// No file, for an event never configured or saved without one: its default file.
	QString filename = Settings->value(event).toString();
	if (filename.isEmpty()) filename = defaultFilename(event, true);
	Settings->endGroup();
	Settings->endGroup();

	/* A default sound saved with an absolute path, by an older version or from a
	 * data directory that has moved since (an AppImage is mounted at a new place
	 * at every start): take the same file from the current data directory. */
	if (!filename.isEmpty() && QDir::isAbsolutePath(filename) && !QFileInfo::exists(filename)) {
		QString defaultFile = defaultFilename(event, true);
		if (!defaultFile.isEmpty() && QFileInfo(defaultFile).fileName() == QFileInfo(filename).fileName()) {
			return defaultFile;
		}
	}

	return filename;
}

void SoundManager::setEventFilename(const QString &event, const QString &filename)
{
	Settings->beginGroup(GROUP_MAIN);
	Settings->beginGroup(GROUP_SOUNDFILE);
	Settings->setValue(event, filename);
	Settings->endGroup();
	Settings->endGroup();
}

QString SoundManager::convertFilename(const QString &filename)
{
	if (RsInit::isPortable ()) {
		// Save path relative to application path
		QDir baseDir = QDir(qApp->applicationDirPath());
		QString relativeFilename = baseDir.relativeFilePath(filename);
		if (!relativeFilename.startsWith("..")) {
			// Save only subfolders as relative path
			return relativeFilename;
		}
	} else {
		// Save a file of the data directory relative to it, as the data directory
		// can move (an AppImage is mounted at a new place at every start). On
		// Windows the data directory is ".", the working directory: keep the
		// absolute path there.
		if (QDir::isAbsolutePath(dataDirectory())) {
			QString relativeFilename = QDir(dataDirectory()).relativeFilePath(filename);
			if (QDir::isRelativePath(relativeFilename) && !relativeFilename.startsWith("..")) {
				return relativeFilename;
			}
		}
	}

	return filename;
}

QString SoundManager::realFilename(const QString &filename)
{
	if (RsInit::isPortable ()) {
		// Path relative to application path
		QDir baseDir = QDir(qApp->applicationDirPath());
		return baseDir.absoluteFilePath(filename);
	}

	if (QDir::isRelativePath(filename)) {
		// Path relative to the data directory, see convertFilename()
		QDir baseDir = QDir(dataDirectory());
		return baseDir.absoluteFilePath(filename);
	}

	return filename;
}

void SoundManager::play(const QString &event)
{
	// Logged with the chat timing it is made in, or alone from 100 ms on (see ChatTiming.h)
	ChatTiming timing("sound", -1);
	if (isMute() || !eventEnabled(event)) {
		return;
	}
	timing.lap("enabled");

	QString filename = eventFilename(event);
	timing.lap("file name");
	playFile(filename);
}

void SoundManager::playFile(const QString &filename)
{
	if (filename.isEmpty()) {
		return;
	}

	ChatTiming timing("sound file", -1);
	QString playFilename = realFilename(filename);
	timing.lap("real name");

#ifdef SOUND_ON_OWN_THREAD
	if (soundManager)
		soundManager->mSoundPlayer->play(playFilename);
#else
        bool played = false ;

#if QT_VERSION >= QT_VERSION_CHECK (6, 0, 0)
    const bool hasOutput = !QMediaDevices::audioOutputs().isEmpty();
#elif QT_VERSION >= QT_VERSION_CHECK (5, 0, 0)
    const bool hasOutput = !QAudioDeviceInfo::availableDevices(QAudio::AudioOutput).isEmpty();
#else
    const bool hasOutput = QSound::isAvailable();
#endif
    timing.lap("audio outputs");
    if (hasOutput)
        {
#if QT_VERSION >= QT_VERSION_CHECK (6, 0, 0)
        if (soundManager) {
            const bool made = !soundManager->mSoundEffect;
            QSoundEffect& effect = *soundManager->soundEffect();
            timing.lap(made ? "new effect" : "kept effect");
            const QUrl source = QUrl::fromLocalFile(playFilename);
            static const char* const STATUS[] = { "null", "loading", "ready", "error" };
            const int status = static_cast<int>(effect.status());
            timing.note(std::string(effect.source() == source ? "same source" : "new source")
                        + ", status " + (status >= 0 && status < 4 ? STATUS[status] : "?")
                        + (effect.isPlaying() ? ", playing" : ""));
            effect.setSource(source);
            timing.lap("set source");
            effect.play();
            timing.lap("play");
            played = true;
        }
#else
        QSound::play(playFilename);
        timing.lap("play");
            played = true ;
#endif
        }

        if(!played)	// let's go for the hard core stuff
            playExternal(playFilename);
#endif
}

void SoundManager::playExternal(const QString &filename)
{
#ifdef Q_OS_LINUX
	QStringList args = soundDetectPlayer().split(' ');
	args += filename;
	QString prog = args.takeFirst();
	QProcess::startDetached(prog, args);
#else
	Q_UNUSED(filename);
#endif
}

#ifdef Q_OS_LINUX
/** Detect default player helper on unix like systems
 * Inspired by Psi IM (0.15) in common.cpp
 */
QString SoundManager::soundDetectPlayer()
{
    // prefer ALSA on linux

    if (QFile("/proc/asound").exists()) {
        return "aplay -q";
    }
    // fallback to "play"
    return "play";
}
#endif





