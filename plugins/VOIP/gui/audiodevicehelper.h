/*******************************************************************************
 * plugins/VOIP/gui/audiodevicehelper.h                                        *
 *                                                                             *
 * Copyright (C) 2012 by Retroshare Team <retroshare.project@gmail.com>        *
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

#pragma once

#include <QList>
#include <QString>
#include <QIODevice>
#include <QPointer>
#include "gui/qtmultimedia_compat.h"

// Opening or closing a device can block for seconds: a camera or a microphone
// on Windows (Camera Frame Server, audio endpoints), a microphone on macOS
// (CoreAudio, 2.8 s seen). The objects that drive the devices live on threads
// of their own, one per kind of device: the GUI never waits for them, and two
// devices of a kind never open or close at the same time. The threads run
// until the application quits.
//
// Microphones get their thread on every platform, cameras on Windows only.
// Elsewhere a camera stays on the GUI thread: converting a camera frame
// (QVideoFrame::toImage()) creates a graphics device for the calling thread,
// an OpenGL offscreen surface on Linux, which is not safe outside the GUI
// thread on every platform.
class VOIPDeviceThread
{
public:
    enum Kind { CAMERA = 0, MICROPHONE = 1 } ;

    // Moves obj (which has no parent) to the thread of that kind, started on
    // first use, and returns true. An object still alive when the application
    // quits is deleted on that thread, which closes its device. Returns false
    // for a camera outside Windows, and once the application quits: obj then
    // stays on the calling thread.
    static bool adopt(QObject *obj, Kind kind) ;

    // True once the application quits: the objects of the device threads may be
    // gone, or being deleted. Do not touch them any more.
    static bool quitting() ;

    // Deletes an object given to adopt(): later, on its device thread, when it
    // was moved there (its device closes without the caller waiting), else now.
    static void release(QObject *obj, bool adopted) ;
};

// Microphone of a ThreadedAudioInput, on the microphone thread. The audio source
// writes the captured sound into it.
class AudioInputWorker: public QIODevice
{
    Q_OBJECT

public:
    AudioInputWorker() ;
    ~AudioInputWorker() override ;

    void startSource(const QString& device_key) ;
    void stopSource() ;

signals:
    // Emitted on the thread the audio source writes from.
    void captured(const QByteArray& data) ;

protected:
    qint64 readData(char *, qint64) override { return -1 ; }
    qint64 writeData(const char *data, qint64 len) override ;

private:
    RsAudioInput *_source ;
};

// A microphone opened and closed on the microphone thread (VOIPDeviceThread).
// What it captures (voipAudioFormat()) is written into target on the thread of
// this object. Deleting it never waits for the microphone to close.
class ThreadedAudioInput: public QObject
{
    Q_OBJECT

public:
    ThreadedAudioInput(QIODevice *target, QObject *parent = nullptr) ;
    ~ThreadedAudioInput() override ;

    void start(const QString& device_key) ;	// empty key: system default
    void stop() ;

private:
    QPointer<QIODevice> _target ;
    QPointer<AudioInputWorker> _worker ;
    bool _worker_adopted ;	// on the microphone thread
    bool _running ;
};

class AudioDeviceHelper
{
public:
    AudioDeviceHelper();

    // System default devices.
    static RsAudioInput* getDefaultInputDevice();
    static RsAudioOutput* getDefaultOutputDevice();

    // Devices chosen by the user (rsVOIP settings, see the audio/video wizard).
    // Fall back to the default devices above when nothing was chosen or when the
    // chosen device is not plugged in.
    static RsAudioInput* getPreferedInputDevice();
    static RsAudioOutput* getPreferedOutputDevice();

    // ---- Device selection ----
    // A device is identified by a key string (saved in the settings):
    //   Qt5: QAudioDeviceInfo::deviceName()   Qt6: QAudioDevice::id()
    // An empty key means "system default".

    static QString deviceKey(const RsAudioDevice& dev);
    static QString deviceLabel(const RsAudioDevice& dev);	// human readable name

    // Available devices, without duplicates and without the "null" device.
    static QList<RsAudioDevice> availableInputDevices();
    static QList<RsAudioDevice> availableOutputDevices();

    // Device for a key. Empty or unknown key: the system default device.
    static RsAudioDevice inputDeviceInfo(const QString& key);
    static RsAudioDevice outputDeviceInfo(const QString& key);

    // Create a device from a key (empty/unknown key: same as getDefault*Device()).
    static RsAudioInput* createInputDevice(const QString& key, QObject *parent = nullptr);
    static RsAudioOutput* createOutputDevice(const QString& key, QObject *parent = nullptr);

    // 16 kHz, mono, 16 bit signed: the format used by the speex processors.
    static QAudioFormat voipAudioFormat();
};
