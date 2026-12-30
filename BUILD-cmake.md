# RetroShare Bleeding Edge — building from source (Linux / macOS / Windows / Android / iOS)

This guide is for the branch `bleeding-edge`. RetroShare is built with CMake: one configure for the whole super-project, a
shared libretroshare used by the programs and the plugins, and a
self-contained package per system. Built and tested with Qt6 on Ubuntu 24.04
and 26.04, macOS 15 (Homebrew, Apple Silicon) and Windows 10 (MSYS2 UCRT64).

The mobile app is in its own repository, see [Android and iOS](#android-and-ios).

Install the tools and dependencies first: they include git, which you need to
get the sources.

## Dependencies

### Linux (Ubuntu / Debian)

```bash
sudo apt-get update
sudo apt-get install -y \
  build-essential g++ cmake ninja-build pkg-config git wget file \
  qt6-base-dev qt6-base-dev-tools qt6-multimedia-dev \
  qt6-5compat-dev qt6-tools-dev qt6-tools-dev-tools \
  libssl-dev zlib1g-dev libbz2-dev libbotan-2-dev libjson-c-dev \
  libasio-dev libsqlcipher-dev libsecret-1-dev libx11-dev libxss-dev \
  libspeex-dev libspeexdsp-dev libminiupnpc-dev \
  libavcodec-dev libavutil-dev \
  libxml2-dev libxslt1-dev libcurl4-openssl-dev \
  doxygen python3
```

On Ubuntu 26.04 and newer there is no Botan 2: write `libbotan-3-dev` instead
of `libbotan-2-dev`. `libx11-dev` and `libxss-dev` give the idle detection
(automatic away); configure stops without them. `wget` and `file` are needed by
the AppImage step.

### macOS (Homebrew)

The Xcode command line tools (`xcode-select --install`, they bring git) and
[Homebrew](https://brew.sh), then:

```bash
brew install cmake ninja pkgconf qt openssl@4 botan sqlcipher miniupnpc \
  json-c asio speex speexdsp ffmpeg libxml2 libxslt bzip2 zlib rapidjson doxygen
```

Homebrew's `qt` formula is Qt6 with everything the GUI needs (Core5Compat,
SVG, Multimedia, the tools). If `brew install qt` refuses because `qt@5` is
linked, run `brew unlink qt@5` first.

### Windows (MSYS2, UCRT64 shell)

1. Install MSYS2 from [msys2.org](https://www.msys2.org) (the default folder
   `C:\msys64` is fine).
2. Open **MSYS2 UCRT64** from the Start menu. Every command of this page runs
   in that window, not in the other MSYS2 shells nor in `cmd`.
3. Update MSYS2 with `pacman -Syu`. The first run updates MSYS2 itself and
   closes the window: open MSYS2 UCRT64 again and run `pacman -Syu` once more.
4. Install the packages:

```bash
pacman -S --needed base-devel git perl ruby \
  mingw-w64-ucrt-x86_64-toolchain mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja \
  mingw-w64-ucrt-x86_64-doxygen mingw-w64-ucrt-x86_64-python \
  mingw-w64-ucrt-x86_64-qt6-base mingw-w64-ucrt-x86_64-qt6-multimedia \
  mingw-w64-ucrt-x86_64-qt6-svg mingw-w64-ucrt-x86_64-qt6-5compat mingw-w64-ucrt-x86_64-qt6-tools \
  mingw-w64-ucrt-x86_64-openssl mingw-w64-ucrt-x86_64-libbotan mingw-w64-ucrt-x86_64-sqlcipher \
  mingw-w64-ucrt-x86_64-miniupnpc mingw-w64-ucrt-x86_64-json-c mingw-w64-ucrt-x86_64-rapidjson \
  mingw-w64-ucrt-x86_64-asio mingw-w64-ucrt-x86_64-libxml2 mingw-w64-ucrt-x86_64-libxslt \
  mingw-w64-ucrt-x86_64-speex mingw-w64-ucrt-x86_64-speexdsp mingw-w64-ucrt-x86_64-ffmpeg \
  mingw-w64-ucrt-x86_64-bzip2 mingw-w64-ucrt-x86_64-zlib mingw-w64-ucrt-x86_64-nsis p7zip
```

Use the UCRT64 doxygen, not the base MSYS one (it mishandles `D:/` paths).
NSIS and 7-Zip are only needed for the installer and the portable archives.

## Sources

```bash
git clone -b bleeding-edge https://github.com/jolavillette/RetroShare.git
cd RetroShare
git submodule update --init libretroshare retroshare-webui supportlibs/openpgpsdk supportlibs/rapidjson
git clone -b feature/retroshare-cmake-targets https://github.com/jolavillette/RetroChess.git plugins/RetroChess
```

Never add `--remote` to `git submodule update`: it would move libretroshare
and the web UI off the commits this tree is built and tested with.

The other dependencies (rnp, restbed, libsam3, udp-discovery-cpp, BitDHT,
cpptrace) are downloaded at configure time, each at its pinned commit. To build
without network, initialise their submodules too:

```bash
git submodule update --init --recursive supportlibs/librnp
git submodule update --init supportlibs/restbed supportlibs/libsam3 supportlibs/udp-discovery-cpp supportlibs/libbitdht
```

A populated submodule is used instead of a download. RetroChess is optional:
without the clone, drop `-DRS_PLUGIN_RETROCHESS=ON`.

## Options used below

| Option | Meaning |
|---|---|
| `RS_GUI`, `RS_SERVICE` | build retroshare-gui, retroshare-service |
| `RS_JSON_API`, `RS_WEBUI` | the JSON API and the web interface served by it |
| `RS_SERVICE_TERMINAL_WEBUI_PASSWORD` | lets retroshare-service turn the web interface on (`-W`, `-B`) |
| `RS_PLUGINS` | FeedReader and VOIP; needs `RS_LIBRETROSHARE_SHARED=ON` |
| `RS_PLUGIN_RETROCHESS` | RetroChess, when checked out in `plugins/RetroChess` |
| `RS_LIBRETROSHARE_SHARED` | libretroshare as a shared library |
| `RS_USE_NATIVE_DIALOGS` | the system's file dialogs (recommended on Windows) |

## Jobs and memory

The build commands below run one compile job per core (`-j$(nproc)`, on macOS
`-j$(sysctl -n hw.ncpu)`). Each job needs memory; measured with a Release build
and 8 jobs:

| System | Peak memory of the whole build | Largest single compile |
|---|---|---|
| Linux (Ubuntu 26.04, GCC 15) | 5.8 GB | 1.6 GB |
| Windows 10 (MSYS2 UCRT64, GCC) | 7.2 GB | 2.2 GB |
| macOS 15 (Apple M-series, 8 GB, Xcode 26) | 2.1 GB | 1.1 GB (the link) |

On Linux and Windows the links need less than the largest compile; give the
build about 1 GB of free memory per job: with less free memory than cores,
write a smaller number after `-j`. macOS compresses memory and always shows
little of it free: one job per core worked on an 8 GB Mac. If a compiler is killed or runs out of memory (`Killed signal terminated
program cc1plus`, `out of memory`, `virtual memory exhausted`), run the same
build command again with one job less: ninja resumes where it stopped.

## Package names

Every package has the same kind of name, whatever the system:

    RetroShare-v<version>-<build day>-<commits>-g<commit>-lib-<commits>-g<commit>-Qt-<Qt version>-<runtime>-<architecture>.<extension>

`<commits>-g<commit>` is `git describe` of the repository, then of
libretroshare. `<version>` is the last official version the build is based on.
`<runtime>` is what the package needs to run: `glibc-<lowest
glibc>` on Linux, `macos-<lowest macOS>` on macOS, `ucrt64-msys2` on Windows.

## Linux — AppImage

```bash
cmake -G Ninja -B Build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=/usr -DCMAKE_INSTALL_LIBDIR=lib \
  -DRS_GUI=ON -DRS_SERVICE=ON -DRS_JSON_API=ON -DRS_WEBUI=ON -DRS_SERVICE_TERMINAL_WEBUI_PASSWORD=ON \
  -DRS_LIBRETROSHARE_SHARED=ON -DRS_PLUGINS=ON -DRS_PLUGIN_RETROCHESS=ON
cmake --build Build -j$(nproc)
build_scripts/AppImage/build-appimage-cmake.sh Build Build/appimage
```

The AppImage lands in `Build/appimage/`: one file, run it. `cpack` in `Build/`
makes a `.tar.xz` instead, which relies on the libraries of the system;
`cmake --install Build` installs the same files.

## macOS — disk image

```bash
cmake -G Ninja -B Build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$(brew --prefix qt);$(brew --prefix libxml2);$(brew --prefix libxslt)" \
  -DOPENSSL_ROOT_DIR="$(brew --prefix openssl@4)" \
  -DRS_GUI=ON -DRS_SERVICE=ON -DRS_JSON_API=ON -DRS_WEBUI=ON -DRS_SERVICE_TERMINAL_WEBUI_PASSWORD=ON \
  -DRS_LIBRETROSHARE_SHARED=ON -DRS_PLUGINS=ON -DRS_PLUGIN_RETROCHESS=ON
cmake --build Build -j$(sysctl -n hw.ncpu)
cd Build && cpack
```

`libxml2` and `libxslt` must come from Homebrew, as `CMAKE_PREFIX_PATH` says:
without it CMake takes those of the Command Line Tools SDK and the FeedReader
plugin fails to compile with Xcode 26 (`<cstddef> tried including <stddef.h>
but didn't find libc++'s <stddef.h> header`).

`cpack` makes a `.dmg` in `Build/` holding `RetroShare.app`, signed ad hoc, with
Qt, every other library, the plugins, the data, the web interface,
retroshare-service and retroshare-friendserver inside it, and a link to
`/Applications`. Set `RS_MACOS_CODESIGN_IDENTITY` to sign with a real identity.

## Windows — portable archive and installer

```bash
cmake -G Ninja -B Build -DCMAKE_BUILD_TYPE=Release \
  -DRS_GUI=ON -DRS_SERVICE=ON -DRS_JSON_API=ON -DRS_WEBUI=ON -DRS_SERVICE_TERMINAL_WEBUI_PASSWORD=ON \
  -DRS_LIBRETROSHARE_SHARED=ON -DRS_PLUGINS=ON -DRS_PLUGIN_RETROCHESS=ON -DRS_USE_NATIVE_DIALOGS=ON
cmake --build Build -j$(nproc)
BUILD_DIR=Build bash build_scripts/Windows-msys2/deploy-windows.sh
```

`deploy-windows.sh` gathers the programs, Qt and every DLL in a folder of
`Build/`, packs it as a portable `.7z`, then makes the setup installer
`RetroShare-…-setup.exe` (NSIS). The installer puts RetroShare in
`C:\Program Files\RetroShare` with its own entry in the list of installed
programs. A portable copy keeps its profiles in its `Data` folder. `cpack -G ZIP`
in `Build/` makes a plain `.zip` of the same programs instead.

## Android and iOS

The mobile app is
[jolavillette/retroshare-mobile](https://github.com/jolavillette/retroshare-mobile/tree/bleeding-edge),
branch `combo`. It runs the libretroshare of `bleeding-edge` inside the app. Its
README has every command, from the dependencies to the installed app:

- [Android](https://github.com/jolavillette/retroshare-mobile/blob/bleeding-edge/README.md#android):
  libretroshare as an Android archive (AAR), then the APK with Flutter. On Linux,
  or WSL 2 on Windows; arm64 phones, Android 9 or later.
- [iOS](https://github.com/jolavillette/retroshare-mobile/blob/bleeding-edge/README.md#ios):
  libretroshare as a static library (`misc/iOS/build-ios-core.sh`), then the app
  with Flutter. On a Mac with Apple silicon and Xcode; it runs in the iOS
  simulator, there is no iPhone build yet.

## Profiles

RetroShare keeps its profiles in `~/.retroshare` on Linux and macOS, in
`%APPDATA%\RetroShare` on Windows (a portable copy: its `Data` folder). A
build of this branch opens the profiles of the official version: make a copy
of that folder before the first start, or start on another folder with
`-c <folder>`.
