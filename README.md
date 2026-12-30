# RetroShare Bleeding Edge

RetroShare is a decentralized, private and secure communication application:
chat, mail, file sharing, forums, channels, boards, voice and video, between
friends, with no central server.

This branch, `bleeding-edge`, is the official
[RetroShare](https://github.com/RetroShare/RetroShare) plus our own bug fixes,
interface improvements, new features and performance work. It is the source of
the Bleeding Edge builds, and it uses the same network and the same profiles as
the official version. Its history is never rewritten: each change is a branch
merged on top, and the official changes are merged in regularly. The
[list of the commits](https://github.com/jolavillette/RetroShare/commits/bleeding-edge)
shows each change with its branch, its date and its description.

## Get the source

Install the dependencies listed in [BUILD-cmake.md](BUILD-cmake.md) first: they
include git. Then:

    git clone -b bleeding-edge https://github.com/jolavillette/RetroShare.git
    cd RetroShare

and initialise the submodules listed in [BUILD-cmake.md](BUILD-cmake.md).
Never add `--remote` to `git submodule update`: it moves the submodules off the
commits this tree is built and tested with, and the build breaks.

## Build

[BUILD-cmake.md](BUILD-cmake.md) has everything, for Linux, macOS and Windows:
the dependencies to install, the build commands, the packages (AppImage,
`.dmg`, zip) and how to run what you built. The build system is CMake.

The Android and iOS app is built from
[retroshare-mobile](https://github.com/jolavillette/retroshare-mobile/tree/bleeding-edge#build).

The programs are `retroshare-gui`, the desktop application, and
`retroshare-service`, a node without interface driven through its JSON API.
On macOS the application is `RetroShare.app`.

## Repositories

| Repository | Content |
|---|---|
| [jolavillette/RetroShare](https://github.com/jolavillette/RetroShare/tree/bleeding-edge) | this repository: desktop application, service, plugins, build |
| [jolavillette/libretroshare](https://github.com/jolavillette/libretroshare/tree/bleeding-edge) | the core library: network, encryption, every service |
| [jolavillette/retroshare-mobile](https://github.com/jolavillette/retroshare-mobile/tree/bleeding-edge) | the mobile app, Android and iOS |
| [jolavillette/RSNewWebUI](https://github.com/jolavillette/RSNewWebUI) | the web interface |

The other dependencies are submodules or are downloaded at configure time,
each at a pinned commit.

## Licence

RetroShare is free software. The application is mostly under the
AGPL-3.0-or-later and libretroshare mostly under the LGPL-3.0-or-later; each
file names its licence in its header, third-party code keeps its own, and the
licence texts are in [LICENSES](LICENSES).

## Credits

RetroShare was founded by [drbob](https://github.com/drbob) in 2006 and is developed by [Cyril Soler](https://github.com/csoler) and the
RetroShare contributors. The CMake build of this branch comes from the work of
[David Bears](https://github.com/dbear496).
