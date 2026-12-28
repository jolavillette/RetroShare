# RetroShare AppImage

The commands to build it are in [BUILD-cmake.md](../../BUILD-cmake.md), section "Linux — AppImage": compile, then
`build-appimage-cmake.sh` makes the package.

An AppImage runs on the distributions whose glibc is at least as recent as the one of the machine that built it
(`ldd --version` shows it). To support older distributions, build on an older one.

## Run it

    chmod +x RetroShare-*.AppImage
    ./RetroShare-*.AppImage

If it stops with an error about `libfuse.so.2`, install `libfuse2`, or run it without FUSE:

    APPIMAGE_EXTRACT_AND_RUN=1 ./RetroShare-*.AppImage

It uses the profiles in `~/.retroshare`, the same as an installed RetroShare. To try it apart from your real profile:

    mkdir -p /tmp/rs-test
    HOME=/tmp/rs-test ./RetroShare-*.AppImage

Do not run it from a folder that RetroShare is sharing: the file is then in use, and the start can fail with
"Text file busy".
