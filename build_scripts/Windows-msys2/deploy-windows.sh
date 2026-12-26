#!/bin/bash
# ==============================================================================
# RetroShare Windows Portability & Deployment Packaging Script
# Designed for MSYS2 MinGW64 Shell environment
# ------------------------------------------------------------------------------
# Why this is more than a one-liner: windeployqt IS the standard tool and does the
# heavy lifting (bundling Qt DLLs/plugins). The extra steps around it handle MSYS2
# /MinGW + RetroShare specifics that windeployqt does not reliably cover:
#   - Manual fallback copy of the Qt 'platforms'/'styles'/'imageformats' plugins,
#     which windeployqt sometimes misses under MSYS2.
#   - Recursive ldd-based resolution of MinGW runtime DLLs (compiler runtime,
#     3rd-party libs) into the portable folder.
#   - RetroShare's portable layout (Data/extensions6 for plugins, qss/stylesheets/
#     sounds/translations) and the 'portable' marker file.
# ==============================================================================
set -e

# Always operate from the repository root (this script lives under
# build_scripts/Windows-msys2/); otherwise the relative paths (retroshare-gui/src,
# libbitdht, ...) resolve to nothing and silently produce an incomplete package.
cd "$(dirname "$0")/../.." || exit 1

# Build directory (override with: BUILD_DIR=mydir ./build_scripts/Windows-msys2/deploy-windows.sh)
BUILD_DIR="${BUILD_DIR:-Build-cmake}"

# Prefix of the MSYS2 environment used for the build
# (mingw64 / ucrt64 / clang64). Required to locate the compiler runtime
# and the Qt plugins whatever environment is used.
MINGW_PREFIX="${MSYSTEM_PREFIX:-/mingw64}"

# 1. Initial checks on the build directory
if [ ! -d "$BUILD_DIR" ]; then
    echo "ERROR: Build directory '$BUILD_DIR' not found. Please compile the project first!"
    exit 1
fi

echo "================================================================================"
echo "          RETROSHARE WINDOWS DEPLOYMENT GENERATOR"
echo "================================================================================"

# 2. Dynamically determine the version variables (inspired by qmake)
echo ">>> Extracting versioning info from Git and environment..."

# Date in YYYYMMDD format
DATE_STR=$(date +%Y%m%d)

# Get the Git describe (e.g. v0.6.7.2-892-g5341b777d)
GIT_DESC=$(git describe --tags --always 2>/dev/null || echo "0.6.7-unknown")
CLEAN_DESC=${GIT_DESC#v} # Strip the leading 'v'

# Default values
VERSION="$CLEAN_DESC"
GIT_SUFFIX=""
REVISION_VAL="0"

if [[ "$CLEAN_DESC" == *-* ]]; then
    # Format: tag-commits-hash (e.g. 0.6.7.2-892-g5341b777d)
    VERSION=$(echo "$CLEAN_DESC" | cut -d'-' -f1)
    COMMIT_INFO=$(echo "$CLEAN_DESC" | cut -d'-' -f2-)
    GIT_SUFFIX="-${DATE_STR}-${COMMIT_INFO}"
    REVISION_VAL="${COMMIT_INFO}"
else
    # Exactly on a tag
    GIT_SUFFIX="-${DATE_STR}"
fi

# libretroshare is a separate repository with its own history: name its commit
# too, or two builds of the same root commit against different libretroshare
# commits get the same name (e.g. ...-1225-g60bada54a-lib-749-g3e6b4d0c7-...).
LIB_DESC=$(git -C libretroshare describe --tags --always 2>/dev/null || echo "unknown")
[[ "$LIB_DESC" == *-*-g* ]] && LIB_DESC="${LIB_DESC#*-}"   # strip the tag
GIT_SUFFIX="${GIT_SUFFIX}-lib-${LIB_DESC}"
REVISION_VAL="${REVISION_VAL}-lib-${LIB_DESC}"

# ------------------------------------------------------------------------------
# Detect the MAJOR Qt version actually used by the build. We extract it from the
# compiled binary's imports (objdump), NOT from whichever qmake happens to be
# first in PATH: on an MSYS2 install where Qt5 AND Qt6 coexist, `qmake` may point
# to Qt6 while the binary is linked against Qt5 (or vice versa). If deployment is
# not locked to the right version, windeployqt and the fallback plugins
# (platforms/qwindows.dll...) are taken from the wrong Qt, causing the
# "no Qt platform plugin could be initialized" crash at startup.
# ------------------------------------------------------------------------------
QT_MAJOR=""
GUI_EXE_SRC=$(find "$BUILD_DIR" -path "$BUILD_DIR/RetroShare-*" -prune -o -name "retroshare-gui.exe" -print 2>/dev/null | head -n 1)
if [ -n "$GUI_EXE_SRC" ] && command -v objdump &> /dev/null; then
    if objdump -p "$GUI_EXE_SRC" 2>/dev/null | grep -qiE 'Qt6(Core|Gui|Widgets)\.dll'; then
        QT_MAJOR=6
    elif objdump -p "$GUI_EXE_SRC" 2>/dev/null | grep -qiE 'Qt5(Core|Gui|Widgets)\.dll'; then
        QT_MAJOR=5
    fi
fi
if [ -z "$QT_MAJOR" ]; then
    echo "  WARNING: Could not detect the Qt major version from the binary; defaulting to 6."
    QT_MAJOR=6
fi
echo "  Qt major version linked by the build: Qt${QT_MAJOR}"

# Find the windeployqt matching THIS major version. We validate the version
# returned by --version: the bare `windeployqt` may belong to the other Qt on a
# mixed install.
if [ "$QT_MAJOR" = "6" ]; then
    WINDEPLOYQT_CANDIDATES="windeployqt6 windeployqt-qt6 windeployqt"
else
    WINDEPLOYQT_CANDIDATES="windeployqt-qt5 windeployqt"
fi
WINDEPLOYQT_CMD=""
for cmd in $WINDEPLOYQT_CANDIDATES; do
    if command -v "$cmd" &> /dev/null; then
        cand_ver=$("$cmd" --version 2>/dev/null | grep -o -E '[0-9]+\.[0-9]+\.[0-9]+' | head -n 1)
        if [[ "$cand_ver" == "${QT_MAJOR}."* ]]; then
            WINDEPLOYQT_CMD="$cmd"
            break
        fi
    fi
done

# Detect the full Qt version via the qmake of the RIGHT major version.
QT_VERSION=""
if [ "$QT_MAJOR" = "6" ]; then
    QMAKE_CANDIDATES="qmake6 qmake-qt6 qmake"
else
    QMAKE_CANDIDATES="qmake-qt5 qmake"
fi
for q in $QMAKE_CANDIDATES; do
    if command -v "$q" &> /dev/null; then
        v=$("$q" -query QT_VERSION 2>/dev/null)
        if [[ "$v" == "${QT_MAJOR}."* ]]; then
            QT_VERSION="$v"
            break
        fi
    fi
done

# If qmake returned nothing, fall back to windeployqt (already filtered by version).
if [[ ! "$QT_VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] && [ -n "$WINDEPLOYQT_CMD" ]; then
    QT_VERSION=$("$WINDEPLOYQT_CMD" --version 2>/dev/null | grep -o -E '[0-9]+\.[0-9]+\.[0-9]+' | head -n 1 || echo "")
fi

# Fallback value consistent with the detected major version.
if [[ ! "$QT_VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    if [ "$QT_MAJOR" = "6" ]; then QT_VERSION="6.0.0"; else QT_VERSION="5.15.18"; fi
fi

# Base name of the final archive. The environment tag reflects the MSYS2 shell
# actually used (ucrt64 / mingw64 / clang64) instead of a hard-coded 'mingw64'
# that lied on UCRT64/CLANG64 builds.
#
# Naming mirrors the Linux AppImage scheme:
#   RetroShare-v<ver>-<YYYYMMDD>-<count>-g<hash>-lib-<count>-g<hash>-Qt-<qtver>-<env>-msys2-x86_64
# GIT_SUFFIX already carries "-<YYYYMMDD>-<count>-g<hash>-lib-<count>-g<hash>" (just
# "-<YYYYMMDD>-lib-..." when exactly on a tag). The runtime slot is the MSYS2
# environment (ucrt64-msys2), the Windows analog of the AppImage's glibc-<ver>.
ENV_TAG=$(echo "${MSYSTEM:-mingw64}" | tr '[:upper:]' '[:lower:]')
ARCHIVE_BASE="RetroShare-v${VERSION}${GIT_SUFFIX}-Qt-${QT_VERSION}-${ENV_TAG}-msys2-x86_64"
DEPLOY_DIR="${BUILD_DIR}/${ARCHIVE_BASE}"

# The portable package is tagged -tor when step 9.2 bundles Tor, like the
# installer (RSTYPE in retroshare.nsi). The name is also the deploy folder, so
# it is set before the folder exists: a freshly written folder can stay locked
# by Windows for a moment, and renaming it then fails with "Permission denied".
TOR_EXE="$MINGW_PREFIX/bin/tor.exe"
if [ "${RS_BUNDLE_TOR:-1}" = "1" ] && [ -f "$TOR_EXE" ]; then
    ARCHIVE_BASE="${ARCHIVE_BASE}-tor"
    DEPLOY_DIR="${BUILD_DIR}/${ARCHIVE_BASE}"
fi

echo "  Target Package Name: ${ARCHIVE_BASE}"
echo "  Deploy Directory:    ${DEPLOY_DIR}"

# Clean up previous deployment generations
echo ">>> Cleaning up previous deployment directories..."
# Only remove old deployment DIRECTORIES, not the .7z / .zip archives produced
# by previous runs (which match the same pattern). The pattern must match the
# ARCHIVE_BASE naming above: a stale deployment directory left behind here is
# also a copy of every binary, and the "find ... -exec cp" steps below would
# pick its outdated DLLs over the freshly built ones.
find "$BUILD_DIR" -maxdepth 1 -type d -name "RetroShare-*" -exec rm -rf {} + 2>/dev/null || true
mkdir -p "$DEPLOY_DIR"

# 3. Create the full directory tree expected by RetroShare
echo ">>> Creating target directory layout..."
mkdir -p "$DEPLOY_DIR/Data/extensions6" # Directory for RetroShare plugins
mkdir -p "$DEPLOY_DIR/qss"               # UI stylesheets
mkdir -p "$DEPLOY_DIR/stylesheets"       # Chat stylesheets
mkdir -p "$DEPLOY_DIR/sounds"            # UI system sounds
mkdir -p "$DEPLOY_DIR/translations"      # Translation files (RetroShare + Qt)
mkdir -p "$DEPLOY_DIR/license"           # License files
mkdir -p "$DEPLOY_DIR/log"               # Runtime log directory

# 4. Create the 'portable' marker file
echo ">>> Creating 'portable' mode indicator file..."
touch "$DEPLOY_DIR/portable"

# 5. Copy the executables and DLLs produced by the build
echo ">>> Copying compiled binaries..."
for exe in retroshare-gui.exe retroshare-service.exe retroshare-friendserver.exe; do
    found_exe=$(find "$BUILD_DIR" -path "$BUILD_DIR/RetroShare-*" -prune -o -name "$exe" -print | head -n 1)
    if [ -n "$found_exe" ]; then
        echo "  Found and copying: $found_exe"
        cp "$found_exe" "$DEPLOY_DIR/"
    else
        echo "  WARNING: Executable '$exe' not found. Skipping."
    fi
done

echo ">>> Copying local build libraries (DLLs)..."
# Find and copy the DLLs built internally by the project (RNP, CMark, RetroShare, Restbed)
# NB: we prune every deployment directory under "$BUILD_DIR" (the current one and
# any stale one) to avoid re-finding already deployed DLLs and shipping a stale variant.
find "$BUILD_DIR" -path "$BUILD_DIR/RetroShare-*" -prune -o -name "libcmark.dll" -exec cp {} "$DEPLOY_DIR/" \; 2>/dev/null || true
find "$BUILD_DIR" -path "$BUILD_DIR/RetroShare-*" -prune -o -name "*retroshare.dll" -exec cp {} "$DEPLOY_DIR/" \; 2>/dev/null || true
find "$BUILD_DIR" -path "$BUILD_DIR/RetroShare-*" -prune -o -name "*restbed*.dll" -exec cp {} "$DEPLOY_DIR/" \; 2>/dev/null || true
if [ -d "supportlibs/librnp/Build" ]; then
    find "supportlibs/librnp/Build" -name "librnp.dll" -exec cp {} "$DEPLOY_DIR/" \; 2>/dev/null || true
fi
find "$BUILD_DIR" -path "$BUILD_DIR/RetroShare-*" -prune -o -name "librnp.dll" -exec cp {} "$DEPLOY_DIR/" \; 2>/dev/null || true

echo ">>> Copying RetroShare plugins..."
# The CMake build of the refactored tree puts the plugins where the engine looks
# for them, <build>/lib/retroshare/extensions6; the older one in <build>/plugins.
PLUGIN_BUILD_DIR="$BUILD_DIR/plugins"
[ -d "$BUILD_DIR/lib/retroshare/extensions6" ] && PLUGIN_BUILD_DIR="$BUILD_DIR/lib/retroshare/extensions6"
if [ -d "$PLUGIN_BUILD_DIR" ]; then
    find "$PLUGIN_BUILD_DIR" -name "*.dll" -exec cp {} "$DEPLOY_DIR/Data/extensions6/" \; 2>/dev/null || true
    echo "  Plugins copied to Data/extensions6."
else
    echo "  WARNING: Plugins directory not found. Skipping plugins."
fi

# 6. Copy RetroShare's static assets (QSS, sounds, etc.)
echo ">>> Copying RetroShare static assets..."

# The refactored tree keeps its data under retroshare-gui/data and installs it
# with CMake: take the data files from a scratch `cmake --install` instead of
# from source paths, so they are the ones the build installs.
INSTALLED_DATA=""
if [ -d "retroshare-gui/data/stylesheets" ]; then
    INSTALL_STAGE="${BUILD_DIR%/}.deploy-install-stage"   # beside the build directory: the find steps above must not see it
    rm -rf "$INSTALL_STAGE"
    if cmake --install "$BUILD_DIR" --prefix "$INSTALL_STAGE" > "$BUILD_DIR/deploy-install.log" 2>&1 &&
       [ -d "$INSTALL_STAGE/share/retroshare" ]; then
        INSTALLED_DATA="$INSTALL_STAGE/share/retroshare"
        for d in qss stylesheets sounds; do
            [ -d "$INSTALLED_DATA/$d" ] && cp -r "$INSTALLED_DATA/$d/." "$DEPLOY_DIR/$d/"
        done
        [ -f "$INSTALLED_DATA/bdboot.txt" ] && cp "$INSTALLED_DATA/bdboot.txt" "$DEPLOY_DIR/"
        echo "  Data files taken from cmake --install ($INSTALLED_DATA)."
    else
        echo "ERROR: cmake --install failed, see $BUILD_DIR/deploy-install.log"
        exit 1
    fi
fi

if [ -d "retroshare-gui/src/qss" ]; then
    cp -r retroshare-gui/src/qss/* "$DEPLOY_DIR/qss/" 2>/dev/null || true
fi

if [ -d "retroshare-gui/src/gui/qss/chat" ]; then
    cp -r retroshare-gui/src/gui/qss/chat/* "$DEPLOY_DIR/stylesheets/" 2>/dev/null || true
    # Remove the useless directories, following the historical pack.bat
    rm -rf "$DEPLOY_DIR/stylesheets/compact" "$DEPLOY_DIR/stylesheets/standard"
fi

if [ -d "retroshare-gui/src/sounds" ]; then
    cp -r retroshare-gui/src/sounds/* "$DEPLOY_DIR/sounds/" 2>/dev/null || true
fi

# The VOIP plugin plays its call sounds from the same sounds/ directory.
if ls "$DEPLOY_DIR"/Data/extensions6/*VOIP*.dll >/dev/null 2>&1; then
    cp plugins/VOIP/gui/sounds/*.wav "$DEPLOY_DIR/sounds/"
    cp plugins/VOIP/gui/sounds/CREDITS "$DEPLOY_DIR/sounds/CREDITS-VOIP"
    echo "  VOIP call sounds copied to sounds/."
fi

if [ -d "retroshare-gui/src/license" ]; then
    cp -r retroshare-gui/src/license/* "$DEPLOY_DIR/license/" 2>/dev/null || true
fi

if [ -f "supportlibs/libbitdht/src/bitdht/bdboot.txt" ]; then
    cp "supportlibs/libbitdht/src/bitdht/bdboot.txt" "$DEPLOY_DIR/"
    echo "  Copied bdboot.txt"
fi

# 7. Copy the translation files
echo ">>> Copying translations (RetroShare + Qt system)..."
if [ -d "retroshare-gui/src/translations" ]; then
    find "retroshare-gui/src/translations" -name "*.qm" -exec cp {} "$DEPLOY_DIR/translations/" \; 2>/dev/null || true
fi

# Qt translations of the RIGHT major version only (do not mix Qt5 and Qt6 .qm
# files in the same package).
for tdir in \
    "$MINGW_PREFIX/share/qt${QT_MAJOR}/translations" \
    "$MINGW_PREFIX/lib/qt${QT_MAJOR}/translations" \
    "$MINGW_PREFIX/qt${QT_MAJOR}/translations"; do
    if [ -d "$tdir" ]; then
        cp "$tdir"/qt_*.qm "$DEPLOY_DIR/translations/" 2>/dev/null || true
        cp "$tdir"/qtbase_*.qm "$DEPLOY_DIR/translations/" 2>/dev/null || true
        break
    fi
done

# 8. Deploy the Qt dependencies via windeployqt
if [ -f "$DEPLOY_DIR/retroshare-gui.exe" ]; then
    if [ -n "$WINDEPLOYQT_CMD" ]; then
        echo ">>> Running $WINDEPLOYQT_CMD on retroshare-gui.exe..."
        # Convert path to Windows-style for the native windeployqt tool if cygpath is available
        if command -v cygpath &> /dev/null; then
            WIN_EXE_PATH=$(cygpath -w "$DEPLOY_DIR/retroshare-gui.exe")
            echo "  Using Windows path: $WIN_EXE_PATH"
            "$WINDEPLOYQT_CMD" --no-compiler-runtime "$WIN_EXE_PATH" || true
        else
            "$WINDEPLOYQT_CMD" --no-compiler-runtime "$DEPLOY_DIR/retroshare-gui.exe" || true
        fi
    else
        echo "  WARNING: windeployqt tool not found in PATH! Make sure Qt package is installed."
    fi
fi

# Manual fallback for the essential Qt plugins (such as 'platforms' and 'styles').
# Required if windeployqt failed or was not present.
# NB: every fallback plugin below is taken EXCLUSIVELY from the directory of the
# detected major version (qt${QT_MAJOR}). Mixing a Qt6 qwindows.dll with Qt5*.dll
# (or vice versa) causes the "no Qt platform plugin could be initialized" crash.
QT_PLUGIN_DIRS=( \
    "$MINGW_PREFIX/share/qt${QT_MAJOR}/plugins" \
    "$MINGW_PREFIX/lib/qt${QT_MAJOR}/plugins" \
    "$MINGW_PREFIX/qt${QT_MAJOR}/plugins" )

if [ ! -d "$DEPLOY_DIR/platforms" ] || [ ! -f "$DEPLOY_DIR/platforms/qwindows.dll" ]; then
    echo ">>> Manual fallback: Copying Qt${QT_MAJOR} 'platforms' plugin (qwindows.dll)..."
    mkdir -p "$DEPLOY_DIR/platforms"
    COPIED_PLATFORMS=false
    for base in "${QT_PLUGIN_DIRS[@]}"; do
        if [ -f "$base/platforms/qwindows.dll" ]; then
            echo "  Found platforms plugin at: $base/platforms/qwindows.dll"
            cp "$base/platforms/qwindows.dll" "$DEPLOY_DIR/platforms/"
            COPIED_PLATFORMS=true
            break
        fi
    done
    if [ "$COPIED_PLATFORMS" = false ]; then
        echo "  WARNING: Could not find Qt${QT_MAJOR} qwindows.dll in standard MSYS2 paths!"
    fi
fi

echo ">>> Deploying Qt${QT_MAJOR} 'styles' plugins..."
mkdir -p "$DEPLOY_DIR/styles"
for base in "${QT_PLUGIN_DIRS[@]}"; do
    if [ -d "$base/styles" ]; then
        echo "  Found styles plugin directory at: $base/styles"
        # The plugins only: MSYS2 puts their separate debug info (*.debug) beside them.
        cp "$base/styles"/*.dll "$DEPLOY_DIR/styles/" 2>/dev/null || true
        break
    fi
done

echo ">>> Deploying Qt${QT_MAJOR} 'imageformats' plugins (essential for SVG/ICO icons)..."
mkdir -p "$DEPLOY_DIR/imageformats"
COPIED_IMAGEFORMATS=false
for base in "${QT_PLUGIN_DIRS[@]}"; do
    if [ -d "$base/imageformats" ]; then
        echo "  Found imageformats plugin directory at: $base/imageformats"
        cp "$base/imageformats"/*.dll "$DEPLOY_DIR/imageformats/" 2>/dev/null || true
        COPIED_IMAGEFORMATS=true
        break
    fi
done
if [ "$COPIED_IMAGEFORMATS" = false ]; then
    echo "  WARNING: Could not find Qt${QT_MAJOR} imageformats directory in standard MSYS2 paths!"
fi


# 9. Dynamically resolve MinGW dependencies (ldd)
echo ">>> Resolving system and 3rd party DLL dependencies using ldd..."
TEMP_DEPENDENCY_LIST=$(mktemp)
trap 'rm -f "$TEMP_DEPENDENCY_LIST"' EXIT

PREV_COUNT=0
while true; do
    # Scan every exe and dll present in the deployment folder
    find "$DEPLOY_DIR" \( -name "*.exe" -o -name "*.dll" \) -exec ldd {} \; 2>/dev/null \
        | grep -i "$MINGW_PREFIX/bin" | awk '{print $3}' | sort -u > "$TEMP_DEPENDENCY_LIST"

    CURR_COUNT=$(wc -l < "$TEMP_DEPENDENCY_LIST")
    if [ "$CURR_COUNT" -eq "$PREV_COUNT" ]; then
        break
    fi
    PREV_COUNT=$CURR_COUNT

    while read -r dll_path; do
        if [ -f "$dll_path" ]; then
            dll_name=$(basename "$dll_path")
            # Do not overwrite DLLs already present (Qt or locally built)
            if [ ! -f "$DEPLOY_DIR/$dll_name" ]; then
                echo "  Deploying dependency: $dll_name"
                cp "$dll_path" "$DEPLOY_DIR/"
            fi
        fi
    done < "$TEMP_DEPENDENCY_LIST"
done
rm -f "$TEMP_DEPENDENCY_LIST"

# 9.2 Bundle Tor, for hidden nodes. RetroShare runs <exe dir>/tor/tor.exe
# before any other tor it could find, so a stale copy here breaks hidden
# nodes for good (0.6.7 shipped one). It is therefore taken from the MSYS2
# package at every deploy, never from a stored binary: keep the package
# current (pacman -Syu) before a release. RS_BUNDLE_TOR=0 skips this step.
# It runs after step 9 on purpose: that loop never sees tor/, so it does not
# copy tor's DLLs to the top folder.
if [ "${RS_BUNDLE_TOR:-1}" = "1" ]; then
    echo ">>> Bundling Tor..."
    if [ -f "$TOR_EXE" ]; then
        mkdir -p "$DEPLOY_DIR/tor"
        cp "$TOR_EXE" "$DEPLOY_DIR/tor/"

        # tor.exe runs from tor/ and Windows looks for its DLLs next to it,
        # not in the parent folder: give it its own copies.
        TOR_PREV_COUNT=-1
        while true; do
            TOR_DEPS=$(find "$DEPLOY_DIR/tor" \( -name "*.exe" -o -name "*.dll" \) -exec ldd {} \; 2>/dev/null \
                | grep -i "$MINGW_PREFIX/bin" | awk '{print $3}' | sort -u)
            TOR_COUNT=$(printf '%s\n' "$TOR_DEPS" | grep -c . || true)
            if [ "$TOR_COUNT" -eq "$TOR_PREV_COUNT" ]; then
                break
            fi
            TOR_PREV_COUNT=$TOR_COUNT
            for dll_path in $TOR_DEPS; do
                if [ -f "$dll_path" ] && [ ! -f "$DEPLOY_DIR/tor/$(basename "$dll_path")" ]; then
                    cp "$dll_path" "$DEPLOY_DIR/tor/"
                fi
            done
        done

        # Tor is BSD-3 licensed: ship its licence with the binary, next to the
        # other licences of the package.
        TOR_LICENSE_DIR="$MINGW_PREFIX/share/licenses/tor"
        if [ -d "$TOR_LICENSE_DIR" ] && [ -n "$(ls -A "$TOR_LICENSE_DIR" 2>/dev/null)" ]; then
            mkdir -p "$DEPLOY_DIR/license"
            for lic in "$TOR_LICENSE_DIR"/*; do
                if [ -f "$lic" ]; then
                    cp "$lic" "$DEPLOY_DIR/license/tor-$(basename "$lic")"
                fi
            done
        else
            echo "  WARNING: no licence file in $TOR_LICENSE_DIR: Tor's licence is not shipped."
        fi

        TOR_VERSION_STR=$("$DEPLOY_DIR/tor/tor.exe" --version 2>/dev/null | head -n 1 | tr -d '\r')
        echo "  Bundled: ${TOR_VERSION_STR:-tor.exe (version not reported)} with $TOR_COUNT DLL(s)"
    else
        echo "  WARNING: $TOR_EXE not found: this package will ship WITHOUT Tor."
        echo "  Install it with: pacman -S ${MINGW_PACKAGE_PREFIX:-mingw-w64-ucrt-x86_64}-tor"
    fi
fi

# Detect if we should strip debug symbols (only in explicit Release or MinSizeRel builds)
IS_RELEASE_BUILD=false
if [ -f "$BUILD_DIR/CMakeCache.txt" ]; then
    if grep -q "CMAKE_BUILD_TYPE:STRING=Release" "$BUILD_DIR/CMakeCache.txt" || grep -q "CMAKE_BUILD_TYPE:STRING=MinSizeRel" "$BUILD_DIR/CMakeCache.txt"; then
        IS_RELEASE_BUILD=true
    fi
fi

# 9.5 Stripping debug symbols to reduce file sizes (shrinks exe from 91MB down to ~22MB)
if [ "$IS_RELEASE_BUILD" = false ]; then
    echo ">>> Non-Release build detected (CMakeCache.txt). Skipping stripping of debug symbols to preserve GDB compatibility!"
else
    echo ">>> Stripping debug symbols from our compiled binaries..."
    if command -v strip &> /dev/null; then
        # Strip main executables and core DLLs
        for binary in \
            "$DEPLOY_DIR"/retroshare-gui.exe \
            "$DEPLOY_DIR"/retroshare-service.exe \
            "$DEPLOY_DIR"/retroshare-friendserver.exe \
            "$DEPLOY_DIR"/retroshare.dll \
            "$DEPLOY_DIR"/libretroshare.dll \
            "$DEPLOY_DIR"/libcmark.dll \
            "$DEPLOY_DIR"/librestbed-shared.dll \
            "$DEPLOY_DIR"/librestbed.dll \
            "$DEPLOY_DIR"/librnp.dll; do
            if [ -f "$binary" ]; then
                echo "  Stripping: $(basename "$binary")"
                strip "$binary" || true
            fi
        done
        # Strip plugins
        if [ -d "$DEPLOY_DIR/Data/extensions6" ]; then
            find "$DEPLOY_DIR/Data/extensions6" -name "*.dll" | while read -r plugin; do
                echo "  Stripping plugin: $(basename "$plugin")"
                strip "$plugin" || true
            done
        fi
    else
        echo "  WARNING: 'strip' tool not found. Skipping stripping of debug symbols."
    fi
fi
# 9.6 plugins.sha1 next to retroshare-gui.exe lists the plugins as shipped
# (after the strip above): RetroShare loads a plugin listed there without asking.
echo ">>> Writing plugins.sha1..."
if [ -d "$DEPLOY_DIR/Data/extensions6" ]; then
    (cd "$DEPLOY_DIR/Data/extensions6" && find . -maxdepth 1 -type f -name "*.dll" -exec sha1sum {} +) > "$DEPLOY_DIR/plugins.sha1"
fi
[ -s "$DEPLOY_DIR/plugins.sha1" ] || rm -f "$DEPLOY_DIR/plugins.sha1"

# 10. Deploy the WebUI (if present)
echo ">>> Deploying WebUI static assets..."
# RetroShare looks for the web files in ./webui relative to the executable,
# which is exactly $DEPLOY_DIR/webui (retroshare-webui/src never existed, so
# the old copy from there silently did nothing).
# Where the build left the generated web files. The CMake build of
# retroshare-webui (the one that ships mk/build-app.cmake) writes them into the
# build tree; its older build script writes them into retroshare-webui/webui.
# Pick by which one this checkout has, so that a folder left by an earlier
# build of the other kind is never shipped.
if [ -n "$INSTALLED_DATA" ] && [ -f "$INSTALLED_DATA/webui/index.html" ]; then
    WEBUI_OUT="$INSTALLED_DATA/webui"
elif [ -f "retroshare-webui/mk/build-app.cmake" ]; then
    WEBUI_OUT="$BUILD_DIR/webui/webui"
else
    WEBUI_OUT="retroshare-webui/webui"
fi
if [ -f "$WEBUI_OUT/index.html" ]; then
    mkdir -p "$DEPLOY_DIR/webui"
    cp -r "$WEBUI_OUT/." "$DEPLOY_DIR/webui/"
    echo "  WebUI copied to deployment folder from $WEBUI_OUT."
else
    echo "  WARNING: $WEBUI_OUT/index.html not found, the archive will ship no web interface."
    echo "           Configure the build with -DRS_WEBUI=ON to generate it."
fi

# 11. Create the final archive (7z preferred, zip as fallback)
echo ">>> Packaging final compressed archive..."
(
    cd "$BUILD_DIR" || exit 1

    if command -v 7z &> /dev/null; then
        echo "  Using 7z for ultra high compression..."
        # At -mx=9, 7z compresses several blocks at once, one per pair of CPU
        # threads, each with its own dictionary and buffers: several GB on 8
        # threads once the payload is large (a build that keeps its debug symbols
        # is over 1 GB). When the allocation fails, 7z exits with code 8: halve
        # the thread count and try again. Fewer threads cost time, not compression.
        SEVENZ_THREADS=$(nproc 2>/dev/null || echo 2)
        while :; do
            SEVENZ_RC=0
            7z a -t7z -mx=9 -mmt="${SEVENZ_THREADS}" "${ARCHIVE_BASE}.7z" "${ARCHIVE_BASE}" || SEVENZ_RC=$?
            if [ "$SEVENZ_RC" -ne 8 ] || [ "$SEVENZ_THREADS" -le 1 ]; then
                break
            fi
            SEVENZ_THREADS=$((SEVENZ_THREADS / 2))
            echo "  7z ran out of memory. Trying again with ${SEVENZ_THREADS} thread(s)..."
        done
        if [ "$SEVENZ_RC" -ne 0 ]; then
            echo "ERROR: 7z could not create the archive (exit code ${SEVENZ_RC})."
            echo "       The deployment folder itself is complete: ${DEPLOY_DIR}"
            exit "$SEVENZ_RC"
        fi
        echo "================================================================================"
        echo "SUCCESS: Standalone package created at: ${BUILD_DIR}/${ARCHIVE_BASE}.7z"
        echo "================================================================================"
    elif command -v zip &> /dev/null; then
        echo "  7z not found. Falling back to standard zip..."
        zip -r "${ARCHIVE_BASE}.zip" "${ARCHIVE_BASE}"
        echo "================================================================================"
        echo "SUCCESS: Standalone package created at: ${BUILD_DIR}/${ARCHIVE_BASE}.zip"
        echo "================================================================================"
    else
        echo "================================================================================"
        echo "SUCCESS: Folder generated at: ${DEPLOY_DIR}"
        echo "NOTE: Neither '7z' nor 'zip' commands were found. Archive creation skipped."
        echo "================================================================================"
    fi
)

# 12. Create the setup installer if NSIS (makensis) is available
MAKENSIS_CMD=""
if command -v makensis &> /dev/null; then
    MAKENSIS_CMD="makensis"
else
    # Fallback to standard MSYS2 MinGW paths if it's not in the active PATH
    for prefix in "${MINGW_PREFIX}" "/ucrt64" "/mingw64" "/clang64" "/mingw32"; do
        if [ -f "${prefix}/bin/makensis" ]; then
            MAKENSIS_CMD="${prefix}/bin/makensis"
            break
        elif [ -f "${prefix}/bin/makensis.exe" ]; then
            MAKENSIS_CMD="${prefix}/bin/makensis.exe"
            break
        fi
    done
fi

if [ -n "$MAKENSIS_CMD" ]; then
    echo ""
    echo ">>> Generating Windows Installer using NSIS ($MAKENSIS_CMD)..."
    
    # Resolve absolute Windows paths (NSIS requires absolute paths for DEPLOYDIR and OUTDIR
    # because it resolves relative paths relative to the .nsi file's directory).
    if command -v cygpath &> /dev/null; then
        WIN_DEPLOY_DIR=$(cygpath -w "$(pwd)/${DEPLOY_DIR}")
        WIN_OUT_DIR=$(cygpath -w "$(pwd)/${BUILD_DIR}")
    else
        if command -v realpath &> /dev/null; then
            WIN_DEPLOY_DIR=$(realpath "${DEPLOY_DIR}")
            WIN_OUT_DIR=$(realpath "${BUILD_DIR}")
        else
            WIN_DEPLOY_DIR="$(pwd)/${DEPLOY_DIR}"
            WIN_OUT_DIR="$(pwd)/${BUILD_DIR}"
        fi
    fi


    # Determine architecture
    if [[ "$ENV_TAG" == *64 ]]; then
        ARCH="x64"
    else
        ARCH="x86"
    fi

    # Run makensis with correct parameters
    # MSYS2_ARG_CONV_EXCL="/D" prevents MSYS2 from translating "/D..." options as Unix paths
    MSYS2_ARG_CONV_EXCL="/D" "$MAKENSIS_CMD" \
        /DDEPLOYDIR="${WIN_DEPLOY_DIR}" \
        /DOUTDIR="${WIN_OUT_DIR}" \
        /DVERSION="${VERSION}" \
        /DARCHITECTURE="${ARCH}" \
        /DTOOLCHAIN="${ENV_TAG}" \
        /DREVISION="${REVISION_VAL}" \
        /DQTVERSION="${QT_VERSION}" \
        /DEXE_NAME="retroshare-gui.exe" \
        build_scripts/Windows-msys2/installer/retroshare.nsi

    echo "================================================================================"
    echo "SUCCESS: Installer package created under: ${BUILD_DIR}/"
    echo "================================================================================"
else
    echo ""
    echo ">>> NSIS (makensis) not found. Skipping installer generation."
    echo "    To build the installer, install NSIS:"
    echo "      UCRT64: pacman -S mingw-w64-ucrt-x86_64-nsis"
    echo "      MINGW64: pacman -S mingw-w64-x86_64-nsis"
fi


