#!/bin/sh
# Starts DFT Studio as an app, on a Mac and on Linux.
#
# Everything it needs lies beside this script; nothing is downloaded. The first time, it unpacks the programs into a folder of the user's own,
# which takes less than a minute. Two folders are used, nothing else on the computer is changed:
#   Mac    ~/Library/DFTStudio          programs, a copy of Studio, logs
#   Linux  ~/.local/share/dft-studio
#   both   ~/DFT-Studio                 the runs
#
# "start.sh --server" does the same without a window: it prints the address and stays until Studio stops (used on Windows, inside WSL).
set -eu
here=$(cd "$(dirname "$0")" && pwd)

case "$(uname -s)" in
Darwin)
    folder=$HOME/Library/DFTStudio
    # asked this way because a translated shell on Apple's own chips calls itself x86_64
    if [ "$(sysctl -n hw.optional.arm64 2>/dev/null || echo 0)" = 1 ]; then
        platform=osx-arm64
    else
        platform=osx-64
    fi
    ;;
Linux)
    folder=${XDG_DATA_HOME:-$HOME/.local/share}/dft-studio
    platform=linux-64
    # inside Windows: its own ssh knows the keys and the clusters of the user
    ssh=/mnt/c/Windows/System32/OpenSSH/ssh.exe
    if [ -n "${WSL_DISTRO_NAME:-}" ] && [ -x "$ssh" ]; then
        export DFT_STUDIO_SSH="$ssh"
    fi
    ;;
*)
    echo "DFT Studio has no programs for $(uname -s)." >&2
    exit 1
    ;;
esac

# ---- messages: on a Mac nobody sees the output of an app
exec 3>&1
say() {
    echo "$1" >&3
    if [ "$platform" != linux-64 ]; then
        osascript -e 'on run a' -e 'display notification (item 1 of a) with title "DFT Studio"' -e 'end run' "$1" >/dev/null 2>&1 || true
    fi
}
give_up() {
    echo "$1" >&3
    if [ "$platform" != linux-64 ]; then
        osascript -e 'on run a' -e 'display dialog (item 1 of a) with title "DFT Studio" buttons {"OK"} default button 1 with icon stop' \
            -e 'end run' "$1" >/dev/null 2>&1 || true
    fi
    explained=yes
    exit 1
}
explained=

if [ "$(cat "$here/platform")" != "$platform" ]; then
    give_up "This copy of DFT Studio is made for another kind of computer. This one needs the edition for $platform."
fi
id=$(cat "$here/programs/id")
version=$(cat "$here/version")
programs=$folder/programs-$id
studio=$folder/studio-$version
mkdir -p "$folder"

# ---- what this script and the installer say goes to start.log, for the case that something does not work
exec >>"$folder/start.log" 2>&1

# ---- one start at a time: the app may be opened again while the first start is still copying
starting=$folder/starting
if ! mkdir "$starting" 2>/dev/null; then
    other=$(cat "$starting/pid" 2>/dev/null || echo 0)
    if ps -p "$other" -o command= 2>/dev/null | grep -q start.sh; then
        say "DFT Studio is already starting."
        exit 0
    fi
fi
echo $$ >"$starting/pid"
ended() {
    code=$?
    rm -rf "$starting"
    if [ "$code" != 0 ] && [ -z "$explained" ]; then
        give_up "Setting up did not work: $(tail -n 1 "$folder/start.log" 2>/dev/null)"
    fi
}
trap ended EXIT

# ---- a folder is filled under another name first: whatever interrupts this, a folder with its final name is complete
if [ -e "$here/xz/bin/xz" ] && { [ ! -d "$studio" ] || [ ! -d "$programs" ]; }; then
    rm -rf "$folder/xz" # a bare Linux has no xz of its own. A copy, because the disk of Windows does not know which files are programs
    cp -R "$here/xz" "$folder/xz"
    chmod 755 "$folder/xz/bin/xz"
fi
unpack() { # archive folder
    if [ -d "$folder/xz" ]; then
        "$folder/xz/bin/xz" -dc "$1" | tar -xf - -C "$2"
    else
        tar -xJf "$1" -C "$2"
    fi
}

# ---- Studio itself. A copy, because runs go on when the app is closed, moved or replaced.
if [ ! -d "$studio" ]; then
    rm -rf "$studio.part"
    mkdir -p "$studio.part"
    unpack "$here/studio.tar.xz" "$studio.part"
    mv "$studio.part" "$studio"
fi

# ---- Python and the DFT programs
if [ ! -d "$programs" ]; then
    if ! ls "$here"/programs/*.tar.xz >/dev/null; then
        give_up "The programs of DFT Studio are gone from $programs. Install it again: your runs are kept."
    fi
    free=$(df -Pk "$folder" | awk 'NR == 2 { print int($4 / 1024) }')
    if [ "$free" -lt 1500 ]; then
        give_up "DFT Studio needs 1.5 GB of free space to unpack its programs. There are $free MB."
    fi
    say "Setting up for the first time. The window opens in less than a minute."
    rm -rf "$programs.part"
    mkdir -p "$programs.part"
    waiting=
    for archive in "$here"/programs/*.tar.xz; do # at the same time
        unpack "$archive" "$programs.part" &
        waiting="$waiting $!"
    done
    for one in $waiting; do
        wait "$one" || give_up "The programs could not be unpacked. The details are in $folder/start.log"
    done
    "$programs.part/bin/python" "$studio/exploration/dft_studio/app/repack.py" "$programs.part"
    mv "$programs.part" "$programs"
fi
rm -rf "$folder/xz"
if [ "$here" = "$folder/app" ]; then # installed by linux.sh: the packed programs would only take space
    rm -f "$here"/programs/*.tar.xz
fi

# ---- the surroundings of Studio and of every run
PATH=$programs/bin:$PATH:$programs/abinit/bin
export PATH
export OMP_NUM_THREADS=1
export PYTHONNOUSERSITE=1
export PYTHONPYCACHEPREFIX=$folder/pycache
export DFT_STUDIO_DIR=${DFT_STUDIO_DIR:-$HOME/DFT-Studio}
unset PYTHONPATH PYTHONHOME GPAW_SETUP_PATH || true # GPAW brings its own data
# Open MPI looks for its files where it was built, unless it is told
export OPAL_PREFIX="$programs" PMIX_PREFIX="$programs" PRTE_PREFIX="$programs"
export DFT_STUDIO_PSEUDODOJO="$programs/share/pseudodojo"
export SSL_CERT_FILE=${SSL_CERT_FILE:-$programs/ssl/cacert.pem}
if [ "$platform" != linux-64 ]; then
    # Open MPI makes sockets in the temporary folder, and the usual one on a Mac has a name too long for that
    TMPDIR=/tmp/dft-studio-$(id -u)
    mkdir -p -m 700 "$TMPDIR"
    export TMPDIR
    # all processes of a run are on this computer: without this the firewall asks about each program
    export OMPI_MCA_btl=self,sm
fi

rm -rf "$starting"
trap - EXIT
exec "$programs/bin/python" "$studio/exploration/dft_studio/app/window.py" --folder "$folder" --programs "$programs" \
    --version "$version" "$@" >&3 3>&-
