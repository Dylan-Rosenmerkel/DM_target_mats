#!/bin/sh
# Starts DFT Studio as an app, on a Mac and on Linux.
#
# The first time, it puts Python and what the page needs into a folder of the user's own. The DFT programs follow in the background
# (programs.py) while the window is already open. Two folders are used, nothing else on the computer is changed:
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

if [ ! -f "$here/locks/$platform/id" ]; then
    give_up "This copy of DFT Studio is made for another kind of computer. This one needs the edition for $platform."
fi
case "$folder" in
*[[:space:]]*) give_up "The programs cannot be installed in a folder whose name contains a space: $folder" ;;
esac
id=$(cat "$here/locks/$platform/id")
version=$(cat "$here/version")
programs=$folder/programs-$id
installer=$folder/installer-$id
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

# ---- downloads are checked against the certificates of the system. A bare Linux, as inside Windows, has none.
found=
for f in /etc/ssl/cert.pem /etc/ssl/certs/ca-certificates.crt /etc/pki/tls/certs/ca-bundle.crt /etc/ssl/ca-bundle.pem \
    /etc/pki/tls/cacert.pem /etc/pki/ca-trust/extracted/pem/tls-ca-bundle.pem; do
    [ ! -s "$f" ] || found=$f
done
if [ -z "$found" ] && [ -z "${MAMBA_SSL_VERIFY:-}" ]; then
    cat "$here/bin/cacert.pem" >"$folder/cacert.pem"
    export MAMBA_SSL_VERIFY=$folder/cacert.pem
fi

# ---- Studio itself. A copy, because runs go on when the app is closed, moved or replaced.
if [ ! -f "$studio/complete" ]; then
    rm -rf "$studio"
    mkdir -p "$studio"
    cp -R "$here/source/." "$studio/"
    touch "$studio/complete"
fi

# ---- Python and what the page needs
if [ ! -f "$programs/ready-to-start" ]; then
    free=$(df -Pk "$folder" | awk 'NR == 2 { print int($4 / 1048576) }')
    if [ "$free" -lt 5 ]; then
        give_up "DFT Studio needs 5 GB of free space for the DFT programs. There are $free GB."
    fi
    say "Setting up for the first time. The window opens in about a minute."
    rm -rf "$programs" "$installer"
    mkdir -p "$installer" "$folder/packages"
    cp -R "$here/locks/$platform/." "$installer/"
    # written anew instead of copied: the copy then belongs to this folder and not to the download
    cat "$here/bin/micromamba-$platform" >"$installer/micromamba"
    chmod +x "$installer/micromamba"
    if [ -d "$here/packages" ]; then
        cp -R "$here/packages/." "$folder/packages/"
        touch "$installer/offline"
    fi
    MAMBA_ROOT_PREFIX=$folder/mamba CONDA_PKGS_DIRS=$folder/packages "$installer/micromamba" create -y --no-rc \
        $([ ! -f "$installer/offline" ] || echo --offline) -p "$programs" -f "$installer/start.lock" ||
        give_up "Setting up did not work. Without the network only the full edition can be installed. The details are in $folder/start.log"
    if [ -d "$here/wheels" ]; then
        "$programs/bin/python" -m pip install -q --no-index --no-deps --no-build-isolation "$here"/wheels/* ||
            give_up "Setting up did not work. The details are in $folder/start.log"
    fi
    touch "$programs/ready-to-start"
fi

# ---- the surroundings of Studio and of every run
PATH=$programs/bin:$PATH:$programs/abinit/bin
export PATH
export OMP_NUM_THREADS=1
export PYTHONNOUSERSITE=1
export PYTHONPYCACHEPREFIX=$folder/pycache
export DFT_STUDIO_DIR=${DFT_STUDIO_DIR:-$HOME/DFT-Studio}
unset PYTHONPATH PYTHONHOME GPAW_SETUP_PATH || true # GPAW brings its own data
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
exec "$programs/bin/python" "$studio/exploration/dft_studio/app/window.py" --folder "$folder" --installer "$installer" \
    --programs "$programs" --version "$version" "$@" >&3 3>&-
