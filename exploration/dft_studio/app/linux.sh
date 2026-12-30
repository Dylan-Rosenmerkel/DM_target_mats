#!/bin/sh
# DFT Studio for Linux (x86-64), with all programs inside. Start it with:  sh DFT-Studio-Linux.sh
#
# It puts itself into ~/.local/share/dft-studio and an entry into the menu of the desktop, then opens. After that, start it from the menu;
# this file is not needed any more. A newer version replaces the old one in the same way. Runs are kept in ~/DFT-Studio.
#
#   sh DFT-Studio-Linux.sh --remove      removes the programs and the entry, not your runs
set -eu
BEGINS_AT=0000000 # where in this file the archive with the app begins (written by build.py)
data=${XDG_DATA_HOME:-$HOME/.local/share}
folder=$data/dft-studio
entry=$data/applications/dft-studio.desktop

if [ "${1:-}" = --remove ]; then
    rm -rf "$folder"
    rm -f "$entry"
    echo "DFT Studio is removed. Your runs are still in $HOME/DFT-Studio."
    exit 0
fi

echo "Unpacking DFT Studio."
mkdir -p "$folder" "$data/applications"
rm -rf "$folder/app.part"
mkdir "$folder/app.part"
tail -c +$BEGINS_AT "$0" | tar -xf - -C "$folder/app.part"
rm -rf "$folder/app"
mv "$folder/app.part" "$folder/app"
cat >"$entry" <<END
[Desktop Entry]
Type=Application
Name=DFT Studio
Comment=Calculate materials from first principles
Exec=sh "$folder/app/start.sh"
Icon=$folder/app/icon.png
Categories=Science;Education;Physics;Chemistry;
END
exec sh "$folder/app/start.sh" "$@"
exit 1 # the shell must not read on: the archive follows
