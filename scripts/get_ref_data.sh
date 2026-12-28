#!/bin/bash
# Public reference data used by the reach scripts (research/deep_acceptors/scripts/reach.py, research/interfaces/scripts/ge_absorption_window.py), sparse clones
# into $DMT_WORK/ref (~250 MB). They live outside the repository and are lost with a container: run this again then. Idempotent.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"
R=$DMT_WORK/ref; mkdir -p "$R"
get(){ # directory, repository, paths...
  local d=$R/$1 u=https://github.com/$2; shift 2
  [ -d "$d/.git" ] || git clone -q --depth 1 --filter=blob:none --sparse "$u" "$d" || return 1
  git -C "$d" sparse-checkout set "$@" && echo "ok $d"
}
get axionlimits cajohare/AxionLimits limit_data/DarkPhoton &
get DarkELF tongylin/DarkELF data/Si data/Ge &
get refractiveindex.info-database polyanskiy/refractiveindex.info-database database/data/main/Ge database/data/main/Si &
wait
