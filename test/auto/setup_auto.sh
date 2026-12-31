#!/bin/sh
# Download AUTO-07p and compile it into test/auto/auto-07p (about a minute, first time only).
# Needs git, make, python3 and gfortran:  sudo apt install gfortran
# To use an AUTO you already have, set AUTO_DIR to its folder and skip this script.
set -e
version=v0.9.3      # a fixed release, so that everyone compares with the same AUTO
folder=$(cd "$(dirname "$0")" && pwd)/auto-07p

command -v gfortran >/dev/null || { echo "Install gfortran first: sudo apt install gfortran" >&2; exit 1; }
[ -d "$folder" ] || git -c advice.detachedHead=false clone --quiet --depth 1 \
    --branch "$version" https://github.com/auto-07p/auto-07p "$folder"
cd "$folder"
./configure --enable-plaut=no --enable-plaut04=no --enable-gui=no > build.log 2>&1 &&
    make >> build.log 2>&1 || { tail -20 build.log; exit 1; }
echo "AUTO-07p $version is ready in $folder"
