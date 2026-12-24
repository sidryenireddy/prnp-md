#!/usr/bin/env bash
set -euo pipefail

name="${1:?usage: prep_system.sh <structure>}"
cd "$(dirname "$0")"
mkdir -p "build/$name"

sed "s|NAME|$name|g" tleap.in > "build/$name/tleap.in"
tleap -f "build/$name/tleap.in" > "build/$name/tleap.log"
python3 cell.py "build/$name/$name-solv-sys.pdb" > "build/$name/cell.namd"
