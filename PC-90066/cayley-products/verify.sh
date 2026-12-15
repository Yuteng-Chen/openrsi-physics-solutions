#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B example.py
lean --version
lean -DwarningAsError=true Slices.lean
