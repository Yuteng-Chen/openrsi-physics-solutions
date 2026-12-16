#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
py="${PYTHON:-python3}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH="$(cd .. && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
"$py" -B constants.py
lean --version
lean -DwarningAsError=true Radius.lean
cd ../supplement
"$py" -B ../verify.py > "$tmp/deletions"
tail -1 "$tmp/deletions"
(cd radius && "$py" -B constants.py && "$py" -B cpu_gram.py > "$tmp/gram")
tail -1 "$tmp/gram"
cp review/radius/radius.py "$tmp/"
"${CXX:-c++}" -O3 -std=c++17 -shared -fPIC -pthread review/radius/dot.cpp -o "$tmp/dot.so"
"$py" -B "$tmp/radius.py" radius > "$tmp/review"
tail -2 "$tmp/review"
