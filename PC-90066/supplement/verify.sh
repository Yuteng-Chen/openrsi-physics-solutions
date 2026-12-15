#!/usr/bin/env bash
# Execute inside PC-90066/supplement in the full source checkout.
set -euo pipefail
py="${PYTHON:-python3}"
cc="${CXX:-c++}"
export PYTHON="$py" CXX="$cc" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH="$(cd .. && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
"$py" -B -c 'import sys; sys.exit(0 if __debug__ else 1)'
echo "Four-deletion baseline and representatives"
"$py" -B ../verify.py > "$tmp/orbits.log"
tail -1 "$tmp/orbits.log"
echo "Radius proof"
(cd radius && "$py" -B constants.py && "$py" -B cpu_gram.py > "$tmp/gram.log")
tail -1 "$tmp/gram.log"
cp review/radius/radius.py "$tmp/"
"$cc" -O3 -std=c++17 -shared -fPIC -pthread review/radius/dot.cpp -o "$tmp/dot.so"
"$py" -B "$tmp/radius.py" radius > "$tmp/second.log"
tail -2 "$tmp/second.log"
echo "Cayley checks"
(cd cayley && bash verify.sh)
echo "Independent rational checks"
"$py" -B review/low/audit.py cayley
"$py" -B review/low/generation.py cayley
"$py" -B review/high/catalogue.py cayley
"$cc" -O3 -std=c++17 review/high/screen24.cpp -o "$tmp/screen"
"$tmp/screen" < cayley/high/high.txt | "$py" -B review/high/compare.py cayley 24
echo "PASS offline supplement"
