#!/usr/bin/env bash
# Pass the package root containing high/ and normal/. Requires Python 3,
# NumPy, gzip, a C++17 compiler with int128, shasum and UBSan support.
set -euo pipefail
root="$(cd "$1" && pwd)"
cd "$(dirname "$0")"
high="$root/high"
tmp="$(mktemp -d "$PWD/replay.XXXXXXXX")"
trap 'rm -rf -- "$tmp"' EXIT
py="${PYTHON:-python3}"
cxx="${CXX:-c++}"
echo "UTC $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
"$py" -B catalogue.py "$root"
cp "$high/high.txt" "$tmp/high.txt"
"$cxx" -std=c++17 -O3 -fno-omit-frame-pointer -fsanitize=undefined -fno-sanitize-recover=undefined "$high/lp.cpp" -o "$tmp/lp"
(gzip -dc "$high"/hits?.txt.gz | (cd "$tmp" && ./lp)) > "$tmp/out" 2> "$tmp/err"
cmp "$high/unresolved.txt" "$tmp/out"
cmp "$high/lp.log" "$tmp/err"
cat "$tmp/err"
"$cxx" -std=c++17 -O3 screen24.cpp -o "$tmp/screen"
"$tmp/screen" < "$tmp/high.txt" | "$py" -B compare.py "$root" 24
echo "UTC $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
