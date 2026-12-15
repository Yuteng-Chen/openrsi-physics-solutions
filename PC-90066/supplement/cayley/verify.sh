#!/usr/bin/env bash
# Offline verification from the package directory. Does not submit or contact any service.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
py="${PYTHON:-python3}"
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
for folder in . normal primitive; do
  (
    cd "$folder"
    shasum -a 256 -c cuda.sha256 > /dev/null
    "$py" -B report.py > "$tmp/report"
    cmp "$tmp/report" report.log
    grep '^TOTAL\|GPU refusals\|^PASS' "$tmp/report"
  )
done
"$py" -B validate.py
(
  cd normal
  "$py" -B - <<'PY'
from build import groups,partition,check
import numpy as np,json
data=json.load(open('all.json'))
assert len(data)==918
for (n,j,M),(name,A,f) in zip(groups(),data,strict=True):
    B,p=partition(M)
    assert name=='Full_%d-%d'%(n,j)
    check(B,p,np.array(A,dtype=np.int64),np.array(f,dtype=np.int64))
from make import generate
lines=[' '.join(map(str,[name,sum(f),len(f),*f,*sum(A,[])])) for name,A,f in generate()]
assert lines==open('schemes.txt').read().splitlines()
print('PASS: all 918 nonabelian group multiplication and spectral tables.')
PY
)
(
  cd primitive
  cp make.py perm.txt "$tmp"
  (cd "$tmp" && "$py" -B make.py > schemes.txt)
  cmp schemes.txt "$tmp/schemes.txt"
)
(
  cd high
  cp high.txt high.cu run.sh high.sha256 pass?.log "$tmp/"
  for f in hits?.txt.gz; do gzip -dc "$f" > "$tmp/${f%.gz}"; done
  (cd "$tmp" && shasum -a 256 -c high.sha256 > /dev/null)
  "${CXX:-c++}" -std=c++17 -O3 lp.cpp -o "$tmp/lp"
  cat "$tmp"/hits?.txt | "$tmp/lp" > "$tmp/out" 2> "$tmp/log"
  cmp unresolved.txt "$tmp/out"; cmp lp.log "$tmp/log"; cat "$tmp/log"
  "$py" -B check.py
)
