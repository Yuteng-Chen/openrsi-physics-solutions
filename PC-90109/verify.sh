#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
p="${PYTHON:-python3}"
"$p" -B - <<'PY'
import sys, numpy, flint
if not __debug__: raise SystemExit("enable assertions")
print('Python', sys.version.split()[0], 'NumPy', numpy.__version__, 'python-flint', flint.__version__)
PY
for s in schubr.py spectrum.py compare.py check_closed.py six/fock6.py six/blocks6.py direct/fock_gram.py proof/trace_audit.py five/verify5.py five/allcuts5.py five/regular.py six/verify6.py robust.py
do
    echo "-- $s"
    (cd "$(dirname "$s")" && "$p" -B "$(basename "$s")")
done
echo 'PASS offline mathematical checks'
