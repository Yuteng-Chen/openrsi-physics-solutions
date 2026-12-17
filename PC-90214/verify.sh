#!/bin/sh
# Run from the PC-90214 folder, with python-flint 0.9.0 installed.
set -eu
export PYTHONDONTWRITEBYTECODE=1
py=${PYTHON:-python3}
"$py" -c 'import sys,flint;print("Python",sys.version.split()[0],"python-flint",flint.__version__)'
if [ "${1:-}" = "--base" ]; then
  (cd hard/src && "$py" rank.py && "$py" interpolate.py)
  PYTHONPATH=hard/src "$py" hard2/check.py
  PYTHONPATH=hard/src "$py" hard2/check_close.py
  (cd hard && "$py" direct_check.py)
elif [ "$#" != 0 ]; then
  echo 'Usage: sh verify.sh [--base]' >&2
  exit 1
fi
"$py" newton.py 9
"$py" diagonal.py 32
echo 'Local checks completed. Expert review of the mathematical argument is required.'
