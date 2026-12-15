set -eu
nvcc -std=c++17 -O3 -arch=sm_90 scan.cu -o scan
pids=""
for card in 0 1 2 3 4 5 6 7; do
  ./scan "$card" "$card" 8 2 18 <schemes.txt >"scan$card.tsv" 2>"scan$card.err" &
  pids="$pids $!"
done
ret=0
for p in $pids; do wait "$p" || ret=1; done
for card in 0 1 2 3 4 5 6 7; do wc -l scan$card.tsv; tail -2 scan$card.err; done
exit "$ret"
