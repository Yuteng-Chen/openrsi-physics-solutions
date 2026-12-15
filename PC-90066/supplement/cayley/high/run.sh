set -eu
nvcc -O3 -arch=sm_90 -std=c++17 high.cu -o high
pids=""
for i in 0 1 2 3 4 5 6 7; do
  ./high "$i" < high.txt > "pass$i.log" 2> "hits$i.txt" &
  pids="$pids $!"
done
fail=0
for p in $pids; do wait "$p" || fail=1; done
wc -l pass?.log hits?.txt
sha256sum high.cu high.txt run.sh pass?.log hits?.txt > high.sha256
exit "$fail"
