cd "$(dirname "$0")"
: > out_scan_pairs.txt
run() {
  timeout -k 2 20 python -I replay_wide_int.py 2 $1 $2 $3 $4 $5 >> out_scan_pairs.txt 2>&1 || echo "LMAX=2 m=$1 r=$2/$3 {$4,$5}: TIMEOUT(20s)" >> out_scan_pairs.txt
}
for rr in "1 5" "3 20" "13 100" "7 50" "1 10"; do
  set -- $rr
  for m in 2 3 4; do
    for pair in "2 3" "2 5" "3 5"; do
      run $m $1 $2 $pair
    done
  done
done
echo FINISHED >> out_scan_pairs.txt
