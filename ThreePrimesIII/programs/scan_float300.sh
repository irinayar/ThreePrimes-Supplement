cd "$(dirname "$0")"
# usage: sh scan_fast.sh LIMIT OUT  (reads cases "m rn rd p pp" from cases_fast.txt)
LIMIT=$1; OUT=$2
: > $OUT
while read m rn rd p pp; do
  timeout -k 2 $LIMIT python -I replay_wide_float.py 2 $m $rn $rd $p $pp >> $OUT 2>&1 || echo "LMAX=2 m=$m r=$rn/$rd {$p,$pp}: TIMEOUT(${LIMIT}s)" >> $OUT
done < cases_fast.txt
echo FINISHED >> $OUT
