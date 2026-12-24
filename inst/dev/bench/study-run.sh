#!/bin/bash
# start <setting> <rep> <curve>: run a full fit in the background, with a dated log.
# wait <minutes>: wait until the fit ends or that long after the first chain
#   file was written, whichever comes first.
# stop: stop a fit that is still running.
O=study-out; mkdir -p $O/csv
case $1 in
start)
  cat > $O/go.sh <<G
Rscript inst/dev/bench/study-full.R $2 $3 $4 2>&1 | while IFS= read -r l; do printf '%(%H:%M:%S)T %s\n' -1 "\$l"; done > $O/fit.log
echo \${PIPESTATUS[0]} > $O/exit
G
  nohup bash $O/go.sh > /dev/null 2>&1 &
  ;;
wait)
  while [ ! -f $O/exit ]; do
    f=$(ls $O/csv/*.csv 2> /dev/null | head -1)
    if [ -n "$f" ] && [ ! -f $O/first ]; then date +%s > $O/first; fi
    if [ -f $O/first ] && [ $(($(date +%s) - $(cat $O/first))) -ge $(($2 * 60)) ]; then break; fi
    sleep 5
  done
  [ -f $O/exit ] && echo "ended, exit $(cat $O/exit)" || echo "still running"
  tail -8 $O/fit.log; ls -l $O/csv
  ;;
stop)
  if [ -f $O/exit ]; then echo "had ended"; else
    echo "stopping" | tee $O/stopped
    p=$(pgrep -f "output file=.*study-out/csv" | tr '\n' ' '); echo "chains: $p"
    # Ask the chains first, so that they write out what they hold.
    [ -n "$p" ] && kill $p; sleep 5; pkill -f study-full.R; sleep 2
    pgrep -af "study-out/csv" || echo "no chain is left"
  fi
  ;;
esac
