#!/bin/bash
# Chain 3 again, stopped after 12 minutes. replay.sh BINARY
D=inst/dev/stuck
timeout 720 "$1" sample num_samples=1000 num_warmup=1000 save_warmup=1 adapt delta=0.8 \
  algorithm=hmc metric=dense_e engine=nuts max_depth=10 id=3 random seed=204 \
  data file=$D/data.json init=$D/${INIT:-init_3}.json output file=chain3.csv refresh=0 sig_figs=8 profile_file=p.csv > sample.log 2>&1
echo "exit $?"
grep -v '^#' chain3.csv | awk -F, 'NR==1{next} NF>12{n++; g+=$5; if(n<=30||n%100==0) printf "DRAW %d lp %s step %s depth %s grads %s | report mu %s log sd %s | logit wrong %s\n",n,$1,$3,$4,$5,$8,$9,$14} END{print "TOTAL draws",n,"gradients",g}'
