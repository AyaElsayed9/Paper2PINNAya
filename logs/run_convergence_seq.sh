#!/bin/bash
# Convergence study, sequential version (10 Dec 2026, after two trainings were killed by the 8 GB memory limit):
# one job at a time, nothing else on the machine. Resumable (labels skip finished designs, training uses --ckpt).
cd /home/claude/paper2pinnaya
TAG=symmetry_crossply_SS_v2; OPS=data/operators/$TAG; EX=data/exact_targets/$TAG; RUN=runs/conv; LOG=$RUN/driver.log
export OMP_NUM_THREADS=1
stage() { echo "=== $1  $(date '+%d %b %H:%M:%S')" >> $LOG; }
if [ $(ls $EX/train/*.pt | wc -l) -lt 152 ]; then
  stage "labels of the training designs (2 parts)"
  for P in 0 1; do python3 -u scripts/exact_targets.py $RUN/train_src $EX/train --iters 400 --part $P --parts 2 >> $RUN/labels_train_p$P.log 2>&1 & done; wait
fi
[ $(ls $EX/train/*.pt | wc -l) -ge 152 ] || { stage "LABELS INCOMPLETE"; exit 1; }
train() {  # $1 mode  $2 outer
  local M=$1 O=$2 MT=${TAG}_${1}_O$2 MODE="--mode physics"
  [ $M = hybrid ] && MODE="--mode hybrid --n-labels 120"
  if [ ! -f $RUN/$MT.pt ]; then
    stage "train $MT (2 threads, alone)"
    python3 -u scripts/train_epinn.py --train $OPS/train --files $RUN/files.txt --test $OPS/test --bc SS \
      --method ngfull --n-train 152 --val 32 --epochs 10 --arch decoder --cache 8 --n-eval-train 16 --outer $O \
      --batch 16 --lr 1e-3 --lr-final 1e-5 --ema 0.995 --R 8 --k 3 --seed 0 --threads 2 --no-test-log \
      --inputs geom --exact $EX/train $MODE --ckpt $RUN/${MT}_ckpt.pt --out $RUN/$MT.pt >> $RUN/$MT.log 2>&1 || { stage "TRAIN FAILED $MT"; return 1; }
  fi
  if [ ! -f results/conv/${MT}_cert.log ]; then
    stage "evaluate $MT"
    python3 -u scripts/eval_epinn.py $RUN/$MT.pt --test $OPS/test --steps 3,5,8,12 --threads 2 > results/conv/${MT}_cert.tmp 2>&1 &&
    mv results/conv/${MT}_cert.tmp results/conv/${MT}_cert.log
  fi
  stage "DONE $MT"
}
train physics 15; train hybrid 15; train physics 60; train hybrid 60
stage "ALL DONE (sequential)"
