#!/bin/bash
# Convergence study of the number of outer steps (Aya, 10 Dec 2026): cross-ply network, symmetry sides, SS ends,
# physics only and hybrid (120 labels), 15 and 60 outer steps (the 30-step networks exist in runs/experts).
# All other settings exactly as logs/run_expert.sh. Every stage is resumable.
cd /home/claude/paper2pinnaya
SIDE=symmetry; LAY=crossply; BC=SS; TAG=${SIDE}_${LAY}_${BC}_v2
OPS=data/operators/$TAG; EX=data/exact_targets/$TAG; RUN=runs/conv; LOG=$RUN/driver.log
export OMP_NUM_THREADS=1
stage() { echo "=== $1  $(date '+%d %b %H:%M:%S')" >> $LOG; }
if [ ! -f $OPS/BUILD_DONE ]; then
  stage "build operators"
  python3 -u scripts/build_operators.py --side $SIDE --bc $BC --layups $LAY --space v2 --set test --n 40 --seed 99 --full --workers 2 >> $RUN/build.log 2>&1 &&
  python3 -u scripts/build_operators.py --side $SIDE --bc $BC --layups $LAY --space v2 --set train --n 152 --seed 11 --full --workers 2 >> $RUN/build.log 2>&1 &&
  touch $OPS/BUILD_DONE || { stage "BUILD FAILED"; exit 1; }
fi
cp runs/experts/${TAG}_files.txt $RUN/files.txt
# validation designs (last 32) first, so the physics runs can start
mkdir -p $RUN/val_src $RUN/train_src
tail -32 $RUN/files.txt | while read f; do ln -sf "$PWD/$f" $RUN/val_src/; done
head -120 $RUN/files.txt | while read f; do ln -sf "$PWD/$f" $RUN/train_src/; done
if [ $(ls $EX/train/*.pt 2>/dev/null | wc -l) -lt 32 ] || [ ! -f $RUN/VAL_LABELS_DONE ]; then
  stage "labels of the 32 validation designs"
  for P in 0 1; do python3 -u scripts/exact_targets.py $RUN/val_src $EX/train --iters 400 --part $P --parts 2 >> $RUN/labels_val_p$P.log 2>&1 & done; wait
  touch $RUN/VAL_LABELS_DONE
fi
train() {  # $1 mode (physics|hybrid)  $2 outer
  local M=$1 O=$2 MT=${TAG}_${1}_O$2 MODE="--mode physics"
  [ $M = hybrid ] && MODE="--mode hybrid --n-labels 120"
  if [ ! -f $RUN/$MT.pt ]; then
    stage "train $MT"
    python3 -u scripts/train_epinn.py --train $OPS/train --files $RUN/files.txt --test $OPS/test --bc $BC \
      --method ngfull --n-train 152 --val 32 --epochs 10 --arch decoder --cache 8 --n-eval-train 16 --outer $O \
      --batch 16 --lr 1e-3 --lr-final 1e-5 --ema 0.995 --R 8 --k 3 --seed 0 --threads 1 --no-test-log \
      --inputs geom --exact $EX/train $MODE --ckpt $RUN/${MT}_ckpt.pt --out $RUN/$MT.pt >> $RUN/$MT.log 2>&1 || { stage "TRAIN FAILED $MT"; return 1; }
  fi
  if [ ! -f results/conv/${MT}_cert.log ]; then
    stage "evaluate $MT"
    python3 -u scripts/eval_epinn.py $RUN/$MT.pt --test $OPS/test --steps 3,5,8,12 --threads 1 > results/conv/${MT}_cert.tmp 2>&1 &&
    mv results/conv/${MT}_cert.tmp results/conv/${MT}_cert.log
  fi
  stage "DONE $MT"
}
# slot A: physics 60 -> physics 15 -> hybrid 15 ; slot B: training labels -> hybrid 60
( train physics 60; train physics 15; while [ ! -f $RUN/TRAIN_LABELS_DONE ]; do sleep 60; done; train hybrid 15 ) &
( if [ ! -f $RUN/TRAIN_LABELS_DONE ]; then
    stage "labels of the 120 training designs"
    python3 -u scripts/exact_targets.py $RUN/train_src $EX/train --iters 400 >> $RUN/labels_train.log 2>&1 && touch $RUN/TRAIN_LABELS_DONE
  fi
  train hybrid 60 ) &
wait
stage "ALL DONE"
