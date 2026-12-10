#!/bin/bash
# Second part of the convergence study (memory: two trainings at ~4 GB each do not fit into 8 GB):
# wait for the training labels, mark them done, then wait until slot A (physics 60, physics 15, hybrid 15)
# has finished, then train hybrid 60 alone with two threads.
cd /home/claude/paper2pinnaya
TAG=symmetry_crossply_SS_v2; OPS=data/operators/$TAG; EX=data/exact_targets/$TAG; RUN=runs/conv; LOG=$RUN/driver.log
stage() { echo "=== $1  $(date '+%d %b %H:%M:%S')" >> $LOG; }
while pgrep -f "exact_targets.py runs/conv/train_src" > /dev/null; do sleep 60; done
[ $(ls $EX/train/*.pt | wc -l) -ge 152 ] && { touch $RUN/TRAIN_LABELS_DONE; stage "training labels done"; } || { stage "LABELS INCOMPLETE"; exit 1; }
while [ ! -f $RUN/${TAG}_hybrid_O15.pt ] || pgrep -f "eval_epinn.py $RUN/${TAG}_hybrid_O15" > /dev/null; do sleep 120; done
MT=${TAG}_hybrid_O60
if [ ! -f $RUN/$MT.pt ]; then
  stage "train $MT (alone, 2 threads)"
  OMP_NUM_THREADS=1 python3 -u scripts/train_epinn.py --train $OPS/train --files $RUN/files.txt --test $OPS/test --bc SS \
    --method ngfull --n-train 152 --val 32 --epochs 10 --arch decoder --cache 8 --n-eval-train 16 --outer 60 \
    --batch 16 --lr 1e-3 --lr-final 1e-5 --ema 0.995 --R 8 --k 3 --seed 0 --threads 2 --no-test-log \
    --inputs geom --exact $EX/train --mode hybrid --n-labels 120 --ckpt $RUN/${MT}_ckpt.pt --out $RUN/$MT.pt >> $RUN/$MT.log 2>&1 || { stage "TRAIN FAILED $MT"; exit 1; }
fi
stage "evaluate $MT"
python3 -u scripts/eval_epinn.py $RUN/$MT.pt --test $OPS/test --steps 3,5,8,12 --threads 2 > results/conv/${MT}_cert.tmp 2>&1 && mv results/conv/${MT}_cert.tmp results/conv/${MT}_cert.log
stage "ALL DONE (tail)"
