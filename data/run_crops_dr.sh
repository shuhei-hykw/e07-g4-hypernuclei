#!/bin/sh
# Domain-randomised training crops (--randomise): captures of
# train_nagara (new seed) and hard negatives, as crops_v26_train /
# crops_v26_hardneg otherwise.
set -e
COMMON="--seed 5200 --model output/signal_model_v20.json \
  --track-weight 0.57 --exclude output/labels/excluded_background_views.txt \
  --randomise -j 6"
./run.py crops data/sim/train_nagara.root --name crops_v26dr_train \
  --samples 3000 $COMMON
