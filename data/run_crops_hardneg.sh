#!/bin/sh
# Hard-negative training crops: single through-going (samples 0-999)
# and stopping (1000-1999) tracks, same backgrounds as crops_v26_train.
set -e
./run.py hardneg --kind through --name hardneg_through --events 1200 \
  --seed 63
./run.py hardneg --kind stop --name hardneg_stop --events 1400 --seed 64
COMMON="--name crops_v26_hardneg --samples 1000 --seed 7100 \
  --model output/signal_model_v20.json --track-weight 0.57 \
  --exclude output/labels/excluded_background_views.txt --negative -j 6"
./run.py crops data/sim/hardneg_through.root $COMMON
./run.py crops data/sim/hardneg_stop.root $COMMON --first 1000
