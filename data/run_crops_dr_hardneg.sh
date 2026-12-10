#!/bin/sh
# Domain-randomised hard negatives (--randomise), 1000 samples per kind:
# 0-999 through, 1000-1999 stop, 2000-2999 cross, 3000-3999 star,
# 4000-4999 outside (captures anchored 60-90 um from the vertex).
set -e
./run.py hardneg --kind cross --name hardneg_cross --events 1100 --seed 65
./run.py hardneg --kind star --name hardneg_star --events 1800 --seed 66
COMMON="--name crops_v26dr_hardneg --samples 1000 --seed 7400 \
  --model output/signal_model_v20.json --track-weight 0.57 \
  --exclude output/labels/excluded_background_views.txt --randomise -j 6"
./run.py crops data/sim/hardneg_through.root $COMMON --negative
./run.py crops data/sim/hardneg_stop.root $COMMON --negative --first 1000
./run.py crops data/sim/hardneg_cross.root $COMMON --negative --first 2000
./run.py crops data/sim/hardneg_star.root $COMMON --negative --first 3000
./run.py crops data/sim/train_nagara.root $COMMON --outside --first 4000
