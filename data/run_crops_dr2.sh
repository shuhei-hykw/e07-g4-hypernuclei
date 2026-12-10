#!/bin/sh
# Domain-randomised capture crops with the incoming Xi- (stopping Xi-
# gun tracks ending at the capture vertex).
set -e
./run.py hardneg --kind xi --name xi_incoming --events 2000 --seed 67
./run.py crops data/sim/train_nagara.root --name crops_v26dr2_train \
  --samples 3000 --seed 5300 --model output/signal_model_v20.json \
  --track-weight 0.57 --exclude output/labels/excluded_background_views.txt \
  --randomise --incoming data/sim/xi_incoming.root -j 6
