#!/bin/sh
# crops_v27/<kind>: 51-slice, domain-randomised crops of every kind for
# the "any physical vertex" target. Positives: prong3, kink, prong2
# (inelastic p / pi+- interactions, three gun files), capture (with the
# incoming Xi-), star (pi- capture at rest), pidecay; negatives: layer
# (fake crossings 5-30 um apart in depth), cross, through, stop, outside.
# Sets in priority order; the gun files are made first.
set -e
./run.py hardneg --kind inel --name inel_a --events 20000 --seed 91
./run.py hardneg --kind inel --name inel_b --events 20000 --seed 92
./run.py hardneg --kind inel --name inel_c --events 20000 --seed 93
./run.py hardneg --kind layer --name hardneg_layer --events 1100 --seed 94
./run.py hardneg --kind pidecay --name pidecay --events 800 --seed 95
COMMON="--model output/signal_model_v20.json --track-weight 0.57 \
  --exclude output/labels/excluded_background_views.txt --randomise \
  --slices 51 -j 6"
# Interaction kinds: 1000 samples over the three inel files
inel() {
  ./run.py crops data/sim/inel_a.root --name crops_v27/$1 --kind $1 \
    --interaction --samples 336 --seed $2 $COMMON
  ./run.py crops data/sim/inel_b.root --name crops_v27/$1 --kind $1 \
    --interaction --samples 336 --first 336 --seed $2 $COMMON
  ./run.py crops data/sim/inel_c.root --name crops_v27/$1 --kind $1 \
    --interaction --samples 328 --first 672 --seed $2 $COMMON
  echo "SET_DONE $1"
}
one() {
  name=$1; shift
  ./run.py crops "$@" --name crops_v27/$name --kind $name $COMMON
  echo "SET_DONE $name"
}
inel prong3 8100
inel kink 8200
inel prong2 8300
one layer data/sim/hardneg_layer.root --negative --samples 1000 \
  --seed 8400
one capture data/sim/train_nagara.root --samples 3000 --seed 8500 \
  --incoming data/sim/xi_incoming.root
one cross data/sim/hardneg_cross.root --negative --samples 1000 \
  --seed 8600
one through data/sim/hardneg_through.root --negative --samples 1000 \
  --seed 8700
one stop data/sim/hardneg_stop.root --negative --samples 1000 --seed 8800
one star data/sim/hardneg_star.root --negative --samples 1000 --seed 8900
one outside data/sim/train_nagara.root --outside --samples 1000 \
  --seed 9000
one pidecay data/sim/pidecay.root --interaction --samples 500 --seed 9100
