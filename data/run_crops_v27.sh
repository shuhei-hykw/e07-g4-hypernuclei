#!/bin/sh
# crops_v27/<kind>: 51-slice, domain-randomised crops of every kind for
# the "any physical vertex" target. Positives: prong3, kink, prong2
# (inelastic p / pi+- interactions, three gun files), capture (with the
# incoming Xi-), star (pi- capture at rest), pidecay; negatives: layer
# (fake crossings 5-30 um apart in depth), cross, through, stop, outside.
# Sets in priority order; the gun files are made first (if missing).
# Resumable: a finished set gets a DONE file and is skipped; an
# unfinished set (interrupted run) is removed and rendered again.
set -e
OUT=data/crops/crops_v27
gun() {
  [ -f data/sim/$2.root ] || ./run.py hardneg --kind $1 --name $2 \
    --events $3 --seed $4
}
gun inel inel_a 20000 91
gun inel inel_b 20000 92
gun inel inel_c 20000 93
gun layer hardneg_layer 1100 94
gun pidecay pidecay 800 95
# 0 if the set is done, else clear any partial set
todo() {
  [ -f $OUT/$1/DONE ] && return 1
  rm -rf $OUT/$1
  return 0
}
COMMON="--model output/signal_model_v20.json --track-weight 0.57 \
  --exclude output/labels/excluded_background_views.txt --randomise \
  --slices 51 -j 6"
# Interaction kinds: 1000 samples over the three inel files
inel() {
  todo $1 || return 0
  ./run.py crops data/sim/inel_a.root --name crops_v27/$1 --kind $1 \
    --interaction --samples 336 --seed $2 $COMMON
  ./run.py crops data/sim/inel_b.root --name crops_v27/$1 --kind $1 \
    --interaction --samples 336 --first 336 --seed $2 $COMMON
  ./run.py crops data/sim/inel_c.root --name crops_v27/$1 --kind $1 \
    --interaction --samples 328 --first 672 --seed $2 $COMMON
  touch $OUT/$1/DONE
  echo "SET_DONE $1"
}
one() {
  name=$1; shift
  todo $name || return 0
  ./run.py crops "$@" --name crops_v27/$name --kind $name $COMMON
  touch $OUT/$name/DONE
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
