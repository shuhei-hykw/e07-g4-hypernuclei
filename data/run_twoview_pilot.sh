set -e
# Two-view pilot: nagara events 0-29 (dev) embedded into a real view and
# its VX + 1 neighbour (module/synth/twoview.py), v26 settings.
./run.py twoview data/sim/eval_nagara.root --events 0-29 \
  --name twoview_v26_nagara30 --seed 3000 \
  --model output/signal_model_v20.json --track-weight 0.57 \
  --exclude output/labels/excluded_background_views.txt -j 4
echo ALLDONE
