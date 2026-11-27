set -e
# Two-view, more events: nagara dev events 30-99 and the tune events
# (100-102, 104, 108-113); evalA (114-123) and evalU (124+) untouched.
./run.py twoview data/sim/eval_nagara.root \
  --events 30-102,104,108-113 --name twoview_v26_nagara80 --seed 3100 \
  --model output/signal_model_v20.json --track-weight 0.57 \
  --exclude output/labels/excluded_background_views.txt -j 6
echo ALLDONE
