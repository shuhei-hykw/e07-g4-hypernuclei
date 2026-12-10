set -e
# Training crops for the crop classifier: 3000 samples (each of the 1500
# events of data/sim/train_nagara.root, seed 51, twice), 4 per real view
# pair of the training split; views used by any image dataset excluded.
./run.py crops data/sim/train_nagara.root --name crops_v26_train \
  --samples 3000 --seed 5100 --model output/signal_model_v20.json \
  --track-weight 0.57 \
  --exclude output/labels/excluded_background_views.txt -j 8
echo ALLDONE
