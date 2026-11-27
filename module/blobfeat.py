"""Blob features of review candidates: thick dark regions vs thin tracks.

  ./run.py blobfeat data/images/<dataset> --a A.csv --b B.csv
    --features F.parquet [--real] -o out.parquet

Per candidate of the union pool (every method-A candidate and the top
UNION_TOP B' points by darkness of the event), the minimum projection
over +-HALF_SLICES slices around the candidate is background-subtracted
with a wide blur (BG_SIGMA_PX, wider than any track width) and
thresholded at THRESH_SIGMA robust standard deviations of the view.
The dark component touching the candidate (any pixel within
TOUCH_RADIUS_PX) gives
  blob_thick_px  maximum of its distance transform (half-width of the
                 thickest part; a grain track is 1-2 px)
  blob_area_px   its area, clipped to a (2 CLIP_PX + 1)^2 window
  blob_fill      area / (pi thick^2): ~1 for a round blob, large for
                 a track or a star of thin prongs
--real reads the background view of each event (the image before
embedding) instead of the embedded stack, with the same candidates
files given for the real views. Output: event, source, cand_id and the
three features, to join with the fullscan feature table.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage

from . import efficiency as eff
from . import imagestats as st

UNION_TOP = 770
HALF_SLICES = 3
BG_SIGMA_PX = 25.
THRESH_SIGMA = 3.
MAD_TO_SIGMA = 1.4826
TOUCH_RADIUS_PX = 3
CLIP_PX = 40


def detection_maps(stack):
  """Thresholded dark mask per central slice, computed lazily."""
  n, cache = stack.shape[0], {}

  def get(k):
    if k not in cache:
      lo, hi = max(0, k - HALF_SLICES), min(n, k + HALF_SLICES + 1)
      mp = stack[lo:hi].min(axis=0).astype(float)
      det = st.gaussian_blur(mp, BG_SIGMA_PX) - mp
      mad = np.median(np.abs(det - np.median(det)))
      cache[k] = det > THRESH_SIGMA * MAD_TO_SIGMA * max(mad, 1e-6)
    return cache[k]
  return get


def blob(mask, x, y):
  """(thick, area, fill) of the component touching (x, y)."""
  h, w = mask.shape
  xi, yi = int(round(x)), int(round(y))
  y0, y1 = max(0, yi - CLIP_PX), min(h, yi + CLIP_PX + 1)
  x0, x1 = max(0, xi - CLIP_PX), min(w, xi + CLIP_PX + 1)
  win = mask[y0:y1, x0:x1]
  lab, _ = ndimage.label(win)
  cy, cx = yi - y0, xi - x0
  near = lab[max(0, cy - TOUCH_RADIUS_PX):cy + TOUCH_RADIUS_PX + 1,
             max(0, cx - TOUCH_RADIUS_PX):cx + TOUCH_RADIUS_PX + 1]
  ids = np.unique(near[near > 0])
  if not len(ids):
    return 0., 0., 0.
  comp = np.isin(lab, ids)
  thick = float(ndimage.distance_transform_edt(comp).max())
  area = float(comp.sum())
  return thick, area, area / (np.pi * thick ** 2)


def event_rows(name, stack, zs, a, b, dark):
  """Feature rows of the union pool of one event."""
  get = detection_maps(stack)
  dz = np.median(np.diff(zs))
  keep_b = np.argsort(-dark, kind="stable")[:UNION_TOP]
  rows = []
  for source, cs, ids in (("A", a, range(len(a))), ("Bprime", b, keep_b)):
    for i in ids:
      c = cs[i]
      k = int(np.clip(round((c["z"][0] - zs[0]) / dz), 0, len(zs) - 1))
      rows.append((name, source, int(i)) + blob(get(k), c["col"],
                                                c["row"]))
  return rows


def main():
  parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
  parser.add_argument("dataset")
  for k in ("a", "b", "features"):
    parser.add_argument(f"--{k}", required=True)
  parser.add_argument("--real", action="store_true")
  parser.add_argument("-o", "--output", required=True)
  args = parser.parse_args()

  a_all, b_all = eff.load_candidates(args.a), eff.load_candidates(args.b)
  feats = pd.read_parquet(args.features,
                          columns=["event", "source", "cand_id", "darkness"])
  dark = {e: g.sort_values("cand_id")["darkness"].to_numpy()
          for e, g in feats[feats["source"] == "Bprime"].groupby("event")}
  rows = []
  for d in sorted(Path(args.dataset).glob("ev*")):
    truth = json.loads((d / "truth.json").read_text())
    img = Path(truth["background_view"]) if args.real else d / "image.json"
    meta = json.loads(img.read_text())
    zs = np.array([float(i["z"]) for i in meta["Images"]])
    a, b = a_all.get(d.name, []), b_all.get(d.name, [])
    db = dark.get(d.name, np.zeros(len(b)))
    if len(db) != len(b):
      raise SystemExit(f"{d.name}: {len(b)} B' points, {len(db)} features")
    stack = np.array(st.read_stack(img))
    rows += event_rows(d.name, stack, zs, a, b, db)
    print(d.name, len(rows), flush=True)
  out = pd.DataFrame(rows, columns=["event", "source", "cand_id",
                                    "blob_thick_px", "blob_area_px",
                                    "blob_fill"])
  out.to_parquet(args.output)
  print(f"{args.output}: {len(out)} rows")


if __name__ == "__main__":
  main()
