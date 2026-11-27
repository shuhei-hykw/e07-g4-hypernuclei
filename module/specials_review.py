"""Review rank of the real special events against shifted controls.

  ./run.py specialsreview [--tol-um T] [-o FILE]

The special events of e07-fullscan results/specials_0507 (known
hypernuclear events, crops at 0.507 um/px centred on the clicked
vertex; gt.json vx, vy, z_mm) are scored with the fullscan candidates
and features (sim_eval/specials_0507_*). Pool: every method-A candidate
and every B' point of the crop. Per ranker the best rank of a pool
candidate within the tolerance of the vertex (XY, and TOL_Z_UM in stage
z) is compared with the best rank at N_SHIFTS positions shifted by
SHIFT_MIN_PX..SHIFT_MAX_PX: p = fraction of controls with a rank at
least as good. Ranks are also scaled to a 2048 px full-scan view by
the area (same candidate density), to compare with per-view budgets.
Rankers: darkness, n_tracks_max (A only) and the frozen logistic models
of output/models (./run.py candscore).
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import candrank as cr
from . import candscore as cs
from . import efficiency as eff

FULLSCAN = Path.home() / "work/e07-fullscan/results"
SPECIALS = FULLSCAN / "specials_0507"
SIM_EVAL = FULLSCAN / "sim_eval"
MODELS = {"logistic": "output/models/review_logistic_v25.json",
          "no_mi": "output/models/review_logistic_v25_no_mean_intens.json"}
FULL_VIEW_PX = 2048
PIXEL_UM = 0.507
TOL_Z_UM = 30.
UM_PER_MM = 1000.
N_SHIFTS = 200
SHIFT_MIN_PX = 250.
SHIFT_MAX_PX = 450.
SEED = 0


def model_score(feats, path):
  model = json.loads(Path(path).read_text())
  saved = (list(cr.COMMON), list(cr.A_FEATURES), list(cr.B_FEATURES))
  cr.drop_features(",".join(model.get("dropped", [])))
  try:
    return cs.score(model, feats)
  finally:
    cr.COMMON[:], cr.A_FEATURES[:], cr.B_FEATURES[:] = saved


def best_rank(xy, z, rank, pos, z_mm, tol_px):
  """Best (smallest) rank of a candidate within tol of pos, or inf."""
  dz = np.maximum(z[:, 0] - z_mm, z_mm - z[:, 1]).clip(min=0.)
  ok = (np.hypot(*(xy - pos).T) <= tol_px) & (dz * UM_PER_MM <= TOL_Z_UM)
  return rank[ok].min() if ok.any() else np.inf


def main():
  parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
  parser.add_argument("--tol-um", type=float, default=15.)
  parser.add_argument("-o", "--output")
  args = parser.parse_args()

  a = eff.load_candidates(SIM_EVAL / "specials_0507_methodA_production.csv")
  b = eff.load_candidates(SIM_EVAL / "specials_0507_bprime.csv")
  feats = pd.read_parquet(SIM_EVAL / "specials_0507_features.parquet")
  scores = {"darkness": feats["darkness"].to_numpy(),
            "n_tracks": np.where(feats["source"] == "A",
                                 feats["n_tracks_max"].fillna(0.), -np.inf)}
  scores.update({k: model_score(feats, p) for k, p in MODELS.items()})
  rng = np.random.default_rng(SEED)
  tol_px = args.tol_um / PIXEL_UM
  rows = []
  for d in sorted(SPECIALS.iterdir()):
    if not (d / "gt.json").exists():
      continue
    gt = json.loads((d / "gt.json").read_text())
    size = int(json.loads((d / "image.json").read_text())
               ["ImageType"]["Width"])
    scale = (FULL_VIEW_PX / size) ** 2
    m = (feats["event"] == d.name).to_numpy()
    f = feats[m]
    cands = {"A": a.get(d.name, []), "Bprime": b.get(d.name, [])}
    c = [cands[s][i] for s, i in zip(f["source"], f["cand_id"])]
    xy = np.array([(q["col"], q["row"]) for q in c])
    z = np.array([q["z"] for q in c])
    pos = np.array([gt["vx"], gt["vy"]], dtype=float)
    r = rng.uniform(SHIFT_MIN_PX, SHIFT_MAX_PX, N_SHIFTS)
    phi = rng.uniform(0., 2. * np.pi, N_SHIFTS)
    sh = pos + np.c_[r * np.cos(phi), r * np.sin(phi)]
    sh = sh[((sh >= 0) & (sh < size)).all(1)]
    out = {}
    for k, s in scores.items():
      v = s[m]
      rank = np.empty(len(v))
      rank[np.argsort(-v, kind="stable")] = np.arange(1, len(v) + 1)
      rank[~np.isfinite(v)] = np.inf
      br = best_rank(xy, z, rank, pos, gt["z_mm"], tol_px)
      ctrl = np.array([best_rank(xy, z, rank, p, gt["z_mm"], tol_px)
                       for p in sh])
      out[k] = (br, br * scale, (ctrl <= br).mean())
    rows.append((d.name, len(f), out))
    print(d.name, out, flush=True)

  names = list(scores)
  text = [f"# Review rank of the special events (tolerance {args.tol_um:g} "
          f"um XY, {TOL_Z_UM:g} um z)", "",
          "Cells: best rank in the crop / scaled to a "
          f"{FULL_VIEW_PX} px view / p (fraction of {N_SHIFTS} shifted "
          "controls at least as good).", "",
          "| event | candidates | " + " | ".join(names) + " |",
          "|---|---|" + "---|" * len(names)]
  for ev, n, out in rows:
    text.append(f"| {ev} | {n} | " + " | ".join(
      f"{o[0]:.0f} / {o[1]:.0f} / {o[2]:.2f}" for o in
      (out[k] for k in names)) + " |")
  text += ["", "| ranker | events within 16 / 64 / 256 per full view |",
           "|---|---|"]
  for k in names:
    sc = np.array([out[k][1] for _, _, out in rows])
    text.append(f"| {k} | " + " / ".join(
      str(int((sc <= b).sum())) for b in (16, 64, 256))
      + f" of {len(rows)} |")
  out = "\n".join(text) + "\n"
  print(out)
  if args.output:
    Path(args.output).write_text(out)


if __name__ == "__main__":
  main()
