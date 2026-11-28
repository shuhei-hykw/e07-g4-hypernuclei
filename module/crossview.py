"""Cross-view presence of review candidates on two-view embedded sets.

  ./run.py crossview NAME [NAME ...] [--tol-z UM] [-o FILE]

Each NAME (several are pooled; event numbers must differ) is a pair
of datasets from ./run.py twoview (data/images/NAME_A, NAME_B, one
event in both with pair.json). The fullscan inputs are read
from e07-fullscan results/sim_eval/NAME_{A,B}{,_real}_{methodA_
production.csv, bprime.csv, features.parquet} (embedded and the real
views alone). Per view the union pool is every method-A candidate and
the top UNION_TOP B' points by darkness. A candidate of A is present in
B when a pool candidate of B lies within TOL_XY_UM in XY and --tol-z
(default TOL_Z_UM; A vertex depth scatters by ~11 um between real
views) in depth after the pair offset (dx, dy, dk); only candidates
whose mapped position falls inside B by EDGE_PX count. Reported:
  capture found in A, in B, in both (TOLS, union pool)
  presence rate of the capture candidates of A against the other A
  candidates of the overlap, embedded and real
  capture found among the top K of A by darkness: all candidates, and
  present ones first (chance from the real views alone)
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import candrank as cr
from . import efficiency as eff

SIM_EVAL = Path.home() / "work/e07-fullscan/results/sim_eval"
IMAGE_DIR = Path("data/images")
UNION_TOP = 770
PIXEL_UM = 0.507
SLICE_UM = 3.
TOL_XY_UM = 12.
TOL_Z_UM = 15.
EDGE_PX = 20
TOLS = (6., 12.)
BUDGETS = (16, 64, 256, 770)


def in_pool(df):
  """Union pool mask: every A candidate, top UNION_TOP B' per event."""
  b = df["source"] == "Bprime"
  r = df[b].groupby("event")["darkness"].rank(ascending=False,
                                              method="first")
  keep = ~b
  keep[r.index] = r <= UNION_TOP
  return keep.to_numpy()


def union(df):
  """Every A candidate and the top UNION_TOP B' points per event."""
  return df[in_pool(df)].copy()


def with_coords(df, a_csv, b_csv, dataset):
  """Add col, row and the slice index of each candidate."""
  cands = {"A": eff.load_candidates(a_csv),
           "Bprime": eff.load_candidates(b_csv)}
  z0 = {}
  for d in Path(dataset).glob("ev*"):
    t = json.loads((d / "truth.json").read_text())
    z0[d.name] = (t["stage_z0_mm"], t["stage_dz_mm"])
  col, row, sl = [], [], []
  for e, s, i in zip(df["event"], df["source"], df["cand_id"]):
    c = cands[s][e][i]
    zs, dz = z0[e]
    col.append(c["col"])
    row.append(c["row"])
    sl.append((0.5 * (c["z"][0] + c["z"][1]) - zs) / dz)
  return df.assign(col=col, row=row, sl=sl)


def load(name, tag, real):
  ds = IMAGE_DIR / f"{name}_{tag}"
  p = SIM_EVAL / f"{name}_{tag}{'_real' if real else ''}"
  a, b = f"{p}_methodA_production.csv", f"{p}_bprime.csv"
  df = cr.load_set(str(ds), a, b, f"{p}_features.parquet", False)
  return with_coords(union(df), a, b, ds)


def other_view(df, pool, pairs, size, tol_zs, sign=1):
  """Map each row of df into the other view of its pair (sign 1: A to
  B, -1: B to A) and compare with that view's pool. Returns inside
  (by EDGE_PX), the XY distance in um to the nearest pool candidate
  (any depth; inf without one) and, per tol_z of tol_zs, present
  (inside, and a pool candidate within TOL_XY_UM in XY and tol_z in
  depth)."""
  n = len(df)
  inside, d = np.zeros(n, bool), np.full(n, np.inf)
  present = {z: np.zeros(n, bool) for z in tol_zs}
  col, row, sl = (df[c].to_numpy() for c in ("col", "row", "sl"))
  gp = {e: g for e, g in pool.groupby("event")}
  for e, idx in df.groupby("event").indices.items():
    p = pairs[e]
    x = col[idx] - sign * p["dx_px"]
    y = row[idx] - sign * p["dy_px"]
    s = sl[idx] + sign * p["dk_slices"]
    ins = ((x >= EDGE_PX) & (x < size - EDGE_PX) & (y >= EDGE_PX)
           & (y < size - EDGE_PX))
    inside[idx] = ins
    h = gp.get(e)
    if h is None:
      continue
    tree = cKDTree(np.c_[h["col"], h["row"]])
    hs = h["sl"].to_numpy()
    xy = np.c_[x, y]
    d[idx] = tree.query(xy)[0] * PIXEL_UM
    near = tree.query_ball_point(xy, TOL_XY_UM / PIXEL_UM)
    for z in tol_zs:
      hit = [bool(len(j)) and bool((np.abs(hs[j] - sj)
                                    <= z / SLICE_UM).any())
             for j, sj in zip(near, s)]
      present[z][idx] = np.array(hit, bool) & ins
  return inside, d, present


def presence(da, db, pairs, size, tol_z):
  """Per row of da: inside B (bool) and present in B (bool)."""
  inside, _, present = other_view(da, db, pairs, size, (tol_z,))
  return inside, present[tol_z]


def found(df, tol, events):
  hit = df[df["d_cap"] <= tol].groupby("event").size()
  return hit.reindex(events).fillna(0).gt(0).to_numpy()


def found_top(df, score, tol, events):
  d = df.assign(_s=score)
  d["_r"] = d.groupby("event")["_s"].rank(ascending=False, method="first")
  best = d[d["d_cap"] <= tol].groupby("event")["_r"].min()
  best = best.reindex(events).fillna(np.inf).to_numpy()
  return np.array([[b <= k for k in BUDGETS] for b in best], dtype=float)


def main():
  parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
  parser.add_argument("names", nargs="+",
                      help="two-view sets (distinct event numbers)")
  parser.add_argument("--tol-z", type=float, default=TOL_Z_UM)
  parser.add_argument("-o", "--output")
  args = parser.parse_args()

  pairs, size = {}, None
  dirs = [d for n in args.names
          for d in sorted((IMAGE_DIR / f"{n}_A").glob("ev*"))]
  if len({d.name for d in dirs}) != len(dirs):
    raise SystemExit("event numbers repeat across the sets")
  for d in dirs:
    pairs[d.name] = json.loads((d / "pair.json").read_text())
    size = size or json.loads((d / "truth.json").read_text())["size_px"]
  events = sorted(pairs)
  sets = {(t, r): pd.concat([load(n, t, r) for n in args.names],
                            ignore_index=True)
          for t in "AB" for r in (0, 1)}
  rng = np.random.default_rng(cr.SEED)
  text = [f"# Cross-view presence on {' + '.join(args.names)}", "",
          f"{len(events)} events; union pool per view (A + top "
          f"{UNION_TOP} B'); present = a pool candidate of B within "
          f"{TOL_XY_UM:g} um in XY and {args.tol_z:g} um in depth after "
          "the pair offset. Cells: embedded (real views alone).", ""]
  text += ["| tol | found in A | in B | in both |", "|---|---|---|---|"]
  for tol in TOLS:
    fa = found(sets["A", 0], tol, events)
    fb = found(sets["B", 0], tol, events)
    ra = found(sets["A", 1], tol, events)
    rb = found(sets["B", 1], tol, events)
    text.append(f"| {tol:g} | {fa.mean():.0%} ({ra.mean():.0%}) | "
                f"{fb.mean():.0%} ({rb.mean():.0%}) | "
                f"{(fa & fb).mean():.0%} ({(ra & rb).mean():.0%}) |")
  text += ["", "| candidates of A in the overlap | n | present in B |",
           "|---|---|---|"]
  pres = {}
  for r in (0, 1):
    da = sets["A", r]
    ins, pr = presence(da, sets["B", r], pairs, size, args.tol_z)
    pres[r] = pr
    near = da["d_cap"].to_numpy() <= TOL_XY_UM
    groups = [("capture (within 12 um), embedded", near & ins)] if not r \
      else []
    groups += [(f"other, {'real' if r else 'embedded'}", ~near & ins)]
    for label, m in groups:
      for src in ("A", "Bprime"):
        mm = m & (da["source"] == src).to_numpy()
        text.append(f"| {label}, {src} | {mm.sum()} | "
                    f"{pr[mm].mean() if mm.any() else float('nan'):.0%} |")
  text += ["", "Capture found among the top K of A by darkness: "
           "embedded (real), G = difference with 95 % bootstrap interval; "
           "'present first' ranks the present candidates above the rest.",
           ""]
  for tol in TOLS:
    text += [f"## capture within {tol:g} um", "",
             "| ranker | " + " | ".join(f"K={k}" for k in BUDGETS) + " |",
             "|---|" + "---|" * len(BUDGETS)]
    for label, bonus in (("darkness", 0.), ("present first", 1.)):
      fe, fr = [found_top(sets["A", r], sets["A", r]["darkness"].rank(
        pct=True).to_numpy() + bonus * pres[r], tol, events)
        for r in (0, 1)]
      g = fe - fr
      lo, hi = cr.boot_ci(g, rng)
      text.append(f"| {label} | " + " | ".join(
        f"{fe.mean(0)[i]:.0%} ({fr.mean(0)[i]:.0%}) G {g.mean(0)[i]:+.0%} "
        f"[{lo[i]:+.0%}, {hi[i]:+.0%}]" for i in range(len(BUDGETS)))
        + " |")
    text.append("")
  out = "\n".join(text)
  print(out)
  if args.output:
    Path(args.output).write_text(out + "\n")


if __name__ == "__main__":
  main()
