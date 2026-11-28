"""Per-candidate truth labels of embedded sets, joinable to the fullscan
feature tables on (event, source, cand_id): distance (um, developed
space, inclusive depth, any candidate, no one-to-one matching) to the
capture vertex and to the nearest LL decay vertex. The real-view rows
use the same truth, so a small distance there is a chance match.
Two-view sets (module/crossview.py definitions) also get, per row:
  in_pool       in the union pool of its view (every method-A candidate
                and the top 770 B' points by darkness of the event)
  in_overlap    maps inside the other view of the pair (by 20 px)
  d_other_um    XY distance after the pair offset to the nearest pool
                candidate of the other view (any depth; inf if none)
  present_dz15, present_dz30
                in_overlap and a pool candidate of the other view
                within 12 um in XY and 15 / 30 um in depth
  view_a, view_b  background view pair (stems of pair.json)
Embedded rows are compared with the embedded other view, real rows
with the real other view.
  python data/union_audit/simlabels.py [SET ...]   (default: all;
  writes output/simlabels/)
"""
import json
import sys
from pathlib import Path
sys.path.insert(0, ".")
from module import candrank as cr
from module import crossview as cv

SD = Path.home() / "work/e07-fullscan/results/sim_eval"
SETS = [("v26_embed_nagara_dz4", "v26_embed_nagara_dz4",
         "v19_bgonly_nagara_dz4")]
TWOVIEW = ["twoview_v26_nagara30", "twoview_v26_nagara80"]
PRESENCE_DZ = (15., 30.)
OUT = Path("output/simlabels")
COLS = ["event", "source", "cand_id", "view", "d_cap", "d_ll"]


def load(ds, p, coords):
  a, b = f"{p}_methodA_production.csv", f"{p}_bprime.csv"
  df = cr.load_set(f"data/images/{ds}", a, b, f"{p}_features.parquet",
                   False)
  return cv.with_coords(df, a, b, f"data/images/{ds}") if coords else df


def labels(df):
  return df[COLS].assign(is_capture_6um=df["d_cap"] <= 6.,
                         is_capture_12um=df["d_cap"] <= 12.)


def save(out, ds, tag):
  f = OUT / f"{ds}_{tag}.parquet"
  out.to_parquet(f)
  print(f, len(out), int(out.is_capture_6um.sum()),
        int(out.is_capture_12um.sum()), flush=True)


def twoview(name):
  dirs = sorted(Path(f"data/images/{name}_A").glob("ev*"))
  pairs = {d.name: json.loads((d / "pair.json").read_text())
           for d in dirs}
  size = json.loads((dirs[0] / "truth.json").read_text())["size_px"]
  views = {e: (Path(p["view_a"]).stem, Path(p["view_b"]).stem)
           for e, p in pairs.items()}
  for tag, sfx in (("emb", ""), ("real", "_real")):
    df = {t: load(f"{name}_{t}", SD / f"{name}_{t}{sfx}", True)
          for t in "AB"}
    pool = {t: cv.in_pool(df[t]) for t in "AB"}
    for t, o, sign in (("A", "B", 1), ("B", "A", -1)):
      d = df[t]
      ins, dist, pres = cv.other_view(d, df[o][pool[o]], pairs, size,
                                      PRESENCE_DZ, sign)
      out = labels(d).assign(in_pool=pool[t], in_overlap=ins,
                             d_other_um=dist)
      for z in PRESENCE_DZ:
        out[f"present_dz{z:g}"] = pres[z]
      out["view_a"] = out["event"].map(lambda e: views[e][0])
      out["view_b"] = out["event"].map(lambda e: views[e][1])
      save(out, f"{name}_{t}", tag)


names = sys.argv[1:]
for ds, emb, real in SETS:
  if names and ds not in names:
    continue
  for tag, p in (("emb", emb), ("real", real)):
    save(labels(load(ds, SD / p, False)), ds, tag)
for name in TWOVIEW:
  if not names or name in names:
    twoview(name)
