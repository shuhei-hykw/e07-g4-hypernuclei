"""Per-candidate truth labels of embedded sets, joinable to the fullscan
feature tables on (event, source, cand_id): distance (um, developed
space, inclusive depth, any candidate, no one-to-one matching) to the
capture vertex and to the nearest LL decay vertex. The real-view rows
use the same truth, so a small distance there is a chance match.
  python data/union_audit/simlabels.py   (writes output/simlabels/)
"""
import sys
from pathlib import Path
sys.path.insert(0, ".")
from module import candrank as cr

SD = Path.home() / "work/e07-fullscan/results/sim_eval"
SETS = [("v26_embed_nagara_dz4", "v26_embed_nagara_dz4",
         "v19_bgonly_nagara_dz4")]
SETS += [(f"twoview_v26_nagara30_{t}", f"twoview_v26_nagara30_{t}",
          f"twoview_v26_nagara30_{t}_real") for t in "AB"]
OUT = Path("output/simlabels")
COLS = ["event", "source", "cand_id", "view", "d_cap", "d_ll"]
for ds, emb, real in SETS:
  for tag, p in (("emb", emb), ("real", real)):
    p = SD / p
    df = cr.load_set(f"data/images/{ds}", f"{p}_methodA_production.csv",
                     f"{p}_bprime.csv", f"{p}_features.parquet", False)
    out = df[COLS].assign(is_capture_6um=df["d_cap"] <= 6.,
                          is_capture_12um=df["d_cap"] <= 12.)
    f = OUT / f"{ds}_{tag}.parquet"
    out.to_parquet(f)
    print(f, len(out), int(out.is_capture_6um.sum()),
          int(out.is_capture_12um.sum()), flush=True)
