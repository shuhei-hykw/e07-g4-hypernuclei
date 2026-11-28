"""Which captures have no union-pool candidate within TOL_UM, by truth
topology (any-candidate definition of candrank / crossview).
  python data/union_audit/ceiling.py [-o output/ceiling_v26_nagara.md]
Sets: v26_embed_nagara_dz4 (real = v19_bgonly) and the two-view A and
B views of nagara30 + nagara80; the same truth events appear in
several sets on different backgrounds. Per (set, event): found in the
union pool (every method-A candidate and the top 770 B' by darkness) of
the embedded view and of the real view alone (chance), and whether any
candidate (pool or not) is within TOL_UM. Truth per event from
truth.json: charged capture prongs, their ranges, the dip of the
longest one, the capture-to-nearest-hypernuclear-decay distance and
the depth of the capture in the stack. First table: the found rate
as the B' cut widens (all B' points: about 30k per view, so a random
point has one within TOL_UM). Then rows group by each quantity at the
union cut; net = embedded - real. Last table: per truth event, the fraction of
its backgrounds in which it is found (topology vs background).
Needs output/simlabels/ (simlabels.py).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
sys.path.insert(0, ".")

SD = Path.home() / "work/e07-fullscan/results/sim_eval"
LABELS = Path("output/simlabels")
SETS = [("v26_embed_nagara_dz4", "v26_embed_nagara_dz4",
         "v19_bgonly_nagara_dz4")]
SETS += [(f"twoview_v26_nagara{n}_{t}",) * 2
         + (f"twoview_v26_nagara{n}_{t}_real",)
         for n in (30, 80) for t in "AB"]
TOL_UM = 12.
UNION_TOP = 770
B_TOPS = (0, 770, 2000, 5000, 10000, np.inf)
VISIBLE_UM = 2.   # a prong shorter than this is a few grains at most
LONG_UM = 4.


def found(ds, tag, feats):
  """Per event: method-A candidate within TOL_UM (bool) and the best
  darkness rank among the B' points of one within TOL_UM (inf if
  none)."""
  lab = pd.read_parquet(LABELS / f"{ds}_{tag}.parquet",
                        columns=["event", "source", "cand_id", "d_cap"])
  f = pd.read_parquet(SD / f"{feats}_features.parquet",
                      columns=["event", "source", "cand_id", "darkness"])
  lab = lab.merge(f, on=["event", "source", "cand_id"],
                  validate="one_to_one")
  b = lab["source"] == "Bprime"
  lab["brank"] = np.inf
  lab.loc[b, "brank"] = lab[b].groupby("event")["darkness"].rank(
    ascending=False, method="first")
  near = lab[lab["d_cap"] <= TOL_UM]
  a = near[~(near["source"] == "Bprime")].groupby("event").size() > 0
  ev = lab["event"].unique()
  return (a.reindex(ev, fill_value=False),
          near.groupby("event")["brank"].min().reindex(ev,
                                                       fill_value=np.inf))


def dip_deg(t):
  a, b = np.array(t["start"]["um"]), np.array(t["end"]["um"])
  d = b - a
  return float(np.degrees(np.arctan2(abs(d[2]), np.hypot(d[0], d[1]))))


def topology(truth):
  verts = truth["vertices"]
  cap = next(v for v in verts if v["type"] == "capture")
  pr = sorted((t for t in truth["tracks"]
               if t["vertex_start"] == cap["index"] and t["charge"]),
              key=lambda t: -t["range_um"])
  r = [t["range_um"] for t in pr] + [0., 0.]
  hyp = [np.linalg.norm(np.subtract(v["um"], cap["um"])) for v in verts
         if v["type"] == "HypernucleusDecay"]
  return dict(n_prongs=sum(x >= VISIBLE_UM for x in r),
              n_long=sum(x >= LONG_UM for x in r), r1=r[0], r2=r[1],
              dip1=dip_deg(pr[0]) if pr else np.nan,
              d_decay=min(hyp) if hyp else np.inf,
              depth=cap["slice"] / (truth["n_slices"] - 1))


def table(df, col, bins, labels):
  c = pd.cut(df[col], bins, labels=labels, right=False)
  g = df.groupby(c, observed=True)
  out = [f"### {col}", "",
         "| bin | n | found | real | net |", "|---|---|---|---|---|"]
  for k, h in g:
    out.append(f"| {k} | {len(h)} | {h.emb.mean():.0%} | "
               f"{h.real.mean():.0%} | {h.emb.mean() - h.real.mean():+.0%} |")
  return out + [""]


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument("-o", "--output")
  args = parser.parse_args()
  rows = []
  for ds, emb, real in SETS:
    ae, be = found(ds, "emb", emb)
    ar, br = found(ds, "real", real)
    for d in sorted(Path(f"data/images/{ds}").glob("ev*")):
      e = d.name
      if e not in ae:
        continue
      t = json.loads((d / "truth.json").read_text())
      rows.append(dict(set=ds, event=e, a_emb=bool(ae[e]),
                       b_emb=be[e], a_real=bool(ar.get(e, False)),
                       b_real=br.get(e, np.inf), **topology(t)))
  df = pd.DataFrame(rows)
  df["emb"] = df.a_emb | (df.b_emb <= UNION_TOP)
  df["real"] = df.a_real | (df.b_real <= UNION_TOP)
  inf = np.inf
  text = [f"# Union ceiling by capture topology ({TOL_UM:g} um)", "",
          f"{len(df)} (set, event) rows, {df.event.nunique()} truth "
          f"events; found = a union-pool candidate (every A and the top "
          f"{UNION_TOP} B' by darkness) within {TOL_UM:g} um, embedded; "
          "real = same in the real view alone (chance). Overall: found "
          f"{df.emb.mean():.0%}, real {df.real.mean():.0%}.", "",
          "### method A or the top N B' points by darkness", "",
          "| N | found | real | net |", "|---|---|---|---|"]
  for n in B_TOPS:
    fe = (df.a_emb | (df.b_emb <= n)).mean()
    fr = (df.a_real | (df.b_real <= n)).mean()
    text.append(f"| {n:g} | {fe:.0%} | {fr:.0%} | {fe - fr:+.0%} |")
  text.append("")
  text += table(df, "n_prongs", [0, 1, 2, 3, 4, inf],
                ["0", "1", "2", "3", ">=4"])
  text += table(df, "n_long", [0, 1, 2, 3, inf], ["0", "1", "2", ">=3"])
  text += table(df, "r1", [0, 4, 10, 30, 100, inf],
                ["<4", "4-10", "10-30", "30-100", ">=100"])
  text += table(df, "r2", [0, 2, 4, 10, 30, inf],
                ["<2", "2-4", "4-10", "10-30", ">=30"])
  text += table(df, "dip1", [0, 15, 30, 45, 60, 91],
                ["0-15", "15-30", "30-45", "45-60", "60-90"])
  text += table(df, "d_decay", [0, 2, 5, 10, 30, inf],
                ["<2", "2-5", "5-10", "10-30", ">=30"])
  text += table(df, "depth", [-inf, 0.1, 0.3, 0.7, 0.9, inf],
                ["<0.1", "0.1-0.3", "0.3-0.7", "0.7-0.9", ">=0.9"])
  per = df.groupby("event").agg(n=("emb", "size"), f=("emb", "mean"))
  per = per[per.n >= 3]
  text += ["### per truth event (>= 3 backgrounds)", "",
           f"{len(per)} events: found in no background "
           f"{(per.f == 0).mean():.0%}, in all {(per.f == 1).mean():.0%}, "
           f"mixed {((per.f > 0) & (per.f < 1)).mean():.0%}; a "
           "background-independent outcome per event at the overall rate "
           f"would give {(1 - df.emb.mean()) ** 3:.0%} / "
           f"{df.emb.mean() ** 3:.0%} for three backgrounds.", ""]
  out = "\n".join(text)
  print(out)
  if args.output:
    Path(args.output).write_text(out + "\n")
  df.to_parquet(LABELS / "ceiling_rows.parquet")


if __name__ == "__main__":
  main()
