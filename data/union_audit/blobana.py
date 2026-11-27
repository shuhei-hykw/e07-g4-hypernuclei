import sys, numpy as np, pandas as pd
sys.path.insert(0, ".")
from module import candrank as cr
SD = "/home/hayakawa/work/e07-fullscan/results/sim_eval/"
S = "data/images/v26_embed_nagara_dz4"
K = ["event", "source", "cand_id"]
emb = cr.load_set(S, SD+"v26_embed_nagara_dz4_methodA_production.csv",
  SD+"v26_embed_nagara_dz4_bprime.csv",
  SD+"v26_embed_nagara_dz4_features.parquet", False)
real = cr.load_set(S, SD+"v19_bgonly_nagara_dz4_methodA_production.csv",
  SD+"v19_bgonly_nagara_dz4_bprime.csv",
  SD+"v19_bgonly_nagara_dz4_features.parquet", False)
emb = emb.merge(pd.read_parquet("output/blob/v26_nagara_emb.parquet"), on=K)
real = real.merge(pd.read_parquet("output/blob/v26_nagara_real.parquet"), on=K)
q = [.1, .25, .5, .75, .9, .99]
for tol in (6, 12):
  p = emb[emb.d_cap <= tol]
  print(f"positives {tol} um: n={len(p)} thick q", np.round(p.blob_thick_px.quantile(q).values, 1),
        "fill q", np.round(p.blob_fill.quantile(q).values, 1))
far = real[real.d_cap > 200]
print("real far: thick q", np.round(far.blob_thick_px.quantile(q).values, 1),
      "fill q", np.round(far.blob_fill.quantile(q).values, 1))
ev = sorted(emb.event.unique())
def eff(df, tol, keep):
  h = df[keep & (df.d_cap <= tol)].groupby("event").size()
  return h.reindex(ev).fillna(0).gt(0).to_numpy()
for T in (np.inf, 8, 6, 5, 4, 3):
  ke, kr = emb.blob_thick_px <= T, real.blob_thick_px <= T
  row = [f"thick<={T}", f"real kept {kr.mean():.0%}"]
  for tol in (6, 12):
    e, r = eff(emb, tol, ke), eff(real, tol, kr)
    row.append(f"{tol}um emb {e.mean():.0%} real {r.mean():.0%} G {(e.astype(int)-r).mean():+.0%}")
  print(" | ".join(row))
for k in (16, 64, 256):
  r = real.assign(rk=real.groupby("event")["darkness"].rank(ascending=False, method="first"))
  top = r[r.rk <= k]
  print(f"real darkness top {k}/view: thick>5 {(top.blob_thick_px > 5).mean():.0%}")
  e = emb.assign(s=np.where(emb.blob_thick_px > 5, -np.inf, emb.darkness))
  e["rk"] = e.groupby("event")["s"].rank(ascending=False, method="first")
  e0 = emb.assign(rk=emb.groupby("event")["darkness"].rank(ascending=False, method="first"))
  for nm, d in (("darkness", e0), ("darkness+veto", e)):
    f = d[(d.rk <= k) & (d.d_cap <= 12)].event.nunique() / len(ev)
    print(f"   emb capture 12um in top {k}: {nm} {f:.0%}")
