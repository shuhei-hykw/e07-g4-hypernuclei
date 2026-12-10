"""Training crops for a crop classifier: simulated captures embedded into
small patches of two overlapping real full-scan views.

  ./run.py crops ROOT --name NAME --samples N --seed S --model M
    [--track-weight W] [--exclude LIST] [--per-pair 4] [-j N]

Only the patches around the vertex are rendered (PATCH_PX square,
PATCH_SLICES slices), so a sample costs a fraction of a full view.
Sample s embeds event s mod (events in ROOT); every --per-pair samples
share one real view pair: A from the training split of the real views
and its neighbour B at VX + 1, also in the training split, neither in
--exclude (files of view-name prefixes, e.g. output/labels/
excluded_background_views.txt), nor used as a background by any image
dataset in data/images, nor among the hand-labelled views. The pair
offset (dx, dy, dk) is measured as in ./run.py twoview and the signal
grains are drawn once in the event frame and projected into both
views. The vertex lies in the overlap, at least
PATCH_PX / 2 + JITTER_PX from the edges of both views and PATCH_PX from
the other vertices of the pair; the patch centre is the vertex shifted
by up to JITTER_PX in XY, and the slice window is centred on the vertex
slice shifted by up to JITTER_SLICES, kept inside the stack. B's patch
covers the same place (shifted by the pair offset).

Output data/crops/NAME/:
  sNNNNN.npz  emb_a, real_a, emb_b, real_b: uint8 (PATCH_SLICES,
              PATCH_PX, PATCH_PX) embedded and real patches; cls_a, cls_b:
              per-pixel label class as in labels.npz (1 capture products,
              2 hypernuclear decay products, 3 other secondaries)
  sNNNNN.json views, pair offset, patch origin (col0, row0, k0) in each
              full view, the truth record (vertices and tracks in patch
              coordinates) of A and of B, seed and event
  index.csv   one row per sample: sample, event, view_a, view_b, vertex
              in the patch of A (col, row, slice), n_capture_prongs
"""

import argparse
import csv
import json
import multiprocessing
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

from .. import config
from .. import imagestats
from . import calibrate
from . import cli
from . import render
from . import twoview
from .event import EventFile

CROP_DIR = config.IMAGE_DIR.parent / "crops"
PATCH_PX = 192          # 97 um at 0.507 um/px
PATCH_SLICES = 31       # +-15 slices
JITTER_PX = 24          # patch centre off the vertex, ~12 um
JITTER_SLICES = 3
PER_PAIR = 4
MAX_TRIES = 200
INDEX_COLUMNS = ["sample", "event", "view_a", "view_b", "col", "row",
                 "slice", "n_capture_prongs"]


def used_views():
  """Name prefixes of the real views used as a background by any image
  dataset (evaluation sets included)."""
  out = set()
  for t in config.IMAGE_DIR.glob("*/ev*/truth.json"):
    v = json.loads(t.read_text()).get("background_view")
    if v:
      out.add(twoview.view_key(v)[0])
  return out


def train_pairs(exclude, rng):
  """Shuffled (A, B) neighbour pairs, both in the training split."""
  views = cli.background_views("train")
  names = {v.name for v in views}
  by_xy = {twoview.view_key(v)[1:]: v for v in views}
  pairs = []
  for a in views:
    name, x, y = twoview.view_key(a)
    b = by_xy.get((x + twoview.NEIGHBOUR_DX, y))
    if b is None or b.name not in names or name in exclude \
        or twoview.view_key(b)[0] in exclude:
      continue
    pairs.append((a, b))
  return [pairs[i] for i in rng.permutation(len(pairs))]


def patch_view(view, col0, row0, k0, o):
  """View of the patch whose corner is (col0, row0, k0) in `view`."""
  p = replace(o, size_px=PATCH_PX, n_slices=PATCH_SLICES)
  cx = view.cx + (col0 + PATCH_PX / 2. - o.size_px / 2.) * o.pixel_um
  cy = view.cy + (row0 + PATCH_PX / 2. - o.size_px / 2.) * o.pixel_um
  cz = view.czdev + (k0 + (PATCH_SLICES - 1) / 2.
                     - (o.n_slices - 1) / 2.) * o.dz_um
  return render.View(cx, cy, cz, view.devz, p)


def render_patch(view, real, k0, col0, row0, grains, t_min):
  """Embedded and real patch and the label class per pixel."""
  pts, cls, ids, w = grains
  o = view.optics
  v = view.to_view(pts)
  margin = render.max_defocus_um(o) / o.dz_um + 1.
  lo, hi = -o.pad_px, o.size_px + o.pad_px
  sel = ((v[:, 0] >= lo) & (v[:, 0] < hi) & (v[:, 1] >= lo)
         & (v[:, 1] < hi) & (v[:, 2] > -margin)
         & (v[:, 2] < o.n_slices - 1 + margin))
  v, cls, ids, w = v[sel], cls[sel], ids[sel], w[sel]
  renderer = render.Renderer(o)
  emb, bg, lab = [], [], []
  for k in range(o.n_slices):
    r = np.asarray(real[k0 + k][row0:row0 + PATCH_PX,
                                col0:col0 + PATCH_PX], dtype=float)
    trans = np.exp(-renderer.density(v, w, k))
    if o.image_blur_px > 0.:
      trans = render.gaussian_blur(trans, o.image_blur_px)
    img = r * (t_min + (1. - t_min) * trans)
    emb.append(np.clip(np.rint(img), 0, cli.GRAY_MAX).astype(np.uint8))
    bg.append(r.astype(np.uint8))
    lab.append(renderer.labels(v, cls, ids, k)[0].astype(np.uint8))
  counts = {int(t): int((ids == t).sum()) for t in np.unique(ids)}
  return np.array(emb), np.array(bg), np.array(lab), counts


def place(rng, n, dx, dy, taken):
  """Vertex column / row in A: overlap, margins, apart from `taken`."""
  m = PATCH_PX // 2 + JITTER_PX
  for _ in range(MAX_TRIES):
    col = rng.uniform(max(m, dx + m), min(n - m, n + dx - m))
    row = rng.uniform(max(m, dy + m), min(n - m, n + dy - m))
    if all(np.hypot(col - c, row - r) >= PATCH_PX for c, r in taken):
      return col, row
  return None


def window(rng, k, n):
  """First slice of the patch window around slice k, inside the stack."""
  k0 = int(round(k)) - PATCH_SLICES // 2 \
    + int(rng.integers(-JITTER_SLICES, JITTER_SLICES + 1))
  return int(np.clip(k0, 0, n - PATCH_SLICES))


def corner(rng, col, row, n):
  """Patch corner around (col, row) with jitter, inside the view."""
  c0 = int(round(col + rng.uniform(-JITTER_PX, JITTER_PX))) - PATCH_PX // 2
  r0 = int(round(row + rng.uniform(-JITTER_PX, JITTER_PX))) - PATCH_PX // 2
  return (int(np.clip(c0, 0, n - PATCH_PX)),
          int(np.clip(r0, 0, n - PATCH_PX)))


def render_sample(s, ev, pair, args, optics, emulsion, background, rng,
                  taken):
  ja, jb, sa, sb, dx, dy, dk, cxy = pair
  o = replace(optics, n_slices=len(sa), size_px=sa[0].shape[0])
  n = o.size_px
  devz = render.DevelopedZ(args.layers, o.shrink)
  # Depth: the vertex inside both stacks
  for _ in range(twoview.MAX_TRIES):
    base = render.View.around(ev.vertex, devz, o, rng)
    k = base.to_view(np.asarray(ev.vertex)[None, :])[0, 2]
    if 0 <= k + dk <= o.n_slices - 1:
      break
  else:
    k = rng.uniform(max(0, -dk), min(o.n_slices - 1, o.n_slices - 1 - dk))
    vdev = float(devz.to_dev(np.array([ev.vertex[2]]))[0])
    base = render.View(base.cx, base.cy,
                       vdev - (k - (o.n_slices - 1) / 2.) * o.dz_um, devz, o)
  pos = place(rng, n, dx, dy, taken)
  if pos is None:
    return None
  taken.append(pos)
  col, row = pos
  cx = ev.vertex[0] - (col - n / 2.) * o.pixel_um
  cy = ev.vertex[1] - (row - n / 2.) * o.pixel_um
  va = render.View(cx, cy, base.czdev, devz, o)
  vb = render.View(cx + dx * o.pixel_um, cy + dy * o.pixel_um,
                   base.czdev - dk * o.dz_um, devz, o)
  grains = twoview.signal_grains(ev, devz, emulsion, rng)
  c0, r0 = corner(rng, col, row, n)
  k0 = window(rng, k, o.n_slices)
  out, meta = {}, dict(
    sample=s, event=ev.index, root_file=str(args.root_file),
    seed=args.seed, commit=cli.git_commit(), model=args.model,
    track_weight=emulsion.track_weight, pixel_um=o.pixel_um,
    patch_px=PATCH_PX, patch_slices=PATCH_SLICES,
    pair=dict(view_a=str(ja), view_b=str(jb), dx_px=dx, dy_px=dy,
              dk_slices=dk, corr_xy=round(cxy, 4),
              convention="B(col, row, k + dk) = A(col + dx, row + dy, k)"))
  for tag, view, origin, stack in (
      ("a", va, (c0, r0, k0), sa),
      ("b", vb, (c0 - dx, r0 - dy, k0 + dk), sb)):
    oc, orow, ok = origin
    oc = int(np.clip(oc, 0, n - PATCH_PX))
    orow = int(np.clip(orow, 0, n - PATCH_PX))
    ok = int(np.clip(ok, 0, o.n_slices - PATCH_SLICES))
    pv = patch_view(view, oc, orow, ok, o)
    emb, bg, lab, counts = render_patch(pv, stack, ok, oc, orow, grains,
                                        background.min_transmission)
    out.update({f"emb_{tag}": emb, f"real_{tag}": bg, f"cls_{tag}": lab})
    meta[f"origin_{tag}"] = [oc, orow, ok]
    meta[f"truth_{tag}"] = cli.truth_record(ev, pv, counts)
  d = CROP_DIR / args.name
  np.savez_compressed(d / f"s{s:05d}.npz", **out)
  (d / f"s{s:05d}.json").write_text(json.dumps(meta))
  vtx = meta["truth_a"]["vertices"][0]
  prongs = sum(1 for t in meta["truth_a"]["tracks"]
               if t["vertex_start"] == vtx["index"] and t["charge"])
  return [s, ev.index, Path(ja).name, Path(jb).name, round(vtx["col"], 2),
          round(vtx["row"], 2), round(vtx["slice"], 3), prongs]


def render_pair_task(p, pair_files, samples, args, optics, emulsion,
                     background):
  rng = np.random.default_rng(args.seed + p)
  ja, jb = pair_files
  sa, sb = imagestats.read_stack(ja), imagestats.read_stack(jb)
  dx, dy, dk, cxy, _ = twoview.measure_offset(sa, sb)
  if sa[0].shape[0] - abs(dx) < twoview.OVERLAP_MIN_PX \
      or abs(dx) < sa[0].shape[0] // 4 or cxy < twoview.MIN_CORR_XY:
    print(f"pair {p}: {Path(ja).name} rejected (dx {dx}, corr {cxy:.3f})",
          file=sys.stderr, flush=True)
    return []
  ev_file = _events(args.root_file)
  pair = (ja, jb, sa, sb, dx, dy, dk, cxy)
  rows, taken = [], []
  for s in samples:
    ev = ev_file.event(s % len(ev_file))
    row = render_sample(s, ev, pair, args, optics, emulsion, background,
                        rng, taken)
    if row:
      rows.append(row)
  return rows


_EVENT_FILE = {}


def _events(path):
  if path not in _EVENT_FILE:
    _EVENT_FILE[path] = EventFile(path)
  return _EVENT_FILE[path]


def _work(task):
  start = time.time()
  p, pair_files, samples, args, optics, emulsion, background = task
  args.layers = _events(args.root_file).layers
  rows = render_pair_task(p, pair_files, samples, args, optics, emulsion,
                          background)
  print(f"pair {p}: {len(rows)} samples ({time.time() - start:.1f} s)",
        file=sys.stderr, flush=True)
  return rows


def main():
  parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
  parser.add_argument("root_file")
  parser.add_argument("--name", required=True)
  parser.add_argument("--samples", type=int, required=True)
  parser.add_argument("--first", type=int, default=0,
                      help="first sample index (to extend a set)")
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--model", required=True)
  parser.add_argument("--track-weight", type=float)
  parser.add_argument("--exclude", action="append", default=[],
                      help="file of view-name prefixes (repeatable)")
  parser.add_argument("--per-pair", type=int, default=PER_PAIR)
  parser.add_argument("-j", "--jobs", type=int, default=1)
  args = parser.parse_args()

  optics, emulsion, background = calibrate.apply_values(
    calibrate.load_model(args.model), render.Optics(), render.Emulsion(),
    render.Background())
  optics = calibrate.rescale_optics(optics, render.FULLSCAN_PIXEL_UM,
                                    calibrate.model_pixel_um(args.model))
  if args.track_weight is not None:
    emulsion = replace(emulsion, track_weight=args.track_weight)
  exclude = {w for f in args.exclude for w in Path(f).read_text().split()}
  exclude |= used_views()
  pairs = train_pairs(exclude, np.random.default_rng(args.seed))
  samples = list(range(args.first, args.first + args.samples))
  groups = [samples[i:i + args.per_pair]
            for i in range(0, len(samples), args.per_pair)]
  if len(groups) > len(pairs):
    raise SystemExit(f"{len(groups)} pairs needed, {len(pairs)} usable")
  print(f"{len(pairs)} usable pairs, {len(groups)} used", file=sys.stderr)
  (CROP_DIR / args.name).mkdir(parents=True, exist_ok=True)
  first_pair = args.first // args.per_pair
  tasks = [(first_pair + g, pairs[first_pair + g], grp, args, optics,
            emulsion, background) for g, grp in enumerate(groups)]
  rows = []
  if args.jobs > 1:
    ctx = multiprocessing.get_context("spawn")
    with ctx.Pool(args.jobs) as pool:
      for r in pool.imap_unordered(_work, tasks):
        rows += r
  else:
    for t in tasks:
      rows += _work(t)
  index = CROP_DIR / args.name / "index.csv"
  new = not index.exists()
  with open(index, "a", newline="") as f:
    w = csv.writer(f)
    if new:
      w.writerow(INDEX_COLUMNS)
    w.writerows(sorted(rows))
  print(f"{index}: {len(rows)} samples")


if __name__ == "__main__":
  main()
