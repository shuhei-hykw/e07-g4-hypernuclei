"""One simulated event embedded into two overlapping real full-scan views.

  ./run.py twoview ROOT --events 0-29 --name NAME --seed S
    [--model M] [--track-weight W] [--exclude LIST] [-j N]

For cross-view checks (is a capture point found in both images of the
same place?). Per event a real view A (eval split, not in --exclude, a
file of view-name prefixes such as output/labels/
excluded_background_views.txt) and its neighbour B at VX + 1 are
drawn. The image offset of B against A is measured on the real images:
XY by phase correlation of the middle slice (sign chosen by the overlap
correlation), the slice offset by correlating the overlap of the
slices. The signal grains and their darkness weights are drawn once in
the event frame and projected into both views, so the same grains
appear in A and B; the vertex lies in the overlap, VERTEX_MARGIN_PX
from the edges of both views. Output: data/images/NAME_A/evNNNN and
NAME_B/evNNNN in the usual embedded format (image.json, truth.json,
slices), and pair.json in both with the offsets. Fog and background
come from the real images only (embedded mode).
"""

import argparse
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
from .event import EventFile
from .pngio import write_gray_png

NEIGHBOUR_DX = 1          # B = A at VX + 1, same VY
DETREND_SIGMA_PX = 8.
DK_RANGE = 10             # slice offsets searched
DK_SAMPLE_SLICES = 5      # slices of A used for the slice offset
OVERLAP_MIN_PX = 600      # pairs with less overlap are skipped
MAX_TRIES = 50
MIN_CORR_XY = 0.2         # below: the two images do not overlap


def view_key(path):
  """(name prefix, VX, VY) of a full-scan view file name."""
  parts = Path(path).name.split("_")
  return "_".join(parts[:4]), int(parts[2][2:]), int(parts[3][2:])


def detrend(img):
  a = img.astype(float)
  return imagestats.gaussian_blur(a, DETREND_SIGMA_PX) - a


def overlap(a, b, dx, dy):
  """Overlapping parts of A and B when B(col, row) = A(col+dx, row+dy)."""
  n = a.shape[0]
  ax, bx = (slice(dx, n), slice(0, n - dx)) if dx >= 0 else \
    (slice(0, n + dx), slice(-dx, n))
  ay, by = (slice(dy, n), slice(0, n - dy)) if dy >= 0 else \
    (slice(0, n + dy), slice(-dy, n))
  return a[ay, ax], b[by, bx]


def corr(a, b):
  a, b = a - a.mean(), b - b.mean()
  return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def measure_offset(sa, sb):
  """(dx, dy, dk): B(col, row, k + dk) = A(col + dx, row + dy, k)."""
  k = len(sa) // 2
  a, b = detrend(sa[k]), detrend(sb[k])
  f = np.fft.fft2(a) * np.conj(np.fft.fft2(b))
  r = np.fft.ifft2(f / np.maximum(np.abs(f), 1e-9)).real
  r[0, 0] = 0.
  iy, ix = np.unravel_index(np.argmax(r), r.shape)
  n = a.shape[0]
  sx, sy = (ix + n // 2) % n - n // 2, (iy + n // 2) % n - n // 2
  best = max(((corr(*overlap(a, b, x, y)), x, y)
              for x in {sx, -sx} for y in {sy, -sy}))
  _, dx, dy = best
  ks = np.linspace(DK_RANGE, len(sa) - 1 - DK_RANGE,
                   DK_SAMPLE_SLICES).astype(int)
  da = {i: detrend(sa[i]) for i in ks}
  db = {j: detrend(sb[j]) for j in range(ks[0] - DK_RANGE,
                                          ks[-1] + DK_RANGE + 1)}
  scores = [np.mean([corr(*overlap(da[i], db[i + dk], dx, dy))
                     for i in ks])
            for dk in range(-DK_RANGE, DK_RANGE + 1)]
  dk = int(np.argmax(scores)) - DK_RANGE
  return int(dx), int(dy), dk, float(best[0]), float(max(scores))


def pick_pair(rng, exclude):
  views = cli.background_views("eval")
  by_xy = {view_key(v)[1:]: v for v in
           Path(calibrate.REAL_DIR).glob("V*_L0_VX*_VY*_0_*.json")}
  for _ in range(MAX_TRIES):
    a = views[int(rng.integers(len(views)))]
    name, x, y = view_key(a)
    b = by_xy.get((x + NEIGHBOUR_DX, y))
    if b is None or name in exclude or view_key(b)[0] in exclude \
        or b.name.startswith(calibrate.EXCLUDED_VIEWS):
      continue
    return a, b
  raise SystemExit("no usable view pair")


def signal_grains(ev, devz, emulsion, rng):
  """Signal grains in the event frame (um), class, track id, weight."""
  pts, cls, ids = [], [], []
  for t in ev.tracks:
    if t.charge == 0 or len(t.points) < 2:
      continue
    g = render.track_grains(t.points, t.edep, emulsion, rng)
    g = g[devz.in_emulsion(g[:, 2])]
    pts.append(g)
    cls.append(np.full(len(g), render.LABEL_OF_ORIGIN[t.origin]))
    ids.append(np.full(len(g), t.id))
  pts, cls, ids = np.vstack(pts), np.concatenate(cls), np.concatenate(ids)
  w = render.grain_weights(len(pts), emulsion, rng)
  w[cls != render.LABEL_JUNK] *= (emulsion.track_weight
                                  / emulsion.track_grain_scale)
  return pts, cls, ids, w


def render_view(ev, view, bg_json, real, grains, t_min, info, out_dir):
  """Embed the grains (event frame) into one real view."""
  pts, cls, ids, w = grains
  o = view.optics
  v = view.to_view(pts)
  margin = render.max_defocus_um(o) / o.dz_um + 1.
  lo, hi = -o.pad_px, o.size_px + o.pad_px
  sel = ((v[:, 0] >= lo) & (v[:, 0] < hi) & (v[:, 1] >= lo)
         & (v[:, 1] < hi) & (v[:, 2] > -margin)
         & (v[:, 2] < o.n_slices - 1 + margin))
  v, cls, ids, w = v[sel], cls[sel], ids[sel], w[sel]
  counts = {int(t): int((ids == t).sum()) for t in np.unique(ids)}
  out_dir.mkdir(parents=True, exist_ok=True)
  renderer = render.Renderer(o)
  stack_min = np.full((o.size_px, o.size_px), cli.GRAY_MAX, dtype=np.uint8)
  cls_stack, ins_stack = [], []
  for k in range(o.n_slices):
    trans = np.exp(-renderer.density(v, w, k))
    if o.image_blur_px > 0.:
      trans = render.gaussian_blur(trans, o.image_blur_px)
    img = real[k] * (t_min + (1. - t_min) * trans)
    img = np.clip(np.rint(img), 0, cli.GRAY_MAX).astype(np.uint8)
    write_gray_png(out_dir / f"{k:04d}.png", img)
    np.minimum(stack_min, img, out=stack_min)
    c, i = renderer.labels(v, cls, ids, k)
    cls_stack.append(c)
    ins_stack.append(i)
  np.savez_compressed(out_dir / "labels.npz", labels=np.array(cls_stack),
                      instance=np.array(ins_stack))
  cli.embedded_json(bg_json, o.n_slices, o.pixel_um, info, out_dir)
  stage_z = [im["z"] for im in json.loads(bg_json.read_text())["Images"]]
  truth = cli.truth_record(ev, view, counts)
  truth.update(
    n_track_grains=int(len(v)), n_fog_grains=0,
    physical_dz_um=o.dz_um, stage_z0_mm=stage_z[0],
    stage_dz_mm=(stage_z[-1] - stage_z[0]) / max(len(stage_z) - 1, 1),
    background_view=str(bg_json), background_transform=None,
    shrink=o.shrink, pixel_um=o.pixel_um, size_px=o.size_px,
    n_slices=o.n_slices,
    view_center_um=[round(view.cx, 3), round(view.cy, 3)],
    dead_pixels=[])
  (out_dir / "truth.json").write_text(json.dumps(truth, indent=1))
  vtx = truth["vertices"][0]
  cli.preview(stack_min, np.array([vtx["col"], vtx["row"]]), out_dir)


def render_pair(ev, layers, args, optics, emulsion, background):
  rng = np.random.default_rng(args.seed + ev.index)
  exclude = set(args.exclude_names)
  while True:
    ja, jb = pick_pair(rng, exclude)
    sa, sb = imagestats.read_stack(ja), imagestats.read_stack(jb)
    dx, dy, dk, cxy, cz = measure_offset(sa, sb)
    shifted = abs(dx) >= optics.size_px // 4
    if optics.size_px - abs(dx) >= OVERLAP_MIN_PX and shifted \
        and cxy >= MIN_CORR_XY:
      break
    exclude.add(view_key(ja)[0])
  o = replace(optics, n_slices=len(sa), size_px=sa[0].shape[0])
  devz = render.DevelopedZ(layers, o.shrink)
  # Depth of the stack: the vertex inside the slices of both views
  for _ in range(MAX_TRIES):
    base = render.View.around(ev.vertex, devz, o, rng)
    k = base.to_view(np.asarray(ev.vertex)[None, :])[0, 2]
    if 0 <= k + dk <= o.n_slices - 1:
      break
  else:
    # Vertex slice drawn directly inside both stacks (layer ignored)
    s = rng.uniform(max(0, -dk), min(o.n_slices - 1, o.n_slices - 1 - dk))
    vdev = float(devz.to_dev(np.array([ev.vertex[2]]))[0])
    base = render.View(base.cx, base.cy,
                       vdev - (s - (o.n_slices - 1) / 2.) * o.dz_um, devz, o)
  # Vertex column / row in A inside the overlap, margin from both views
  m, n = cli.VERTEX_MARGIN_PX, o.size_px
  col = rng.uniform(max(m, dx + m), min(n - m, n + dx - m))
  row = rng.uniform(max(m, dy + m), min(n - m, n + dy - m))
  cx = ev.vertex[0] - (col - n / 2.) * o.pixel_um
  cy = ev.vertex[1] - (row - n / 2.) * o.pixel_um
  va = render.View(cx, cy, base.czdev, devz, o)
  vb = render.View(cx + dx * o.pixel_um, cy + dy * o.pixel_um,
                   base.czdev - dk * o.dz_um, devz, o)
  grains = signal_grains(ev, devz, emulsion, rng)
  pair = dict(view_a=str(ja), view_b=str(jb), dx_px=dx, dy_px=dy,
              dk_slices=dk, corr_xy=round(cxy, 4), corr_z=round(cz, 4),
              convention="B(col, row, k + dk) = A(col + dx, row + dy, k)")
  for tag, view, bg, real in (("A", va, ja, sa), ("B", vb, jb, sb)):
    out = config.IMAGE_DIR / f"{args.name}_{tag}" / f"ev{ev.index:04d}"
    info = dict(
      generator="e07-g4-hypernuclei module.synth.twoview",
      commit=cli.git_commit(), created=time.strftime("%Y%m%dT%H%M%S"),
      root_file=str(args.root_file), event=ev.index,
      seed=args.seed + ev.index, model=args.model, pixel_um=o.pixel_um,
      track_weight=emulsion.track_weight,
      track_grain_scale=emulsion.track_grain_scale,
      background_view=str(bg), pair=dict(pair, this=tag))
    render_view(ev, view, bg, np.asarray(real, dtype=float), grains,
                background.min_transmission, info, out)
    (out / "pair.json").write_text(json.dumps(dict(pair, this=tag),
                                              indent=1))


_EVENT_FILE = {}


def _work(task):
  i, args, optics, emulsion, background = task
  if args.root_file not in _EVENT_FILE:
    _EVENT_FILE[args.root_file] = EventFile(args.root_file)
  f = _EVENT_FILE[args.root_file]
  start = time.time()
  render_pair(f.event(i), f.layers, args, optics, emulsion, background)
  print(f"event {i}: {args.name} ({time.time() - start:.1f} s)",
        file=sys.stderr, flush=True)


def main():
  parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
  parser.add_argument("root_file")
  parser.add_argument("--events", default="0")
  parser.add_argument("--name", required=True)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--model", required=True)
  parser.add_argument("--track-weight", type=float)
  parser.add_argument("--exclude", help="file of view-name prefixes")
  parser.add_argument("-j", "--jobs", type=int, default=1)
  args = parser.parse_args()

  optics, emulsion, background = calibrate.apply_values(
    calibrate.load_model(args.model), render.Optics(), render.Emulsion(),
    render.Background())
  model_pixel = calibrate.model_pixel_um(args.model)
  optics = calibrate.rescale_optics(optics, render.FULLSCAN_PIXEL_UM,
                                    model_pixel)
  if args.track_weight is not None:
    emulsion = replace(emulsion, track_weight=args.track_weight)
  args.exclude_names = Path(args.exclude).read_text().split() \
    if args.exclude else []
  indices = cli.parse_events(args.events, len(EventFile(args.root_file)))
  tasks = [(i, args, optics, emulsion, background) for i in indices]
  if args.jobs > 1:
    ctx = multiprocessing.get_context("spawn")
    with ctx.Pool(args.jobs) as pool:
      for _ in pool.imap_unordered(_work, tasks):
        pass
  else:
    for t in tasks:
      _work(t)


if __name__ == "__main__":
  main()
