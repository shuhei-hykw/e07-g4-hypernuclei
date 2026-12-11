"""Training crops for a crop classifier: simulated captures embedded into
small patches of two overlapping real full-scan views.

  ./run.py crops ROOT --name NAME --samples N --seed S --model M
    [--track-weight W] [--exclude LIST] [--per-pair 4] [-j N]

Only the patches around the vertex are rendered (PATCH_PX square,
--slices slices, default PATCH_SLICES), so a sample costs a fraction of
a full view.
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
  sNNNNN.npz  emb_a, real_a, emb_b, real_b: uint8 (--slices,
              PATCH_PX, PATCH_PX) embedded and real patches; cls_a, cls_b:
              per-pixel label class as in labels.npz (1 capture products,
              2 hypernuclear decay products, 3 other secondaries)
  sNNNNN.json views, pair offset, patch origin (col0, row0, k0) in each
              full view, the truth record (vertices and tracks in patch
              coordinates) of A and of B, seed and event, the sample
              "kind" and its "label" (positive or negative)
  index.csv   one row per sample: sample, event, view_a, view_b, vertex
              in the patch of A (col, row, slice), n_capture_prongs,
              kind

--negative renders hard negatives from ./run.py hardneg files (one
primary, no capture) in the same format. The anchor replacing the
vertex is the actual end of a primary stopping within ANCHOR_END_UM of
the reference point ("stop"), else the reference point ("through",
closest approach); events are skipped when the anchor is outside the
emulsion, a through primary ends within CLEAN_RADIUS_UM of it or does
not pass within PASS_MAX_UM of it, or a
charged secondary other than an electron (nuclear interaction, decay)
longer than CLEAN_RANGE_UM starts within CLEAN_RADIUS_UM of it. All
grains get class 3 (other), vertex 0 has type "stop" or "through", the
json has a "negative" record and n_capture_prongs is 0. Kinds: "through"
and "stop" (one primary), "cross" (several primaries, anchor at the
reference point, none ending near it), "star" (a stopping pi- with at
least STAR_MIN_PRONGS charged prongs from its capture and nothing else
near it).

--outside re-anchors capture events (Nagara files) on a charged track
(capture or decay product) OUTSIDE_UM in XY from the vertex, with no
track start within OUTSIDE_CLEAR_UM in XY of the anchor (kind
"outside"): tracks enter the window, the vertex lies beyond it.
Classes stay those of the capture; the record holds the capture
position (event frame and patch coordinates of A and B) and
n_capture_prongs is 0.

--incoming XI_FILE adds to every capture an incoming Xi- (a stopping
Xi- of ./run.py hardneg --kind xi, total range >= XI_MIN_RANGE_UM,
stopped and captured at rest, not decayed in flight) translated so
that its end is the capture vertex. Only its polyline is used (its own
capture products are dropped); its grains follow its dE/dx, it gets
class 1 and its truth track has "incoming": true and vertex_end 0.

--interaction renders positives from ./run.py hardneg --kind inel or
pidecay files: the end of the primary, inside the emulsion and at least
INCOMING_MIN_UM from its start, is the vertex; the primary is the
incoming track. Kinds: "kink" (inelastic, one charged prong turned by
at least KINK_MIN_DEG), "prong2", "prong3" (three or more prongs) and
"pidecay" (pi+ -> mu+ at rest). Prongs are charged, not electrons,
longer than CLEAN_RANGE_UM and start within STAR_VERTEX_UM of the end.
The json record is "positive" (kinds in POSITIVE_KINDS: capture, star
and these) or "negative".

--kind K keeps only events of kind K and names the samples K; "layer"
(./run.py hardneg --kind layer) selects as "cross". Without it the kind
is that of the event (capture for the Nagara files).

--randomise draws the signal rendering per sample (domain
randomisation against render-vs-real differences; the real background
is untouched): factors on track_weight, grain_sigma_um, defocus_slope,
image_blur_px and min_transmission (log-uniform in the *_FACTOR
ranges), defocus_power and grain_spread uniform in their ranges. The
draws go into the json ("randomisation").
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
from .event import INCOMING_PROCESS, EventFile

CROP_DIR = config.IMAGE_DIR.parent / "crops"
PATCH_PX = 192          # 97 um at 0.507 um/px
PATCH_SLICES = 31       # +-15 slices
JITTER_PX = 24          # patch centre off the vertex, ~12 um
JITTER_SLICES = 3
PER_PAIR = 4
MAX_TRIES = 200
# Domain randomisation of the signal rendering (--randomise)
TRACK_WEIGHT_FACTOR = (0.6, 1.6)
GRAIN_SIGMA_FACTOR = (0.8, 1.3)
DEFOCUS_SLOPE_FACTOR = (0.85, 1.3)
DEFOCUS_POWER = (1.4, 2.0)    # real depth FWHM ~20 % above v19 / v20
GRAIN_SPREAD = (0.25, 0.5)
IMAGE_BLUR_FACTOR = (0.6, 1.6)
MIN_TRANSMISSION_FACTOR = (0.5, 2.0)
XI_MIN_RANGE_UM = 300.
XI_DECAY_PROCESS = "Decay"
ANCHOR_END_UM = 300.
CLEAN_RADIUS_UM = 120.
CLEAN_RANGE_UM = 2.
ELECTRONS = ("e-", "e+")
STAR_PRIMARY = "pi-"
STAR_VERTEX_UM = 1.
STAR_MIN_PRONGS = 1
OUTSIDE_UM = (60., 90.)
PASS_MAX_UM = 40.         # through / cross primaries near the anchor
OUTSIDE_CLEAR_UM = 40.
OUTSIDE_EVENT_TRIES = 20
INCOMING_MIN_UM = 150.    # interaction primaries: start to vertex
KINK_MIN_DEG = 15.
DIRECTION_UM = 10.        # track direction from the first / last 10 um
INELASTIC = "Inelastic"
DECAY = "Decay"
PIDECAY = ("pi+", "mu+")
INTERACTION_KINDS = ("kink", "prong2", "prong3", "pidecay")
POSITIVE_KINDS = ("capture", "star") + INTERACTION_KINDS
NEGATIVE_KINDS = ("through", "stop", "cross", "layer")
KIND_ALIAS = {"layer": "cross"}   # layer files select as cross
INDEX_COLUMNS = ["sample", "event", "view_a", "view_b", "col", "row",
                 "slice", "n_capture_prongs", "kind"]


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


def patch_view(view, col0, row0, k0, o, m):
  """View of the m-slice patch whose corner is (col0, row0, k0)."""
  p = replace(o, size_px=PATCH_PX, n_slices=m)
  cx = view.cx + (col0 + PATCH_PX / 2. - o.size_px / 2.) * o.pixel_um
  cy = view.cy + (row0 + PATCH_PX / 2. - o.size_px / 2.) * o.pixel_um
  cz = view.czdev + (k0 + (m - 1) / 2.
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


def window(rng, k, n, m):
  """First slice of the m-slice window around slice k, in the stack."""
  k0 = int(round(k)) - m // 2 \
    + int(rng.integers(-JITTER_SLICES, JITTER_SLICES + 1))
  return int(np.clip(k0, 0, n - m))


def corner(rng, col, row, n):
  """Patch corner around (col, row) with jitter, inside the view."""
  c0 = int(round(col + rng.uniform(-JITTER_PX, JITTER_PX))) - PATCH_PX // 2
  r0 = int(round(row + rng.uniform(-JITTER_PX, JITTER_PX))) - PATCH_PX // 2
  return (int(np.clip(c0, 0, n - PATCH_PX)),
          int(np.clip(r0, 0, n - PATCH_PX)))


def polyline_distance(points, x):
  """Distance from x to the polyline `points`."""
  a, b = points[:-1], points[1:]
  ab = b - a
  t = np.clip(np.einsum("ij,ij->i", x - a, ab)
              / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-12), 0., 1.)
  return float(np.linalg.norm(a + t[:, None] * ab - x, axis=1).min())


def _secondary(t, primaries):
  return (t.id not in primaries and t.charge and t.name not in ELECTRONS
          and t.range_um > CLEAN_RANGE_UM and len(t.points))


def negative_event(ev, devz):
  """(event with the anchor as vertex, record) or None if unclean."""
  prim = [t for t in ev.tracks if t.parent == 0 and len(t.points) > 1]
  if not prim:
    return None
  ids = {t.id for t in prim}
  near = [t for t in ev.tracks if _secondary(t, ids)]
  pr = prim[0]
  end = pr.points[-1]
  stop = (len(prim) == 1 and not pr.escaped
          and np.linalg.norm(end - ev.vertex) < ANCHOR_END_UM)
  anchor = end if stop else ev.vertex
  if not devz.in_emulsion(np.array([anchor[2]]))[0]:
    return None
  if not stop and any(np.linalg.norm(t.points[-1] - anchor)
                      < CLEAN_RADIUS_UM
                      or polyline_distance(t.points, anchor) > PASS_MAX_UM
                      for t in prim):
    return None
  near = [t for t in near
          if np.linalg.norm(t.points[0] - anchor) < CLEAN_RADIUS_UM]
  prongs = [t for t in near if t.parent == pr.id
            and np.linalg.norm(t.points[0] - end) < STAR_VERTEX_UM]
  star = stop and pr.name == STAR_PRIMARY
  if star and (len(prongs) < STAR_MIN_PRONGS or len(near) > len(prongs)):
    return None
  if not star and near:
    return None
  kind = ("star" if star else "stop") if stop else \
    ("cross" if len(prim) > 1 else "through")
  rec = dict(kind=kind, species=pr.name, ke_mev=round(pr.ke, 4),
             range_um=round(pr.range_um, 2), n_tracks=len(prim),
             anchor_um=[round(float(c), 3) for c in anchor])
  if star:
    rec["star_prongs"] = [t.name for t in prongs]
  return replace(ev, vertex=np.asarray(anchor, dtype=float)), rec


def direction(points, from_end):
  """Unit direction of a polyline over its last (from_end) or first
  DIRECTION_UM, pointing along the motion."""
  p = points[::-1] if from_end else points
  d = np.linalg.norm(p - p[0], axis=1)
  i = int(np.argmax(d >= DIRECTION_UM)) if (d >= DIRECTION_UM).any() \
    else len(p) - 1
  v = p[i] - p[0]
  v = -v if from_end else v
  return v / max(np.linalg.norm(v), 1e-12)


def interaction_event(ev, devz):
  """(event with the primary's end as vertex, record) for an inelastic
  interaction (kink, prong2, prong3) or a pi+ -> mu+ decay (pidecay) of
  the primary inside the emulsion, at least INCOMING_MIN_UM from its
  start; None otherwise."""
  prim = [t for t in ev.tracks if t.parent == 0 and len(t.points) > 1]
  if len(prim) != 1 or prim[0].escaped:
    return None
  pr = prim[0]
  end = pr.points[-1]
  if np.linalg.norm(end - pr.points[0]) < INCOMING_MIN_UM \
      or not devz.in_emulsion(np.array([end[2]]))[0]:
    return None
  daughters = [t for t in ev.tracks if t.parent == pr.id
               and np.linalg.norm(t.points[0] - end) < STAR_VERTEX_UM]
  prongs = [t for t in daughters if _secondary(t, {pr.id})]
  procs = {t.process for t in daughters}
  rec = dict(species=pr.name, ke_mev=round(pr.ke, 4),
             range_um=round(pr.range_um, 2), n_prongs=len(prongs),
             prongs=[t.name for t in prongs],
             anchor_um=[round(float(c), 3) for c in end])
  if pr.name == PIDECAY[0] and DECAY in procs:
    if not any(t.name == PIDECAY[1] for t in prongs):
      return None
    rec["kind"] = "pidecay"
  elif any(INELASTIC in p for p in procs) and prongs:
    if len(prongs) == 1:
      c = float(np.dot(direction(pr.points, True),
                       direction(prongs[0].points, False)))
      deg = float(np.degrees(np.arccos(np.clip(c, -1., 1.))))
      if deg < KINK_MIN_DEG:
        return None
      rec.update(kind="kink", kink_deg=round(deg, 2))
    else:
      rec["kind"] = "prong2" if len(prongs) == 2 else "prong3"
  else:
    return None
  return replace(ev, vertex=np.asarray(end, dtype=float)), rec


def outside_event(ev, devz, rng):
  """Capture event re-anchored on a charged track (capture or decay
  product) at an XY distance in OUTSIDE_UM from the vertex, no track
  start (capture, decay or star) within OUTSIDE_CLEAR_UM in XY of the
  anchor; None if no track qualifies."""
  r = rng.uniform(*OUTSIDE_UM)
  starts = np.array([t.points[0] for t in ev.tracks
                     if _secondary(t, set())])
  prongs = [t for t in ev.tracks if _secondary(t, set())]
  for k in rng.permutation(len(prongs)):
    t = prongs[k]
    dxy = np.hypot(*(t.points[:, :2] - ev.vertex[:2]).T)
    far = np.flatnonzero(dxy >= r)
    if not len(far):
      continue
    anchor = t.points[far[0]]
    if not devz.in_emulsion(np.array([anchor[2]]))[0]:
      continue
    if len(starts) and np.hypot(*(starts[:, :2] - anchor[:2]).T).min() \
        < OUTSIDE_CLEAR_UM:
      continue
    rec = dict(kind="outside", species=t.name, prong_id=t.id,
               distance_xy_um=round(float(dxy[far[0]]), 2),
               capture_um=[round(float(c), 3) for c in ev.vertex],
               anchor_um=[round(float(c), 3) for c in anchor])
    out = replace(ev, vertex=np.asarray(anchor, dtype=float))
    out.negative = rec
    out.capture = np.asarray(ev.vertex, dtype=float)
    return out
  return None


_INCOMING = {}


def incoming_tracks(path):
  """Stopping Xi- primaries of a hardneg --kind xi file."""
  if path not in _INCOMING:
    ef = _events(path)
    out = []
    for i in range(len(ef)):
      ev = ef.event(i)
      for t in ev.tracks:
        if t.parent != 0 or t.range_um < XI_MIN_RANGE_UM \
            or len(t.points) < 2:
          continue
        if any(d.parent == t.id and d.process == XI_DECAY_PROCESS
               for d in ev.tracks):
          continue
        out.append(t)
    if not out:
      raise SystemExit(f"{path}: no stopping Xi- tracks")
    _INCOMING[path] = out
  return _INCOMING[path]


def with_incoming(ev, path, rng):
  """Capture event plus an incoming Xi- ending at the vertex."""
  lib = incoming_tracks(path)
  t = lib[int(rng.integers(len(lib)))]
  shift = np.asarray(ev.vertex) - t.points[-1]
  inc = replace(t, id=max(x.id for x in ev.tracks) + 1, parent=-1,
                process=INCOMING_PROCESS, points=t.points + shift)
  out = replace(ev, tracks=ev.tracks + [inc])
  out.incoming = dict(id=inc.id, range_um=round(t.range_um, 2),
                      ke_mev=round(t.ke, 4))
  return out


def randomised(optics, emulsion, background, rng):
  """Randomised signal rendering and the record of the draws."""
  def factor(lo_hi):
    return float(np.exp(rng.uniform(*np.log(lo_hi))))
  d = dict(track_weight=factor(TRACK_WEIGHT_FACTOR),
           grain_sigma=factor(GRAIN_SIGMA_FACTOR),
           defocus_slope=factor(DEFOCUS_SLOPE_FACTOR),
           defocus_power=float(rng.uniform(*DEFOCUS_POWER)),
           grain_spread=float(rng.uniform(*GRAIN_SPREAD)),
           image_blur=factor(IMAGE_BLUR_FACTOR),
           min_transmission=factor(MIN_TRANSMISSION_FACTOR))
  o = replace(optics,
              grain_sigma_um=optics.grain_sigma_um * d["grain_sigma"],
              defocus_slope=optics.defocus_slope * d["defocus_slope"],
              defocus_power=d["defocus_power"],
              image_blur_px=optics.image_blur_px * d["image_blur"])
  e = replace(emulsion,
              track_weight=emulsion.track_weight * d["track_weight"],
              grain_spread=d["grain_spread"])
  b = replace(background, min_transmission=min(
    1., background.min_transmission * d["min_transmission"]))
  rec = {k: round(v, 4) for k, v in d.items()}
  rec.update(track_weight_abs=round(e.track_weight, 4),
             grain_sigma_um_abs=round(o.grain_sigma_um, 4),
             defocus_slope_abs=round(o.defocus_slope, 5),
             image_blur_px_abs=round(o.image_blur_px, 4),
             min_transmission_abs=round(b.min_transmission, 5))
  return o, e, b, rec


def render_sample(s, ev, pair, args, optics, emulsion, background, rng,
                  taken):
  ja, jb, sa, sb, dx, dy, dk, cxy = pair
  dr = None
  if args.randomise:
    optics, emulsion, background, dr = randomised(optics, emulsion,
                                                  background, rng)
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
  if args.incoming:
    ev = with_incoming(ev, args.incoming, rng)
  grains = twoview.signal_grains(ev, devz, emulsion, rng)
  if args.negative and args.kind not in POSITIVE_KINDS:
    grains[1][grains[1] != render.LABEL_JUNK] = render.LABEL_OTHER
  c0, r0 = corner(rng, col, row, n)
  m = args.slices
  if o.n_slices < m:
    raise SystemExit(f"{ja}: {o.n_slices} slices < --slices {m}")
  k0 = window(rng, k, o.n_slices, m)
  out, meta = {}, dict(
    sample=s, event=ev.index, root_file=str(args.root_file),
    seed=args.seed, commit=cli.git_commit(), model=args.model,
    track_weight=emulsion.track_weight, pixel_um=o.pixel_um,
    patch_px=PATCH_PX, patch_slices=m,
    pair=dict(view_a=str(ja), view_b=str(jb), dx_px=dx, dy_px=dy,
              dk_slices=dk, corr_xy=round(cxy, 4),
              convention="B(col, row, k + dk) = A(col + dx, row + dy, k)"))
  for tag, view, origin, stack in (
      ("a", va, (c0, r0, k0), sa),
      ("b", vb, (c0 - dx, r0 - dy, k0 + dk), sb)):
    oc, orow, ok = origin
    oc = int(np.clip(oc, 0, n - PATCH_PX))
    orow = int(np.clip(orow, 0, n - PATCH_PX))
    ok = int(np.clip(ok, 0, o.n_slices - m))
    pv = patch_view(view, oc, orow, ok, o, m)
    emb, bg, lab, counts = render_patch(pv, stack, ok, oc, orow, grains,
                                        background.min_transmission)
    out.update({f"emb_{tag}": emb, f"real_{tag}": bg, f"cls_{tag}": lab})
    meta[f"origin_{tag}"] = [oc, orow, ok]
    meta[f"truth_{tag}"] = cli.truth_record(ev, pv, counts)
    if args.incoming:
      for t in meta[f"truth_{tag}"]["tracks"]:
        if t["id"] == ev.incoming["id"]:
          t.update(incoming=True, vertex_end=0)
    if args.outside:
      c = pv.to_view(ev.capture[None, :])[0]
      ev.negative[f"capture_{tag}"] = [round(float(x), 2) for x in c]
  if dr:
    meta["randomisation"] = dr
  if args.incoming:
    meta["incoming"] = dict(ev.incoming, file=str(args.incoming))
  kind = ev.negative["kind"] if args.negative or args.outside \
    or args.interaction else "capture"
  kind = args.kind or kind
  meta.update(kind=kind, label="positive" if kind in POSITIVE_KINDS
              else "negative")
  if args.negative or args.outside or args.interaction:
    meta["negative" if kind not in POSITIVE_KINDS else "positive"] = \
      dict(ev.negative, kind=kind)
    for tag in ("a", "b"):
      meta[f"truth_{tag}"]["vertices"][0].update(
        type=kind, parent=ev.negative["species"])
  d = CROP_DIR / args.name
  np.savez_compressed(d / f"s{s:05d}.npz", **out)
  (d / f"s{s:05d}.json").write_text(json.dumps(meta))
  vtx = meta["truth_a"]["vertices"][0]
  prongs = 0 if args.negative or args.outside or args.interaction \
    else sum(
    1 for t in meta["truth_a"]["tracks"]
    if t["vertex_start"] == vtx["index"] and t["charge"])
  return [s, ev.index, Path(ja).name, Path(jb).name, round(vtx["col"], 2),
          round(vtx["row"], 2), round(vtx["slice"], 3), prongs, kind]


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
    if args.negative or args.interaction:
      ev = _negatives(args)[s % len(_negatives(args))]
    elif args.outside:
      devz = render.DevelopedZ(ev_file.layers, render.Optics().shrink)
      for t in range(OUTSIDE_EVENT_TRIES):
        ev = outside_event(ev_file.event((s + t) % len(ev_file)), devz,
                           rng)
        if ev:
          break
      else:
        continue
    else:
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


_NEGATIVES = {}


def _negatives(args):
  """Clean hard-negative (or, with --interaction, interaction) events
  of args.root_file of kind --kind, with their record as attribute
  `negative`."""
  if args.root_file not in _NEGATIVES:
    ef = _events(args.root_file)
    devz = render.DevelopedZ(ef.layers, render.Optics().shrink)
    out = []
    want = KIND_ALIAS.get(args.kind, args.kind)
    for i in range(len(ef)):
      r = interaction_event(ef.event(i), devz) if args.interaction \
        else negative_event(ef.event(i), devz)
      if r and (want is None or r[1]["kind"] == want):
        ev, rec = r
        ev.negative = rec
        out.append(ev)
    if not out:
      raise SystemExit(f"{args.root_file}: no events of kind {want}")
    _NEGATIVES[args.root_file] = out
  return _NEGATIVES[args.root_file]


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
  parser.add_argument("--negative", action="store_true",
                      help="hard negatives from ./run.py hardneg files")
  parser.add_argument("--outside", action="store_true",
                      help="captures re-anchored outside the window")
  parser.add_argument("--incoming", metavar="XI_FILE",
                      help="add an incoming Xi- from this hardneg xi file")
  parser.add_argument("--interaction", action="store_true",
                      help="interaction vertices of hardneg inel / "
                      "pidecay files (positives)")
  parser.add_argument("--kind", choices=POSITIVE_KINDS + NEGATIVE_KINDS
                      + ("outside",),
                      help="keep only events of this kind (sample kind)")
  parser.add_argument("--slices", type=int, default=PATCH_SLICES,
                      help="slices per patch")
  parser.add_argument("--randomise", action="store_true",
                      help="per-sample signal rendering randomisation")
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
  # Pair indices wrap when --first goes past the usable pairs (a pair is
  # then reused with another seed and other places)
  tasks = [(first_pair + g, pairs[(first_pair + g) % len(pairs)], grp,
            args, optics, emulsion, background)
           for g, grp in enumerate(groups)]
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
