"""Gun events for hard-negative training crops.

  ./run.py hardneg --kind through --name hardneg_through --events 1100
  ./run.py hardneg --kind stop --name hardneg_stop --events 1300
  ./run.py hardneg --kind cross --name hardneg_cross --events 1100
  ./run.py hardneg --kind star --name hardneg_star --events 1500
  ./run.py hardneg --kind xi --name xi_incoming --events 2000
  ./run.py hardneg --kind inel --name inel --events 40000
  ./run.py hardneg --kind layer --name hardneg_layer --events 1100
  ./run.py hardneg --kind pidecay --name pidecay --events 1000

No Xi- capture. The reference point (the gun
"center", stored as the event vertex) lies in a random thick emulsion
layer, at least LAYER_MARGIN_UM from its surfaces.

  through  p or pi+- crossing the reference point within THROUGH_MAX_UM
           (closest approach), started BACK_UM before it so it enters
           a crop from outside; momenta keep it far from stopping
  stop     p, d, t or 4He whose expected end is within STOP_MAX_UM of
           the reference point; the residual range is log-uniform in
           STOP_RANGE_UM and the kinetic energy follows from the
           range-energy relation of the single-track simulations
  cross    CROSS_TRACKS through tracks (as "through") whose lines pass
           within CROSS_XY_UM of the reference point in XY but at
           depths within +-CROSS_DZ_UM, every pair of lines at least
           CROSS_MIN_UM apart in 3D: crossing in projection, no vertex
  star     pi- stopping as in "stop" (the pi- range-energy relation);
           its nuclear capture at rest makes a star with the pi- as
           one prong
  layer    two through tracks whose XY projections cross within
           LAYER_XY_UM of the reference point at a projected angle of
           at least LAYER_MIN_ANGLE_DEG, |dz| between the lines at the
           crossing uniform in LAYER_DZ_UM: a fake crossing at depth
  inel     a positive: p or pi+- (INEL momenta) started at the
           reference point; the few percent that interact inelastically
           in the emulsion give kinks, 2-prong vertices and spallation
           stars with the primary as the incoming track (./run.py
           crops --interaction)
  pidecay  a positive: stopping pi+ (as "stop") whose decay at rest
           makes a pi -> mu kink (./run.py crops --interaction decay)
  xi       not a negative: stopping Xi- tracks for the incoming track
           of the capture crops (./run.py crops --incoming); polar
           angle to the beam axis (+z, the sheet normal) uniform in cos
           up to XI_MAX_POLAR_DEG, residual range log-uniform in
           XI_RANGE_UM, end aimed at the reference point

The dip is drawn from the mixture of ./run.py singletrack. The emulsim
file is data/sim/<name>.root; ./run.py crops --negative centres the
crops on the reference point (through, cross) or the actual end of the
primary (stop, star) and skips events with an unwanted interaction
near it.
"""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

import numpy as np

from . import config
from . import singletrack

THROUGH = {"p": (300., 1500.), "pi+": (100., 1000.),
           "pi-": (100., 1000.)}           # MeV/c, log-uniform
THROUGH_MAX_UM = 10.
BACK_UM = 150.
STOP = {"p": 0.5, "d": 0.15, "t": 0.1, "4He": 0.25}  # species fractions
STOP_MAX_UM = 10.
STOP_RANGE_UM = (30., 1500.)
CROSS_TRACKS = (2, 3)
CROSS_XY_UM = 5.
CROSS_DZ_UM = 30.
CROSS_MIN_UM = 10.
MAX_TRIES = 1000
LAYER_XY_UM = 2.
LAYER_DZ_UM = (5., 30.)
LAYER_MIN_ANGLE_DEG = 20.
INEL = {"p": (300., 1500.), "pi+": (200., 1000.),
        "pi-": (200., 1000.)}               # MeV/c, log-uniform
PIDECAY = "pi+"
STAR = "pi-"
XI = "Xi-"
XI_MASS_MEV = 1321.71
XI_MAX_POLAR_DEG = 40.
XI_RANGE_UM = (300., 3000.)
LAYER_MARGIN_UM = 20.
RANGE_TABLES = ("single_eval_tracks.csv", "single_tune_tracks.csv")
PROTON = "p"


def range_table():
  """log(range) -> log(kinetic energy) per species, from stopping
  primaries of the single-track simulations."""
  rows = {}
  for name in RANGE_TABLES:
    with open(config.SIM_DIR / name) as f:
      for r in csv.DictReader(f):
        if r["stops"] == "True" and float(r["range_um"]) > 0.:
          rows.setdefault(r["species"], []).append(
            (float(r["range_um"]), float(r["ke_mev"])))
  out = {}
  for sp, v in rows.items():
    # Sorted by energy; a track ending in a nuclear interaction is
    # shorter than a lower-energy one: keep the running range maximum
    v = np.log(np.array(sorted(v, key=lambda x: x[1])))
    keep = v[:, 0] >= np.maximum.accumulate(v[:, 0])
    out[sp] = (v[keep, 0], v[keep, 1])
  return out


def stop_ke(species, range_um, table):
  """Kinetic energy (MeV) of `species` with residual range `range_um`;
  hydrogen isotopes scale the proton: R_M(T) = M/m_p R_p(T m_p / M)."""
  if species in table:
    lr, lk = table[species]
    return float(np.exp(np.interp(np.log(range_um), lr, lk)))
  ratio = mass(species) / mass(PROTON)
  return ratio * stop_ke(PROTON, range_um / ratio, table)


def mass(name):
  return XI_MASS_MEV if name == XI else singletrack.species_mass(name)


def unit(dip, phi):
  return np.array([np.cos(dip) * np.cos(phi), np.cos(dip) * np.sin(phi),
                   np.sin(dip)])


def perpendicular_offset(d, r_max, rng):
  """Random point within r_max of the origin, perpendicular to d."""
  a = np.cross(d, [0., 0., 1.] if abs(d[2]) < 0.9 else [1., 0., 0.])
  a /= np.linalg.norm(a)
  b = np.cross(d, a)
  r = r_max * np.sqrt(rng.random())
  t = rng.uniform(0., 2. * np.pi)
  return r * (np.cos(t) * a + np.sin(t) * b)


def line_distance(p1, d1, p2, d2):
  n = np.cross(d1, d2)
  nn = np.linalg.norm(n)
  if nn < 1e-9:
    return float(np.linalg.norm(np.cross(p2 - p1, d1)))
  return float(abs(np.dot(p2 - p1, n)) / nn)


def random_direction(rng):
  return unit(np.radians(singletrack.sample_dip(rng)),
              rng.uniform(0., 2. * np.pi))


def through_track(target, rng):
  """(species, start, momentum vector) of a track through `target`."""
  d = random_direction(rng)
  name = str(rng.choice(list(THROUGH)))
  p = float(np.exp(rng.uniform(*np.log(THROUGH[name]))))
  return name, target - BACK_UM * d, p * d, BACK_UM


def xi_direction(rng):
  """Polar angle to +z uniform in cos up to XI_MAX_POLAR_DEG."""
  c = rng.uniform(np.cos(np.radians(XI_MAX_POLAR_DEG)), 1.)
  return unit(np.arcsin(c), rng.uniform(0., 2. * np.pi))


def stop_track(name, center, table, rng, d=None, ranges=STOP_RANGE_UM):
  """A track of `name` expected to end within STOP_MAX_UM of center."""
  d = random_direction(rng) if d is None else d
  length = float(np.exp(rng.uniform(*np.log(ranges))))
  m = mass(name)
  ke = stop_ke(name, length, table)
  p = float(np.sqrt(ke * (ke + 2. * m)))
  r = STOP_MAX_UM * np.cbrt(rng.random())
  target = center + r * unit(np.arcsin(rng.uniform(-1., 1.)),
                             rng.uniform(0., 2. * np.pi))
  return name, target - length * d, p * d, length


def cross_tracks(center, rng):
  n = int(rng.integers(CROSS_TRACKS[0], CROSS_TRACKS[1] + 1))
  for _ in range(MAX_TRIES):
    targets = [center + np.array([*rng.uniform(-1., 1., 2) * CROSS_XY_UM,
                                  rng.uniform(-CROSS_DZ_UM, CROSS_DZ_UM)])
               for _ in range(n)]
    tracks = [through_track(t, rng) for t in targets]
    dist = [line_distance(targets[a], tracks[a][2], targets[b],
                          tracks[b][2])
            for a in range(n) for b in range(a + 1, n)]
    if min(dist) >= CROSS_MIN_UM:
      return tracks, min(dist)
  raise RuntimeError("no crossing configuration found")


def layer_tracks(center, rng):
  """Two through tracks crossing in XY near center, apart in depth."""
  for _ in range(MAX_TRIES):
    dz = rng.uniform(*LAYER_DZ_UM)
    a = through_track(center + [0., 0., dz / 2.], rng)
    b = through_track(center + [0., 0., -dz / 2.], rng)
    da, db = a[2] / np.linalg.norm(a[2]), b[2] / np.linalg.norm(b[2])
    ua, ub = da[:2], db[:2]
    det = ua[0] * ub[1] - ua[1] * ub[0]
    na, nb = np.linalg.norm(ua), np.linalg.norm(ub)
    if na * nb < 1e-9 or abs(det) / (na * nb) < np.sin(
        np.radians(LAYER_MIN_ANGLE_DEG)):
      continue
    # Projected crossing: center + s ua = center + t ub (exact here),
    # then jitter both lines in XY so the crossing moves off center
    shift = rng.uniform(-1., 1., 2) * LAYER_XY_UM
    a = (a[0], a[1] + [*shift, 0.], a[2], a[3])
    b = (b[0], b[1] + [*shift, 0.], b[2], b[3])
    return [a, b], dz
  raise RuntimeError("no layered crossing found")


def make_gun(kind, n_events, rng):
  layers = singletrack.thick_layers()
  table = range_table() if kind in ("stop", "star", "xi", "pidecay") \
    else None
  rows, meta = [], []
  for ev in range(n_events):
    l = layers[int(rng.integers(len(layers)))]
    center = np.array([rng.uniform(-1e4, 1e4), rng.uniform(-1e4, 1e4),
                       rng.uniform(l.zmin + LAYER_MARGIN_UM,
                                   l.zmax - LAYER_MARGIN_UM)])
    rows.append([ev, "center", *center, 0., 0., 0.])
    sep = None
    if kind == "through":
      target = center + perpendicular_offset(random_direction(rng),
                                             THROUGH_MAX_UM, rng)
      tracks = [through_track(target, rng)]
    elif kind == "cross":
      tracks, sep = cross_tracks(center, rng)
    elif kind == "layer":
      tracks, sep = layer_tracks(center, rng)
    elif kind == "inel":
      name = str(rng.choice(list(INEL)))
      p = float(np.exp(rng.uniform(*np.log(INEL[name]))))
      d = random_direction(rng)
      tracks = [(name, center, p * d, 0.)]
    elif kind == "pidecay":
      tracks = [stop_track(PIDECAY, center, table, rng)]
    elif kind == "xi":
      tracks = [stop_track(XI, center, table, rng, xi_direction(rng),
                           XI_RANGE_UM)]
    else:
      name = STAR if kind == "star" else \
        str(rng.choice(list(STOP), p=list(STOP.values())))
      tracks = [stop_track(name, center, table, rng)]
    for name, start, pv, length in tracks:
      rows.append([ev, name, *start, *pv])
      meta.append({"event": ev, "kind": kind, "species": name,
                   "p_mev": round(float(np.linalg.norm(pv)), 3),
                   "length_um": round(length, 2),
                   "min_line_distance_um":
                     "" if sep is None or kind == "layer"
                     else round(sep, 2),
                   "dz_um": round(sep, 2) if kind == "layer" else ""})
  return rows, meta


def main():
  parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
  parser.add_argument("--kind", required=True,
                      choices=("through", "stop", "cross", "star", "xi",
                               "layer", "inel", "pidecay"))
  parser.add_argument("--name", required=True)
  parser.add_argument("--events", type=int, required=True)
  parser.add_argument("--seed", type=int, default=1)
  args = parser.parse_args()
  rng = np.random.default_rng(args.seed)
  rows, meta = make_gun(args.kind, args.events, rng)
  gun = config.OUTPUT_DIR / "gun" / f"{args.name}.csv"
  gun.parent.mkdir(parents=True, exist_ok=True)
  with open(gun, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["event", "name", "x_um", "y_um", "z_um", "px_mev",
                "py_mev", "pz_mev"])
    w.writerows(rows)
  with open(gun.with_name(f"{args.name}_meta.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(meta[0]))
    w.writeheader()
    w.writerows(meta)
  return subprocess.run(
    [sys.executable, "-m", "module.simulate", "--gun", str(gun),
     "--events", str(args.events), "--name", args.name, "--seed",
     str(args.seed)], cwd=Path(__file__).resolve().parent.parent
  ).returncode


if __name__ == "__main__":
  raise SystemExit(main())
