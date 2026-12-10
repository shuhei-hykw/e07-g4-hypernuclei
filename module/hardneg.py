"""Single-track events for hard-negative training crops.

  ./run.py hardneg --kind through --name hardneg_through --events 1100
  ./run.py hardneg --kind stop --name hardneg_stop --events 1300

One primary per event and no capture. The reference point (the gun
"center", stored as the event vertex) lies in a random thick emulsion
layer, at least LAYER_MARGIN_UM from its surfaces.

  through  p or pi+- crossing the reference point within THROUGH_MAX_UM
           (closest approach), started BACK_UM before it so it enters
           a crop from outside; momenta keep it far from stopping
  stop     p, d, t or 4He whose expected end is within STOP_MAX_UM of
           the reference point; the residual range is log-uniform in
           STOP_RANGE_UM and the kinetic energy follows from the
           range-energy relation of the single-track simulations

The dip is drawn from the mixture of ./run.py singletrack. The emulsim
file is data/sim/<name>.root; ./run.py crops --negative centres the
crops on the closest approach (through) or the actual end (stop) and
skips events with a nuclear interaction near it.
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
  ratio = singletrack.species_mass(species) \
    / singletrack.species_mass(PROTON)
  return ratio * stop_ke(PROTON, range_um / ratio, table)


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


def make_gun(kind, n_events, rng):
  layers = singletrack.thick_layers()
  table = range_table() if kind == "stop" else None
  rows, meta = [], []
  for ev in range(n_events):
    l = layers[int(rng.integers(len(layers)))]
    center = np.array([rng.uniform(-1e4, 1e4), rng.uniform(-1e4, 1e4),
                       rng.uniform(l.zmin + LAYER_MARGIN_UM,
                                   l.zmax - LAYER_MARGIN_UM)])
    rows.append([ev, "center", *center, 0., 0., 0.])
    d = unit(np.radians(singletrack.sample_dip(rng)),
             rng.uniform(0., 2. * np.pi))
    if kind == "through":
      name = str(rng.choice(list(THROUGH)))
      p = float(np.exp(rng.uniform(*np.log(THROUGH[name]))))
      length = BACK_UM
      target = center + perpendicular_offset(d, THROUGH_MAX_UM, rng)
    else:
      name = str(rng.choice(list(STOP), p=list(STOP.values())))
      length = float(np.exp(rng.uniform(*np.log(STOP_RANGE_UM))))
      m = singletrack.species_mass(name)
      ke = stop_ke(name, length, table)
      p = float(np.sqrt(ke * (ke + 2. * m)))
      r = STOP_MAX_UM * np.cbrt(rng.random())
      target = center + r * unit(np.arcsin(rng.uniform(-1., 1.)),
                                 rng.uniform(0., 2. * np.pi))
    start = target - length * d
    rows.append([ev, name, *start, *(p * d)])
    meta.append({"event": ev, "kind": kind, "species": name,
                 "p_mev": round(p, 3), "length_um": round(length, 2)})
  return rows, meta


def main():
  parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
  parser.add_argument("--kind", choices=("through", "stop"),
                      required=True)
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
