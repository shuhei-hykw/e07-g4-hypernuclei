#!/usr/bin/env python3
"""E07 Geant4 hypernuclear event simulation entry point.

Usage:
  ./run.py <command> [args...]
  ./run.py <command> --help

Commands:
  channels     enumerate Xi- capture channels  -> output/channels_*.csv
  decays       enumerate hypernuclear weak decays -> output/decays.csv
  build        build the Geant4 application g4/build/emulsim
  sim          run emulsim for one channel     -> data/sim/<name>.root
  draw         event display of one event (PNG)
  summary      containment summary plot (PNG)
  check-range  compare Geant4 ranges with the kinema range-energy relation
  replay       fixed kinematics of Nagara / Ibuki -> output/replay/
  images       render microscope image stacks  -> data/images/<name>/
  twoview      one event embedded into two overlapping real views
  crops        training crops: captures in patches of two real views
  compare      image statistics of real vs synthetic stacks
  calibrate    tune the image model to real views -> output/image_model.json
  flatfield    illumination profile of real views -> output/flatfield.npy
  validate     realism of synthetic stacks on held-out real views
  beamgrains   grains per slice on perpendicular beam tracks (step)
  rankstudy    ranking study for point candidates (B')
  unionstudy   gain of method A + darkness-ranked B' over A alone
  armcompare   paired comparison of candidate variants (unionstudy)
  candrank     ranking of A + B' candidates per view for review
  candleak     leak check of the ranking features (embedded vs real)
  candchance   chance-subtracted ranking (learned vs darkness)
  candscore    frozen logistic ranker: fit and apply
  specialsrank darkness ranking of B' points on real special events
  specialsreview review rank of the specials vs shifted controls
  specialsveto veto check of candidate arms on the specials at 0.507
  mipdensity   in-plane MIP grain density from flat tracks
  layerdepth   physical step from the emulsion layer extent
  singletrack  isolated single tracks for the point-cloud evaluation
  hardneg      single through / stopping tracks for hard-negative crops
  efficiency   vertex-finding efficiency of candidates vs truth
  report       efficiency table over datasets and methods
  zbias        depth bias of candidate z_best vs truth
  evalreport   markdown summary of the full-scan evaluation
  pipelinefig  Geant4 tracks -> grains -> microscope image (PNG)
  setup        channels + decays + build

Typical:
  ./run.py setup
  ./run.py sim --preset nagara --events 100
  ./run.py draw data/sim/nagara.root --event 0 -o ev0.png
  ./run.py images data/sim/nagara.root --events 0-4
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent

COMMANDS: dict[str, str] = {
  "channels":    "module.enumerate_channels",
  "decays":      "module.enumerate_decays",
  "build":       "module.build",
  "sim":         "module.simulate",
  "draw":        "module.draw_event",
  "summary":     "module.summary",
  "check-range": "module.check_range",
  "replay":      "module.replay",
  "images":      "module.synth.cli",
  "twoview":     "module.synth.twoview",
  "crops":       "module.synth.crops",
  "compare":     "module.imagestats",
  "calibrate":   "module.synth.calibrate",
  "flatfield":   "module.synth.flatfield",
  "validate":    "module.synth.validate",
  "beamgrains":  "module.beamgrains",
  "rankstudy":   "module.rankstudy",
  "unionstudy":  "module.unionstudy",
  "armcompare":  "module.armcompare",
  "candrank":    "module.candrank",
  "candleak":    "module.candleak",
  "candchance":  "module.candchance",
  "candscore":   "module.candscore",
  "blobfeat":    "module.blobfeat",
  "crossview":   "module.crossview",
  "mipdensity":  "module.mipdensity",
  "singletrack": "module.singletrack",
  "hardneg":     "module.hardneg",
  "layerdepth":  "module.layerdepth",
  "specialsrank": "module.specials_rank",
  "specialsveto": "module.specials_veto",
  "specialsreview": "module.specials_review",
  "efficiency":  "module.efficiency",
  "report":      "module.report",
  "zbias":       "module.zbias",
  "evalreport":  "module.evalreport",
  "pipelinefig": "module.pipelinefig",
}
SEQUENCES: dict[str, list[str]] = {
  "setup": ["channels", "decays", "build"],
}


def _usage() -> None:
  print(__doc__)


def _run(cmd: str, rest: list[str]) -> int:
  argv = [sys.executable, "-m", COMMANDS[cmd], *rest]
  return subprocess.run(argv, cwd=str(ROOT)).returncode


def main() -> int:
  if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
    _usage()
    return 0
  cmd = sys.argv[1]
  rest = sys.argv[2:]
  if cmd in SEQUENCES:
    for step in SEQUENCES[cmd]:
      code = _run(step, [])
      if code != 0:
        return code
    return 0
  if cmd not in COMMANDS:
    print(f"unknown command: {cmd}\n", file=sys.stderr)
    _usage()
    return 2
  return _run(cmd, rest)


if __name__ == "__main__":
  raise SystemExit(main())
