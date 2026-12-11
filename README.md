# e07-g4-hypernuclei

Geant4 track simulation of double-strangeness events in the J-PARC E07
nuclear emulsion: Xi- capture at rest on the light emulsion nuclei 12C,
14N, 16O, followed by the weak decays of the produced hypernuclei.

## Quick start

Everything is driven by `./run.py` (`./run.py --help`, `./run.py <command>
--help`). Requires Python 3 with numpy and PyROOT, ROOT (tested with
6.40) and Geant4 (tested with 11.4.3; `GEANT4_DIR`, default
`~/software/geant4/11.4.3`).

```
./run.py setup                       # tables + Geant4 build
./run.py sim --preset nagara --events 100
./run.py draw data/sim/nagara.root --event 0 -o ev0.png
./run.py summary data/sim/nagara.root -o summary.png
./run.py check-range data/sim/nagara.root
```

| Command | Module | Output |
|---------|--------|--------|
| `channels` | `module/enumerate_channels.py` | `output/channels_*.csv`, `species.csv`, `targets.csv` |
| `decays` | `module/enumerate_decays.py` | `output/decays.csv` |
| `build` | `module/build.py` | `g4/build/emulsim` |
| `sim` | `module/simulate.py` | `data/sim/<name>.{mac,log,root}` |
| `draw` | `module/draw_event.py` | event display PNG |
| `summary` | `module/summary.py` | containment summary PNG |
| `check-range` | `module/check_range.py` | range comparison with kinema |
| `replay` | `module/replay.py` | `output/replay/{nagara,ibuki}.csv` fixed kinematics |
| `images` | `module/synth/` | `data/images/<name>/ev<NNNN>/` microscope stacks |
| `compare` | `module/imagestats.py` | image statistics of real vs synthetic stacks |
| `calibrate` | `module/synth/calibrate.py` | `output/image_model.json` tuned image model |
| `flatfield` | `module/synth/flatfield.py` | `output/flatfield.npy` illumination profile |
| `validate` | `module/synth/validate.py` | `output/realism.md` realism on held-out real views |
| `efficiency` | `module/efficiency.py` | vertex-finding efficiency vs truth |
| `unionstudy` | `module/unionstudy.py` | gain of A + darkness-ranked B' over A |
| `pipelinefig` | `module/pipelinefig.py` | Geant4 tracks -> grains -> image figure |
| `setup` | | `channels` + `decays` + `build` |

Layout: `module/` Python package, `g4/` Geant4 application (C++),
`output/` tables (tracked), `data/` generated files (not tracked).

## Channel enumeration

```
./run.py channels [--measured-only] [--max-bodies N]
```

Conservation laws: baryon number A+1, charge Z-1, two Lambdas
(S = -2). Every multiset of particle-stable species satisfying them with

    Q = M(A) + M(Xi-) - B_Xi - sum M_f > 0

is listed (up to `--max-bodies`, default 6).

### Inputs (`module/species.py`)

| Item | Source / assumption |
|------|---------------------|
| Nuclear masses | AME2020 mass excess (unbound 5He, 5Li, 6Be, 7He, 8Be, 9B used only as hypernuclear cores) |
| B_Lambda | Emulsion compilation (Juric 1973 / Davis 2005); 7He_L and 16N_L from JLab |
| B_Xi | Atomic 3D state: 0.126 (C), 0.174 (N), 0.231 (O) MeV (`TARGETS`) |
| Unmeasured B_Lambda | Isobar mean of measured B_Lambda, interpolated in A (flagged `estimated`) |
| B_LambdaLambda | Measured: 6He_LL = 6.91 MeV (Nagara). Others: 2 B_Lambda(A-1) + 0.67 MeV (flagged) |

Hypernuclei (measured or estimated) are kept only if they are stable
against any strong breakup into lighter species of the database (e.g.
6Li_L is rejected because 6Li_L -> 5He_L + p is open).

### Outputs (`output/`)

- `species.csv`: particle-stable species with masses.
- `channels_<target>.csv`: one row per channel with columns
  `category` (`double`, `twin`, `single+L`, `free-LL`), `channel`,
  `q_mev`, `n_bodies`, `n_charged`, `n_neutral`, `p_2body_mev`
  (CM momentum for two-body states), `uses_estimate`.

A single-body final state (e.g. `LL13B + gamma`) means compound formation
followed by radiative de-excitation.

`output/targets.csv` holds the initial mass M(A) + M(Xi-) - B_Xi used by
the Geant4 generator.

### Limitations

- Only ground states; excited hypernuclei / fragments (e.g. 12Be_LL*)
  shift Q by their excitation energy and are not listed separately.
- Estimated B_Lambda and B_LambdaLambda carry ~1 MeV uncertainties;
  channels with small Q and `uses_estimate = 1` may be closed.
- Xi hypernucleus formation is not included.

## Weak-decay enumeration

```
./run.py decays [--measured-only] [--max-bodies N]
```

For every hypernucleus in `species.csv` one Lambda decays at a time:

| Mode | Process | Products (A, Z, nL) |
|------|---------|---------------------|
| `pi-` | Lambda -> p pi- | (A, Z+1, nL-1) + pi- |
| `pi0` | Lambda -> n pi0 | (A, Z, nL-1) + pi0 |
| `nm` | Lambda N -> N N, Lambda Lambda -> Lambda N | (A, Z, nL-1), >= 2 bodies |

All partitions into particle-stable species with Q > 0 are written to
`output/decays.csv` (`parent`, `mode`, `channel`, `q_mev`, `n_bodies`,
`n_charged`, `uses_estimate`), up to `--max-bodies` (default 4,
including the pion). Double-Lambda hypernuclei decay into single-Lambda
hypernuclei (or a free Lambda), which decay in turn.

## Geant4 track simulation (`g4/`)

`emulsim` generates one channel of Xi- capture at rest with
`TGenPhaseSpace` (isotropic, unweighted n-body phase space, masses from
`output/species.csv` / `output/targets.csv`) at a random point in the
emulsion layers of an E07 emulsion module and tracks the products.
Stopped
hypernuclei decay at rest into a channel of `output/decays.csv`, again
with phase-space kinematics, so that chains such as
LL6He -> L5He + p + pi-, L5He -> 4He + p + pi- are followed.

### Running

`./run.py sim` writes a macro to `data/sim/<name>.mac` and runs emulsim
with the Geant4 environment:

```
./run.py sim --preset nagara --events 1000      # 12C -> LL6He + 4He + t
./run.py sim --preset ibuki                      # 14N -> L10Be + L5He
./run.py sim --target 16O --channel LL13B,4He --policy uniform \
  --name o16_ll13b --events 100
./run.py sim --preset nagara --fix LL6He=L5He,p,pi- \
  --set "/emul/thickEmulsion 530 um"
```

Presets `nagara_replay` and `ibuki_replay` reproduce the observed events
with their measured kinematics (see below).

`--set` passes any macro command below (`/emul/*` are placed before
`/run/initialize` automatically).

Macro commands:

| Command | Default | Meaning |
|---------|---------|---------|
| `/emul/density` | 3.53 | Emulsion density (g/cm3) |
| `/emul/sheetX`, `/emul/sheetY` | 345 mm, 350 mm | Sheet area |
| `/emul/thickEmulsion`, `/emul/thickBase` | 450 um, 40 um | Thick sheet: emulsion (per side), base |
| `/emul/thinEmulsion`, `/emul/thinBase` | 100 um, 180 um | Thin sheet: emulsion (per side), base |
| `/emul/numThick` | 11 | Number of thick sheets |
| `/emul/numThinUp`, `/emul/numThinDown` | 1, 1 | Thin sheets upstream / downstream |
| `/emul/minStep`, `/emul/maxStep` | 0.1 um, 10 um | Bounds of the step limit |
| `/emul/rangeFraction` | 0.01 | Step limit / estimated residual range |
| `/xi/speciesFile`, `/xi/targetsFile`, `/xi/decaysFile` | `../../output/*.csv` | Tables |
| `/xi/target` | `12C` | `12C`, `14N` or `16O` |
| `/xi/channel` | `LL6He,4He,t` | Products, comma separated, names as in `species.csv` |
| `/xi/replayFile` | | Fixed momenta of the capture and of hypernuclear decays (overrides `/xi/channel` and the decay policy for the listed parents) |
| `/xi/seed` | 12345 | Seed of `gRandom` (TGenPhaseSpace) |
| `/xi/vertexMode` | `random` | `random`: uniform in the thick emulsion layers; `fixed`: `/xi/vertex` |
| `/xi/vertex` | 0 0 0 um | Capture point for the fixed mode |
| `/decay/policy` | `simple` | Choice of the decay channel (see below) |
| `/decay/channel <parent> <products>` | | Fix the channel of one parent, e.g. `LL6He L5He,p,pi-` |
| `/out/file` | `emulsim.root` | Output file |

`/emul/*` must precede `/run/initialize`. The generator checks
conservation of A, Z and S and that Q > 0.

Decay policies (branching ratios are **not** physical):

- `simple`: the pi- mode with the fewest bodies, highest Q among them
  (falls back to all modes if no pi- mode is open).
- `uniform`: any channel of `decays.csv` with equal probability.
- `uniformPiMinus`: any pi- channel with equal probability.

### Geometry

One E07 emulsion module (nominal thicknesses before development): thin
sheet + 11 thick sheets + thin sheet stacked along the beam axis z
without gaps, each sheet being emulsion | polystyrene base | emulsion,
area 345 x 350 mm2, total thickness 11.1 mm, centered at the origin
inside an air world. The thin-sheet thicknesses and the emulsion
thickness at exposure (the measured sheet thickness of about 1.1 mm in
kinema suggests ~530 um per side) should be confirmed.

A track that leaves the module is flagged (`escaped`) and killed.

### Physics

- FTFP_BERT with `G4EmStandardPhysics_option4`, production cut 1 um,
  `G4StepLimiterPhysics`. The step limit of charged particles is
  `rangeFraction` times a Bragg-Kleeman estimate of the residual range,
  clamped to [`minStep`, `maxStep`], so short tracks and track ends are
  sampled finely.
- Hypernuclei are `G4IonTable::GetIon(Z, A, nL)` ions; their dynamic mass
  is that of `species.csv`. `HypernucleusDecayPhysics` adds the at-rest
  process `HypernucleusDecay` to GenericIon and to the light hypernuclei
  predefined by Geant4 (hypertriton, hyperHe5, ...), whose own `Decay`
  is removed and which are given ion EM processes. Decays in flight are
  neglected (c tau ~ 8 cm vs. ranges of um).
- pi- stop and are absorbed by Bertini (sigma stars); free Lambdas decay
  via `G4Decay`.
- Emulsion: AgBr + gelatin with approximate mass fractions
  (`DetectorConstruction.cc`).

### Output (`tree`)

One entry per event with the capture point `vx/vy/vz` (um) and
`contained` (no charged capture or hypernuclear decay product left the
module). All tracks except e+-, gamma and neutrinos are stored as
vectors: `id`, `parent` (0 for capture products), `process` (creator:
`primary`, `HypernucleusDecay`, `hBertiniCaptureAtRest`, ...), `name`,
`z`, `a`, `nl`, `escaped`, `ke` (MeV), `px/py/pz` (MeV/c), `range`
(start-to-end distance, um), `length` (path length, um), step points
`x/y/zpos` (um) and `edep` (MeV). About 0.11 MB per event for
nagara.mac.

The tree `layers` lists the module layers (`sheet`, `emulsion`, `thick`,
`zmin`, `zmax`, `halfx`, `halfy` in um).

### Plots and checks

- `./run.py draw file.root --event N [--zoom 40] [--neutral]
  -o ev.png`: event display relative to the capture point; top row
  +-zoom um, bottom row the whole capture / decay chain; columns XY
  (sheet plane), ZX, ZY with base films shaded and the outside of the
  module hatched. Capture products thick, decay products medium, other
  secondaries thin; escaping tracks end with an open circle.
- `./run.py summary file.root -o summary.png`: capture-point depth
  of all / contained events and escape fraction per particle.
- `./run.py check-range file.root [--kinema <dir>] [--density 3.53]`
  (`KINEMA_DIR`, default `~/work/kinema`): compares Geant4 ranges of the capture products with
  the kinema range-energy relation (`rangeenergy.py`) and checks
  energy-momentum conservation.

With the default emulsion model the Geant4 ranges of t and alpha are
about 5 % shorter than the kinema relation at the same density; the
density / composition should be calibrated (e.g. with 8.78 MeV alpha
from ThC') before quantitative use.

## Observed events with measured kinematics (`./run.py replay`)

`module/replay.py` converts the measured ranges and angles of Nagara
(kinema `runcard.json`, NagaraA/B/C, density 3.629) and Ibuki (kinema
`input/twin_mod047pl10/e07twin_mod047pl10_{A,B,C}.json`, density 3.605)
into momentum vectors with the kinema range-energy relation, and writes
`output/replay/<event>.csv` (vertex, name, px, py, pz). The capture
products and the listed hypernuclear decays are then generated with
exactly these momenta (`./run.py sim --preset nagara_replay`); the
capture point and the background are random as usual.

| Vertex | Nagara | Ibuki |
|--------|--------|-------|
| A (capture) | LL6He + 4He + t | L10Be + L5He |
| B | LL6He -> L5He + p + pi- (pi- energy from Q) | L10Be -> d + t + t + p + n (kinema best candidate, not unique) |
| C | L5He -> d + p + n + n (only balancing 2-prong channel) | L5He -> 4He + pi- + p |

Missing neutrons take the missing momentum (one) or share the missing
four-momentum isotropically (two, `--seed`). The Geant4 ranges of the
short tracks reproduce the measured ones within a few percent (e.g.
Nagara t 88.3 / 88.3 um, Ibuki L10Be 9.2 / 9.17 um); long p and pi-
tracks may end earlier by interactions or by leaving the module.

## Synthetic microscope images (`./run.py images`)

```
./run.py images data/sim/nagara.root --events 0-99 -j 20 --name nagara_dz3.0
./run.py images data/sim/nagara.root --events 0-99 -j 20 --dz 1.5 \
  --name nagara_dz1.5
```

From Geant4 tracks to a microscope image, for event 0 of
`v20_embed_nagara_dz4` (12C -> LL6He + 4He + t; LL6He -> 5LHe + p + pi-;
5LHe -> 4He + p + pi-) embedded into a real eval view:

![pipeline](docs/pipeline_ev0000.png)

(1), (2) Geant4 steps of the charged tracks around the capture point
(circles: capture and the two weak-decay vertices; the 2.3 um 5LHe is
barely visible). (3) Silver grains developed along the tracks, with the
emulsion depth shrunk by 1.9. (4) Their transmission in the slice in
focus at the capture point, including the blurred grains of the
neighbouring depths. (5) The same slice of the real background view and
(6) the synthetic slice = real x transmission. (7) The minimum projection
of the whole synthetic stack, compared with (8) the real view alone:
the event, clear in its own slice, is hard to pick out of the projection
of the dark background. Made with

```
./run.py pipelinefig data/images/v20_embed_nagara_dz4/ev0000 \
  --root data/sim/eval_nagara.root --model output/signal_model_v20.json \
  -o docs/pipeline_ev0000.png
```

(needs a real background without `--bg-augment`; the transmission is
recomputed from `grains.npz` with the given model).

Each simulated event becomes one view of the E07 full scan
(`module/synth/render.py` holds all model parameters):

- Geometry: 2048 x 2048 px at 0.289 um/px, 60 slices. `--dz` is the
  physical focal step per slice in the developed emulsion (default 3.0
  um; 1.5 um is the alternative under discussion); emulsion layers
  shrink along z by `--shrink` (1.9) on development, base films do not.
  The capture point is placed at a random x, y in the view (100 px from
  the edges) and the stack at a random depth inside its emulsion layer
  (`--centered` puts it in the middle).
- Grains: along each charged track, Poisson with a linear density
  saturating in dE/dx (14.8 grains / 100 um for a MIP, 2.5 / um at
  saturation), only inside emulsion layers; fog 6e-3 grains / um3;
  lognormal grain darkness.
- Optics: a grain at defocus dz is a Gaussian of width
  sqrt(s0^2 + (k dz)^2) (s0 = 0.35 um, k = 0.35) with constant
  integrated density; I = B (t_min + (1 - t_min) exp(-sum D)) with a
  mottled brightness B (two scales), t_min = 0.4 and pixel noise.
- Background (densities per mm2 of view, tuned by `calibrate`): nearly
  parallel beam MIP tracks around an axis close to z, isotropic straight
  tracks, flat tracks nearly in the sheet plane (the many thin lines of
  real single slices), large junk clusters; mottle at two scales, a
  static fine texture, temporal and fixed-pattern pixel noise; the flat
  field of the real microscope.

Files per event:

| File | Content |
|------|---------|
| `0000.png` ... | 8-bit grayscale slices |
| `image.json` | full-scan JSON (`SpngReader`): `AffineP2S` in mm, stage z per slice (`--stage-dz`, default -0.003 mm as tohoku-v1), `Sh` |
| `truth.json` | col / row / slice and `polyline` are image (developed) coordinates, `um` the Geant4 (undeveloped) position; vertices (`capture`, `HypernucleusDecay`, `hBertiniCaptureAtRest`, `Decay`) with col / row / slice and `in_view`; charged tracks with origin, start / end, `vertex_start` / `vertex_end`, 3-D `polyline` (2 um steps); dataset parameters |
| `labels.npz` | per slice: `labels` class of in-focus grains (1 capture, 2 decay, 3 other secondary, 4 background track, 5 junk) and `instance` (track id; -1-i background track i, unique over beam / isotropic / flat tracks; -100001-i junk cluster i); grains within half a slice of the focal plane are painted as 2 px disks, lower classes win where disks overlap, fog is not labelled |
| `grains.npz` | per-grain truth: `col`, `row`, `slice` (view coordinates), `x_um`, `y_um`, `z_um` (developed um from the view corner and slice 0), `weight` (darkness), `cls` / `instance` as in the labels (fog 0 / 0), `fog` flag, `focus_slice` |
| `background_tracks.json` | straight background tracks: instance id, kind (beam, isotropic, flat), grains per um and straight segments [[col, row, slice] start, end], one per emulsion layer crossed, inside the emulsion near the view |
| `preview.png` | minimum projection: crop around the capture point and the whole view |
| `g4_tracks.png` | Geant4 event display before imaging (as `./run.py draw`) |
| `g4_view.png` | Geant4 tracks in the image coordinates of the view (crop as `preview.png`, whole view, column vs slice) |

Rendering takes about 70 s and 170 MB per event (`-j` renders events in
parallel). `--tracks-only` writes only the two Geant4 track pictures for
an existing dataset (the view placement is reproduced from the seed).

### Single isolated tracks (`./run.py singletrack`)

```
./run.py singletrack --name single_eval --events 80 --tracks 25
./run.py images data/sim/single_eval.root --events 0-79 --centered \
  --background random --bg-split eval --dz 4.0 --name single_eval_dz4
```

For the point-cloud evaluation of e07-fullscan: 25 particles per event
(p, pi+, pi-, alpha, 7Li, 12C; log-uniform momentum from nearly
stopping to minimum ionizing; dip from the sheet plane drawn favouring
flat (< 10 deg) and steep (> 60 deg) tracks) start at random points of
one view, 60 um apart, in the middle thick layer chosen at random. The
gun CSV (`output/gun/<name>.csv`; emulsim `/xi/gunFile`, one primary
vertex per row, the row `center` sets the view / stack center) is
simulated with Geant4, and `data/sim/<name>_tracks.csv` lists per track
the event, Geant4 track id (instance id of the labels), species, dip,
azimuth, momentum, kinetic energy, range, mean dE/dx and whether it
stops in the module. The image dataset gets a copy as
`single_tracks.csv`. With `--beam` every particle is a 1.8 GeV/c pi-
starting at the bottom of the layer, tilted 0-3 deg from the normal
(the nearly perpendicular minimum-ionizing beam; `data/run_beam.sh`
renders `beam_eval_v20_dz4` with signal model v20).

`~/work/.venv/bin/python -m module.trackprofile data/images/<single-track
dataset>` compares, in the same embedded images, the centre lines of the
e07-fullscan line detector on signal tracks (near signal grains of
grains.npz) and on the real background tracks: darkness, beading
(spread / mean along the line), gaps and width, also at equal apparent
darkness (the real lines have no truth). With v15/v19 signal rendering
the signal lines are more beaded than real lines of the same darkness
(beading 0.63 vs 0.42, gaps 8.6 % vs 1.8 % at darkness 20-30,
`output/trackprofile_v15.md`) and minimum-ionizing signal tracks are
hardly detected as lines. `track_grain_scale` (model parameter,
`--track-grain-scale`) renders more, fainter grains along tracks (same
mean darkness) to study this.

`output/signal_model_v20.json` (v19 with `track_grain_scale` 8,
`grain_spread` 0.35, `grain_sigma_um` 0.35) was tuned on train
backgrounds and checked on eval backgrounds (`single_eval_v20_dz4`,
`output/trackprofile_v20.md`, 40 events): at darkness 20-30 the signal
lines have beading 0.46 vs 0.41, gaps 2.4 % vs 1.7 % and width 5.7 vs
5.8 px per px (flat signal, dip < 15 deg: 0.45, 2.0 %, 5.6).
Minimum-ionizing signal is still mostly not detected as lines. At
darkness 30-50 the signal is more beaded (0.48 vs 0.37), but 312 of its
323 lines come from steep tracks, whose focus moves along the line; the
dip mixture of the gun (1/3 above 60 deg) is not that of the real lines,
so this bin compares different populations rather than showing a
grain-model error. v20 is
for embedding only: grain width and spread also act on fog, so fully
synthetic views keep model v19. `v20_embed_nagara_dz4` re-renders the
100 embedded events of `v19_embed_nagara_dz4` (same eval backgrounds,
seed 3000) with v20 signal.

`~/work/.venv/bin/python -m module.mipcheck <single-track dataset>`
compares steep minimum-ionizing signal tracks with the persistent dark
dots of the real background (the beam is minimum ionizing and nearly
perpendicular). The result is inconclusive (`output/mipcheck_v20.md`):
a MIP signal track is only ~3 gray levels darker than random positions
(median 14 vs 11, window maximum per slice), and random positions pass
the persistence cut as often as the real dots, so no clean real beam
sample is obtained this way.

`~/work/.venv/bin/python -m module.beamlines <dataset> [--events 20]`
finds steep straight tracks as 3-D lines: dark peaks of the even
slices inside the emulsion joined through anchor pairs (peaks within 2
px in 60 % of the slices, drift below 8 px per slice); the odd slices
alone measure darkness, gaps, radial width and depth correlation, also
for the line shifted by 25 px. Real views (`output/beamlines_real.md`)
hold ~2,370 such lines per 1024 px crop (~27,000 per mm2 of crop,
0.8-2.3 deg from the normal, darkness 46 against 11 shifted), and the
scrambled control (selection slices from different views) gives none.
The checks of `output/beamlines_checks.md` argue against a fixed sensor
pattern and simple stack artefacts: unique slices, no stack shift, no
coincidence of line positions across views, 100-250 lines left with
the slice order permuted, and fading outside the emulsion; the lines
are consistent with the nearly perpendicular beam. Perpendicular
minimum-ionizing tracks rendered with signal model v20 into real views
(`beam_eval_v20_dz4`, `output/beamlines_beam_v20.md`): the finder
recovers 109 distinct tracks of the 147 inside the crop. Among
finder-selected tracks, v20 MIP tracks have median darkness 41.9
against 45.5 for the real lines of the same views (8 % lower), median
HWHM 3 against 2 px and a similar median depth autocorrelation (0.67
vs 0.69). This suggests a broadly similar appearance within this
selection; it does not establish agreement with an identified real
beam sample: the real lines may include non-beam steep tracks, their
finder recall is unknown, and all 147 v20 tracks measured at the truth
line give a median of 38.9 (15 % below the real lines). In the
whole-synthetic views no rendered beam track of model v19 (620 per
mm2) is matched by this finder (`output/beamlines_v19.md`); v24 yields
581 finder lines per crop before cuts against about 2,370 in real
views, and after the edge cuts 397 lines per crop uniquely match
rendered beam tracks (`output/beamlines_v24.md`). The real count is a
finder-selected steep-line density, with unknown beam purity and
recall; it is not a corrected beam flux and is not used in
calibration.
A targeted renderer revision built on this (beam tracks with the v20
grain model, beam density fitted through the finder) is sketched in
`output/renderer_note.md`; not started.

`~/work/.venv/bin/python -m module.depthsplit <event dir | view.json>
...` runs the isolated-grain depth profile of e07-fullscan
(`scripts/grain_depth_profile.py`, DoG response vs slice offset, FWHM in
slices) and splits synthetic grains by truth (fog, background track,
signal); a truth-free "compact" cut (below 0.2 of the peak at +-8
slices) removes depth-extended structures in real and synthetic views
alike. Compact grains: real held-out views FWHM 6.4-6.5 slices, model
v19 5.4-5.5 (fog alone 5.0-5.2), i.e. the v19 defocus is ~20 % too
sharp in depth (calibration views give the same 6.3-6.5).
Lowering `defocus_slope` to 0.034 matches the depth width but, with the
other parameters recalibrated (v21, kept in `output/image_model_v21_dz4.json`
and `data/`), breaks the lateral statistics (held-out: 2 then 5 of 23
beyond 3 spreads: dark component size, high-frequency power, contrast),
since the slope sets depth width and lateral blur together. The optics
therefore gained `defocus_power` p: a defocused grain has peak density
d0 (s0/s)^p (p = 2, the default and all models up to v21, conserves the
integrated density); p < 2 makes grains fade more slowly in depth at the
same lateral blur (p = 1.4: compact FWHM 6.9-7.0, p = 1.0: 7.1-7.3).
v22 (p = 1.6, other parameters recalibrated,
`output/image_model_v22_dz4.json`) matches the depth width (6.3) and the
number of long lines (z +0.1, `output/linecheck_v22.md`) but has 4 of 23
held-out statistics beyond 3 spreads (dark component size +7.8,
high-frequency power +6.0; `output/realism_v22_dz4.md`). v19 rendered
at a smaller step (dz 3.4 / 3.6, `output/realism_v19_dz3.4.md`,
`..._dz3.6.md`) widens the depth profile to 6.0-6.1 slices with the
lateral statistics intact, but the slice correlations at 2 and 5 slices
become too high (z +5.5 / +4.8 at dz 3.4). No single parameter fixes
the depth width without breaking other statistics, so v19 stays the
default and the ~15 % narrower depth response of isolated grains is a
known limitation (a single-grain depth position from synthetic images
is likely somewhat more precise than in real data). Real views also
have fewer compact isolated grains (~26 % vs ~43 %) and more
depth-extended ones, which points to more nearly perpendicular track
structure (beam) than in the model rather than to the optics alone.

Known gap (found by e07-fullscan on real views, 593f158): v19 renders
tracks as chains of resolved grains, while real E07 tracks are
continuous dark streaks, so a DoG point detector tuned on v19 sets
fails on real data. The v20 grain settings (8x more, fainter grains)
give streaks matching real lines of equal darkness (see the v20 signal
below), but they cannot simply replace v19 for whole synthetic views:
applied to the v19 background (`output/realism_v20full_dz4.md`) 14 of
23 held-out statistics leave 3 spreads and there are 3x too many long
lines (`output/linecheck_v20full.md`); recalibrating the background
with the grain appearance, density, defocus and blur fixed (v23,
`output/image_model_v23_dz4.json`, loss 25 vs 8 for v19) leaves 15 of
23 beyond 3 spreads and too few long lines
(`output/realism_v23_dz4.md`, `output/linecheck_v23.md`), with the fog
weight at its bound and junk blobs 500x denser. That v23 calibration
rendered its patches with the background track grains 8x too dark (the
division of the track grain weights by `track_grain_scale` was missing
in `calibrate.render_patch`, fixed since), so v23 does not settle the
question. v24 (`data/run_v24.sh`, `output/image_model_v24_dz4.json`)
redoes it with the fix: calibration loss 10.8 (start 85, v23 start
3366), 9 of 23 held-out statistics beyond 3 spreads
(`output/realism_v24_dz4.md`: intensity skew -9.6, dark fraction +8.3,
kurtosis -6.1, minimum-projection dark fraction -5.2) and 95 lines per
Mpx against 62 real and 103 for v19 (`output/linecheck_v24.md`), with
12x the beam tracks of v19 and the minimum transmission at its bound,
i.e. faint streak tracks standing in for the dotted texture. The fix
narrows the gap but does not close it. In v19 the grain-chain
tracks also supplied part of the dotted texture of real views, so the
next renderer revision needs separate appearances for track grains and
for fog / junk, and track-appearance targets (transverse profile, depth
response, darkness variation and gaps along tracks, grain overlap)
measured against real tracks of similar darkness, width and dip, not
hit counts. Until then, whole synthetic views (`v19_*`) should not be
used to tune detectors on point / grain appearance; embedded sets with
the v20 signal are the closer stand-in.

### Embedding into real views (`--background`)

Real views make the most faithful background (beam and cosmic tracks,
fog, junk, illumination and optics as recorded); only the signal comes
from the model. For training data, `--bg-split train|eval` draws the
random backgrounds from disjoint subsets of the 2025 views (1 in 5, by a
hash of the view name, is kept for evaluation; the four hand-labelled
views are never used), and `--bg-augment` rotates the background stack
by a random multiple of 90 degrees and mirrors it at random (recorded
as `background_transform` in truth.json). `--bg-exclude d1,d2` drops
the background views already used by the given image datasets and
`--bg-unique` gives every event a different view (a permutation fixed
by `--seed`, so two sets made with the same seed and exclusion list
share their views event by event).

```
./run.py images data/sim/eval_nagara.root --events 0-4 -j 5 \
  --background random --name embed_nagara_dz3.0
```

The Geant4 signal is rendered alone (same grain and optics model) and
its transmission multiplies the slices of a real tohoku-v1 view
(`/home/hayakawa/microscope-image/.../AREA00/IMAGE00_AREA00`, read
only), so fog, beam tracks, junk and noise are real and the candidate
background of the full scan is preserved. The stack size and stage z
follow the real view, `truth.json` records `background_view`, and the
labels cover the signal only. Views used for CNN labels (V00000011,
V00000991, V00001012, V00001339) are never picked.

Pixel scale of embedded signals: the full-scan views are 0.507 um/px
(`render.FULLSCAN_PIXEL_UM`, from the mover encoder, see the full-scan
audit), while the image models up to v24 were fitted to the pixel
statistics of the same views assuming 0.289 um/px. With `--background`
the signal is drawn at 0.507 um/px by default (`--pixel-um` to change;
the model scale is the model JSON's `pixel_um`, default 0.289): the
grain image keeps its calibrated size in pixels and its growth per um
of defocus (`grain_sigma_um` and `defocus_slope` scale by the pixel
ratio), while grains per um of track and the Geant4 geometry stay
physical, so the event is 1/1.754 smaller in pixels than in the v20
sets. Synthetic (non-embedded) views are refused at a scale other than
the model's (fog, mottle and track densities would need a
recalibration). Embedded `image.json` is the real view JSON (stage x /
y / z per slice, `DateTime`, `Stage`, ...) with the slices renamed to
the PNGs (`SourcePath` keeps the original), `AffineP2S` set to the
pixel scale in mm (`SourceAffineP2S` keeps the original) and a
`Synthetic` block: commit, creation time, Geant4 file and event, seed,
model and its pixel scale, pixel scale and its source, grain sigma,
defocus slope, track grain scale, physical dz, Sh, background view and
transform, view centre. `--bg-same-as <dataset>` reuses the background
view of every event of an existing dataset (paired re-rendering).
`data/run_v25.sh` re-renders the v20 embed sets this way as v25
(`v25_embed_{tune,evalA,nagara,evalU}_dz4`, same events, seeds and
views); all efficiencies of the v20 / v19 embed sets were made with the
signal 1.75 times too large in xy.

### Calibration against real views

`./run.py compare --real <view.json> --synth <event dir> -o cmp.png`
computes, for central slices and a central crop: intensity percentiles,
blobs of the darkest 5 % of pixels, connected components after a
full-scan-like preprocessing (Gaussian background subtraction, Otsu),
the radial power spectrum and the correlation of background-subtracted
slices. In real views this correlation stays high over many slices
(about 0.7 at 1-5 slices, 0.33 at 13, 0.05 at 40): the nearly
perpendicular, dense beam tracks appear at almost the same place in
consecutive slices. The calibration therefore matches the correlation
at offsets 1, 2, 5 and 13, which separates beam density / slope /
spread from the defocus blur of the grains.

`./run.py calibrate --views 6 --iterations 150` averages these
statistics over random real views (`output/real_image_stats.json`) and
searches the model parameters (brightness, mottle, residual
transmission, temporal and fixed-pattern noise, grain image width,
defocus blur, grain density, fog density, grain darkness spread) that
reproduce them; the result `output/image_model.json` is used by
`./run.py images` unless `--model none`. Several parameters are moved
at once in the search (e.g. wider grains need weaker defocus blur and
more fog together).

Grain darkness is constrained by the depth of the darkest blobs
relative to their local background (real: median 0.19, 90 % 0.32).
As a check of the signal, `module/synth/profile.py` measures the
transverse profile of tracks on minimum projections: a heavy track of
the real Ibuki image (specials_x20, another scanner) has depth 0.22 and
FWHM 4 px, the simulated Ibuki replay gives 0.17-0.19 / 3-4 px for t
and L5He and 0.36 / 4 px for alpha, while p and pi- (0.03-0.04) are as
faint as real MIP tracks. The tuned model (v3) puts the beam density at
about 1e4 tracks / mm2 nearly perpendicular to the sheets (slope ~0.01),
consistent with the long-range slice correlation.

Image model v14 (calibrated for a physical step of 1.5 um per slice,
superseded; see v19 below) adds to the
model flat tracks nearly in the sheet plane, fine mottle of two depth
correlation lengths (`mottle_z_um`, `mottle_long`), a static fine
texture and an optics / camera blur of the transmitted image (0.6 px);
straight background tracks have a fixed length (1 mm) and flat /
isotropic ones a density per volume, so that the grain density does not
depend on the view size or stack depth. The calibration matches,
besides the statistics above, elongated components, the raw power
spectrum in three bands, the shape of the background-subtracted
intensity distribution, the near-saturated fraction and the minimum
projection; its loss is the mean squared z score in units of the real
view-to-view spread, with patch statistics averaged over three seeds.

Since v16 the calibration also matches the response of point-cloud
methods, which the background statistics do not see: line-like pixels
of the Hessian of the background-subtracted slice (`line_thin`, scale
1.5 px, strong; `line_wide`, 3 px, weak), DoG maxima per Mpx
(`dog_per_mpx`) and their fraction on lines (`dog_on_line`). Real flat
tracks look like smooth continuous lines of varying width with many
isolated grains around, v15 rendered them as beaded, sharp lines with
fewer isolated points (DoG 1.0e4 vs 1.2e4 per Mpx, 0.21 vs 0.17 on
lines). The lower bound of the flat-track grain density (`flat_ion_min`)
is tuned as well. Model v15 (`output/image_model_v15_dz4.json`) is v14
recalibrated at dz 4.0 (held-out: 20 / 23 within 3 spreads,
`output/realism_v15_dz4.md`).

`~/work/.venv/bin/python -m module.linecheck --synth
data/images/<dataset>` applies the oriented long-line detector of
e07-fullscan (`ridge_response` / `line_mask` of
`scripts/eval_pointcloud.py`, imported from ~/work/e07-fullscan, needs
its cv2 / skimage environment) to held-out real views and synthetic
views: centre-line pixels and lines per Mpx, line lengths and DoG
points near lines (an unseen realism check; the commit is written into
the report). v15: twice as many lines as real (z +7.5) and twice the
DoG fraction near lines (`output/linecheck_v15.md`).

Image model v19 (`output/image_model.json`, the default; physical step
4.0 um per slice, now the default `--dz`) is v15 recalibrated with
`--ridge` (run in ~/work/.venv), i.e. with the e07-fullscan line
detector statistics among the targets. On a synthetic set not used for
any choice (`v19_synth_eval_dz4`, seed 6000) all 23 held-out statistics
are within 3 spreads (`output/realism.md`), and the long-line check
improves from z = +4.3 / +7.3 / +5.3 (v15: centre-line pixels, lines,
DoG near lines) to +2.2 / +5.0 / +2.2 (`output/linecheck_v19.md`); the
synthetic views still show more short lines than real ones. v16-v18
(line / DoG targets, fog darkness, denser flat tracks) were not adopted.

Model v19 sets of `data/sim/eval_nagara.root` for the e07-fullscan
point-cloud study (events of different sets do not overlap):
`v19_synth_tune_dz4` (events 0-9, seed 1000, tuning),
`v19_synth_eval_dz4` (30-39, seed 6000, realism), `v19_synth_eval2_dz4`
(40-49, seed 7000, held-out; spent), and the fresh held-out pair
`v19_synth_eval3_dz4` (60-69, seed 9000) and `v19_embed_eval3_dz4`
(60-69, seed 9100, real eval-split backgrounds). Events 60-69 are also
part of `v19_embed_nagara_dz4` (efficiency study), rendered there with
other backgrounds and grains.
`v19_synth_eval4_dz4` (seed 9200) and `v19_embed_eval4_dz4` (seed
9300) use events 103, 105-107, 125, 135, 162, 202, 238, 283 (100-299 are
in no image set), chosen for the most capture / decay charged tracks
shorter than 15 um (4.7 per event vs 3.2 on average): a check of short
heavily ionising tracks, not a random sample (`data/run_eval4.sh`).
v20-signal embed sets for point placement on streak-like signal (model
`output/signal_model_v20.json`, eval-split real backgrounds, as
`v20_embed_nagara_dz4`): `v20_embed_tune_dz4` (events 100-102, 104,
108-113, seed 9400) and `v20_embed_evalA_dz4` (114-123, seed 9500), no
overlap with eval4 (`data/run_v20_embed_sets.sh`).
Union evaluation sets (A + darkness-ranked B', `data/run_evalU.sh`):
100 fresh events (124-227 without the eval4 events), one eval-split
real view per event not used by any earlier image set, seed 9600, the
same views in all three: `v20_embed_evalU_dz4` (primary),
`v19_embed_evalU_dz4` (v19 signal, appearance sensitivity) and
`v20_embed_evalU_dz3.6` (step bracket).

`./run.py validate data/images/<dataset>` compares a synthetic dataset
with 20 real views not used in the calibration (`output/realism.md`).
For v14 all 23 statistics are within 3 spreads of the real views
(largest deviations: slice correlation at 13 slices z = -2.8,
minimum-projection detail z = +2.6, high-frequency power z = +2.5). v14
is v13 refined with `--only` on the grain, blur, flat-track, junk,
texture and fog parameters.
With synthetic images method A of e07-fullscan finds 800-900
candidates per view, as on real views (~770; model v3: ~40). Heavy
signal tracks have depth 0.11-0.22 and width 3-4 px on minimum
projections (real Ibuki heavy track 0.22 / 4 px). The v3_* evaluation
datasets were made with model v3 (`data/image_model_v3.json`).

`./run.py flatfield` stores the median middle slice of 20 real views
(smoothed, normalized to 1 at the center) in `output/flatfield.npy`:
the circular field stop and the vignetting, applied to the brightness
of fully synthetic images.

## Vertex-finding efficiency (`./run.py efficiency`)

```
./run.py efficiency data/images/nagara_dz3.0 candidates.csv \
  --tolerances 6,12,30 --details rows.csv -o eff.png
```

`candidates.csv` holds the merged vertex candidates of a full-scan
method (columns `event` or `view_id`, `vx_px`, `vy_px`, `z_min`/`z_max`
or `z_mean` in stage mm, optional `n_tracks_max`). The matching
specification, agreed with the e07-fullscan analysis:

- Truth: in-view vertices of `truth.json`.
- Distance in the developed emulsion (`--space undeveloped`: z x Sh):
  x, y = pixels x 0.289 um, z = slice difference x `physical_dz_um`.
- Candidate z ranges: `edge` (primary) uses the distance to the nearer
  end of the range, `inclusive` counts the inside of the range as zero;
  point candidates use the plain distance.
- One-to-one greedy matching per tolerance; the optimal assignment is
  computed for comparison; unmatched candidates within the tolerance of
  a truth are reported as duplicates.
- Control: mean over 10 random shifts of 400-1000 px of the truths.
- Full-scan criterion (200 px XY, depth within 30 um of the z range) as
  a loose recovery measure; "LL event" = capture and double-Lambda decay
  vertex both found; rank by `n_tracks_max`.
- `./run.py beamgrains <view.json> ...`: grains per slice along
  perpendicular beam tracks, a step handle independent of the beam
  divergence and defocus (output/dz_comparison.md).
- `./run.py layerdepth <image.json> ...`: physical step from the number
  of slices spanned by whole emulsion layers in deep stacks (450 um / Sh
  developed thickness); independent of the grain density. On the
  200-slice special events it gives 3.6-4.4 um per slice (mean 4.0 um
  for the 3 um stage step, `output/layerdepth.txt`), which excludes the
  1.5 um step.
- `./run.py rankstudy <dataset> <bprime.csv>`: ranking of point
  candidates by multiplicity, local density or image darkness at fixed
  candidates per view (`output/bprime_ranking.md`), with event-level
  binomial uncertainties; ties are averaged in the rank fractions and
  broken at random (fixed seed) at the top-K boundary.
- `./run.py unionstudy <dataset> --a A.csv --b B.csv --a-bg A_bg.csv
  --b-bg B_bg.csv [--top 770]`: union of all method-A candidates and the
  top K B' points by darkness, ungrouped, against A alone on the
  embedded and on the real views; per vertex and LL event the
  efficiencies, the rescued A misses and the gain G = (union - A)
  embedded - (union - A) real with a 95 % paired bootstrap interval.
  `--border-px N` drops B' points within N px of the image edge before
  the darkness ranking (dev set: +1-4 of 100 events in a few cells, no
  cell worse; candidate only, `output/fullscan_union_audit.md`).
  The per-event run record `<name>_events.csv` of the fullscan run must
  list every event (listed events without rows are empty views).
  Note: the darkness slice of a point is (z - z0) / stage_dz_mm with
  float32 stage z, so B' points on exact half slices round by float
  noise; the production merge of e07-fullscan (module/pipeline/union.py,
  fdc74f4) snaps to 1e-6 and rounds half to even, and its top 770
  differs from this one by 4-7 points per view (darkness values equal).
  The frozen evalU scoring keeps the rounding used here.
- `./run.py specialsrank`: the same rankings on the B' branch points of
  the real special events (`output/specials_ranking.md`; at z 3.8 with
  the production placement `output/specials_ranking_dz38.md`, tolerances
  `--tols 200:30,20:30,200:24,20:24`): integer rank,
  number of matching points and XY / z offset of the best one, control
  distribution with positions common to all scores (no match = rank
  fraction 1), at a loose (200 px) and a strict (20 px) XY tolerance.
  The darkness model was checked on IBUKI, so these events are not a
  fully independent test.
- `./run.py specialsveto [--arm name:A.csv:B.csv ...]`: veto check of
  candidate arms on the specials resampled by e07-fullscan to 0.507
  um/px (`results/specials_0507`, clicked vertex within tol_xy_um 30 um
  in XY and 30 um in stage z; union of all A and the darkness top 770
  scaled by image area, 250 per 1167 px view;
  `output/specials_veto_0507.md`): production, zfix and alen each find
  9 of 9 with none lost, but random positions are found 78-83 % of the
  time at this tolerance, so the check only vetoes, it does not rank.
- `./run.py zbias <dataset> <csv> --sim <root>`: offset z_best - z_true
  of the XY-nearest candidate, split by layer / stack position, daughter
  z asymmetry and n_tracks_max.
- `--background-candidates <csv>`: background control with the method
  run on the original real views (lists in `output/background_views_*`).
- `--nearest`: XY distance to the nearest candidate in XY and the edge
  z gap of that candidate, true vs control (separates XY accuracy from
  the depth convention).

`./run.py evalreport` writes the user-facing summary
`output/efficiency_report.md` (section 0: method A at the measured step,
dz 4.0 / 3.6, with v19 and v20 signal and the background-only control;
then the older dz 3.0 / 1.5 comparison with the three depth conventions,
XY accuracy, z_best bias, B' vs A). With the v20 signal (production
cuts, inclusive depth) the capture vertex is found within 6 / 12 um in
27 % / 51 % of the events against 17 % / 33 % for the real views alone,
the LL decay vertex in 34 % / 48 % against 8 % / 36 %; the v19 signal
gave no excess for the capture vertex, so the efficiency depends on
the signal appearance.
B' at dz 4.0 (`./run.py rankstudy`, 100 events): at 770 points per
view the darkness ranking finds, with the v20 signal
(`output/rankstudy_v20_dz4.txt`), the capture vertex within 6 / 12 um
in 9 % / 26 % of the events and the LL decay vertex in 14 % / 26 %
(chance 0-3 %), ahead of multiplicity and of the combined score; with
the v19 signal (`output/rankstudy_v19_dz4.txt`) only 5 % / 10 % for
the capture vertex and chance for the LL decay. `--background-candidates
<csv>` adds the background-only control (B' on the real views before
embedding, scored and cut the same way, darkness from the real view):
for v20 it equals the shifted-truth level (darkness top 770: 0 % / 2 %
capture, 0 % / 1 % LL decay; `output/rankstudy_v20_dz4_bgctrl.txt`), so
the darkness-ranked B' gains about 24 points at 12 um over the real
views alone, against about 18 for method A.
On the special events re-run at z 3.8 (production placement) the
darkness still puts a branch point within 6 um XY of the clicked
vertex into the top 770 in 7 / 9 events (combined 9 -> 7, multiplicity
6). The union of A and the darkness top 770 (`./run.py unionstudy`,
development set `v20_embed_nagara_dz4`, `output/unionstudy_v20_dz4.txt`)
finds the capture vertex within 12 um (inclusive) in 71 % of the events
against 51 % for A alone (real views 34 % / 33 %): G = +19 % [+12, +27];
the LL event (both vertices) 54 % against 23 %, G = +31 %. The
darkness-ranked B' was adopted as a complement to A; the frozen gate
(lower 95 % bound of G for the capture vertex at 12 um > 0) was
evaluated once on `v20_embed_evalU_dz4` (fullscan P0 at z 3.8,
`output/unionstudy_evalU_v20_dz4.txt`) and passed: capture within 12 um
inclusive 72 % for the union against 61 % for A (real views 35 % /
33 %), G = +9 % [+3, +15], 11 A misses rescued and none lost; LL event
52 % against 36 %, G = +13 % [+6, +21]. The gain is about half the
development value (A alone found more here). The sensitivity sets
keep the lower bound above zero: with the v19 signal appearance
(`output/unionstudy_evalU_dz4_v19.txt`) union 48 % against A 40 %,
G = +6 % [+2, +11] (LL event +8 % [+3, +14]); at a 3.6 um step
(`output/unionstudy_evalU_dz3.6_v20.txt`) union 67 % against 55 %,
G = +9 % [+2, +16] (LL event +21 % [+12, +31]). No A find is lost in
either set.
At the full-scan pixel (v25 = v20 signal at 0.507 um/px, same events,
seeds and background views, production candidates, development set
`v25_embed_nagara_dz4`, `output/unionstudy_v25_dz4.txt`) the union
again finds the capture vertex within 12 um (inclusive) in 71 % of the
events, but the split changes: A alone 40 % (real views 16 %; the 12 um
tolerance is now 24 px instead of 42, so the chance level halves) and
the darkness top 770 alone 54 % (v20: 26 %), the compact signal being
darker per pixel; G = +31 % [+23, +41], 31 A misses rescued, none lost;
LL event 59 % against 9 %, G = +50 % [+40, +59]. The frozen gate
(rule and threshold unchanged) evaluated once on `v25_embed_evalU_dz4`
(same events and views as the v20 evalU, real-view candidates of the
v20 evalU run, `output/unionstudy_evalU_v25_dz4.txt`) passes: capture
within 12 um inclusive 69 % for the union against 38 % for A (real
views 11 % / 11 %), B' alone 45 %, G = +31 % [+22, +40], 31 A misses
rescued and none lost; LL event 50 % against 6 %, G = +44 % [+34, +54].
The v19 / v20 evalU numbers above are superseded (signal 1.75 times too
large in xy).
`./run.py unionstudy ... --per-event FILE` writes the found flags per
event and cell; `./run.py armcompare base.csv arm.csv ...` compares
candidate variants (arms, e.g. a corrected B' z scale or a shorter
method-A minimum length) with the production candidates on the same
events (paired bootstrap; embedded views only) and applies the decision
rule fixed with the fullscan session beforehand: union capture at 12 um
paired difference >= 0 with a lower 95 % bound > -5 %, and neither the
B'-only rescues nor the LL-event capture fall. A fresh frozen gate set,
`v25_embed_evalV_dz4` (100 new Geant4 events, `data/sim/
evalV_nagara.root`, seed 31; image seed 9700; eval-split real views
used by no other dataset; `data/run_evalV.sh`), is kept unopened until
an arm is fixed.

Review ranking (`./run.py candrank`, run in ~/work/.venv): the full scan
can only review a few candidates per view (5,000 on the plate, 2.5-4 per
view), so every method-A candidate and every B' point of a view (about
770 + 30,000) is put in one pool and ranked; the capture vertex counts
as found at budget K when one of the top K lies within the tolerance.
Rankers: random, darkness, A by n_tracks_max, A and B' interleaved, and
learned (logistic regression, gradient-boosted trees) on the fullscan
feature table (`<dataset>_features.parquet`, key event / source /
cand_id), out of fold with folds grouped by background view; edge_px
(synthetic capture points stay 100 px from the edge), the slice and
dark_rank_view (with darkness it encodes the number of B' points of the
view, which differs between two runs of the same pixels) are
excluded. On `v25_embed_nagara_dz4` (`output/candrank_v25_nagara.md`;
27 of 100 events have no candidate within 6 um at all) capture within
6 um at K = 1 / 2 / 4 / 8: darkness 0 / 1 / 2 / 3 %, logistic 5 / 6 /
10 / 13 % (paired against darkness +8 % [+3, +14] at K = 4), boosted
trees no better than darkness; at K = 1540 interleaved 57 % against
logistic 52 %. With a budget of a few per view only about a tenth of
the captures would be reviewed. Leak check (`./run.py candleak`,
`output/candleak_v25_nagara.md`): an adversarial classifier on embedded
against real candidates of the same views (not near a truth vertex)
reaches AUC 0.516 beyond 200 um from the capture point, where the
pixels are identical (0.638 with dark_rank_view), and 0.630 within
6-50 um, where the rendered tracks change the image (A mean_intens
0.71 alone). Real stars in the real views still count as negatives.
With `--extra` (more datasets in the pool) on nagara + tune (110
events, `output/candrank_v25_nagara_tune.md`) logistic against darkness
at K = 8 is +10 % [+5, +16] at 6 um and +13 % [+5, +20] at 12 um
(capture 6 um K = 1 / 2 / 4 / 8: 3 / 5 / 8 / 13 %); `--holdout` fits on
the pool and scores another set, on evalA
(`output/candrank_v25_evalA_holdout.md`) only 10 events, too few to
judge.
First arm (`output/arms/armcompare_alen.txt`): method-A minimum length
29 px passes the rule on the dev set, union capture 12 um 71 -> 77 %,
+6 % [+0, +13], all from A, with 8 % more A candidates per view (833
against 773), and no gain at 6 um. The B' detector z scale fixed to
3.8 / 0.507 (zfix) is rejected: union capture 12 um 71 -> 64 %, -7 % [-16, +2],
B' alone -9 %, rescues 31 -> 24, LL event -13 % [-23, -3]; zfix B'
with alen A (both) is rejected too (+3 % [-6, +13], LL event -11 %).
alen passed that rule only on the embedded views: on the real views
alen A also finds more chance matches (capture 12 um 16 -> 21 %, real
alen views `v25_embed_nagara_dz4_real_alen_*`), so the rule got a
chance-subtracted criterion (per event (embedded - real) union, arm
minus base, >= 0 with a lower bound > -5 %), added on the dev set before
evalV was opened. With it alen is rejected as well (+1 % [-8, +11];
`output/arms/armcompare_alen_realalen.txt`); no arm is adopted, the
production candidates stay, and evalV stays unopened.
zfix does not just prune B': 18 % fewer points, only 46 % of them
have a production point within 2 px, and matched pairs differ in z by
-32 to +42 um (5-95 %), i.e. the polylines are re-shaped (e07-fullscan
check).
Chance-subtracted ranking (`./run.py candchance`, real views of the
same events with their own features; `output/candchance_v25_nagara.md`):
at K <= 16 the real views give no chance match, so G equals the
embedded rate; logistic - darkness at capture 6 um is +5 / +5 / +9 /
+10 / +8 % at K = 1 / 2 / 4 / 8 / 16 (K x 2,025 views per plate before
cross-view dedup). The gain rests on mean_intens of method A (largest
coefficient, and the feature most shifted by the rendered signal in the
leak check): without it (`--drop mean_intens`,
`output/candchance_v25_nagara_no_mean_intens.md`) logistic is within
+3 % of darkness. A candidates within 6 um of an embedded capture sit
at the 95th percentile of mean_intens in their view (30 um: 89th),
those matching the clicked vertex of the real specials at 0.507 near
the 50th, so the rendered signal tracks may be darker than real ones
and the mean_intens gain may not carry over. Frozen models for scoring
the full scan (`./run.py candscore fit / apply`, JSON with columns,
transforms, standardisation, coefficients):
`output/models/review_logistic_v25.json` and
`output/models/review_logistic_v25_no_mean_intens.json` (nagara +
tune). Darkness at the true vertex
(`output/vertex_darkness_0507.md`): embedded captures median 18.6 gray
levels (98.8th percentile of the B' points of the view) against 13.2
(94.6th) at the clicked vertices of the specials, consistent with
rendered vertices ~1.4 times too dark but not conclusive (click offset
of 30-60 px, another scanner). Against 70 real full-scan vertices judged
by eye (v6 crops, `data/union_audit/vtxdark_real.py`, darkness maximised
within 20 px and +-3 slices, percentile against 200 random positions of
the view; `output/vertex_darkness_real_v6.txt`): real median 22.1 (94th
percentile), embedded v25 27.7 (99.5th), although the real ones are
A-selected nuclear stars. `--track-weight` scales the darkness of the
signal track grains; on nagara events 0-29 (paired with v25,
`output/vertex_darkness_scan_v26w.txt`) weight 1 / 0.75 / 0.57 gives
28.5 / 23.0 / 20.7 (99.8 / 98.2 / 95.8th percentile). 0.57 = 0.289 /
0.507 keeps the track darkness per pixel of length of the 0.289
calibration (at 0.507 a track has 1.75 times more grains per pixel) and
matches the real vertices; the v26 sets (`data/run_v26.sh`) use it.
v26 dev results (`data/score_v26_nagara.sh`, fixed beforehand): the
realism gate passes (`output/candleak_v26_nagara.md`, adversary AUC
near 0.550 against 0.630 on v25, mean_intens alone 0.559 against
0.71). Union capture within 12 um 47 % (real views 16 %) against 71 %
on v25; G of the union over A +17 % [+10, +24] at 12 um and +8 %
[+3, +14] at 6 um (`output/unionstudy_v26_dz4.txt`), so B' still adds.
Ranking (`output/candrank_v26_nagara.md`, `output/candchance_v26_*`):
at the realistic darkness the capture point sits near the 96th
percentile of the view, so every ranker finds 0-4 % within the top 16
of a view; darkness 14 % and A tracks 31 % at K = 256, union 47 % at
K = 1540. The v25 gain of logistic over darkness is gone (K = 16: -3 %
[-7, +0], with or without mean_intens), i.e. it came from the too-dark
rendering. Real crop labels (round 2) remain the arbiter of precision.
The candidate features hardly separate the capture point within a view
(median within-view percentile of the candidates within 12 um: A
n_tracks_max 0.72, B' darkness 0.76). Blobs (`./run.py blobfeat`,
`data/union_audit/blobana.py`, `output/blob/veto_v26_nagara.txt`):
half-width of the dark component touching a candidate after a wide
background subtraction; capture points have at most 5 px (99th
percentile 4.8-5.0), while 82 % of the real darkness top 16 per view
(61 % of the top 64) are thicker than 5 px, the large blobs seen in
the round-2 crops. Vetoing thickness > 5 px removes 8 % of the real
union at no capture loss and lifts darkness at K = 16 / 64 / 256 from
4 / 8 / 14 % to 7 / 10 / 18 % (12 um). On the whole real scan
(e07-fullscan `results/fullscan_union/blob.parquet`) real nuclear stars
can have thick centres: 8 px is the smallest cut that keeps the eye-good
stars in every top 16, so blob_thick_px > 8 px is the shared working
blob flag, used for stratification and not as a hard cut (no capture
loss in v26 either).
Two-view embedding (`./run.py twoview`, `module/synth/twoview.py`,
`data/run_twoview_pilot.sh`): one event into a real view A and its
VX + 1 neighbour B, with the offset measured on the real images (XY by
phase correlation, slice offset by overlap correlation; pair.json
convention B(col, row, k + dk) = A(col + dx, row + dy, k)), the same
signal grains and weights in both, the vertex in the overlap and in
both stacks. It tests cross-view presence of a capture point, which the
single-view sets cannot; a test pair gave dx -985, dy 2, dk -2 px and a
signal correlation of 0.999 between the two views.
Training crops for a crop classifier (`./run.py crops`,
`module/synth/crops.py`, `data/run_crops_train.sh`): only a 192 px x
31-slice patch (97 um, +-15 slices) around the vertex is rendered, in
a real view A and its VX + 1 neighbour B (same grains and pair offset
as twoview), about 6 s and 3.5 MB per sample. Events come from a new
training simulation, `data/sim/train_nagara.root` (1500 Nagara-channel
events, seed 51, disjoint from eval_nagara and evalV). Backgrounds are
pairs with both views in the training split, excluding the labelling
list and every view used by any image dataset (1030 usable pairs); four
events per pair at distinct places. The patch centre is jittered by up
to 24 px and the slice window by 3 slices. Each sample stores the
embedded and the real (background twin) patch of both views, the label
class per pixel, the patch origins in the full views and the truth in
patch coordinates. `crops_v26_train`: 2996 samples (each event twice)
on 749 pairs (one pair rejected by the overlap guard), track weight
0.57.
Hard negatives (`./run.py hardneg`, `module/hardneg.py`, `./run.py
crops --negative`, `data/run_crops_hardneg.sh`) keep a classifier from
taking any rendered track as a capture: gun events with one primary
and no capture. `hardneg_through` (1200 events, seed 63): p (300-1500
MeV/c) or pi+- (100-1000 MeV/c) passing within 10 um of a reference
point in a thick emulsion layer, started 150 um before it.
`hardneg_stop` (1400 events, seed 64): p, d, t or 4He (50/15/10/25%)
with a log-uniform residual range of 30-1500 um aimed to end near the
reference point (kinetic energy from the range-energy relation of the
single-track simulations, hydrogen isotopes scaled from the proton).
The patch anchor is the actual end of a stopping primary, else the
reference point; events with a charged non-electron secondary (star,
kink) starting within 120 um of the anchor are skipped (1199 / 1200
and 1398 / 1400 clean). All track pixels get class 3 and the json
has a `negative` record (kind, species, energy, range, anchor).
`crops_v26_hardneg`: samples 0-999 through, 1000-1999 stop, same
backgrounds and exclusions as `crops_v26_train`. Samples 1760 and 1863
are empty (a stop-file primary that never reached the reference point;
a later pass-distance check, PASS_MAX_UM 40 um, now skips such events).
The first crop classifier (e07-fullscan 4e53738) reached net 0.24-0.25
at K = 1 on the sim eval but gave no gain on the real specials, so the
rendered content must not tell captures apart by "several rendered
tracks" alone and the signal appearance is randomised:
`./run.py crops --randomise` draws per sample (into the json) factors
on track weight (0.6-1.6), grain sigma (0.8-1.3), defocus slope
(0.85-1.3), image blur (0.6-1.6) and minimum transmission (0.5-2),
defocus power 1.4-2.0 (the real depth FWHM is ~20 % wider than v20)
and grain spread 0.25-0.5; the real background is untouched. More
negative kinds: `hardneg --kind cross` (2-3 through tracks crossing
within 5 um in XY at depths within +-30 um, every pair of lines >= 10
um apart in 3D; 1100 / 1100 clean) and `--kind star` (stopping pi-
whose capture at rest gives >= 1 charged prong; 1194 / 1800), and
`crops --outside` (Nagara captures anchored on a capture or decay
track 60-90 um in XY from the vertex, no track start within 40 um of
the anchor; the capture position is in the json).
`data/run_crops_dr.sh`: `crops_v26dr_train` (3000 samples, seed 5200);
`data/run_crops_dr_hardneg.sh`: `crops_v26dr_hardneg` (1000 each of
through, stop, cross, star, outside; 4988 samples after three pairs
rejected by the overlap guard).
Classifier v6 (DR captures + all DR negatives, e07-fullscan 4792b78)
ranked real stars below chance. The simulated captures had no incoming
Xi- (emulsim starts at the capture at rest), while every pi- star
negative has its incoming pi-, so "a star with an incoming stopping
track" marked negatives, which real stars and the specials all have.
The gun now knows Xi- (`g4/src/SpeciesTable.cc`, G4XiMinus), and
`./run.py hardneg --kind xi` (`xi_incoming`, 2000 events, seed 67)
shoots Xi- with a polar angle to the beam axis (+z) uniform in cos up
to 40 deg and a log-uniform residual range of 300-3000 um; 1567 stop
and are captured at rest with a total range >= 300 um (median 865
um). `./run.py crops --incoming data/sim/xi_incoming.root` adds one of
them to each capture, translated so that it ends at the vertex (its own
capture products dropped; grains follow its dE/dx, class 1, truth
track `incoming`). `data/run_crops_dr2.sh`: `crops_v26dr2_train` (3000
samples, seed 5300, randomised as `crops_v26dr_train`; 2996 written,
one pair rejected, all with an incoming Xi-; 11 GB).
The v9 crop CNN trained on these still ranked real stars below chance,
and the target became any physical vertex (alpha and pi- stars,
spallation, Xi captures) against junk blobs and fake crossings.
`data/run_crops_v27.sh` renders one 51-slice (`--slices 51`; real views
have 56), randomised set per kind under `crops_v27/<kind>`, each with
its own index.csv (column `kind`) and json fields `kind` and `label`
(positive / negative), plus a `positive` or `negative` record.
Positives: `prong3`, `kink`, `prong2` (1000 each; `./run.py hardneg
--kind inel`: p 300-1500 MeV/c and pi+- 200-1000 MeV/c started in the
emulsion, 3 x 20000 events, about 7 % interacting inelastically in the
emulsion; `./run.py crops --interaction`, the primary is the incoming
track, kinks turned >= 15 deg), `capture` (3000, with the incoming
Xi-), `star` (1000, pi- stars, classes not relabelled) and `pidecay`
(500, stopping pi+ -> mu+). Negatives: `layer` (1000; `--kind layer`:
two through tracks crossing within 2 um in XY, 5-30 um apart in depth
at the crossing, projected angle >= 20 deg), `cross`, `through`, `stop`
and `outside` (1000 each). Written: prong3, kink, prong2, layer,
outside 1000; capture 2992; cross, through, star 996; stop 992;
pidecay 496 (two pairs rejected in places; 69 GB). Near the stack ends the vertex lies off the
window centre (the window is clipped to the stack).
Real-star ranking on the owner pool (e07-fullscan b50d497,
`recall_curve.txt`, 70 eye-good stars, 12 um): top 16 per view
logistic 0.51, without mean_intens 0.41, darkness 0.34, n_tracks_max
0.34, random 0.11; logistic - darkness +17 [+4, +29] points. This is
the opposite of v26 captures (no gain over darkness): nuclear stars
are a larger, A-selected population, so the round-2 labels decide.
Without blobs (thickness <= 5 px) the cross-view reappearance of the
darkness top 16 falls from 0.47 to 0.21 (6 um), so most of it was
blobs.
Two-view pilot (`./run.py crossview`, 30 events,
`output/crossview_twoview_v26_nagara30_dz{15,30}.md`): the capture is
found in the union of A 63 % and of B 67 % (real 27 / 20 %), in both
40 % (13 %), at 12 um. Of the union candidates of A within 12 um of the
capture, 71-73 % have a B candidate within 12 um / 15 um depth (81-87 %
at 30 um), against 40-49 % (52-60 %) of the other candidates, the same
on embedded and real views. Cross-view presence is thus a weak
discriminant (likelihood ratio about 1.5-1.8): ranking the present
candidates first lifts darkness at K = 64 from 7 to 17-20 % (12 um),
not resolved on 30 events. With 80 more events (`twoview_v26_nagara80`,
110 pooled: `output/crossview_twoview_v26_nagara{80,110}_dz{15,30}.md`)
the picture holds: on 110 events the capture is in the union of A 62 %
and of B 66 % (real 24 / 17 %), in both 46 % (9 %); capture candidates
of A are present in B at 70-83 % (83-88 % at 30 um) against 40-50 %
(52-61 %) of the others; present first lifts K = 64 from 6 to 15 % and
K = 256 from 20 to 29-30 % (12 um, chance 0-3 %), while K = 16 stays at
3-5 %.
The twoview oracle with these presence columns (e07-fullscan 2425e69,
220 views, GroupKFold by view_a) agrees: net capture at 12 um (ceiling
+44 %) at K = 16 / 64 / 256 / 1024 is darkness 1 / 6 / 19 / 38 %,
present first (30 um, then darkness) 5 / 15 / 30 / 42 %, oracle HGB
6 / 15 / 35 / 43 %. The learned oracle adds only 2-5 % beyond present
first at K = 256, so present first is the default ordering for a review
of about 256 candidates per view (75-80 % of the ceiling, about 1.5x
darkness); a few per view stays out of reach. Only the VX+1 neighbour
is used here; in the scan the VX-1 and VY neighbours also overlap.
Two capture definitions are in use. unionstudy (eff.evaluate) matches
truth vertices to candidates one to one, so a candidate near the
capture can go to a decay vertex a few um away; candrank, crossview and
blobana count any candidate within the tolerance, which is what a 50 um
review crop sees. On v26 nagara: 47 % one to one, 57 % any candidate
(real 24 %) at 12 um; all 10 differing events have another vertex
2-11 um from the capture. The chance-subtracted ceiling of the union
(any candidate) is +33 % at 12 um and +26 % at 6 um (two-view A: +36 /
+27 %). Per-candidate labels for learned rankers:
`data/union_audit/simlabels.py` (output/simlabels/). For the two-view
sets it adds the crossview presence per candidate (in_pool,
in_overlap, d_other_um, present_dz15 / 30, from the shared
`crossview.other_view`, both directions) and the background view pair
(view_a, view_b) for grouped cross-validation.
Ceiling breakdown (`data/union_audit/ceiling.py`,
`output/ceiling_v26_nagara.md`; v26 dz4 plus the two-view A and B sets,
320 set-events on 110 truth events, any candidate within 12 um): the
missing captures are mostly cut, not undetected. A alone finds 50 %
(real 22 %); adding the top N B' points by darkness gives net +40 / +47
/ +57 / +59 % at N = 770 / 2000 / 5000 / 10000. Method A has a depth
hole: it finds 2 % of the captures in the top 10 % of the stack (real
also 2 %, so it has almost no candidates there) against about 60 % in
mid-stack, while B' top 5000 still finds 64 % of them. That decile is
a dense surface layer in every real view: real B' points per slice are
about 5x the mid-stack plateau down to slice 4-6 (110 two-view A
views), then dip below it. The sim draws the capture uniformly in the
stack, so whether captures belong there depends on whether those
slices are emulsion; without them (276 set-events) the net ceiling is
+43 / +50 / +56 % at N = 770 / 2000 / 5000, hardly changed. Captures whose
longest prong is flat (dip < 30 deg) are found less (A 42 %, B' top 770
22 %) than steep ones (> 60 deg: 61 / 62 %). Prong counts barely vary
(the channel is fixed). Per truth event on three backgrounds: found in
none 13 %, in all 37 %, mixed 50 % (independent: 6 / 24 / 70 %), so the
background matters more than the topology.
An oracle trained on sim truth (e07-fullscan 59d6621) does not beat
darkness on v26 (far AUC 0.50, no leak): the candidate features do not
single out sim captures. The real special events (known hypernuclear
events, `./run.py specialsreview`, `output/specials_review_tol{15,30}
.md`, all A and B' candidates of each crop, rank scaled to a 2048 px
view, p against 200 shifted controls) rank much higher: at 15 um,
within the top 16 / 64 / 256 per view darkness 1 / 3 / 5 of 9,
n_tracks_max 2 / 3 / 7, logistic 0 / 1 / 5, against v26 captures 4 /
8 / 14 % (darkness) and 0 / 5 / 25 % (n_tracks). The specials are
famous, clear, centred events from another scan, so they are biased
towards visible; still, the sim captures may be fainter or plainer than
real ones, and the ranking verdict from the sim alone is a lower bound.
The crops hold fewer candidates than a view of the same area (2-12 k
against ~31 k), so the area scaling is optimistic; scaled by the
candidate count instead (rank x 31 k / crop count) darkness gives 1 /
2 / 3 and n_tracks_max 0 / 2 / 6 of 9 within 16 / 64 / 256. The
feature percentiles (e07-fullscan 5108d08, `special_realism.txt`)
place the specials slightly above the sim captures (n_tracks_max 0.86
against 0.76, darkness 0.97 against 0.96; Mann-Whitney p 0.11-0.34):
the sim is at most mildly under-rendered, and a budget of a few
candidates per view stays out of reach on both.
Real-data recall (e07-fullscan `scripts/star_recall.py`,
`results/fullscan_union/star_recall.txt`): the 70 eye-good stars found
again in 166 overlapping neighbour views; at 12 um A 0.75, B' 0.61,
union 0.88 (40 um shifted control 0.12 / 0.07 / 0.18), at 6 um 0.38 /
0.39 / 0.61 (0.04 / 0.01 / 0.05), so B' adds recall on real stars too.
Best rank of a match within the top 16 of the neighbour view at 12 um:
logistic 0.28, logistic without mean_intens 0.21, darkness 0.06. The
stars were selected by v6 method A (angle_spread x n_slices), which
favours A and the A features of both models; correlated trials.
Ranker precision on real sites comes from a blind crop labelling
(`output/labels/protocol_round2.md`, fixed before the crops exist):
300 crops of 50 um with their z stack drawn from the discordant top
5000 sites of darkness, logistic and logistic without mean_intens, a
random floor and 30 repeats, graded 0-3 (3 = Xi-like), compared by the
McNemar test on the discordant sites. Views used as an embedding
background in any set and the CNN views are excluded
(`output/labels/excluded_background_views.txt`).
The production union over all 2,025 full-scan views was audited
read-only (`output/fullscan_union_audit.md`): neighbouring views overlap
by 52 % per axis at a fixed step of 987.5 px (0.5 mm of encoder travel), method A candidates
reproduce weakly between two images of the same place (15 % within
10 px against 5 % by chance; B' 43 % against 3 %), so plate-level
efficiency needs a cross-view merge at matched global candidate
density; and 12 % of the B' points pile up within 10 px of the image
border, a candidate border margin to tune on a dev set.
The full-scan pixel scale, from the mover encoder (independent of the
camera): the encoder readbacks of neighbouring views (`all.txt`, JSON
`x` / `y`) and the phase-correlation image shift agree pair by pair,
including off-nominal steps (0.488 -> 963.9 px, 0.494 -> 973 px, 0.509
-> 1002.0 px, 0.500 -> 984-987 px), giving 0.507 um/px for an encoder
in mm (z: 3 um slices, 147 um surface distance), 1.75 times the RIKEN
0.289 um/px (`data/union_audit/encshift.py`, `output/
fullscan_union_audit.md`, section 5). Every um-based number here for
full-scan views before the v25 sets assumes 0.289 um/px.

`./run.py report [--pattern 'v3_*']` evaluates every candidate file
`<dataset>_<method>_<cuts>.csv` of the e07-fullscan analysis
(`~/work/e07-fullscan/results/sim_eval`) and writes
`output/efficiency_report.md`: efficiency (chance level) of the capture
vertex, the double-Lambda decay vertex and the LL event per tolerance,
duplicates and candidates per event. With real backgrounds (about 800
method-A candidates per view, z ranges of ~50 slices) the chance level
at 30 um reaches 50-90 %, so only the tight tolerances are meaningful.
