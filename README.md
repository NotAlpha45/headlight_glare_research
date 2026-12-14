# Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction

Code and manuscript for **Low-Cost Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction: A Photometry-Based Glare Model, a Calgary Simulation Study, and a Staged Experimental Protocol** (M. M. Hoque, Department of Electrical and Software Engineering, University of Calgary; draft, December 2026).

Vehicle load pitches headlamps upward and raises glare for oncoming drivers. "Stop-referenced" levelling uses one accelerometer and attributes tilt changes at standstill to load. The principle is established prior art. This project studies when it works and when it fails:

1. a **glare model** that maps vertical aim error to a change in de Boer rating, using measured photometry of 64 low-beam lamps from ten vehicle models;
2. a **simulation study** of levelling strategies on a 12 km Calgary-style route and 60 randomised drives: 7-DOF full-car dynamics (heave, pitch, roll) for a compact sedan and a van, partly correlated ISO 8608 roughness in both wheel tracks, curves, one-wheel potholes, load changes, undetected creep, standstill disturbances, winter temperature swings and error accumulation over weeks;
3. a **low-cost design** with wheel-tick motion gating and a door-triggered reference;
4. a **staged experimental protocol** (bench, vehicle load cases, on-road photometry, human-factors rating).

> **Simulation only.** All levelling results are model outputs under stated assumptions. The model has not been validated against a vehicle, and no vehicle or human-subject data have been collected.

## Repository layout

```
.
├── Headlight_Glare_IEEE.tex / .pdf   # manuscript (IEEEtran)
├── refs.bib                          # bibliography
├── figs/                             # figures used by the manuscript (PDF + PNG)
├── sim/
│   ├── levelling_sim.py              # simulation module: strategies, experiments and figures
│   ├── fullcar.py                    # 7-DOF full car, published parameter sets, road and lamp geometry
│   ├── halfcar_reference.py          # former half-car, used by the regression test only
│   ├── levelling_sim.ipynb           # notebook that runs the module and shows the results
│   ├── data/low_beam_photometry.csv  # photometry transcribed from NHTSA FMVSS 108 test reports
│   └── results/                      # results.json is generated (git-ignored); results_halfcar.json: earlier half-car results
├── tests/test_fullcar.py             # regression against the half-car, geometry and sensor checks
├── pyproject.toml / uv.lock          # uv-managed environment
└── README.md
```

## Setup

The environment is managed with [uv](https://docs.astral.sh/uv/) and uses Python 3.12.

```bash
uv sync            # creates .venv with numpy, scipy, matplotlib, pandas + Jupyter
```

## Running the simulation

```bash
uv run python sim/levelling_sim.py                                                        # script
uv run jupyter nbconvert --to notebook --execute --inplace sim/levelling_sim.ipynb        # notebook, headless
uv run jupyter lab sim/levelling_sim.ipynb                                                # notebook, interactive
uv run python -m unittest discover tests                                                  # tests
```

A full run takes about 7 minutes with 8 worker processes on a 6-core, 12-thread laptop CPU (Intel Core i5-11400H). It writes `sim/results/results.json` and regenerates the nine data figures in `figs/`.

## Headline results

Levelling error of the worse lamp at an oncoming eye 50 m ahead, ISO 8608 class C. P95 is the 95th percentile of absolute error over driving time. The sedan is a BMW 320i and the van a VW Vanagon, the two complete published parameter sets used. Scripted drive: sedan, centred loads.

| Strategy | Randomised, sedan, P95 (95% CI) | Randomised, van, P95 (95% CI) | Scripted drive, P95 | Scripted drive, P95 before in-motion load change |
|---|---|---|---|---|
| None | 2.80° (2.66–2.95) | 1.59° (1.51–1.71) | 3.55° | 3.55° |
| SR naive | 1.62° (1.39–1.80) | 1.56° (1.35–1.71) | 3.04° | 2.64° |
| SR gated | 0.72° (0.63–0.88) | 0.53° (0.48–0.61) | 0.79° | 0.55° |
| SR gated + EOL calibration | 0.69° (0.59–0.87) | 0.51° (0.46–0.61) | 0.69° | 0.35° |
| SR gated + EOL + door logic (imperfect door signal) | 0.60° (0.54–0.64) | 0.46° (0.44–0.50) | 0.64° | 0.31° |
| Rear axle-height sensor, trunk calibration | – | – | 0.34° | 0.30° |
| Front + rear axle-height sensors | – | – | 0.46° | 0.46° |

SR = stop-referenced; EOL = end-of-line sensitivity calibration. The door signal opens U(−1, 5) s before each load change, misses 5 % of them and opens falsely at half the other stops (assumed); with an ideal signal the scripted values are 0.60° and 0.25°. Corrections are quantised to 0.05°, so differences below that are ties; the Monte Carlo standard error of the scripted P95 values is about 0.02°. Paired over the randomised drives, door logic lowers P95 by 0.09° (95 % interval 0.01–0.27°, sedan) and 0.05° (0.01–0.14°, van); calibration by only 0.03° and 0.02°. If false door openings are what cause the standstill attitude shifts, door logic gives no benefit on the scripted drive but still helps on the randomised drives (sedan 0.66° → 0.58°).

- **No accelerometer variant meets the ±0.25° target over whole drives.** With centred loads, well-calibrated axle-height sensors do better, so the case for the accelerometer is then cost and retrofit, not accuracy. With loads on one side, sensors on the other side of the sedan do worse (0.64–0.71° against 0.60°).
- A naive implementation is worse than no levelling in 26% (sedan) and 58% (van) of the 31 drives with an undetected creep (95% Wilson intervals 14–43% and 41–74%). Without a creep it is much better than none (P95 0.71° against 2.76° on the sedan).
- Body roll matters little on straight roads (about 0.1° at 50 m) but adds up to 0.6° in a 0.14 g curve (0.5° with a raised roll axis), which pitch levelling cannot correct. Both lamps see the same roll error. A three-axis tilt estimate gives the same levelling accuracy as a two-axis one.
- Main failure modes: load changes within about 2 s of stopping, late, missing or false door signals, load changes in motion, attitude scatter at standstill, and error accumulation over days. Stop-only updating needs an absolute in-motion correction.
- Aim error costs little discomfort until the oncoming eye crosses the cutoff. At 50 m the median loss is 0.07–0.28 de Boer points at 0.25° (halogen 0.07–0.14, LED 0.17–0.28: the two lamp types sit at opposite ends) and about 1.2–1.5 points at 1°, depending on whether the beam near the eye is described by all five test points or only the three at the eye's azimuth. There is no single "points per degree" value.
- Crest curves at minimum design K can displace an oncoming eye toward the beam by *up to* 1.0–2.7° for a few seconds. These are upper bounds from design standards, not measurements of Calgary streets.

## Where results appear in the paper

| Content | Paper |
|---|---|
| Glare model and photometry | §III, Table III, Fig. 1 |
| Estimator and patent comparison | §IV-C, Algorithm 1, Table V |
| Vehicle model, route, disturbances, strategies, aim error at the eye | §V-A to V-C, Table VII, Fig. 3 |
| Randomised drives | §V-D, Table VIII |
| Scripted drive, baselines, ablations, one-sided loads | §V-E, Tables IX and X, Figs. 4–6 |
| Roll, lamps, two-axis and three-axis tilt | §V-F, Figs. 7–8 |
| Failure modes, door-signal sensitivity | §V-G, Fig. 9, Table XI |
| Winter temperature swings | §V-H |
| Vertical curves | §V-I, Table XII, Fig. 10 |
| Translation to glare; ADB mask shift | §V-J; §VI |

## Photometry data

`sim/data/low_beam_photometry.csv` holds intensities at five FMVSS 108 test points, as measured before re-aim. Each row names the NHTSA report and PDF page it came from. The values were extracted by script; the first sample of each of the ten models was checked against its page image. Check other rows against their reports before reusing them. The 1.0U and 0.5U columns are line maxima from 1.5°L leftward; the reports give their location (1.5–2.2°L for eight of ten models in the first sample; 4.4°L for the Leaf's 1.0U, 9.1°L and 9.9°L for the Impreza). The sample is not weighted by sales and contains two LED models and one HID model.

## Reproducibility

Every random draw uses a fixed seed. Exact dependency versions are pinned in `uv.lock`.

## Building the manuscript

```bash
pdflatex Headlight_Glare_IEEE && bibtex Headlight_Glare_IEEE && pdflatex Headlight_Glare_IEEE && pdflatex Headlight_Glare_IEEE
```

## Limitations

The model is a linear, small-angle full car without tyre enveloping, with quasi-static cornering, and loads act as external forces. The two parameter sets describe older vehicles and come from a secondary source (CommonRoad, after DOT HS 807 956); no complete set was found for a current mid-size car or SUV. The sedan pitches 2.4° under 250 kg in the trunk, more than is typical. Standstill disturbances, anti-pitch fraction, lamp, sensor and load positions, temperature profile, hump and pothole geometry, wheel-tick resolution, compensation residual, door-signal timing, miss and false-opening rates and their link to attitude shifts, roll-axis height and camera model are assumptions. So are the distributions behind the randomised drives. The assumed standstill disturbance largely sets the reported accuracy. See §VIII of the manuscript.
