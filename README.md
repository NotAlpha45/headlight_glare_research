# Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction

Code and manuscript for **Low-Cost Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction: A Photometry-Based Glare Model, a Calgary Simulation Study, and a Staged Experimental Protocol** (M. M. Hoque, Department of Electrical and Software Engineering, University of Calgary; draft, December 2026).

Vehicle load pitches headlamps upward and raises glare for oncoming drivers. "Stop-referenced" levelling uses one accelerometer and attributes tilt changes at standstill to load. The principle is established prior art. This project studies when it works and when it fails:

1. a **glare model** that maps vertical aim error to a change in de Boer rating, using measured photometry of 66 low-beam lamps from ten vehicle models;
2. a **simulation study** of levelling strategies on a 12 km Calgary-style route and 60 randomised drives: half-car dynamics, ISO 8608 roughness, load changes, undetected creep, standstill disturbances, winter temperature swings and error accumulation over weeks;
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
│   ├── levelling_sim.py              # simulation module: all models, experiments and figures
│   ├── levelling_sim.ipynb           # notebook that runs the module and shows the results
│   ├── data/low_beam_photometry.csv  # photometry transcribed from NHTSA FMVSS 108 test reports
│   └── results/results.json          # generated (git-ignored)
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
```

A full run takes about 4–5 minutes on eight cores. It writes `sim/results/results.json` and regenerates the seven data figures in `figs/`.

## Headline results

Levelling error, mid-size car, ISO 8608 class C. P95 is the 95th percentile of absolute error over driving time.

| Strategy | Randomised drives, P95 (95% CI) | Scripted drive, P95 | Scripted drive, P95 before in-motion load change |
|---|---|---|---|
| None | 1.89° (1.75–1.97) | 2.41° | 2.41° |
| SR naive | 1.82° (1.39–2.05) | 2.94° | 2.55° |
| SR gated | 0.55° (0.50–0.61) | 0.60° | 0.44° |
| SR gated + EOL calibration | 0.53° (0.48–0.58) | 0.55° | 0.35° |
| SR gated + EOL + door logic | 0.43° (0.39–0.47) | 0.50° | 0.24° |
| Rear axle-height sensor, trunk calibration | – | 0.29° | 0.29° |
| Front + rear axle-height sensors | – | 0.31° | 0.31° |

SR = stop-referenced; EOL = end-of-line sensitivity calibration.

- **No accelerometer variant meets the ±0.25° target over whole drives.** Well-calibrated axle-height sensors do better. The case for the accelerometer is cost and retrofit, not accuracy.
- A naive implementation is worse than no levelling in 69% of the drives with an undetected creep. Without a creep it is much better than none (P95 0.75° against 1.91°).
- Main failure modes: load changes within about 2 s of stopping, load changes in motion, attitude scatter at standstill, and error accumulation over days. Stop-only updating needs an absolute in-motion correction.
- Aim error costs little discomfort until the oncoming eye crosses the cutoff. At 50 m the median loss is 0.1–0.3 de Boer points at 0.25° and about 1.4–1.5 points at 1°. There is no single "points per degree" value.
- Crest curves at minimum design K can displace an oncoming eye toward the beam by *up to* 1.0–2.7° for a few seconds. These are upper bounds from design standards, not measurements of Calgary streets.

## Where results appear in the paper

| Content | Paper |
|---|---|
| Glare model and photometry | §III, Table III, Fig. 1 |
| Estimator and patent comparison | §IV-C, Algorithm 1, Table V |
| Vehicle model, route, disturbances, strategies | §V-A to V-C, Table VII, Fig. 3 |
| Randomised drives | §V-D, Table VIII |
| Scripted drive, baselines, ablations | §V-E, Table IX, Figs. 4–6 |
| Failure modes | §V-F, Fig. 7 |
| Winter temperature swings | §V-G |
| Vertical curves | §V-H, Table X, Fig. 8 |
| Translation to glare; ADB mask shift | §V-I; §VI |

## Photometry data

`sim/data/low_beam_photometry.csv` holds intensities at five FMVSS 108 test points, as measured before re-aim. Each row names the NHTSA report and PDF page it came from. The values were extracted by script and spot-checked against page images for two lamps; check a row against its report before reusing it. The sample is not weighted by sales and contains two LED models and one HID model.

## Reproducibility

Every random draw uses a fixed seed. Exact dependency versions are pinned in `uv.lock`.

## Building the manuscript

```bash
pdflatex Headlight_Glare_IEEE && bibtex Headlight_Glare_IEEE && pdflatex Headlight_Glare_IEEE && pdflatex Headlight_Glare_IEEE
```

## Limitations

The model is a linear, small-angle half-car without roll or tyre enveloping, and loads act as external forces. The mid-size parameters, standstill disturbances, anti-pitch fraction, CG height, temperature profile, hump and pothole geometry, wheel-tick resolution, compensation residual, door timing and camera model are assumptions. So are the distributions behind the randomised drives. The assumed standstill disturbance largely sets the reported accuracy. See §VIII of the manuscript.
