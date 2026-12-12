# Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction

Code and manuscript for **Low-Cost Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction: An Irritation Model, a Calgary Simulation Study, and a Staged Experimental Protocol** (M. M. Hoque, Department of Electrical and Software Engineering, University of Calgary; draft, December 2026).

Oncoming-headlamp glare depends mostly on the illuminance at the other driver's eye, and that illuminance is very sensitive to vertical beam aim. This project:

1. builds an **irritation model** that turns aim error into an eye-illuminance multiplier and a change in de Boer rating (≈2 points per degree of upward error);
2. proposes an **open, low-cost levelling module** built on one AEC-Q100 MEMS accelerometer, with explicit settling, wheel-tick motion gating, plausibility checks and temperature compensation;
3. **validates it in simulation** on a 12 km Calgary-style route: half-car dynamics, City of Calgary and Alberta vertical curves, ISO 8608 roughness, speed humps, potholes, winter load changes and a −30 to +30 °C thermal swing;
4. specifies a **staged experimental protocol** (bench, vehicle load cases, on-road photometry, human-factors rating).

> **Simulation only.** All numerical results are model outputs under stated assumptions. No vehicle or human-subject data have been collected yet.

## Repository layout

```
.
├── Headlight_Glare_IEEE.tex / .pdf   # manuscript (IEEEtran)
├── refs.bib                          # bibliography
├── figs/                             # figures used by the manuscript (PDF + PNG)
├── sim/
│   ├── levelling_sim.ipynb           # documented simulation notebook (primary entry point)
│   ├── levelling_sim.py              # original single-file script (cited in the paper)
│   └── results/                      # generated: results.json, timeseries.npz (git-ignored)
├── pyproject.toml / uv.lock          # uv-managed environment
└── README.md
```

## Setup

The environment is managed with [uv](https://docs.astral.sh/uv/) and uses Python 3.12.

```bash
uv sync            # creates .venv with numpy, scipy, matplotlib, pandas + Jupyter
```

## Running the simulation

**Interactively:**

```bash
uv run jupyter lab sim/levelling_sim.ipynb
```

**Headless (re-executes and saves outputs in place):**

```bash
uv run jupyter nbconvert --to notebook --execute --inplace sim/levelling_sim.ipynb
```

A full run takes about 3 minutes on a laptop. Most of that is the Monte Carlo over 300 sensor units. Set `N_MC` lower in §1 of the notebook for a quick look.

Running the notebook:

- regenerates the five manuscript figures in `figs/` (set `SAVE_FIGURES = False` to leave them untouched);
- writes `sim/results/results.json` (every statistic, plus the assumptions) and `sim/results/timeseries.npz` (drive-cycle inputs).

The original script remains available and produces the same results:

```bash
uv run python sim/levelling_sim.py
```

## Notebook outline

| § | Content | Paper |
|---|---|---|
| 1 | Setup, seeds, modelling assumptions | — |
| 2 | Irritation model: Schmidt-Clausen–Bindels, $M_\mathrm{aim}$, worked example | §III, Table II |
| 3 | 4-DOF half-car, parameter sets, modes, static load pitch | §V-A, Table IV |
| 4 | Road: Calgary/Alberta vertical curves, ISO 8608, humps, potholes | §V-B |
| 5 | Drive cycle, load events, sensor temperature | §V-B, Fig. 2 |
| 6 | Time-domain simulation and AIS2IH-like accelerometer model | §V-A/B |
| 7 | Levelling strategies, including the gated stop-referenced estimator (Algorithm 1) | §IV-C, §V-C |
| 8–9 | Metrics and the Monte Carlo experiment (4 vehicle/road cases) | §V-C |
| 10 | Levelling accuracy | §V-E, Table VI, Figs. 3–5 |
| 11 | Winter key-off/key-on thermal drift | §V-F |
| 12 | Vertical-curve geometry | §V-G, Table V, Fig. 6 |
| 13 | Translation to irritation and ADB mask shift | §V-H, §VI |
| 14–15 | Export, summary and limitations | §VIII |

## Headline results (mid-size car, ISO 8608 class C, 300 sensor units)

| Strategy | Levelling P95, whole route | Levelling P95, before in-motion load change | Cutoff reach at P5 |
|---|---|---|---|
| None | 2.71° | 2.71° | 48 m |
| SR naive | 3.10° | 2.69° | 9 m |
| SR gated | 0.44° | 0.34° | 30 m |
| SR gated + EOL sensitivity cal. | 0.39° | **0.06°** | 31 m |
| Rear axle-height sensor | 0.81° | 0.81° | 46 m |

- A naive stop-referenced implementation is **worse than no levelling**. Creeping onto a driveway is read as load, and the beam ends up ≈3° low.
- Settling plus motion gating meet the ±0.25° target until a load changes *while moving*; in the simulation, snow slides off the trunk at speed. Stop-only updating cannot see that change.
- Vertical-curve geometry on Calgary streets displaces an oncoming eye by 1–3° relative to the beam. That is an order of magnitude more than the levelling residual, so **no levelling system can remove crest glare**.

## Reproducibility

Every random draw uses a fixed seed, collected in `SEEDS` in the notebook. Levelling statistics from the notebook match `levelling_sim.py` bit-for-bit. Dynamic total-pitch statistics agree to within 1e-10°, which is floating-point summation order. Exact dependency versions are pinned in `uv.lock`.

## Building the manuscript

```bash
pdflatex Headlight_Glare_IEEE && bibtex Headlight_Glare_IEEE && pdflatex Headlight_Glare_IEEE && pdflatex Headlight_Glare_IEEE
```

## Limitations

The model is a linear, small-angle half-car: it has no roll or tyre enveloping, and loads act as external forces. The mid-size parameters, anti-pitch fraction, CG height, temperature profile, hump/pothole geometry, wheel-tick resolution, thermal-compensation residual and camera model are author assumptions. The aim multiplier is fitted to three published points and is valid only up to 1°. See §VIII of the manuscript.
