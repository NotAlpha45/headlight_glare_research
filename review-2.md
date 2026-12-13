# Pre-submission Peer Review: Round 2

**Manuscript:** Low-Cost Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction: A Photometry-Based Glare Model, a Calgary Simulation Study, and a Staged Experimental Protocol
**Material reviewed:** commit 9575656: `Headlight_Glare_IEEE.pdf`/`.tex` (16 pp.), `refs.bib`, `README.md`, `sim/fullcar.py`, `sim/levelling_sim.py`, `sim/data/low_beam_photometry.csv`, `tests/test_fullcar.py`, regenerated results
**Previous round:** `review.md` (commit 5b016ba)
**Date:** 12 December 2026

> **Nature of this document.** This is a simulated review written by an AI assistant in three reviewer roles. The three reports are not independent opinions and do not replace external review. Appendix B lists which sources were opened.

## Editor's summary

| Reviewer | Focus | Round 1 | Round 2 |
|---|---|---|---|
| 1 | Photometry, glare modelling, road geometry | Reject, resubmit | **Major revision** |
| 2 | Vehicle dynamics, estimation, code | Major revision | **Minor revision** |
| 3 | Experimental design, statistics, scholarship | Major revision | **Minor revision** |

**Decision: major revision, a short one.** The revision is thorough and honest. Every issue raised in round 1 has been addressed, most of them fully (Appendix C). The misread intensity data are gone, and the glare model now uses NHTSA compliance photometry. The full-car model is checked against the half-car by an automated test. The abstract reports the whole-drive result and states that no variant meets the target. The paper now reports its own negative results.

No sign of fabricated results was found. The simulation reproduces from a clean copy, and the stored results match a fresh run to within 1.2 × 10⁻⁷, which is float32 rounding. A spot-checked photometry row matches its NHTSA report exactly.

**What remains**

| # | Issue | Report |
|---|---|---|
| A | Table III depends heavily on which test points are used. Two of the five sit 2.5° inboard of the oncoming eye. | R1.1 |
| B | The paper says 66 lamps; the data file holds 64 | R1.2 |
| C | The door logic's benefit before the slide depends on an idealised door signal | R2.1 |
| D | Results quantised to the 0.05° actuator step decide "meets the target"; the value is 0.2503° | R2.2 |
| E | The cornering-roll result depends on a high roll gradient (8.8°/g) | R2.3 |
| F | Code is still "available from the author"; the paper is 16 pages and the abstract 262 words | R3.1, R3.2 |

---

## Reviewer 1: photometry, glare modelling and road geometry

**Summary.** The glare model now uses measured low-beam intensities from FMVSS 108 compliance reports. It gives the de Boer penalty as a function of aim error, distance, nominal aim and lamp type, and shows that the penalty is small until the eye crosses the cutoff.

**Assessment of the revision.** The replacement is sound. The paper drops the "points per degree" claim, shows the spread between models, separates halogen, LED and HID, marks extrapolated values, and no longer claims anything about cost-effectiveness. The vertical-curve section now gives upper bounds, states the grade change each bound needs, compares with a realistic 4% case, and notes the 2–3 s exposure. That resolves round-1 comments R1.1 and R1.3–R1.6.

I checked one data row against its source: sample LH1 of 2018 Toyota Camry LED report 108-CAN-22-001, PDF page 12. All five values in the CSV match the "Measured" column exactly (204.67, 288.60, 789.45, 2 464.47 and 13 842.75 cd).

### Major comments

**R1.1 The intensity profile mixes azimuths, and Table III depends on it.**
The Camry data sheet shows *where* each line maximum was found. For "1.0U 1.5L to L" and "0.5U 1.5L to L", the reported location is 1.5L, the inboard end of the line. The model's vertical profile at the eye therefore combines:
- 2U and H points at 4°L;
- 0.86D at 3.5°L;
- 1U and 0.5U points at 1.5°L, about 2.5° nearer the hot spot than the eye.

The 0.5U point sits next to the 50 m baseline (β₀ = 0.55°), so it largely sets the 0.25–0.5° columns of Table III. I recomputed Table III with `delta_w()`, using only the points near the eye's azimuth (2U-4L, H-4L, 0.86D-3.5L). Values are ΔW at 50 m with the lamp aimed at 0°, median [worst model]:

| | 0.25° | 0.5° | 1.0° |
|---|---|---|---|
| Halogen, published | −0.14 [−0.42] | −0.30 [−0.86] | −1.41 [−1.70] |
| Halogen, points near the eye only | −0.07 [−0.29] | −0.14 [−0.57] | −1.16 [−1.48] |
| LED, published | −0.28 [−0.53] | −0.57 [−1.10] | −1.54 [−1.93] |
| LED, points near the eye only | −0.17 [−0.28] | −0.34 [−0.55] | −1.29 [−1.32] |

The penalties for small errors halve, and those at 1° fall by about 15–20%. Neither version is right; the five test points simply cannot resolve the beam near the cutoff. The qualitative conclusion, a small penalty until the cutoff crosses the eye, survives both. The numbers in the abstract ("0.1 (halogen) to 0.3 (LED) points") and the "0.1–0.3 points" design-target argument in §III-C do not.

*Required:*
- State the location of each line maximum, and show Table III both ways or as a range.
- Better, use goniometric files (IES/LDT) for at least a few lamps, sampled along the vertical through the eye's azimuth. This would also place the cutoff, which the paper currently interpolates across a step between H and 0.86D.

**R1.2 Lamp count.** The abstract and §III-B say 66 lamps. `low_beam_photometry.csv` has 64 rows (12 + 8 + 8 + 4 + 4 + 4 + 4 + 4 + 8 + 8), and the results file agrees. Correct the text.

### Minor comments
- **"Measured" vs re-aimed values.** The CSV uses the "Measured" column. In the Camry LH1 sheet the 0.9D-3.5L reading (13 843 cd) exceeds the 12 000 cd maximum, and the lab's re-aimed value is 9 158 cd. Using pre-re-aim data is defensible because it reflects the lamp as aimed, but say so in the paper as well as the README. Show whether the LED results change with re-aimed values.
- **Point label.** The NHTSA sheet labels the point "0.9D 3.5L"; the paper writes 0.86°D. Note the equivalence once.
- **Table III, HID row.** Based on a single model, it adds little and invites over-reading. Fold it into the text or mark it as illustrative.
- **Fig. 1.** The dotted eye positions assume the 0.48 m height difference of the sedan. Say that the van (0.35 m) sits closer to the cutoff.

**Recommendation: Major revision.** The required work is limited to R1.1 and R1.2.

---

## Reviewer 2: vehicle dynamics, estimation and code

**Summary.** A 7-DOF full-car model with published parameter sets for a sedan and a van drives a scripted 12 km route and 60 randomised drives. The paper reports levelling accuracy, ablations, failure modes and baselines.

**Assessment of the revision.** This is a large improvement. Specific checks:
- `fullcar.py` is physically consistent. The anti-roll bar couples body roll to axle roll correctly. Gravity on the leaning body enters K. Per-wheel and per-axle quantities are labelled and used consistently (front static deflection 107 mm checks by hand). The specific force includes yaw and centripetal terms at the sensor.
- The regression test against the half-car (agreement within 10⁻⁹) is exactly the right safeguard. All 9 tests pass.
- Round-1 items are fixed: tick-only gating, a plausibility limit at 1.2 × full-load pitch, calibration acting on sensitivity only, the creep described as an 8.4%→11.4% grade change, early loads, standstill disturbance, multi-day accumulation, key-off storage, fairer baselines, randomised schedules with bootstrap intervals, and the parameter set.
- Reporting is candid: axle sensors do better with centred loads, no variant meets ±0.25° over whole drives, and the plausibility check never acts except in the creep-plus-load case.

### Major comments

**R2.1 The door-logic benefit before the slide depends on a perfect door signal.**
In the code, `door_times()` creates exactly one door event 1.0 s before every load change. No door ever opens without a load change. The rule "changes below 0.15° without a door event are ignored" therefore filters out standstill disturbances perfectly. I tested more realistic door patterns (sedan, class C, scripted drive, 60 units, P95 in degrees):

| Door model | With door logic, whole route | With door logic, before slide | Without door logic (EOL), before slide |
|---|---|---|---|
| As published | 0.60 | 0.25 | 0.39 |
| Empty door openings at 50% of no-load stops | 0.60 | 0.34 | 0.39 |
| Empty door openings at every no-load stop | 0.65 | **0.39** | 0.39 |
| Loads 0.5 s after stop, door 1 s before load | 0.85 | 0.25 | 0.71 |
| Loads 0.5 s after stop, door at load start | 0.89 | 0.26 | 0.71 |
| Loads 0.5 s after stop, door 1 s *after* load start | **1.55** | 0.46 | 0.71 |

Two conclusions follow:
- The early-reference part of the door logic is robust as long as the door opens no later than the load starts. It is a real contribution.
- The no-door filter's benefit is entirely an artefact of the idealised signal. With the driver's door opening at every stop, the before-slide result returns to the no-door value (0.39°).

Drivers and passengers open doors at many stops without changing the load. A tailgate already open before the stop, or loading through an open window, produces a late or missing signal.

*Required:* model door events as a process with false openings and late or missing signals. Report the door variant over a range of these, and state this assumption in §IV-C and the limitations. A one-word change also helps: it is the load event, not the door, that the logic needs.

**R2.2 Reported P95 values are quantised by the actuator step.** The correction moves in 0.05° steps, so error percentiles cluster just above multiples of 0.05°. In the standstill-disturbance sweep, for example, the P95 values are 0.1505, 0.2503, 0.3502 and 0.4492. Two consequences:
- "Only the variant with door logic meets the target" before the slide rests on 0.2503° against a 0.25° target, with 5.9% of driving time outside the band. Strictly, it does not meet the target; at best it is borderline.
- Differences of 0.05–0.10° between variants (Tables IX and X) are one or two actuator steps. With one road and one schedule, they should not be ranked.

*Required:* report RMS or the unquantised estimate error next to the P95, give the exact value against the target, and avoid "meets" when the margin is below one step.

**R2.3 The roll results depend on a high roll gradient.** The model gives 8.8°/g for the sedan and 6.4°/g for the van. These are high for passenger cars. One reason is that the roll axis is at ground level, as in the source, which maximises the moment arm (h_s = 0.61 m). The headline that roll "adds up to 0.6° in a 0.14 g curve" scales almost linearly with this gradient. Please:
- quote typical measured roll gradients for the vehicle class and cite the source;
- run the curve case with a roll axis at, say, 0.1 m front and 0.3 m rear;
- present 0.6° as an upper estimate if the gradient is high.

### Minor comments
- **The in-motion correction in the multi-week model is an oracle.** It measures the true accumulated error with 0.04° noise (`multi_week`, `m = e + z`). The flat 0.06° line in Fig. 9(c) therefore shows the assumed resolution, not a result. The text says the example values "are not a demonstrated accuracy". Say in the caption that the correction is assumed unbiased, or simulate an actual in-motion estimator.
- **The multi-week growth rate comes from the standstill-disturbance assumption.** Without temperature compensation, growth is linear; with it, the errors follow a random walk. The paper flags the disturbance as the parameter that sets the floor. Say explicitly that it also sets the slope of Fig. 9(c).
- **The baselines get different error budgets.** Axle-height sensors have only 0.3 mm noise, no offset, linkage or calibration error. The "trunk cal." sensor is calibrated on exactly the scenario's load. Because this disadvantages your own design, the comparison is conservative. Still, give the sensors a comparable error budget or state the asymmetry beside Table IX.
- **Grade in the specific force.** `specific_force()` rotates `Acc`, the acceleration along the path, as if it were horizontal, using the global pitch that includes grade. This affects only samples taken while moving, which the estimator does not use. Fix it before any in-motion estimator is built on this code.
- **Runtime.** §V says "about 3–4 minutes on a typical CPU core"; the README says "two cores". The code uses up to 8 worker processes. My run took 3 min 05 s. State the core count once.
- **One road per vehicle in the scripted drive.** The randomised drives use 60 road seeds, which is good. Say in the Table IX caption that the scripted rows use one realisation.

**Recommendation: Minor revision.**

---

## Reviewer 3: experimental design, statistics and scholarship

**Summary.** I reviewed the protocol, novelty claims, sourcing and reporting.

**Assessment of the revision.**
- **Survey.** The citation now points to the "What we heard" report. I confirmed the figures there: 361 438 completed surveys, 92.3%, 53.2%, 97.4% and 64.9%. The paper also quotes Transport Canada's warning that the results must not be used to estimate prevalence.
- **Novelty.** The paper describes Koito's settling disclosure correctly. Table V compares features with the patents, and is explicitly labelled a keyword search rather than a legal or novelty search. The claimed novelty is now narrow and defensible: wheel-tick gating and a door-triggered reference.
- **Protocol.** It is consistent with the simulation:
  - E1 now predicts 0.05° at 3° and 0.12° at 8°, which matches my calculation;
  - H6 is one-sided non-inferiority, with power reported across assumed SDs and a pilot to set n;
  - blinding and exposure limits are specified;
  - pass criteria are set where the simulation predicts a pass.
- **Other fixes.** The working notes are gone from the bibliography, and the Bill of Materials adds up. The AI-assistance disclosure is appropriate.

### Major comments

**R3.1 Code and data availability.** The section still reads "available from the author". The repository has no licence. A paper that relies on a simulation and a transcribed dataset should deposit both in a public archive with a DOI (e.g. Zenodo), under a licence, before submission. The photometry CSV is a derived work of public NHTSA reports and is easy to share. This is the one round-1 item not addressed.

**R3.2 Length and focus.** At 16 pages, the manuscript exceeds the usual limits of IEEE Transactions journals (often 10–14 pages, with page charges beyond that). The abstract is 262 words, over IEEE's 250. Splitting the paper would help readers:
1. a simulation and estimator paper (§IV–V);
2. the glare model, once R1.1 is resolved;
3. the protocol, as a registered report.

At minimum, move Table XIII, the BoM details and Fig. 8(c, d) to supplementary material.

### Minor comments
- **Confidence intervals.** "Worse than no levelling in 26% (sedan) and 58% (van) of drives with an undetected creep" rests on 31 drives each, about 8 and 18 drives. Give binomial intervals (roughly ±15 percentage points).
- **Bootstrap.** It resamples drives but not sensor units, and the 10 units per drive are nested. Say so, or use a two-level bootstrap.
- **Original source.** "DOT HS 807 956 … original not consulted" is honest, but a journal will expect the primary source to be read for the parameter sets on which every result depends.
- **Unused entry.** `refs.bib` has an uncited entry (`mathworkssusp`); harmless.
- **E2.** It tests "door opening 0.5, 1, 2 and 5 s after stop". Add the false-opening and late-door cases from R2.1, so that the experiment can falsify the door logic.
- **Limitations.** "Door lead time" is listed as an assumption; add "door events coincide one-to-one with load changes".

**Recommendation: Minor revision.**

---

## Suggested order of work

1. **Photometry (R1.1, R1.2):** report the line-maximum locations, show Table III as a range or use goniometric data, fix the lamp count, and update the abstract's glare numbers.
2. **Door model (R2.1):** add false and late door events, then rerun Tables VIII–X and Fig. 9(b).
3. **Reporting (R2.2):** report unquantised errors and margins against targets; soften "meets".
4. **Roll sensitivity (R2.3):** add a roll-axis-height run and qualify the 0.6° figure.
5. **Release (R3.1):** deposit the code and data with a DOI and a licence.
6. **Length (R3.2):** shorten the paper and the abstract.

---

## Appendix A: Reproduction and checks

| Check | Result |
|---|---|
| `python -m unittest discover tests` | 9 tests pass |
| Clean rerun of `sim/levelling_sim.py` against the committed results | Max abs. difference 1.2 × 10⁻⁷ over all values (float32 rounding); run time 3 min 05 s |
| Tables VIII, IX, X and the abstract against `results.json` | All numbers checked agree after rounding; Table IX's door pre-slide value is 0.2503 |
| Photometry CSV against NHTSA 108-CAN-22-001, LH1, p. 12 | All five values match the "Measured" column exactly |
| Lamp count in CSV | 64 (paper: 66) |
| E1 prediction (±1% per axis, 8°) | 0.12° P95, matches |
| Door-signal tests (R2.1) | New; scratch copy, 60 units |
| Table III with points near the eye only (R1.1) | New; using the paper's own `delta_w()` |

The new tests ran on a scratch copy; no repository code was changed.

## Appendix B: Sources checked this round

| Source | Outcome |
|---|---|
| [1] Transport Canada, "What we heard" | Opened; every quoted figure and the prevalence caveat confirmed |
| [46] NHTSA 108-CAN-22-001 (2018 Camry LED) | Opened; one sample's data sheet read directly; matches the CSV |
| Other NHTSA reports in the CSV | **Not checked** |
| [11]–[14] Koito patents | Not re-read; the paper's claims are now consistent with round 1 |
| [50] CommonRoad parameter document | **Not checked**; parameters checked only for internal consistency |
| All other references | **Not checked** |

## Appendix C: Status of round-1 issues

| Round-1 issue | Status |
|---|---|
| A. Eq. (3) built on misread data | **Resolved.** Replaced by measured photometry; new issue R1.1. |
| B. MathWorks stiffness halved | **Resolved.** Replaced by published full-car sets with a regression test. |
| C. "Naive worse than none" over-general | **Resolved.** Now conditional on creep, with rates over randomised drives. |
| D. Abstract reported only the best case | **Resolved.** Whole-drive results and the missed target now in the abstract. |
| E. Novelty contradicted by patents | **Resolved.** Settling credited to Koito; feature table added. |
| F. Text–code contradictions | **Resolved.** Creep, tick gate, plausibility and EOL now match the code. |
| G. Unverified references and notes | **Resolved.** Notes removed; survey source corrected and verified. |
| Early load changes, standstill disturbance, accumulation, key-off | **Resolved.** All simulated and reported as failure modes. |
| Weak baselines | **Resolved.** Trunk-calibrated and front + rear sensors added; caveat in R2 minor comments. |
| Single schedule, no uncertainty | **Resolved.** 60 randomised drives with bootstrap intervals. |
| Survey self-selection | **Resolved.** |
| Protocol inconsistencies (H1, H2, H6, E3) | **Resolved.** |
| Cost arithmetic | **Resolved.** |
| Code openness | **Open.** See R3.1. |
| Abstract length | **Partly.** 315 → 262 words. |
