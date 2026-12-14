# Pre-submission Peer Review: Round 3

**Manuscript:** Low-Cost Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction: A Photometry-Based Glare Model, a Calgary Simulation Study, and a Staged Experimental Protocol
**Material reviewed:** commit 6f4ec0e: `Headlight_Glare_IEEE.pdf`/`.tex` (18 pp.), `refs.bib`, `README.md`, `sim/fullcar.py`, `sim/levelling_sim.py`, `sim/data/low_beam_photometry.csv`, `tests/test_fullcar.py`, regenerated results
**Previous rounds:** `review.md` (round 1), `review-2.md` (round 2)
**Date:** 13 December 2026

> **Nature of this document.** This is a simulated review written by an AI assistant in three reviewer roles. The three reports are not independent opinions and do not replace external review. Appendix B lists which sources were opened.

## Editor's summary

| Reviewer | Focus | Round 1 | Round 2 | Round 3 |
|---|---|---|---|---|
| 1 | Photometry, glare modelling, road geometry | Reject, resubmit | Major | **Minor revision** |
| 2 | Vehicle dynamics, estimation, code | Major | Minor | **Minor revision** |
| 3 | Experimental design, statistics, scholarship | Major | Minor | **Minor revision** |

**Decision: minor revision.** All the substantive round-2 issues are resolved (Appendix C):
- **Photometry:** Table III is now reported as a bracket between the two plausible beam descriptions, and the reports' locations for the line maxima are stated.
- **Door signal:** it is now modelled as an imperfect process, with a full sensitivity table (Table XI).
- **Quantisation:** the paper explains it, gives RMS alongside P95, and no longer claims "meets" for 0.2503°.
- **Roll:** a cited measured range and a raised-roll-axis sensitivity case support the roll claim.

No sign of fabricated results was found:
- a clean rerun reproduces the committed results to within 1.2 × 10⁻⁷;
- all 9 tests pass;
- every new number checked in the text and tables matches the results file;
- the new roll-gradient citation was checked against the source.

**What remains**

| # | Issue | Report |
|---|---|---|
| A | The new grade term in `specific_force()` double-counts vertical acceleration. No reported result is affected. | R2.1 |
| B | The paper grew from 16 to 18 pages, and the abstract from 262 to 294 words | R3.1 |
| C | Code and data are promised for deposit but not yet deposited | R3.2 |
| D | Overlapping confidence intervals understate the door-logic result; paired differences show it is robust | R3.3 |
| E | P95 sampling noise is about one actuator step; Tables IX and XI disagree by that much for the same configuration | R2.2 |

None of these changes a conclusion.

---

## Reviewer 1: photometry, glare modelling and road geometry

**Assessment.** My round-2 concern was that the 1.0°U and 0.5°U line maxima lie inboard of the eye. It has been handled well:
- §III-B reports where each maximum was found, including the Leaf and Impreza exceptions.
- Table III gives both profiles, the five-point and the near-eye.
- The text explains that the near-eye profile smooths out structure rather than resolving it, and that the two profiles bracket the effect.

The abstract and design-target argument now quote ranges (0.07–0.14 halogen, 0.17–0.28 LED at 0.25°; 1.2–1.5 at 1°), which match Table III. The README says the first sample of each model was checked against its page image. The lamp count is corrected to 64.

### Minor comments
- **Re-aimed values.** §III-B says some reports also list values after re-aim, which "can differ substantially near the cutoff", but these were not evaluated. Re-aiming is what the regulation permits, so a lamp's in-service pattern near the cutoff lies somewhere between the two columns. A short sensitivity row in Table III, or one sentence with the size of the effect for the models that have re-aim data, would close this.
- **Table III layout.** It now has 18 data rows. Consider giving only the 50 m, 0° block in the paper and moving the 100 m and −1.25% blocks to supplementary material. That also helps R3.1.
- **Fig. 1.** It still plots the five-point profiles only. Mark the two inboard points (1.0°U, 0.5°U) with a different marker so readers can see which points the near-eye profile drops.

**Recommendation: Minor revision.**

---

## Reviewer 2: vehicle dynamics, estimation and code

**Assessment.** The round-2 points are addressed:
- **Door signal.** `door_times()` is now drawn per unit, with lead U(−1, 5) s, 5% misses and false openings at half the no-load stops. Table XI varies each property separately; my round-2 test cases now appear in it with matching values. The multi-week model uses the same miss and false-opening rates, which is consistent.
- **Quantisation.** Explained in §V-C, with RMS reported and a "below the target by more than one step" rule.
- **Roll.** A roll-axis height enters both the cornering moment and the gravity moment (`h_roll`). The default stays at ground level, as in the source; the raised axis is a sensitivity case. The cited gradients (4.93 and 6.62°/g) match Table 1 of Vilela and Barbosa.
- **Multi-week oracle.** The caption and text now say plainly that the in-motion correction is an assumed unbiased oracle.

### Major comments

**R2.1 The grade fix in `specific_force()` double-counts vertical acceleration.**
In response to my round-2 comment, `specific_force()` now uses `ax = Acc·cos γ` and adds `Acc·sin γ` to `az` (`sim/fullcar.py`). The first change is right. The second is not: `dd[:, 0]` is the second derivative of the body heave state, and heave already follows the road elevation. It therefore already contains the vertical acceleration of driving up the incline.

I checked this on a smooth 12% grade with a constant 1.5 m/s² acceleration:

| | Value |
|---|---|
| Heave acceleration from the states | 0.180 m/s² (= Acc · tan γ, as expected) |
| Specific-force error in z, new code | **+0.179 m/s²** (counted twice) |
| Resulting tilt error, new code | **−0.15°** |
| Tilt error, round-2 code | +0.06° |

*Impact:* none on any reported number. The estimators read only standstill samples, and rerunning the scripted sedan case (class C, 100 units) without the term gives identical P95 values for every strategy. The term would bias any in-motion estimator built on this code, which the paper recommends as the next step.

*Required:* keep the `cos γ` on `ax`, drop the `Acc·sin γ` term from `az`, and add a unit test for constant acceleration on a grade. (This reviewer's round-2 comment named the horizontal term only, and should have warned about the vertical one.)

### Minor comments

**R2.2 P95 sampling noise is about one actuator step.** The same configuration (scripted sedan, class C, gated + EOL, imperfect door signal, whole route) gives:

| Table | Units | Gated + EOL | Gated + EOL + door |
|---|---|---|---|
| IX | 300 | 0.69° | 0.64° |
| XI | 100 | **0.65°** | 0.64° |

So in Table XI the whole-route door benefit on the scripted drive disappears. Table IX shows a 0.05° gap, but 0.05° is also the size of the Monte Carlo difference between the two tables. Either use the same unit set in both tables, or report the Monte Carlo standard error of the P95. The paper's tie rule already covers this, but Table IX's bold rows invite a comparison that the noise does not support.

**Other minor comments**
- **False openings and attitude shifts.** False door openings are independent of standstill attitude shifts. Physically, a door opened without a load change usually means someone gets in, out, or leans on the car, which is exactly what shifts attitude. Correlating the two, for example by redrawing the offset at a false opening, would make the false-opening penalty more realistic. It would probably make it larger.
- **Hardware detail.** The paper names a specific CPU (Intel Core i5-11400H). Runtime is not a result; one clause in the README is enough.
- **Default roll-axis height.** The default stays at ground level, so Figs. 7–8 and Table VII use the higher gradient. The text calls 0.6° an upper estimate, which is fair. Say the same in the Fig. 8(b) caption.

**Recommendation: Minor revision.**

---

## Reviewer 3: experimental design, statistics and scholarship

**Assessment.**
- **Statistics.** Wilson intervals for the "worse than none" rates have been added (14–43% and 41–74%), and the bootstrap caveat about nested units is in the Table VIII note.
- **Protocol.** E2 now tests door openings without a load change, late openings and load changes with no door event. This makes the door logic falsifiable on a vehicle, which is what round 2 asked for.
- **Limitations.** They now list the door-process statistics and roll-axis height as assumptions.
- **Code release.** The data-availability statement commits to an archive with a DOI and a licence.

### Major comments

**R3.1 Length has grown, not shrunk.** The manuscript went from 16 to 18 pages, and the abstract from 262 to 294 words. IEEE's limit for abstracts is 250 words, and most IEEE Transactions journals limit regular papers to 10–14 pages, with charges beyond that. As written, the paper will likely be returned before review. Suggested cuts, roughly in order of payoff:
1. Move Tables XIII (protocol) and XIV (equipment) and most of §VII to a separate protocol paper or a supplement.
2. Keep one block of Table III (see R1), and move Table XI and Fig. 8(c, d) to a supplement.
3. Shorten §II. Sections II-B to II-D are background that a lighting journal's readers already know.
4. Cut the abstract to the three findings: the glare penalty, the accuracy figures with the missed target, and the failure modes.

**R3.2 Deposit the code and data before submission.** "Will be deposited" is acceptable for a draft. Many IEEE journals expect the archive link at submission, and reviewers will want to rerun the code. The repository is ready: tests pass and the run is deterministic. Mint the DOI now, and add a licence (for example MIT for code, CC BY 4.0 for the CSV).

### Minor comments

**R3.3 Report paired differences.** Table VIII gives marginal intervals: gated + EOL 0.69 [0.59, 0.87] and with door logic 0.60 [0.54, 0.64]. They overlap, which suggests the difference is uncertain. It is not. I bootstrapped the difference in P95 over drives, paired because both variants run on the same drives:

| Comparison (P95 difference, °) | Sedan | Van |
|---|---|---|
| Gated − gated + EOL | +0.03 [0.00, +0.06] | +0.02 [−0.00, +0.03] |
| Gated + EOL − gated + EOL + door | **+0.09 [+0.01, +0.28]** | **+0.05 [+0.01, +0.15]** |

These support the paper's claims: calibration "adds little", and door logic helps. Add a column or sentence with the paired intervals.

**Other minor comments**
- **Roll-gradient source.** The two vehicles in Vilela and Barbosa are unnamed; their twist-beam rear axle suggests small cars. "Two production cars" is accurate. Note that this is a narrow reference range.
- **README ranges.** The README's headline section quotes 0.07–0.28 points at 0.25°. Say that halogen and LED sit at opposite ends, as the abstract does.

**Recommendation: Minor revision.**

---

## Suggested order of work

1. **Fix `specific_force()` (R2.1):** drop the vertical term and add a unit test. Results will not change, but rerun to confirm.
2. **Shorten (R3.1):** move the protocol and some tables to a supplement, and cut the abstract to 250 words or fewer.
3. **Deposit (R3.2):** archive the code and data with a DOI and licences, and put the link in the paper.
4. **Statistics (R2.2, R3.3):** report paired differences and the Monte Carlo error of P95, and use one unit set across tables.
5. **Polish:** the re-aim sentence, Fig. 1 markers, Fig. 8(b) caption.

---

## Appendix A: Reproduction and checks

| Check | Result |
|---|---|
| `python -m unittest discover tests` | 9 tests pass |
| Clean rerun of `sim/levelling_sim.py` against the committed results | Max abs. difference 1.2 × 10⁻⁷ (float32 rounding) |
| Table III, Tables VIII–XI, roll-axis and door text against `results.json` | All checked numbers agree after rounding |
| Abstract length; page count | 294 words; 18 pages |
| `specific_force()` on a 12% grade with constant acceleration | Vertical term counted twice (R2.1) |
| Scripted sedan, class C, with and without the grade term | Identical P95 for every strategy |
| Paired bootstrap over 60 randomised drives | New; reported in R3.3 |

All new tests ran on a scratch copy; no repository code was changed.

## Appendix B: Sources checked this round

| Source | Outcome |
|---|---|
| [59] Vilela & Barbosa 2011 | Opened; Table 1 gives 4.93 and 6.62°/g from steady-state circle tests of two unnamed vehicles; matches the paper |
| [46] NHTSA reports | Not re-read this round (one sample verified in round 2) |
| All other references | **Not checked** this round |

## Appendix C: Status of round-2 issues

| Round-2 issue | Status |
|---|---|
| A. Table III depends on inboard test points | **Resolved.** Both profiles reported as a bracket; locations stated. |
| B. 66 vs 64 lamps | **Resolved.** |
| C. Idealised door signal | **Resolved.** Imperfect signal by default; Table XI sensitivity; E2 tests it. |
| D. Quantised P95 and "meets the target" | **Resolved.** RMS reported, tie rule stated, 0.2503° not counted. |
| E. Roll gradient high | **Resolved.** Measured range cited; raised-axis case; 0.6° called an upper estimate. |
| F1. Code availability | **Partly.** Deposit promised, not yet done (R3.2). |
| F2. Length and abstract | **Worse.** 16 → 18 pages; 262 → 294 words (R3.1). |
| Multi-week oracle disclosure | **Resolved.** |
| Specific force grade term | **Attempted; new bug** (R2.1). |
| Runtime statement | **Resolved.** |
| Binomial intervals; nested bootstrap | **Resolved.** |
| E2 false and late door cases | **Resolved.** |
