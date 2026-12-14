# Pre-submission Peer Review: Round 4

**Manuscript:** Low-Cost Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction: A Photometry-Based Glare Model, a Calgary Simulation Study, and a Staged Experimental Protocol
**Material reviewed:** branch `review/review-3` at commit 766335b: `Headlight_Glare_IEEE.pdf`/`.tex` (18 pp.), `README.md`, `sim/fullcar.py`, `sim/levelling_sim.py`, `tests/test_fullcar.py`, regenerated results
**Previous rounds:** `review.md`, `review-2.md`, `review-3.md`
**Date:** 14 December 2026

> **Nature of this document.** This is a simulated review written by an AI assistant in three reviewer roles. The three reports are not independent opinions and do not replace external review. No new external sources were opened this round (Appendix B).

## Editor's summary

| Reviewer | Focus | R1 | R2 | R3 | Round 4 |
|---|---|---|---|---|---|
| 1 | Photometry, glare modelling, road geometry | Reject, resubmit | Major | Minor | **Accept as is (science)** |
| 2 | Vehicle dynamics, estimation, code | Major | Minor | Minor | **Accept with minor edits** |
| 3 | Experimental design, statistics, scholarship | Major | Minor | Minor | **Minor revision** |

**Decision: minor revision, for presentation only.** The science is ready. Every technical and statistical point from round 3 has been addressed (Appendix C):
- **Specific force:** the double-counted climb term is removed, the docstring explains why no grade term is needed, and a new unit test checks the sensor model against the inertial truth on a 12% grade.
- **Monte Carlo noise:** standard errors of P95 are reported, Table XI now uses the same 300 units as Table IX, and the two tables now agree (0.69° and 0.64°).
- **Paired differences:** reported for the scripted and randomised drives; they match this reviewer's round-3 numbers.
- **False door openings:** a new case lets a false opening cause the stop's attitude shift. It removes the door-logic benefit on the scripted drive, and the paper says so plainly.

No sign of fabricated results was found:
- a clean rerun of the branch reproduces the author's `results.json` to within 1.2 × 10⁻⁷ (float32 rounding), with identical keys;
- all 10 tests pass, including the new grade test;
- every new number checked in the text, Table XI and the README matches the results file.

**What remains**

| # | Issue | Report |
|---|---|---|
| A | Length (18 pp.) and abstract (294 words) are unchanged since round 3 | R3.1 |
| B | Code and data still "will be deposited"; `results.json` is not tracked in git | R3.2 |
| C | The abstract does not name false door openings, the case the new analysis shows can cancel door logic's benefit | R2.1 |
| D | Small items: one paired interval looks odd because of quantisation, two unit counts for the same configuration, untested lever arm | R2.2, R2.3 |

Only A blocks submission. The rest are minor edits.

---

## Reviewer 1: photometry, glare modelling and road geometry

**Assessment.** Two of my three round-3 suggestions were taken up:
- **Fig. 1:** the two inboard line maxima now have open markers, and the caption says the near-eye profile omits them. This makes the bracketing argument in Table III easy to follow.
- **README:** it now says that halogen and LED lamps sit at opposite ends of the 0.07–0.28 range.

Not taken up, both optional:
- **Re-aimed values** (§III-B) are still not evaluated. The paper states this openly, which is acceptable. A sentence with the size of the effect for one model would still be welcome.
- **Table III** still has 18 data rows. Reducing it to the 50 m, 0° block remains the easiest cut for R3.1.

Nothing in this round's changes touches the glare model. I have no further scientific concerns.

**Recommendation: Accept as is for the science. I support Reviewer 3's request to shorten.**

---

## Reviewer 2: vehicle dynamics, estimation and code

**Assessment.** All of my round-3 points are resolved:
- **R2.1 (specific force).** `specific_force()` no longer takes a grade argument. Its docstring now explains the reason: stations are horizontal and elevation is the integral of grade, so `Acc` is the horizontal acceleration, and the climb is already in the heave state. That is correct. The new test `test_constant_acceleration_on_a_grade` builds the true specific force from the second derivatives of the path and the heave. It then rotates that force into body axes and requires the tilt error to stay below 0.01°. It also asserts that the climb appears in the heave (> 0.17 m/s²). This is exactly the test I asked for.
- **R2.2 (Monte Carlo noise).** `unit_bootstrap()` resamples units jointly, so its differences are paired. Text and table notes give the standard error (0.015–0.03°). Table XI now uses 300 units, and its gated + EOL row (0.69°) agrees with Table IX.
- **Correlated false openings.** `standstill_disturbance(..., shift_at)` places the shift 1 s after each false opening, and only there. It keeps the random draws in the same order, so the rest of the disturbance is unchanged. I traced the estimator logic:
  - Without door logic, every standstill change is applied, whether or not a door opened.
  - With door logic, changes below 0.15° are rejected unless a door opened, so a shift that coincides with a false opening is always applied.
  - If every shift coincides with a false opening, door logic therefore rejects nothing it would otherwise have accepted.

  That is exactly what the results show: a paired difference of 0.00° [−0.04, 0.04] on the scripted drive. The model is simple, but it isolates the mechanism. The paper reports the null result rather than hiding it, and lists the link between false openings and shifts as an assumption in §VIII and the README.
- **Smaller points.** The CPU model has moved from the paper to the README. The Fig. 8(b) caption now calls the curve values upper estimates.

### Minor comments

**R2.1 Carry the false-opening result into the abstract.** The new analysis shows what door logic's benefit depends on:
- On the scripted drive, the whole benefit can come from rejecting standstill shifts. That benefit disappears if false openings and shifts coincide.
- On the randomised drives, the benefit survives (sedan 0.66° → 0.58°), because it comes mainly from early loads.

The text and §VIII say this. However, the abstract's list of failure modes names "door signals that arrive late or not at all" but not false ones. The conclusion does name false signals. Add "or falsely" to the abstract to match.

**R2.2 One paired interval needs a word of explanation.** The scripted door-logic difference is given as 0.05° [0.00, 0.06]. The point estimate sits near the top of its interval: the stored values are 0.0499 [0.0029, 0.0554]. This happens because both P95 values sit near multiples of the 0.05° step, so the bootstrap difference takes only a few distinct values. A reader will find it odd. Add a clause such as "(quantised; the difference is one actuator step)", or give the paired RMS difference beside it, since RMS is not quantised.

**R2.3 Two unit counts for one configuration.** §V-G now reports both the 100-unit sweep values (0.65°, 1.90°, 2.30°) and the 300-unit Table XI values (0.69°, 1.95°, 2.34°) for the same early-load cases. The disclosure is honest, but it adds a sentence of bookkeeping. With the run now at about 6 minutes, consider running the Fig. 9 sweeps at 300 units so that one set of numbers serves both.

**Other minor comments**
- **Lever-arm terms are untested.** The new grade test puts the sensor at the CG (`pos_s = (0, 0, 0)`), so the lever-arm terms in `specific_force()` (−r²x, −ṙy, −θ̈z, and so on) are not exercised. A second assertion with the module's real position, during braking or in a curve, would cover them. This is not a known bug.
- **Speed along the road.** `V` is a horizontal speed, so on a 12% grade the speed along the road is 0.7% higher. This is negligible, but the new docstring could say that `V` is also horizontal.

**Recommendation: Accept with minor edits.**

---

## Reviewer 3: experimental design, statistics and scholarship

**Assessment.**
- **R3.3 (paired differences):** done well. The randomised-drive differences in the text match my round-3 bootstrap to rounding:

  | Comparison | Sedan | Van |
  |---|---|---|
  | Door logic | 0.09° [0.01, 0.27] | 0.05° [0.01, 0.14] |
  | Calibration | 0.03° [0.00, 0.06] | 0.02° [−0.00, 0.03] |

  The Table VIII note points to them.
- **The roll-gradient note** ("the source does not name the two cars, so this is a narrow reference range") is in. So is the README's halogen/LED clarification.
- **Runtime:** the paper now says "about 6 minutes … on a laptop". The README gives the CPU. This is consistent.

### Major comments

**R3.1 Length is still the main obstacle.**

| | Round 3 | Round 4 | Typical IEEE limit |
|---|---|---|---|
| Pages | 18 | 18 | 10–14 for regular papers in most Transactions |
| Abstract | 294 words | 294 words (text unchanged) | 250 |

The abstract was not edited this round, and the new material (Monte Carlo errors, paired differences, the shift case) has gone into the body without offsetting cuts. Many journals will return the paper before review on length alone. My round-3 list of cuts still applies:
1. Move the protocol tables (XIII, XIV) and most of §VII to a supplement or companion paper.
2. Keep one block of Table III. Move Table XI and Fig. 8(c, d) to a supplement.
3. Shorten §II.

For the abstract, the following can go without loss:
- the "First/Second/Third" scaffolding;
- the van figures (keep them in the body);
- the roll-axis clause.

A 250-word version is achievable.

**R3.2 Deposit the code and data.** The availability statement is unchanged ("will be deposited"). Note also that `sim/results/` is git-ignored except for the half-car file, so `results.json` exists only on the author's machine. A reader who clones the repository cannot check a number in the paper without a 6-minute run. Include `results.json` in the archived release (the statement already promises "the results"), mint the DOI, and add licences.

### Minor comments
- **Paired intervals in the table.** The paired differences now appear only in the running text. If space allows after R3.1, add a "Δ vs. previous row" column to Table VIII. It is the most compact way to show them.
- **The shift case's 1 s delay is an assumption.** Say so in the Table XI note, alongside the other assumed door statistics. The E2 protocol already measures this, which is good.

**Recommendation: Minor revision (length and deposit).**

---

## Suggested order of work

1. **Shorten (R3.1):** cut the paper toward 12–14 pages and the abstract to at most 250 words. When shortening the abstract's list of failure modes, add false door openings (R2.1).
2. **Deposit (R3.2):** release the code with `results.json`, mint the DOI and add licences.
3. **Polish (R2.2, R2.3, R3 minor):** explain the quantised paired interval, use one unit count for the early-load cases, and note the 1 s shift delay as an assumption.

---

## Appendix A: Reproduction and checks

| Check | Result |
|---|---|
| `python -m unittest discover tests` | 10 tests pass (new: constant acceleration on a grade) |
| Clean rerun of `sim/levelling_sim.py` against the author's local `results.json` | Max abs. difference 1.2 × 10⁻⁷, ignoring run time; same keys. Run time 347 s on this machine |
| Paired differences and P95 standard errors in §V-D, §V-E and README against `monte_carlo`, `random_drives.*.paired` | All agree after rounding |
| Table XI, including the new shift rows, against `door_cases` | All agree after rounding |
| Correlated-shift randomised drives (0.66 → 0.58 sedan, 0.50 → 0.45 van, paired intervals) against `random_drives_door_shift` | Agree |
| "False opening at 50 %" and "Imperfect (default)" rows of Table XI are identical | Explained: on the scripted schedule lead time is irrelevant, and a missed door still lets a large load change through the 0.15° rule |
| Estimator logic under correlated shifts (door-logic benefit is zero) | Traced in code; consistent with the result |
| Abstract length; page count | 294 words (text unchanged); 18 pages |
| PDF rebuilt from the current `.tex` | Yes (new table rows and captions present) |

All tests ran on a clean copy (`git archive HEAD`) in a scratch directory; no repository file was changed.

## Appendix B: Sources checked this round

No external sources were opened. The changes this round are code, statistics and wording; the roll-gradient source was verified in round 3 and the NHTSA reports in round 2. All other references remain **unchecked** by this review.

## Appendix C: Status of round-3 issues

| Round-3 issue | Status |
|---|---|
| A. `specific_force()` double-counts the climb | **Resolved.** Term removed; inertial-truth unit test added. |
| B. Length 18 pp., abstract 294 words | **Not addressed.** Unchanged (R3.1). |
| C. Code and data deposit | **Not addressed.** Still promised (R3.2). |
| D. Paired differences | **Resolved.** In text and README, for both drive sets. |
| E. P95 Monte Carlo noise; Tables IX vs XI | **Resolved.** SE reported; one unit set; tables agree. |
| R1: Fig. 1 markers | **Resolved.** |
| R1: re-aimed values | **Not addressed** (optional; disclosed). |
| R1: Table III layout | **Not addressed** (part of R3.1). |
| R2: false openings and attitude shifts | **Resolved.** New correlated case; null result reported honestly. |
| R2: CPU name in the paper | **Resolved.** Moved to the README. |
| R2: Fig. 8(b) caption | **Resolved.** |
| R3: roll-gradient reference range | **Resolved.** |
| R3: README halogen/LED ranges | **Resolved.** |
