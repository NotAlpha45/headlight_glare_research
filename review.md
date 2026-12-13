# Pre-submission Peer Review

**Manuscript:** Low-Cost Stop-Referenced Accelerometer Headlamp Levelling for Glare Reduction: An Irritation Model, a Calgary Simulation Study, and a Staged Experimental Protocol
**Material reviewed:** `Headlight_Glare_IEEE.pdf`/`.tex`, `refs.bib`, `README.md`, `sim/levelling_sim.py`, `sim/levelling_sim.ipynb`, stored `sim/results/results.json` (commit 5b016ba)
**Date:** 12 December 2026

> **Nature of this document.** This is a simulated review written by an AI assistant in three reviewer roles. The three reports are not independent opinions and do not replace external review. Only some of the cited sources were opened; Appendix B lists which.

## Editor's summary

| Reviewer | Focus | Recommendation |
|---|---|---|
| 1 | Photometry, glare modelling, road geometry | **Reject, resubmission encouraged** |
| 2 | Vehicle dynamics, estimation, code | **Major revision** |
| 3 | Experimental design, statistics, scholarship | **Major revision** |

**Decision: reject in present form, with encouragement to resubmit.** The levelling simulation is reproducible and can be repaired. The irritation model cannot stand, because its input data were misread from the source.

**Must be resolved before any submission**

| # | Issue | Report |
|---|---|---|
| A | Eq. (3), the basis of the irritation model, uses numbers that are not beam intensities under misaim | R1.1 |
| B | The "MathWorks" vehicle has half the cited model's suspension stiffness and damping | R2.1 |
| C | "Naive is worse than no levelling" depends on one scripted event and reverses on the paper's other vehicle | R2.2 |
| D | The abstract reports the 0.06° best case but not the whole-route 0.39°, which misses the paper's own target | R2.3 |
| E | The conclusion says patents leave settling unstated; three cited Koito patents disclose it | R3.1 |
| F | Several statements contradict the paper's own results or code | R2.5 |
| G | The reference list contains unverified entries and private notes | R3.2 |

No sign of fabricated results was found. The reported simulation numbers regenerate from the code (Appendix A), and the paper says prominently that it is simulation only. The problems are misread sources, selective emphasis and over-strong claims.

---

## Reviewer 1: photometry, glare modelling and road geometry

**Summary.** The paper maps vertical aim error to eye illuminance and de Boer rating, uses that map to argue that aim dominates glare, and shows that vertical curves displace the oncoming eye by 1–3°.

**Strengths.** The question matters. Eqs. (1)–(2) are evaluated correctly, and the reduced form reproduces the quoted NHTSA anchors (5.2, 3.8, 2.4 at 0.2, 1, 5 lx). The distinction between levelling error and road geometry is useful.

### Major comments

**R1.1 Eq. (3) is built on a misread source (fatal to contribution 1).**
Section III-B says a 5 000 cd beam gives 11 000 cd at +0.5° misaim and 54 000 cd at +1°, citing Bullough [8]. Slide 16 of that presentation says something different. It is titled "A Preliminary Proposal for Low-Beam Zonal Intensity *Limits* Below the Horizontal Cutoff" and reads:

> "Accounting for relative frequency of angular mis/aim (0°=100), an 'equivalent' amount of glare for upward misaim angles is: +0.5°: relative frequency=44, intensity for equivalent glare=11,000 cd @ -0.5°; +1°: relative frequency=9, intensity for equivalent glare=54,000 cd @ -1°"

These are proposed *permitted* intensities, weighted by how rarely each misaim occurs: 5 000/0.44 ≈ 11 400 and 5 000/0.09 ≈ 55 600. They do not describe how a real beam's intensity changes with aim. Eq. (3) therefore fits the inverse frequency of misaim, not a beam pattern.

Everything derived from it is unsupported:
- "about two de Boer points per degree" (abstract, III-B, conclusion, README);
- "roughly six times the penalty" of a cool-white spectrum;
- the introduction's "half a degree high roughly doubles the light";
- the +0.5° and +1° worked examples, and the "quarter of a de Boer point" justification for the ±0.25° target;
- the M_aim and ΔW columns of Table VI, and all of Section V-G;
- hypothesis H7 and the E4 power argument where they rely on predicted ΔW.

*Required:* Withdraw Eq. (3) and re-derive it from measured low-beam intensity distributions (for example, published market-weighted or IES files), sampled along the vertical through the oncoming eye. Report halogen, HID and LED separately, with spread. The true sensitivity may be larger or smaller. The present paper cannot say which.

**R1.2 A single multiplier cannot hold at all distances.** Even with correct data, the effect of aim depends on where the eye starts relative to the cutoff. With the paper's 0.48 m lamp-to-eye height difference, that angle is 0.55° at 50 m and 0.27° at 100 m. M must be a function of distance, mounting height and beam type, not of Δθ alone. Eq. (4) also fixes θ = 300′ and L_A = 1 cd/m². Please show sensitivity to both, especially on unlit roads.

**R1.3 "Most cost-effective glare lever" is not shown.** The paper has no cost-effectiveness analysis and no comparison with mounting height, intensity limits or aim inspection. The spectrum comparison also sets an arbitrary 1° of error against a fixed spectral change. Remove the claim or support it.

**R1.4 Table VII shows upper bounds, not typical Calgary exposure.** S/(200K) holds only when both vehicles are on the same curve, which needs a grade change of at least S/K. That condition is not stated:

| Curve | Grade change needed |
|---|---|
| Calgary crest, K=7, 65 m | 9.3% |
| Calgary sag, K=6, 65 m | 10.8% |
| Calgary crest, K=15, 85 m | 5.7% |
| Alberta crest, K=17, 104 m | 6.1% |

The route's own K=15 crests change grade by only 3% and 4%, so they never reach the tabulated condition. "Vertical-curve geometry on Calgary streets displaces an oncoming eye … by 1–3°" should read "up to", at minimum K. A real estimate needs surveyed profiles.

**R1.5 "An order of magnitude more than levelling residuals" does not match Fig. 6.** The figure shades the 0.44° residual. The largest crest shift is 2.7°, a ratio of 6, and the range 1–3° gives 2 to 7. The phrase holds only against the 0.06° best case. The comparison also omits duration: crest exposure is brief, while a levelling error persists.

**R1.6 Crests and sags are merged.** By the paper's own account, sags move the eye *away* from the high-intensity zone. The conclusion nevertheless cites "1–3° off-axis at crests and sags" as evidence of a residual glare problem. Only the crest values support that.

### Minor comments
- With three points, two coefficients and a forced zero, Eq. (3) is an exact interpolation, not a "fit". It has no residual and no uncertainty.
- The code clips M_aim at 1.5° and applies only the linear term to downward errors. Neither choice is in the paper, yet Table VI reports M = 13.5 at 1.05°.
- The oracle row has ΔW = −0.61 from dynamic pitch alone. This suggests a limit to semi-static levelling and deserves discussion once M_aim is corrected.

**Recommendation: Reject, resubmission encouraged.**

---

## Reviewer 2: vehicle dynamics, estimation and code

**Summary.** A half-car simulation over a synthetic 12 km route compares levelling strategies. Gated stop-referenced (SR) estimation with sensitivity calibration performs best before an in-motion load change.

**Strengths.** The code runs as supplied and reproduces the results. Seeds are fixed, assumptions are collected in one place, ablations are included, and the in-motion failure is disclosed. I ran additional tests on a scratch copy. Unless noted, they use the mid-size car, class C, and 60 sensor units, so small differences from Table VI are expected.

### Major comments

**R2.1 The MathWorks vehicle is implemented at half its cited stiffness and damping.**
The cited page [49] writes the axle forces as `2K_f(…) + 2C_f(…)`, so 28 and 21 kN/m are per-wheel values. `state_space()` uses them once per axle (`levelling_sim.py:83-84`). The paper then calls the resulting 5.9° trunk pitch "unrealistically large" and says the MathWorks defaults "overstate load pitch". Most of that comes from this error:

| | As published | Springs and dampers doubled |
|---|---|---|
| Pitch, 250 kg trunk | 5.90° | 3.24° |
| Pitch, 0.75 g braking | −2.94° | −1.63° |
| SR gated, P95 whole route | 1.53° | 0.77° |
| SR gated + EOL, P95 before slide | 0.22° | 0.09° |

The published −2.94° was also used as a plausibility check against measured braking pitch [51]. That agreement no longer holds.

The same question applies to the tyre stiffness (200 kN/m) and unsprung mass (40 kg). They come from a *quarter-car* paper but are used per axle for both vehicles. Doubling them changes the mid-size results modestly (SR gated P95 0.46° to 0.40°; trunk pitch 1.90° to 1.69°).

*Required:* Correct the parameters, rerun everything, and revise Table V, Fig. 4 and the text. The correction appears to help the paper, because it removes the anomaly in R2.2(b).

**R2.2 "Naive is worse than no levelling" is not a general result.**

(a) *It comes from one event.* Removing the single 6 m driveway creep and changing nothing else gives:

| Strategy, P95 whole route | With creep | Without creep |
|---|---|---|
| None | 2.71° | 2.71° |
| SR naive | 3.14° | **1.04°** |
| SR gated | 0.46° | 0.46° |

Without that event, naive levelling is much better than none. Even with it, the pre-slide P95 values are almost equal (Table VI: 2.69° and 2.71°).

(b) *It reverses on the paper's second vehicle, and this is not reported.* In the stored MathWorks results:

| Strategy, P95 whole route | Class B | Class C |
|---|---|---|
| None | 8.18° | 8.18° |
| SR naive | **1.32°** | 1.77° |
| SR gated | 1.48° | 1.48° |
| SR gated, no settling | **1.18°** | **1.13°** |

Here naive levelling is far better than none, and *removing* settling improves the proposed method. Fig. 4 shows the class C values, but the text says only that this case confirms sensitivity calibration as "the decisive feature". Results that go against the thesis must be discussed. With the stiffness corrected (R2.1), the ordering returns to the one claimed.

*Required:* Report how often creep events occur, or sweep their frequency and size. Limit the claim to "can be worse than no levelling after an undetected creep".

**R2.3 The headline number is selective.** The abstract gives P95 = 0.06° for the best variant before the snow slide. It omits:
- the whole-route P95 of 0.39° with calibration and 0.44° without;
- 30–32% of driving time outside the ±0.25° target;
- the proposed design *without* optional calibration, which misses the target even before the slide (0.34°, 10% of time outside). Yet the Section V-D heading says "Gating plus settling meets the target".

Both results belong in the abstract.

**R2.4 The scenario favours the settling window.** The reference is averaged 2.5–3.5 s after standstill, and no load event in the simulation begins sooner than 10 s after a stop. Passengers often open doors at once. I moved the three later load events (passengers in, trunk unloaded, passengers out) to start soon after standstill, each with a 3 s ramp. For SR gated + EOL:

| Load change starts | P95 whole route | P95 before slide |
|---|---|---|
| As published | 0.39° | 0.06° |
| 2.0 s after stop | 0.95° | 0.21° |
| 0.5 s after stop | **1.85°** | 0.41° |

This is a second blind spot, comparable to or larger than the snow slide, and the paper does not mention it. Door signals are listed in Section IV-B but are not used in Algorithm 1 or the code. They are the obvious remedy.

**R2.5 The text disagrees with the code or results in several places.**

| Statement | Finding |
|---|---|
| Creep "was read as a −3.4° load change" | The car stops partway through the transition. Grade goes from 8.4% to 11.4% and body tilt changes by **1.9°**. The −3.4° is the nominal 6% grade break, not a result. Fig. 3 also shows a step of about −2°. |
| "Class B and C produced identical levelling statistics" | True for some strategies only. SR naive is 2.94° vs 3.10°, no settling 0.70° vs 0.75°, no motion gate 2.39° vs 2.54°. |
| Motion gate uses "wheel-tick odometry (4 cm)" | The gate also uses the simulator's true speed, `& ~moving` (`levelling_sim.py:407-410`), which a real ECU does not have. With ticks alone the result barely changes (0.49° vs 0.46°), so this is a disclosure error, not an inflated result. Fix it anyway. |
| Plausibility limit is "full-load pitch plus margin" | The code uses 10°, over three times the mid-size full-load pitch, so in practice it never acts. Plausibility is claimed as a contribution but is untested. |
| "No motion gate" ablation | It also disables the plausibility check (`:438`), so it removes two features. |
| Calibration reduces sensitivity error to ±1% | The code also cuts cross-axis error tenfold (`:601`). This is not stated. |
| Code "runs in under two minutes" | The README says about 3 minutes. |

**R2.6 Error has no path back to zero.** The correction is a running sum of differences with no absolute reference. The −0.35° left by the snow slide is permanent, and later errors add to it. One 40-minute drive with 16 stops cannot show this. Simulate weeks of use with repeated loading, parking and thermal cycles, and specify a reset or in-motion correction. The paper credits later Koito patents with exactly this function, so the proposed design is behind the prior art it cites.

**R2.7 Important disturbances at standstill are missing.** The 0.06° figure is close to the 0.05° actuator step, which suggests the model omits what would dominate in practice. Missing items include suspension friction and hysteresis, brake-hold release, engine vibration, occupant movement, wind, actuator backlash, mounting compliance, and thermal gradients between sensor element and temperature reading. Longitudinal load transfer on grades is also omitted. I estimate it at about 0.2° on a 7% grade for the mid-size car before any anti-pitch reduction.

**R2.8 The baselines are weak.**
- The rear axle-height sensor is calibrated on a rear-seat load and then tested mainly on trunk loads. Calibrating it on the trunk load cuts its P95 from 0.81° to **0.34°**, better than the uncalibrated proposed design over the whole route (0.44°). The reported weakness is largely a calibration choice.
- No front-plus-rear sensor system is included, although that is the natural reference.
- The camera model is invented, so its ranking carries no evidence. Remove it or label it as illustrative in the table.
- Ideal manual levelling has a lower pre-slide P95 than uncalibrated SR gated (0.29° vs 0.34°). This should be mentioned.

**R2.9 The thermal conclusion is not tested by the simulation.** In-route, removing compensation changes nothing meaningful (pre-slide P95 is 0.31° without it and 0.34° with it). "Essential" rests on a separate calculation, |d_x| × 60 K, for an algorithm that stores a reference across key-off. Algorithm 1 does not do this, and the code assumes the module stays powered while parked. Specify the key-off behaviour and simulate it. The drift limits are also sampled as hard bounds, although the limitations section calls them *typical* values. "Maximum 0.17°, no units over 0.25°" is therefore not a worst case.

### Minor comments
- The 300 units share one drive, one road realisation and one load schedule. The P95 values reflect the script's timing as much as estimator quality. Randomise the schedule and report intervals.
- The `run_manual` docstring says five detents to −2.0°; the code uses six to −3.0°.
- README and notebook section and table numbers do not match the PDF (the README calls vertical curves Table V; the PDF has Table VII).
- "Validation" should be "simulation study" throughout. Nothing has been validated against measurements.

**Recommendation: Major revision.**

---

## Reviewer 3: experimental design, statistics and scholarship

**Summary.** I reviewed the protocol, novelty claims, sourcing and reporting.

**Strengths.** The simulation-only status is stated on page 1, in Section V and in the README. The authors disclaim the core principle as prior art. The sample-size figures reproduce (34, and 45 with Bonferroni), and using an ordinal model as a robustness check is good practice.

### Major comments

**R3.1 The novelty statement is contradicted by the cited patents.** The conclusion says quality depends on "implementation details that patents leave unstated", naming settling and motion gating. Three cited patents disclose settling:
- **RE49,609 [13]:** reference taken when the sensor "becomes stable after the vehicle speed obtained by the vehicle speed sensor 312 became 0", with a fixed delay as an alternative.
- **EP 2402212 [14]:** "a predetermined time has passed after the detected value of the vehicle speed sensor 312 becomes 0".
- **US 9,969,321 [15]:** "after predetermined time (for example, 1 to 2 seconds) elapses".

The paper itself credits [14] with plausibility logic. I found no creep or wheel-pulse gating in the portions I could read, so that may be the real novelty. The patents were only partly read, and a full search is needed first. *Required:* correct the conclusion and add a feature-by-feature comparison with the patents.

**R3.2 The bibliography is not fit for submission.** The *printed* list contains working notes such as "verify exact title", "title paraphrased", "third author initials not confirmed", "venue inferred from file name; confirm", and "authors and title not recorded in our notes; verify before submission". Section VII-B also says the R48 load cases were "not extracted verbatim in our notes". An author must have read and correctly identified every source. R1.1 shows what happens otherwise: entry [8] is itself marked "slide title paraphrased".

Corrections I could establish:
- **[50]** is J. G. Telles Ribeiro and A. Cunha Jr., "Scenario-driven optimization of passive vehicle suspensions: explaining the effectiveness of asymmetric damping", *J. Vib. Eng. Technol.*, 2026. It labels class C "Unpaved roads and damaged pavements". Please justify using that for a whole urban route.
- **[8]** is titled "Has Headlight Glare Worsened in the New Millenium?" (spelling as in the source).
- **[1]** is cited for the survey results, but the page I read describes the consultation and gives no results. The figures come from news coverage [2]. Cite the actual source.

**R3.3 Survey evidence needs a caveat.** The 361 000 responses came from an open consultation, not a probability sample. People bothered by glare are more likely to respond, so 92% is not a population estimate. State this in the abstract or drop the percentage there.

**R3.4 The protocol's hypotheses, designs and criteria do not line up.**
- **H6 cannot be tested as described.** It compares levelled-loaded with unloaded driving, but E4 manipulates only aim offset (0, 0.25, 0.5, 1.0°). No levelling condition is defined.
- **H6 mixes two tests.** "Not worse by more than 0.5" is non-inferiority; the analysis is two-sided equivalence. Choose one and report its power.
- **H1 conflicts with the calibration specification.** A ±1% residual on each axis gives a P95 error of about 0.12° at 8° tilt, above the 0.05° limit.
- **H2 conflicts with the simulation and its own criterion.** It requires ≤0.1° over 60 K. The simulation predicts P95 0.12° and a maximum of 0.17°, and the pass limit is 0.15°.
- **E3 is predicted to fail.** It requires P95 ≤0.3° and ≤5% of time outside ±0.3°. With an in-motion load change, the simulation gives 0.39° and 26%. State whether E3 includes one.
- **H7 and E4 disagree:** ±0.5 in one, RMSE ≤0.7 in the other.

**R3.5 Power assumptions are unsupported.** The SD of differences (1.0) has no source. The design has repeated measures, several distances and two age groups, so a simulation-based power analysis for the planned mixed model would be more suitable. Describe blinding to condition and how participants are protected from glare at +1.0°.

**R3.6 Cost claims are inconsistent.**
- Table IV without actuators sums to US$7.5–13.4, not "≈6–12".
- Actuators are US$8–16 per *pair* in Table IV but US$70.99 *each* in Table IX. A 100k-unit price does not describe a retrofit.
- "Roughly the cost of a single workshop aim adjustment" has no source.

**R3.7 "Open" is not yet true.** The manuscript gives no repository address, the repository has no licence, and the acknowledgment says code is "available from the author". Publish an archived version with a DOI and a licence, or remove "open".

### Minor comments
- The abstract is about 315 words; IEEE journals typically allow 150–250. The introduction's contribution paragraph breaks mid-argument ("claim the following, narrower contributions: Calgary, Alberta, is used…").
- The Transport Canada/ESV study [31] is described twice in nearly the same words (II-B and II-C).
- Three contributions (model, simulation, protocol) compete for space. Consider moving the protocol to a registered report.
- The fail-safe drives the lamp to maximum dip, while Section V-D calls a beam 3° low "worse than useless". Discuss the visibility cost.
- Check whether the cited 2019 text of UN R48 is current, given the 2027 and 2030 changes the paper mentions.
- If generative AI contributed to text, code or figures, disclose it as the target journal requires.
- `refs.bib` holds uncited entries for named university staff. Remove them before the repository becomes public.

**Recommendation: Major revision.**

---

## Suggested order of work

1. **Replace Eq. (3)** using real beam data, or remove the irritation model. Update the abstract, Table VI, Section V-G, the conclusion and the README.
2. **Correct the vehicle parameters** (R2.1), gate and plausibility code (R2.5), then rerun.
3. **Add scenarios:** prompt door opening, creep sweep, random schedules, multi-week use, key-off thermal case, fairer baselines.
4. **Rewrite the claims:** whole-route result in the abstract, conditional wording for naive levelling, "up to" for curve geometry, corrected novelty statement.
5. **Open and verify every reference**, then clear all notes from the bibliography.
6. **Align the protocol** with the corrected simulation.

The finding most likely to survive is also a useful one: stop-referenced levelling is sensitive to creep, early load changes, sensitivity error and in-motion load changes, and each can be quantified.

---

## Appendix A: Reproduction and checks

| Check | Result |
|---|---|
| Rerun `levelling_sim.py` against stored results | Levelling statistics identical; total-pitch statistics agree within 1e-10. The README's claim is confirmed. |
| Table VI against `results.json` | Spot checks agree after rounding |
| Eq. (2), worked-example arithmetic, Table VII, Eq. (6) | Arithmetic correct (inputs to Eq. (3) are not; see R1.1) |
| Thermal calculation (0.65°, 64%, 0.12°, 0.17°) | Reproduced |
| Sample sizes 34 and 45 | Reproduced |
| Rear-sensor calibration, creep, load timing, tick-only gate, stiffness | New tests, reported above |

The new tests ran on a scratch copy; no repository code was changed. They use 60 units, one road realisation and one schedule, so treat them as indicative.

## Appendix B: Sources checked

| Source | Outcome |
|---|---|
| [8] Bullough slides | Opened; slide 16 read directly. Contradicts the paper's use. |
| [49] MathWorks example | Opened; parameters match, factor of 2 missed |
| [13], [14], [15] Koito patents | Partly read; settling disclosed |
| [50] arXiv 2605.05235 | ISO 8608 values confirmed; tyre and unsprung values seen only in a machine summary |
| [1] Transport Canada page | Opened; no results on the page |
| [2] Global News | 361 438 responses, 53% daily and 97% oncoming confirmed; 65% seen only in a machine summary; 92% equals the reported 69% + 23% |
| [48] AIS2IH datasheet | **Not verified** (download timed out). Check whether ±20 mg, ±0.2 mg/°C and ±10% are typical or guaranteed. |
| All other references | **Not checked** |
