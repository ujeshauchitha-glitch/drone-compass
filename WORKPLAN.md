# WORKPLAN.md — from accepted abstract to full manuscript

Written 2026-12-07. **Hard deadline: full manuscript uploaded to the ION Abstract Management Portal by 1 February 2027** (peer reviewed once; "must be representative of the original abstract"; manuscripts not meeting peer review in the first review are not re-reviewed; corrections allowed to 23 April 2027). Internal target: upload by **28 January 2027**. Owners are suggestions, to be confirmed with the team.

## 0. Things only the team can supply (blocking)
* The **author kit** from ION (page limit, template, figure rules, reference style, whether Distribution/ITAR statements are needed). Everything below is sized without it.
* Confirmed author list and affiliations; who presents (in person, pays registration, attends the speakers' breakfast).
* Whether a faculty co-author/advisor will review.

## 1. Science gaps to close before writing (highest value first)
| # | Gap (from `REVIEW.md` / abstract limits) | Work | Owner | Target |
|---|---|---|---|---|
| 1 | Benefit at σ_rp below 0.3°/axis is unknown (the abstract says so) | **DONE 2026-12-07 (Amendment 4):** benefit saturates (≈ 50–55 % in the two regimes; base setting stays at 16–19 % at 600 s); see CHANGELOG | Ujesha | done |
| 2 | Radical-pair error model is isotropic Gaussian; real bound is direction-dependent and has ambiguity outliers (objection 5) | Design + implement a direction-dependent covariance from the Stage 2 Fisher information and an outlier model (≤ 5 % mode switches) in the calibrated filter; re-run the decision subset | Ujesha / Bibhab | 22 Dec |
| 3 | Scenario too gentle (objection 9) | Add one aggressive trajectory (higher tilt, faster yaw, vibration) as a pre-specified variant; re-run the decision subset | Bibhab | 22 Dec |
| 4 | Ren et al. optimised-signal comparison is off by ≈ 12× | Check the geometry assumptions (1-D head angle, inclination prior, uniform prior); decide whether to explain or just state | Nilesh | 22 Dec |
| 5 | Multiplicity / thresholds (objection 10) | Report effect sizes with CIs for all 270, add a false-discovery check (permute run pairing), state the 20 % threshold as a convention | Ujesha | 5 Jan |
| 6 | Position-level (not attitude) relevance (objection 6) | **Decision needed.** Recommended: do not build position estimation; state attitude-only scope clearly and show how yaw error propagates to horizontal position error over a stated path length as a simple analytic bound | Team | 15 Dec |

## 2. Verification and references (Nilesh lead)
* Read in full and verify every cited paper; resolve `open_questions.md` #1–#7 (Guo 2017 "quantum Fisher information" paper must be read and positioned against our Cramér–Rao analysis; Procopio & Ritz JCP 2020; Player & Hore; Xu 2021 wording "in vitro, fields stronger than Earth's"; arXiv 2504.08167 is Q-CTRL).
* Extend the prior-art search beyond web search (IEEE Xplore, Scopus, Google Scholar, patent families) and record queries.
* **Candidate-materials table** (material, temperature, orientation method, contrast evidence, stability): cryptochrome/FAD, synthetic carotenoid–porphyrin–fullerene triad (120 K), engineered flavin proteins. Required reading first; none of this was verified in depth.

## 3. Manuscript (draft in this order; target ≈ 6–8 pages until the author kit says otherwise)
Structure: `paper_outline.md`. Draft by section, every number generated from `results/` (claims check) and no word "demonstrated/validated/real-time".
| Section | Owner | Draft by |
|---|---|---|
| 1 Introduction, 7 Conclusion | Ujesha | 3 Jan |
| 2 Background and prior art | Nilesh | 3 Jan |
| 3 Models (spin, sensor, filter, calibration) | Ujesha + Nilesh (3.1–3.2 verification) | 10 Jan |
| 4 Validation (gate table incl. failures, independent filter, bugs found) | Bibhab | 10 Jan |
| 5 Results (requirements, ambiguity, pre-registered NO, calibrated study, observability, sensitivity) | Ujesha | 10 Jan |
| 6 Limits and threats to validity | Team (from `REVIEW.md`) | 10 Jan |
| Figures/tables from `results/`, reference list, code-release package | Bibhab / Nilesh | 15 Jan |

## 4. Review and submission
* 11–25 Jan: internal red-team using `REVIEW.md` (each objection answered or stated as a limit); Nilesh checks every claim and citation; Bibhab checks every number against the simulation outputs; faculty read if available.
* 26–28 Jan: final consistency check against the accepted abstract (`portal_submission.md`); any deviation from the abstract is stated and justified; upload; keep 29 Jan–1 Feb as buffer only.

## 5. Rules carried over
Pre-registration discipline: any new analysis gets a dated amendment committed **before** it runs; failed gates and negative results stay in the paper; the calibrated study is always reported next to, never instead of, the pre-registered NO; no result is called measured.
