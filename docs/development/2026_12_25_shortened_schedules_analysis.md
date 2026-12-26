# Shortened schedules scored on three endpoints (2026-12-25)

**What moves:** nothing in the calculator. This adds a research analysis under `tools/shortened_schedules/` that reads the shipped posterior samples. No app code, fit or shipped draw file changed.

## Why

Igor Shuryak asked on 2026-12-25 for an assessment of shortened fractionation for head and neck cancer that considers tumor control, early and late toxicity together, under both versions of accelerated repopulation. Earlier project notes compared 55 Gy in 20 fractions only with 70 Gy in 35 fractions over 47 days. HYPNO's control arm was 66 Gy in 33 fractions at 6 per week over 38 days, so the trial comparison needed its own contrast.

## What was computed

- Tumor: effective BED contrasts with the fixed-onset model (1,000 distinct samples) and the calibrated dose-dependent model (4,000 paired rows).
- Acute: Fowler 2003 acute BED (α/β 10 Gy, onset 7 elapsed days, 0.79 Gy10 per day, zone 59 to 61 Gy10), and the trial-count fit (4,000 samples, repair half-time 3.2 h, onset fixed at 7 days).
- Late: EQD2 at α/β 3 Gy (2 to 4.5), plus the two scenarios already in `R/bed_models.R` (α/β 0.85 Gy, and 0.29 Gy EQD2 per day beyond day 21).
- Dose window: for each number of fractions, the smallest dose that reaches the reference tumor effect, per sample.

## Results (posterior medians, 95% intervals)

| Fractions (days) | Tumor-equivalent dose, fixed onset (Gy) | Tumor-equivalent dose, dose-dependent (Gy) | Late-equivalent dose (Gy) | Fowler zone, 59 to 61 Gy10 (Gy) |
|---|---|---|---|---|
| 30 (40) | 64.1 (61.9 to 65.8) | 66.1 (62.1 to 67.6) | 66.9 | 68.6 to 70.0 |
| 25 (33) | 59.9 (56.8 to 62.2) | 62.1 (58.3 to 64.8) | 63.3 | 63.0 to 64.3 |
| 20 (26) | 56.3 (53.1 to 59.0) | 57.8 (54.0 to 61.7) | 58.9 | 57.0 to 58.3 |
| 15 (19) | 52.1 (48.4 to 55.5) | 53.2 (49.2 to 57.8) | 53.4 | 50.6 to 51.8 |

HYPNO test arm against its own control: effective tumor BED −4.8 Gy (−7.7 to −0.5) with fixed onset and −3.0 Gy (−5.6 to −0.1) with dose-dependent onset. Predicted hazard ratios 1.23 (1.02 to 1.46) and 1.14 (1.01 to 1.32); HYPNO reported 1.098 (90% CI 0.93 to 1.30). The trial-count mucositis fit predicts an odds ratio of 1.54 (1.17 to 2.00) for the radiation schedules alone, against 0.86 computed from the reported counts (190 of 373 and 208 of 380).

## Decisions and findings along the way

- **Reference for HYPNO.** The contrast uses HYPNO's own control arm. The −1.9 Gy figure in earlier notes is against 70 Gy in 35 fractions and understates the difference between the trial's arms, because the accelerated control is itself +2.7 Gy (0.1 to 6.5) under the fixed-onset model.
- **Non-monotone samples.** In about 2% of dose-dependent samples the effective BED does not rise steadily with dose (very small α with an onset that moves earlier as dose rises). Plain bisection failed its bracket check, so the isoeffective dose is the first crossing on a 0.25 Gy grid, refined by bisection. No sample lacked a crossing below 120 Gy.
- **Window share near the reference.** The share of samples with a window is not informative for 31 to 34 fractions, where all curves converge on 70 Gy.
- **Considered and not done.** A threshold on the trial-count mucositis odds ratio as an upper dose limit: no accepted threshold exists, so only the Fowler zone bounds the window. Fitting late effects: not attempted.

## Tests

`tests/python/test_shortened_schedules.py`, 8 tests. Each of the first seven was observed to fail when the line it protects was changed (repair half-time, Fowler clock, sign of the late time term, weekday rule, late-equivalent dose root, reference overall time, first-crossing rule, Fowler limit sign). They check the treatment calendar, the early evaluator against `tests/testthat/fixtures/early_fit_evaluator.json`, the tumor contrasts recorded in `docs/refit_explainer/`, and that the shipped CSV files equal a fresh run.

Verification, 2026-12-25, on the branch `shortened_schedules_2026_12_25` (base `b2c4cfe`): `python3 -m pytest tests/python/test_shortened_schedules.py -q` gives 8 passed.

## Limits

Not reviewed outside the author group. Late effects are assumed, not fitted. The Fowler zone comes from historical schedules. The trial-count mucositis fit pools grading scales and is not a patient risk model.

## Revision after the external audit of 2026-12-25

**What moves:** nothing in the calculator. In this research analysis, `window.csv`, `schedules.csv` and `hypno.csv` gained columns and `contrasts.csv` lost two rows. No value that was already in these files changed.

The audit (`HNSCC_BED_manuscript_and_trial_influence_audit_2026-12-25.md`, kept outside this repository) was checked against the files before anything was changed. Its numbers reproduced: sampler divergences in all 19 leave-one-trial-out folds of the dose-dependent model (415 in total, `fit/output_refit_2026_10_25c/loso_dd.json`), the paired counts (471 of 4,000 for 60 Gy in 25 fractions, 268 for 55 Gy in 20), the common dose range of 0.49 Gy at 20 fractions, and the trial-removal tables.

Changes, with the reason for each:

- **Shares were scored at the late-equivalent dose even where the acute zone was lower.** For 20 fractions the late-equivalent dose is 58.88 Gy and the 61 Gy10 dose is 58.28 Gy. `window_row` now scores at the upper limit `U61 = min(late, acute 61)` and at `U59`, and keeps the old columns.
- **Marginal shares were read as if they were joint.** `score` now also returns the share under both models in the same paired row. For 60 Gy in 25 fractions: fixed onset 53%, dose-dependent 13%, both 12%.
- **A tumor ratio was labeled as a hazard ratio and compared with a noninferiority margin.** The rows `share_draws_ratio_above_1.30` were removed from `contrasts.csv`. `hypno.csv` now names the quantity a model ratio and adds the implied difference in locoregional control (−7.3 and −4.6 percentage points against −0.5 observed).
- **The observed HYPNO mucositis odds ratio was not computed.** `odds_ratio_wald` gives 0.86 (0.64 to 1.14) from the published counts.
- **The loaders accepted damaged posterior files.** `load_tumor` now checks row counts, pairing, finite and positive values, equal shared parameters and the anchor.
- **No measure of dependence on single trials existed.** `influence_tumor.py`, `influence_acute.py` and `clock_sensitivity.py` were added. Removing any one of six trials (CAIR, CHART, Ghoshal, RTOG 9003, TROG 91.01, Yamazaki) reverses the sign of the likelihood estimate for 60 Gy in 25 fractions (+0.23 Gy with all trials). 55 Gy in 20 and 54 Gy in 18 stay negative and 65 Gy in 30 stays positive in all 19 fits. Nominal overall times raise the share for 55 Gy in 20 fractions from 18% to 55% (fixed onset).

Decisions: the accepted fits are retained and the Fowler model stays the default acute model, as the audit recommended. The Bayesian two-stage removal of each tumor trial (19 fixed-onset refits and their dose-dependent calibrations) was not run. The audit states that it is needed only if posterior influence is to be claimed, and nothing here claims it.

Dismissed or deferred: the unit label "Gy·day" for the dose-dependent onset constant in `tools/build_model_methods.py:53` and `draws/model_methods.json` should read Gy of BED. It is shipped calculator metadata, so it is left for the held 4.8.1 repairs and not changed on this research branch. The replay of the calculator's fitted-toxicity research list for each removed trial (R code) was not run.

Tests: `tests/python/test_shortened_schedules.py`, 22 tests. Each new test was observed to fail when the line it protects was changed (anchor check, duplicate check, odds ratio at the limit, paired count, Wald standard error, HYPNO control arm, tolerance sign, clamp of the common range, sign of the chemotherapy term). Two changes stayed green because a second check catches the same damage: removing the equality check on g is still caught by the anchor check, and removing the finite check is still caught by the positivity check.

Verification, 2026-12-25, branch `shortened_schedules_2026_12_25`: `python3 -m pytest tests/python/test_shortened_schedules.py -q` gives 22 passed (8 passed before this revision, at `fc43058`). `influence_tumor.py` with 15 random starts: 26 s on 8 workers.

## Second revision, 2026-12-25: late assumptions at the decision and overall times of single trials

Decision by Igor Shuryak on 2026-12-25: implement the review of the revised manuscript. For this folder that meant two additions and one guard, with no change to any stored value.

- **`window_late.csv` (in `feasibility.py`).** The dose limits were computed under one late assumption. The common range is now also computed under a late α/β of 2 Gy, of 0.85 Gy, and of 3 Gy with a time factor, one at a time. At 30 fractions the range is +0.78 Gy (primary), +0.30, −0.48 and −0.59 Gy. At 25 fractions it is +1.20, +0.25, −1.28 and −1.35 Gy. Combined assumptions were not computed, because the two harsher ones are stress tests.
- **`time_convention.py`.** 26 likelihood fits of the fixed-onset model (17 starting points each, 33 s on 8 workers), each checkpointed and reused only when data, code, starting points and seed match. Replacing the overall times of one trial by its nominal times reverses the sign for 60 Gy in 25 fractions only for RTOG 83-13 (+0.23 to −0.12 Gy), whose times are derived from its scheme. Replacing all delivered times gives +3.60 Gy. These are point estimates without priors, and the dose-dependent model was not refitted.
- **Filters.** `INFLUENCE_FAMILIES` and `TIME_CASES` refuse unknown names, and a subset is written to its own file and never over the complete table. Before, a mistyped trial name ran the full-data fit alone and replaced the table.
- `window_row` refuses a reference other than 70 Gy in 35 fractions at 5 per week, because the late-equivalent dose inside it is defined for that reference.

Not done: Bayesian refits with changed overall times for single trials, and the guard on the sum of squared fraction sizes in `fit/fit_refit.py` (fit code of the calculator, left for a calculator release).

Tests: `tests/python/test_shortened_schedules.py`, 28 tests (6 added). The same tests ran red against the previous revision of this folder (missing functions and files), and the copies of the scripts are byte-identical to those of the manuscript repository.

## Third revision, 2026-12-26: safeguards after a review of the analysis

**What moves:** no result. Every output file is byte-identical after a full rerun.

A review of the analysis and of its unpublished write-up reproduced all ten output files and recommended keeping the fits. It found four places where the code could accept a wrong input without a message. Igor Shuryak asked on 2026-12-26 to implement the review, with local commits only.

- **Loader of the trial table (`fit/fit_refit.py::load`).** The fraction components were used only when every row had both, otherwise every arm fell back to n × d. Options: (a) keep the fallback and print a warning, (b) require both values on every row whenever either column exists, and keep the fallback only for a file with neither column. Chosen: (b), because a warning in a long fit log is not read and the 2018 table (no component columns) must still load. The Stan data hash of the main fit was recomputed after the change and equals the recorded one, so no stored fit is affected. `draws/model_methods.json` was rebuilt because it records the hash of this file.
- **Checkpoints of the likelihood refits.** A record now holds the fit only, with an identity (data, stored full-data fit, reduced design, code, support, starts, seed) and a digest. It is reused only when all match and the optimum is verified again on the current design. Scores are recomputed at every run, so a new scored schedule never needs a refit and a stored score is never read. Considered and not chosen: including the script hash in the identity, which would force 46 refits for a change of a comment.
- **Overall-time comparison.** Each conditional file is checked before any arithmetic (non-empty, finite, a true gate flag, distinct samples, matching parent).
- **Profile figure.** The prior of λ + g is drawn from its exact density.

Cost: the 46 refits took about 3 minutes on 8 workers. Tests: `tests/python/test_shortened_schedules_2026_12_26.py` (the same tests run in the manuscript repository) and `tests/python/test_fit_refit_components.py`. Not done: the weekday-start diagnostic for RTOG 83-13 suggested in the review, which is exploratory.
