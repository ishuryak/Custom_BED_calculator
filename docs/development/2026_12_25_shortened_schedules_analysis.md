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
