# Shortened schedules on three endpoints

Research analysis added on 2026-12-25. It is not used by the web calculator and changes none of its results.

`feasibility.py` reads the posterior samples shipped in `draws/` and scores once-daily schedules against 70 Gy in 35 fractions over 47 days on three endpoints:

- **Tumor:** change in effective tumor BED under the fixed-onset and the calibrated dose-dependent repopulation models (functions in `hypno_contrast.py`).
- **Acute mucosa:** the Fowler 2003 acute BED with its 59 to 61 Gy10 tolerance zone, and the odds ratio of severe mucositis from the trial-count fit (`draws/early_fit_draws.csv`).
- **Late effects:** change in EQD2 at an assumed α/β of 3 Gy (range 2 to 4.5), with two sensitivity scenarios (α/β 0.85 Gy, and 0.29 Gy per day of shortening down to day 21).

Run from the repository root:

    python3 tools/shortened_schedules/feasibility.py draws tools/shortened_schedules/output
    python3 tools/shortened_schedules/hypno_contrast.py draws tools/shortened_schedules/output
    python3 -m pytest tests/python/test_shortened_schedules.py -q

Outputs in `output/`:

- `schedules.csv`: eight named schedules against the reference.
- `window.csv`: for 15 to 35 fractions at 5 per week, the total dose with the same tumor effect as the reference (median and 95% interval, both models), the dose with the same late effect, and the doses at which the Fowler acute BED is 59 and 61 Gy10.
- `hypno.csv`: the HYPNO test arm (55 Gy in 20 fractions, 26 days) against its own control arm (66 Gy in 33 fractions at 6 per week, 38 days).
- `contrasts.csv`: tumor contrasts only, from `hypno_contrast.py`.

These results have not been reviewed outside the author group and have not been published. The mucositis odds ratios are model outputs for radiation schedules alone and are not patient risk estimates. Record: `docs/development/2026_12_25_shortened_schedules_analysis.md`.
