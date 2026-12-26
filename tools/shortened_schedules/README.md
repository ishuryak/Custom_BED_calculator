# Shortened schedules on three endpoints

Research analysis added on 2026-12-25. It is not used by the web calculator and changes none of its results.

`feasibility.py` reads the posterior samples shipped in `draws/` and scores once-daily schedules against 70 Gy in 35 fractions over 47 days on three endpoints:

- **Tumor:** change in effective tumor BED under the fixed-onset and the calibrated dose-dependent repopulation models (functions in `hypno_contrast.py`).
- **Acute mucosa:** the Fowler 2003 acute BED with its 59 to 61 Gy10 tolerance zone, and the odds ratio of severe mucositis from the trial-count fit (`draws/early_fit_draws.csv`).
- **Late effects:** change in EQD2 at an assumed α/β of 3 Gy (range 2 to 4.5), with two sensitivity scenarios (α/β 0.85 Gy, and 0.29 Gy per day of shortening down to day 21).

Run from the repository root:

    python3 tools/shortened_schedules/feasibility.py draws tools/shortened_schedules/output
    python3 tools/shortened_schedules/hypno_contrast.py draws tools/shortened_schedules/output
    python3 tools/shortened_schedules/influence_tumor.py . tools/shortened_schedules/output
    python3 tools/shortened_schedules/time_convention.py . tools/shortened_schedules/output
    python3 tools/shortened_schedules/influence_acute.py . tools/shortened_schedules/output
    python3 tools/shortened_schedules/clock_sensitivity.py . ARCHIVE_DIR tools/shortened_schedules/output
    python3 tools/shortened_schedules/make_figures.py . tools/shortened_schedules/output/window.csv FIGURE_DIR
    python3 -m pytest tests/python/test_shortened_schedules.py tests/python/test_shortened_schedules_2026_12_26.py -q

Both loaders refuse posterior files that are damaged or not paired (4,000 rows, 1,000 fixed-onset parents with four dose-dependent rows each, equal α, α/β and g in the two files, and equal repopulation loss at 70 Gy in 35 fractions over 47 days).

Outputs in `output/`:

- `schedules.csv`: eight named schedules against the reference, with the share of posterior samples in which the tumor effect is at least that of the reference under each model and under both models in the same paired sample.
- `probes.csv`: the same for seven further prescriptions near the limits (66 and 67 Gy in 30 fractions, 62.5 and 63 Gy in 25, 56, 57 and 58 Gy in 20).
- `window.csv`: for 15 to 35 fractions at 5 per week, the total dose with the same tumor effect as the reference (median and 95% interval, both models), the dose with the same late effect, the doses at which the Fowler acute BED is 59 and 61 Gy10, the upper dose limit `U61` (the lower of the late-equivalent dose and the 61 Gy10 dose) and `U59`, and the shares, mucositis odds ratio and late change evaluated at those limits.
- `window_late.csv`: the common range of the two median tumor doses under the primary late assumption and under three others, one at a time (late α/β of 2 Gy, of 0.85 Gy, and 3 Gy with 0.29 Gy per day of shortening). Each has its own late-equivalent dose, its own upper limit against the 61 Gy10 acute edge, and the share of paired samples in which both models preserve tumor effect at that limit. Under the last two no range remains below 35 fractions. `grid61` is the highest dose on a grid of 0.05 Gy per fraction inside the primary range, if any.
- `hypno.csv`: the HYPNO test arm (55 Gy in 20 fractions, 26 days) against its own control arm (66 Gy in 33 fractions at 6 per week, 38 days): tumor contrasts, the structural model ratio exp(−αΔE) (a hazard ratio only under proportional hazards), the implied difference in 3-year locoregional control, and the observed mucositis odds ratio from the published counts (190 of 373 against 208 of 380, log-Wald interval).
- `contrasts.csv`: tumor contrasts only, from `hypno_contrast.py`.
- `influence_tumor_likelihood.csv`: the fixed-onset model refitted by maximum likelihood with each of the 19 trials removed (17 starting points per fit). It has no priors and does not refit the dose-dependent model, so it shows the direction and approximate size of the influence of a trial on a point estimate and not on the posterior shares. Each fit is checkpointed and reused only when the data, code, starting points and seed match.
- `time_convention_likelihood.csv`: the same likelihood fit after the overall times of one trial at a time (18 trials), of all arms with delivered times, of all arms with planned or derived times, or of all 38 arms were replaced by nominal times, and after four alternative assumptions for single arms. Replacing the times of RTOG 83-13 alone reverses the sign for 60 Gy in 25 fractions (+0.23 to −0.12 Gy). No single trial reverses 55 Gy in 20 fractions. `TIME_CASES=a,b` limits the variants for a smoke test and then writes `time_convention_subset.csv`. Unknown names are refused, as they now are in `INFLUENCE_FAMILIES`.
- `influence_acute.csv`: the mucositis fit with each of the 22 trials removed, read from the saved step 6 refits (`docs/development/2026_11_10_early_toxicity/step6_review/cache/`, which is not in the repository, so this file can be regenerated only where those refits exist).
- `clock_sensitivity.csv`: shares at fixed doses with delivered and with nominal overall times in fitting. `ARCHIVE_DIR` is a folder with the full posterior files of both the main fit and the nominal-time fit (`fit/output_refit_2026_10_25c_main` and `_nominal_clock`), which are not in this repository. The script refuses an archive with a missing or non-finite value, a missing gate flag, a repeated sample or a parent that does not match (2026-12-26).

The influence analyses were added after the main results were known and are exploratory. These results have not been reviewed outside the author group and have not been published. The shares express parameter uncertainty under the models and are not probabilities of a clinical outcome. The mucositis odds ratios are model outputs for radiation schedules alone and are not patient risk estimates. A dose below the Fowler zone has not thereby been shown to be tolerated. Record: `docs/development/2026_12_25_shortened_schedules_analysis.md`.

Since 2026-12-26 the two likelihood scripts keep one record per fit (`output/checkpoints/`, `output/time_checkpoints/`, not in the repository) that holds the fitted parameters only. A record is reused when its data, design, code, starts and seed match the run, its digest is intact and its optimum is verified again on the current design. Every score is recomputed from the parameters at each run, the reduced trial table is rewritten at each run, and tables are published by rename. The profile figure draws the exact prior density of λ + g (a lognormal plus a uniform).
