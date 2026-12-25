# Custom BED calculator: version 4.8.1

**Status on 2026-12-25.** The site serves version 4.8.1, deployed on 2026-12-25 at `35088a1` from branch `v481_audit_repairs_2026_12_25` with `Rscript tools/deploy.R` (page title and an 85-check browser walkthrough of the live site confirmed the same day). It replaced version 4.7.0. Version 4.8.0 (branch `codex_review_2026_12_23`) was never deployed: an implementation audit on 2026-12-24 found 15 defects in it, and 4.8.1 repairs them.

**Use the calculator:** https://ishuryak.shinyapps.io/custom_bed_calculator_v4/ · **Source of the served version:** branch `v4` of https://github.com/ishuryak/Custom_BED_calculator

**Version 4.7.0 (deployed 2026-12-16 at `46e6abd`):** applies the internal review of 2026-12-16 to the Organs at risk page and organ replay (library digest on replay, separate % and Gy fields, stricter DVH files, DVH mean intervals, HYHOPE rule levels and bands) and states under the main list when its late limit also covers an organ. No list, BED value or draw changes.

**Version 4.6.2 (deployed 2026-11-12 at `f3d2865`):** applies the external review of 2026-11-12 (B01–B04: stricter validation of the early-fit package and the methods record, HYPNO's evaluable population and assessment schedule, and the smooth tumor hinge on the methods page). No number, draw or default changes. The same release adds an offline comparison of likelihood-based and Bayesian estimates under the same observation model (`fit/frequentist/`, `docs/development/2026_11_12_frequentist_comparison_results.md`). Record: `docs/development/2026_11_12_frequentist_review_response.md`.

A web calculator for designing trials of shorter, hypofractionated radiotherapy for head and neck squamous cell carcinoma: it lists schedules whose modeled tumor dose stays close to 70 Gy in 35 fractions while their modeled early and late side-effect doses do not rise by more than chosen limits. It is a research tool for hypothesis generation, not for treatment decisions. User guide: `docs/user_guide/HNSCC_BED_v4_user_guide.md`. How the models were fitted: the page "How the models were fitted (Bayesian)" in the app (text `how_fitted.md`, priors, settings and checks from `draws/model_methods.json`), and for the tumor fit in full `docs/refit_explainer/`.

The live site runs version 4.6.2 (revision `f3d2865`, deployed 2026-11-12), the review fixes B01–B04 on top of 4.6.1, which added the page "How the models were fitted (Bayesian)". Release records: `docs/development/2026_11_11_v46_review_implementation.md` and, for 4.6.1, `docs/development/2026_11_12_v461_methods_page.md`. Deployment history is in the next section.

R Shiny app for head and neck squamous cell carcinoma (HNSCC), for designing hypofractionated trial regimens. It computes:

- tumor BED under the dose-independent (DI) and dose-dependent (DD) repopulation models
- early (acute mucosal) and late toxicity BED
- organ-at-risk doses against QUANTEC or HYHOPE constraints: maximum doses converted to any number of fractions, mean doses compared on physical dose (new in version 3)
- the uncertainty of the tumor BED differences, from a Bayesian refit to 45 arms of 19 randomized trials re-extracted from their publications (version 3.1).

Every tab compares the evaluated regimen with one comparison regimen and one tumor threshold, shown in a banner. A search lists shorter regimens that meet the threshold within the toxicity and organ limits; a both-model screen requires the threshold under DI and DD. It is a research tool for hypothesis generation, not for treatment decisions.

**Historical (version 3; site archived 2026-10-30):** https://ishuryak.shinyapps.io/custom_bed_calculator_v3/ ran version 3.2.0 ( revision `4876ae4`, deployed 2026-10-26 with `Rscript tools/deploy.R` as its own app; previous release 3.1.0 at `e4ff22f`, the rollback point). Live browser walkthrough `docs/development/2026_10_21_v3/walkthrough_v3.R --live`: 35 of 35 checks on 2026-10-26. `tools/deploy.R` refuses the names of the live version 1 and version 2 apps, an unconfigured account, uncommitted changes, a revision on which the full suite has not passed, a bundle missing any file the app reads, and a bundle holding any file not tracked by git. The version 1, 2.7 and 3 sites were archived on shinyapps.io on 2026-10-30 and are no longer reachable; their code remains in the repository history (version 1 on `main`).

**The refit is for review, not a default.** Version 3.2 uses the refit to 45 trial arms. The DI model is informed by the data (repopulation loss λ/α 0.63 Gy per day at each draw's α/β, 95% interval 0.21–1.19, after about day 37; background growth is essentially its prior). A DD model fitted on its own does not sample reliably, so DD is calibrated to DI at 35 × 2 Gy in 47 days and its rate fitted given each DI draw (0.41 per day, 0.12–1.04). Every DI and conditional DD fit meets the full diagnostic gate, effective sample size included. For HYPNO's 55 Gy in 20 fractions against 35 × 2 Gy the median tumor BED change is −2.0 Gy under DI and −3.3 Gy under DD. The defaults remain Scenario D18 with the DD model calibrated to DI. The records are `docs/development/2026_10_25_stages_BCDE_refit.md` and `docs/development/2026_10_26_review_v31_fixes.md`.

**Version 1 warning.** Version 1 (branch `main`) still carries the DD calibration error described below. Do not use version 1 DD results computed at a tumor α/β other than 10 Gy.

## Deployment history

Version 4 keeps the version 3.2.1 engine and changes the layout for clinicians. The calculator opens on one page: a list of hypofractionated schedules (5 fractions a week, at least 5 fractions fewer than the standard, so 30 or fewer) that, compared with the standard 35 × 2 Gy in 47 days, keep the tumor BED (DI or DD model) at least the standard's minus 5 Gy and the early and late toxicity BEDs at most the standard's plus 5 Gy. These are defaults, and each limit can be changed on the page. Each row gives a number of fractions with the range of doses per fraction that qualifies, and says whether both tumor models agree. Every version 3 tab is still available as a page of a side menu. Version 4 runs on its own site, https://ishuryak.shinyapps.io/custom_bed_calculator_v4/ (live: 4.6.2, revision `f3d2865`, deployed 2026-11-12 with `Rscript tools/deploy.R` after `tools/run_tests.R` passed on that revision, 6860 expectations, 0 failed; live browser walkthrough `docs/development/2026_10_28_v4/walkthrough_v4.R --live`: 73 of 73 checks the same day. Previous release 4.6.1 at `7ec2faf`, the rollback point, deployed 2026-11-12 after 6786 expectations, 0 failed, and a 73 of 73 live walkthrough, including every route to the methods page and its phone view. Previous release 4.6.0 at `c80f63b`, the rollback point, deployed 2026-11-11 after 6701 expectations, 0 failed, and a 62 of 62 live walkthrough. Release before that 4.5.0 at `faf6817`, the rollback point, deployed 2026-11-09 after 6485 expectations, 0 failed, and a 54 of 54 live walkthrough. Release before that 4.4.0 at `62a0a67`, the rollback point, deployed 2026-11-06 with `Rscript tools/deploy.R` after `tools/run_tests.R` passed on that revision, 6272 expectations, 0 failed; checked in a browser the same day: version 4.4 shown, limit boxes, Refit support column, 15 rows, plot and caption, no errors, refit explainer pages served. Previous release 4.3.0 at `a025071`, the rollback point. 4.3.1 was never deployed on its own; live browser walkthrough `docs/development/2026_10_28_v4/walkthrough_v4.R --live`: 50 of 50 checks on 2026-10-31). The earlier sites were archived on 2026-10-30. Current user guide: `docs/user_guide/HNSCC_BED_v4_user_guide.md` (the 3.2.1 guide is kept as a historical record). Reasoning, decisions and checks: `docs/development/2026_10_28_v4_simplified_layout.md`.

## Files

- `R/bed_models.R`: all formulas, as plain functions; `dd_setup()` chooses the calibrated or the fitted DD model.
- `R/schedule.R`: treatment calendars (5 or 6 fractions per week, first day, days without treatment).
- `R/uncertainty.R`: tumor and toxicity BEDs over regimens × parameter draws, shares and quantiles, the search under uncertainty.
- `R/oar.R`: organ constraint library, LQ conversion, DVH reading (refuses identifier fields) and the feasibility table.
- `R/mod_uncertainty.R`, `R/mod_oar.R`: the Uncertainty and Organs at risk tabs (Shiny modules).
- `R/export.R`: the scenario file (schema 3) and ZIP exports, `rerun_scenario()` and `rerun_uncertainty()`.
- `data/`: the 2018 Table 1 trial arms (two independent transcriptions, no disagreement) and the organ constraints, each with source, page and quotation. Also the refit's trial data with provenance tables, and `fit_trial_list.csv`, the references, arm labels and notes of the main page's list of refitted trials (built by `tools/build_fit_trial_list.py`).
- `draws/`: 4000 joint posterior draws per model and fit variant, with SHA-256 manifest. Produced offline by `fit/` (CmdStan); Stan never runs in the app.
- `app.R`: the user interface.
- `about.md`: the "Model and sources" page.
- `how_fitted.md`, `R/methods_page.R`: the page "How the models were fitted (Bayesian)" (version 4.6.1). Its priors, fixed settings, sampler settings and checks come from `draws/model_methods.json`, built offline by `tools/build_model_methods.py`, which refuses unless each fit identity reproduces from the current data, priors and Stan models (`python3 tools/build_model_methods.py --check` tells whether the record is current).
- `tests/testthat/`: tests of the formulas against an independent implementation and published values, of the server logic, and of the export round trip. `tests/python/`: tests of the fitting pipeline and of `tools/build_fit_trial_list.py` (run with `python3 -m pytest tests/python`, not run by continuous integration).
- `run_app.bat`: double-click launcher for Windows. It uses `RSCRIPT` if set, else Rscript on the PATH, else the newest R under Program Files, and starts `tools/launch.R`, which uses the release library when it has been restored.
- `tools/`: `restore_library.R` (installs the versions in `renv.lock`), `run_tests.R` (full suite in that library only), `launch.R`, `env.R`, `deploy.R` (publishes to shinyapps.io as `custom_bed_calculator_v4` only; refuses the version 1 and 2 names; pinned account; clean tree; suite passed on the same revision).
- `.rscignore`: keeps `References/`, `tests/`, `docs/`, `fit/`, `.Rhistory` and `.Renviron` out of a shinyapps.io deployment.
- `docs/FIXES.md`: one row per landed change, with its evidence.
- `docs/user_guide/`: user guide to version 4.8.1 (`HNSCC_BED_v4_user_guide.md` and its Word copy; the edits of 2026-11-12, 2026-12-16, 2026-12-23 and 2026-12-25 each have `_pre_`, `_tracked_` and `_clean_` copies and a diff; the 2026-11-12 edit also has `_pre_`, `_tracked_` and `_clean_` copies and a diff). The guide to version 3.2.1 (every tab and menu item, the model fitting and its literature, and the uncertainty estimation) is kept as a historical record.
- `docs/development/`: review records and plans. For version 3 start with `2026_10_21_v3_build.md` and `2026_10_21_v3/fit_report.md`. For version 3.1, `PLAN_codex_review_2026_10_25.md` and `2026_10_25_stages_BCDE_refit.md`.
- `renv.lock`: the release package versions (R 4.5.1), all from the Posit Package Manager snapshot of 2026-10-15, which serves binaries of exactly these versions for Windows, macOS and Linux.
- `References/`: sources, with `References/README.md` giving each one's license and the quoted parameter values. Paywalled or non-redistributable PDFs are git-ignored.

## Run locally

From the app folder, once per computer (about one minute, binaries only, no compiler needed):

```
Rscript tools/restore_library.R
```

This installs the locked versions into a per-user folder outside the project (`tools::R_user_dir("HNSCC_BED_calculator", "cache")`; set `BED_LIBRARY` to choose another). Then:

```
Rscript tools/run_tests.R      # full suite in that library only; exit status 1 on any failure
run_app.bat                     # or: Rscript tools/launch.R
```

Each prints the R and package versions it used. Without the restore step the app still starts with whatever packages are installed in R, and says so; results from such a session are not from the release environment. On 2026-10-19 a restore into an empty library installed 68 packages as binaries, and `tools/run_tests.R` then gave 2541 expectations, 0 failed, 0 errors, 0 warnings.

## Changes in version 4.8.1 (implementation audit of 2026-12-24; deployed 2026-12-25 at `35088a1`)

**Changes published numbers: no for the main list and every BED value; yes for three kinds of result.** The main list (69 doses by default, 9 with the trial-count early model), every BED value and every draw file are unchanged. Three kinds of result move. Under Uncertainty with applied maximum-dose organ limits and drawn organ α/β, each draw is now compared with its own converted limit (4.8.0 and the served 4.7.0 used the first draw's limit for all). The Both-model screen now uses the comparison's own calendar and the candidate calendar of the custom search (35 × 2 Gy with six-a-week candidates: 5 regimens listed before, 0 now; the HYPNO control with five-a-week candidates: 0 before, 6 now). An Uncertainty search in which no draw is evaluable under both tumor models lists no dose and says why. Uncertainty files are version 3.4 and organ rules 3.4. Uncertainty files of version 3.3 are refused with the reason.

Other repairs: a value equal to a strict organ limit reads the same on every page; a dose file is read only if its whole header is understood; an uploaded curve needs a confirmation bound to its plan; an early limit that does not exist stops the searches with the reason; inputs a calculation does not use no longer change its identifier; a search that listed nothing is saved and replayed as such; every download reruns from its own instructions; a saved file replays only if its identifier matches its contents; dose per fraction and overall time are flagged for the comparison as well as the regimen; the tumor α/β sensitivity reports the state of the DD model per row. Evidence per item: `docs/FIXES.md`. Decisions and reasoning: `docs/development/2026_12_25_v481_audit_repairs.md`. Tests: `tests/testthat/test_v481_release_regressions.R`.

## Changes in version 4.8.0 (external review of 2026-12-23; branch `codex_review_2026_12_23`, pushed, never deployed, superseded by 4.8.1)

**Changes published numbers: no for the main list and every BED value; yes for some Uncertainty page results.** The main list (69 doses by default, 9 with the trial-count early model), every BED value and every draw file are unchanged. The Uncertainty search now evaluates every dose on all 4,000 draws, so it can list a dose that 4.7.0 missed (for example 26 × 2.05 Gy in one tested setting, where 4.7.0 listed nothing). An Uncertainty analysis whose early model cannot be evaluated now reports its toxicity shares as unavailable, where 4.7.0 exported shares of 0. The Uncertainty file records the joint share for the tumor criterion shown (4.7.0 wrote the both-model share whatever the screen showed) and has version 3.3, and 3.2 files are refused on replay with the reason. Other repairs: an overall time that the treatment calendar cannot give is reported as not evaluable on every page; one evaluation of the early limit serves the preview and the report card; a DVH header must name exactly one dose unit and one volume unit, and a DVH needs its source plan's dose and number of fractions with an explicit choice between a review of that plan and a projection (organ rules 3.3); dose and time are checked on both sides of the trial data on every page; the late-coverage sentence states its point-level condition. New displays: how the list depends on the tumor α/β (69, 68, 67 and 66 doses at 10, 13.7, 15 and 25 Gy), the late comparison under four published assumptions, and what the tumor threshold would mean at a stated control rate. Evidence: `docs/FIXES.md`. Record: `docs/development/2026_12_23_codex_review_implementation.md`. The user guide was rebuilt for this version (`docs/user_guide/`, clean, tracked and diff copies dated 2026_12_23). Local browser walkthrough: 81 of 81 checks.

## Changes in version 4.7.0 (internal review of 2026-12-16; deployed 2026-12-16 at `46e6abd`)

**Changes published numbers: no.** The main list, every BED value, every draw file and every percent-of-prescription organ search are unchanged (69 doses by default, 9 in research mode). What changes is the Organs at risk page, organ replay and labels. A DVH-based mean now has an interval and can be "indeterminate", where 4.6.2 gave a definite status from bin midpoints. A new organ-limited search records the SHA-256 of the constraint library, so its scenario ID differs from 4.6.2's. Replay refuses a library that differs from the one recorded. Percent and Gy doses have separate fields. The DVH reader refuses incomplete or ambiguous files. HYHOPE rows show rule level and numerical band. A line under the main list says that it does not use organ doses, and that its late limit also covers an organ only when the organ receives the same fraction of the prescription dose in both plans. Organ rules are now 3.2 (3.1 searches still replay). Evidence: `docs/FIXES.md`. Record: `docs/development/2026_12_16_aria_review_implementation.md`.

## Changes in version 4.6.2 (review of 2026-11-12, B01–B04; deployed 2026-11-12 at `f3d2865`)

**Changes published numbers: no.** Every draw file is byte-identical and every list, BED value and export is unchanged. Changes: typed, finite validation of the early-fit package (B01); the methods record checked against the draw files' actual bytes, also at deploy (B02); HYPNO's evaluable population (753/792) and printed assessment schedule (B03); the smooth tumor hinge shown on the methods page (B04). Evidence: `docs/FIXES.md`.

## Changes in version 4.6.1 (methods page, review of 2026-11-12; deployed 2026-11-12 at `7ec2faf`)

**Changes published numbers: no.** Every list, BED value, draw and export is unchanged; the change is a page and its navigation.

- New page "How the models were fitted (Bayesian)", in the menu between Organs at risk and Settings and sources, and as a button under Details. The links "How was the tumor model fitted?" (main page, Uncertainty, Settings and sources) and "How was the early-toxicity model fitted?" open it at the tumor or early section instead of a dialog.
- The page explains what a Bayesian fit is, what was fitted (tumor control, acute mucositis) and what is not (late toxicity), the DI fit and the DD model calibrated to it one DI sample at a time, the early hierarchical model, the checks and what they do not show, and how the samples are used. The existing tumor and early summaries are embedded unchanged.
- Priors, fixed settings, sampler settings and diagnostics are read from `draws/model_methods.json`, which the app checks against the draws it loads; a mismatch shows a warning instead of the tables. The record can be downloaded from the page.
- The deploy bundle check requires `how_fitted.md` and the record and refuses empty copies of every page text.
- Records: `docs/development/2026_11_12_v461_methods_page.md`; the review that led to it, `docs/development/2026_11_12_bayesian_methods_and_late_toxicity_review.md`.

## Changes in version 4.6.0 (early-toxicity research switch, 2026-11-11; deployed 2026-11-11 at `c80f63b`)

- **Main page switch:** "Early-toxicity model: Fowler 2003 (default) | Trial-count fit (research)". Research mode applies the fitted model everywhere (main list, Check a regimen, custom search, Uncertainty with the 4,000 joint draws, downloads). It shows a banner that names the model and its evidence. Fowler mode reproduces 4.5.0 exactly (69 doses in 18 rows).
- **Model files:** `draws/early_fit_draws.csv` and `draws/early_fit_manifest.json`, exported by `tools/early_tox/export_fit_for_app.py` from the gated step 5 primary unit. They are checked by SHA-256 at startup, and the mode is unavailable on a mismatch.
- **Evaluator:** the same formula as the fitting code, with incomplete repair on the actual treatment days and an exact hinge. It is checked against the Python evaluator (`tests/testthat/fixtures/early_fit_evaluator.json`). Research mode does not require positive early BED, since only differences from the standard are used (review F9: 13% of draws give E <= 0 for 70/35).
- **Exports and replay:** research-mode exports carry an `early` block (model ID, point values, the SHA-256 of the posterior draws and package, the evaluator, and each regimen's calendar), which is part of the analysis ID. Replay refuses another model or posterior, and a calendar that cannot give the recorded overall time. Fowler-mode exports and IDs are unchanged.
- **Second independent review (R1 to R8, 2026-11-11):** corrected clinical wording (the +5 margin has no established risk meaning), each regimen and comparison evaluated on its own treatment dates, a model package validated at startup (gate, point values, evaluator), a primary-only exporter with staged publishing, per-chain diagnostics recomputed from the raw chains, endpoint confirmation by explicit equivalence, a trial list with every schedule variant, and the active early model named on every page and in every export. Record: `docs/development/2026_11_11_v46_review_implementation.md`.
- **Limits:** the Fowler zone limit is refused in research mode.
- **Records and tests:** `docs/development/2026_11_11_early_toxicity_review_response.md` and `docs/FIXES.md`. Tests: `tests/testthat/test_v46_early_research.R`, `test_v46_app_switch.R`, `tests/python/test_early_tox_export.py`.

## Changes in version 4.5.0 (independent review of 4.4.0, 2026-11-09; deployed 2026-11-09 at `faf6817`)

**What moves.** The app now starts on the trial-fit point scenario instead of scenario D18. At the defaults the main list goes from 60 qualifying doses in 15 rows (16 to 30 fractions) to 69 in 18 rows (13 to 30): 58 doses are common, 11 are added (including 13 × 3.65, 14 × 3.45 and 15 × 3.30 Gy, all above the fitted 2.55 Gy per fraction and flagged) and 2 are removed (19 × 2.75 and 21 × 2.55 Gy). Doses meeting the tumor condition under both models go from 17 to 65. Refit support is unchanged (it never used the point values). D18 is still a preset and reproduces the old list exactly. No equation, draws file, fitting data or selection rule changed.

- Named tumor profiles: D18 and the trial-fit point set all six tumor values; every label names the profile whose values are in use (an edited DD rate or g used to keep the refit label).
- Six menu destinations: Check a regimen (Report card, All BED values, Compare), Custom search (advanced, with the both-model screen and the sensitivity table as sections), Uncertainty, Organs at risk, Settings and sources. All input and output ids are kept.
- Main page: tumor change in Gy EQD2 (screening still in BED), an always-visible Caution column (extrapolation, support below 80%, acute above HYPNO), the count of dose and fraction combinations, and "How was the tumor model fitted?".
- Main ZIP: one snapshot feeds the page, file name and every file, so a recovered draw-loading failure can no longer produce a ZIP that disagrees with its own scenario; exact replay (`main_rerun()`) needs the exported ID, and `main_recompute()` is the explicit path for edited inputs.
- Fitted-trial list: published endpoint, time point, rate and source for every arm; corrected CAIR, Jackson and Princess Margaret schedule sources; a list that fails its reference checks says "unavailable" instead of showing it.
- Release checks: `.gitattributes` keeps hashed draws and data byte-exact on Windows checkouts; the bundle check requires both served explainer copies and `refit_in_brief.md`; the deploy tools library is created before use.
- Evidence for each fix: `docs/FIXES.md`.

## Changes in version 4.4.0 (Igor Shuryak's requests, 2026-11-06; deployed 2026-11-06 at `62a0a67`)

- The Refit support column is always shown on the main page. The model column and Notes stay under Details.
- With Details on, the button "Trials the tumor models were refitted to" opens a list of the 45 arms or strata of the 19 randomized trials of the Bayesian refit: reference (PubMed and DOI links), arm, total dose, dose per fraction, fractions, overall time and its basis, all as used in the fit. Lettered notes cover drugs (nimorazole in DAHANCA 6&7, previous chemotherapy allowed in RTOG 83-13, no arm with chemotherapy during radiotherapy) and schedule values that the columns cannot show (ranges, mixed prescriptions, whole-arm times). A star marks the 8 trials not in the 2018 and 2019 papers of Shuryak, Hall and Brenner. Doses and times are read from the fitting file named in the draws manifest. References, labels and notes come from `data/fit_trial_list.csv`, built by `tools/build_fit_trial_list.py` from the full-text extraction and the saved PubMed records.
- The three limits (tumor loss, early and late increase, 5 Gy of BED each by default) can each be set from 0 to 20 Gy on the main page, with "Reset all to 5". The list, the plot (one dashed line per limit), refit support, ZIP export and Report card follow them. While a box is empty or out of range, the page keeps the last valid limits and says so. Exports record the limits and replay with them. Exports from 4.3.x replay unchanged, and an export edited after it was written is refused.
- The plot also marks each row's lowest and highest values with points, so a row with a single dose is drawn, and it fits a phone screen.
- No equation, parameter, draws file or selection rule changed. Record: `docs/development/2026_11_06_v440_trials_and_support.md`. Evidence: `docs/FIXES.md`.

## Changes in version 4.3.1 (2026-11-04)

- The refit explainer is served by the site (`www/refit_explainer.html`, and a Word copy) and linked from the main page and About. Record: `docs/development/2026_11_04_refit_explainer.md`.

## Changes in version 4.3.0 (external review of 4.2.1, 2026-10-31)

No equation, parameter, draws file or selection rule changed. At the defaults the main list is unchanged (60 qualifying doses in 15 rows, 30 down to 16 fractions, same BEDs and refit support). Evidence for each fix: `docs/FIXES.md`. Plan and decisions: `docs/development/2026_10_31_v4_review_fixes.md`.

- Range explanation no longer claims that every BED rises with dose: the DD tumor BED can fall with dose, and the worked example names the dose of each extreme. The explanation uses the search's own validity rule, so an unusable model never "credits" a dose (F01). Disjoint dose runs would be shown separately.
- Units, the EQD2 equivalent of the 5-unit tumor margin, the DD anchor and the DD mode (calibrated or direct) follow Model settings. A finite but negative standard BED is announced as unusable (F02).
- HYPNO acute mucositis: 190 of 373 evaluable (50.9%), 395 randomized, not "50.9% of 395" (F03).
- "Open on the Report card" states what it copies; Search, the Both-model screen, Uncertainty and Organs at risk keep their own criteria (F04). The server accepts only a dose of the row as currently listed (F05).
- Fitting pipeline (not used by the running app): per-chain E-BFMI and sampler arrays validated before aggregation, every expected quantity index required, booleans refused as counts (F06). The ESS repair no longer fills a missing historical anchor from current code (F07). `fit/README.md` says where the retained fit artifacts live (F11).
- New "Download this list (ZIP)" on the main page with exact replay (`main_rerun()`), schema `main-1` (F08). Candidate and agreement exports unchanged.
- New user guide for version 4 (F09). CI runs on pushes to `v4` (F10). A failed load of the refit draws is retried after 5 minutes instead of lasting until restart (F12).

## Changes in version 4.2.1 (2026-10-30)

- Details now explains how the dose and BED ranges are calculated (0.05 Gy dose search, change from the standard at each kept dose, lowest and highest over the kept doses), with a worked example for the top row that names why the next dose below and above fails. Display text only; no number changes.

## Changes in version 4.2.0 (Igor Shuryak's requests, 2026-10-30)

- Main list shows only schedules with at least 5 fractions fewer than 35 × 2 Gy (30 fractions or fewer), sorted with the most fractions at the top.
- Main table: new columns for the early and late toxicity BED change next to the tumor BED change. The columns "Tumor condition holds in", "Refit support" and "Notes" and their footnotes are hidden behind a "Details" checkbox. Table font is larger.
- New plot below the table: BED change from 35 × 2 Gy against the number of fractions, a bar per endpoint spanning the listed doses (tumor DI and DD in blue shades, early toxicity red, late toxicity green), with the −5 / +5 Gy limits as dashed lines.
- No equation, parameter or selection-rule change. At the defaults the list goes from 19 rows (16–34 fractions) to 15 rows (16–30); every remaining row is unchanged.
- Earlier sites (`custom_bed_calculator`, `_v2`, `_v3`) archived on shinyapps.io so that only version 4 is live.

## Changes in version 4.1.0 (review of 4.0.0)

- Main page states its limits: lead text and criteria with units ("candidates for a trial, not equivalent schedules"), a caution box above the table, and a disclosure that the default tumor values are not fitted.
- New columns: tumor BED change under each model (DI / DD), refit support (share of the trial refit's parameter samples meeting the tumor condition), and Notes (outside the trial data above 2.55 Gy, acute BED above HYPNO 55 Gy/20, support below 80%, HYPNO test arm).
- Row card: per-dose values, support and notes, and "Open on the Report card", which applies the main-page rules to the Report card (corrected in 4.3.0: other pages keep their own criteria, so their verdicts need not agree with the list).
- Usability: hint above the table, card scrolls into view, pages open at the top, first column frozen on phones, menu closes after a choice on phones, darker links, menu descriptions.
- Tests: two 4.0.0 tests now check what their names say. Review and decisions: `docs/development/2026_10_28_v4_review_and_plan.md`.

## Changes in version 4.0.0

- New main page (`R/v4_home.R`, `app.R`): the list described above, built by the unchanged `suggest_regimens()` with comparison 35 × 2 Gy, criterion "DI or DD", tumor margin −5 Gy, early and late margins +5 Gy, 5–34 fractions, 0.05 Gy steps up to 8 Gy. A row click shows each dose with its BED differences.
- Layout: the version 3 tabs are menu pages. The evaluated regimen and the comparison are set on the Report card page, the model parameters on a Model settings page. Visible text names pages instead of the sidebar and tabs.
- Deploy target `custom_bed_calculator_v4`. The preflight now also refuses the version 3 site.
- Stale-constant registry: three new constants (margins, standard overall time, search ceiling) and three `app.R` site pointers repaired (they had moved with PR #1).
- No equation, parameter, draw or selection rule changes. Every version 3 page gives the same numbers for the same inputs.

## Changes in version 3.2.1

Response to the independent review of version 3.2 (2026-10-26). No BED equation, selection rule,
draw file or displayed tumor, acute or late number changes. Record: `docs/FIXES.md` and
`docs/development/2026_10_26_v321_review_fixes.md`.

- **DVH import (F01).** A DVH row with a missing or extra field, or two structures with the same
  name, is now refused with its line number. Before, a three-column row missing one field was
  recycled to fill the row and a repeated name replaced the first block, and both could turn an
  exceeded organ limit into "within".
- **Diagnostic gate (F02).** Every quantity's R-hat and ESS must be finite before minima are taken,
  a sampled quantity may not be constant, and counts must be exactly 0, in Python and in R (shared
  fixture table). Fits from before 3.2.1 kept only per-fit aggregates; only those were re-checked.
- **Anchor residual (F03)** is now in Gy of BED (shipped maxima 9.8e-7 and 7.8e-7 Gy, tolerance
  1e-4 Gy). **Repair (F04)** refuses a changed prior, onset penalty, anchor or variant.
  **Draw publication (F05)** restores the previous release if it fails, and uses a lock.
- **Text (F06, F07).** The Both-model screen lists regimens at the current settings and does not
  require 15 of 15 (17 x 3.05 Gy is listed at 12 of 15). Repair count 752. Monte Carlo errors
  re-measured for named scenarios. Selection hash portable across NumPy integer widths.
- **Maintenance (M01-M04).** Deploy identity from checked git calls; unused DVH fraction input
  removed; toxicity shares near the required share shown to one decimal with "meets" or "below";
  the version 2.6 parts of `References/README.md` marked historical.

## Changes in version 3.2

From the review of 2026-10-26 (plan `docs/development/PLAN_codex_review_2026_10_26.md`, record `docs/development/2026_10_26_review_v31_fixes.md`).

- **What moves.**
  - The default evaluated regimen is 18 × 2.9 Gy (52.2 Gy in 24 days) instead of HYPNO's 55 Gy in 20 fractions, so every tab opens on that regimen. The comparison (35 × 2 Gy) and DD anchor are unchanged.
  - The DD draws are regenerated (the DI draws are unchanged). HYPNO against 35 × 2 Gy: DI −2.0 Gy (80% range −4.3 to +1.0, full DI posterior, unchanged), DD −3.27 Gy (−5.92 to −0.53, conditional fits, was −3.3). The change is within Monte Carlo error.
  - On the Results tab, the HYPNO control and HYHOPE benchmark rows now show their tumor BED differences (+1.11/−2.87 and −10.60/−15.14 Gy₁₀) instead of "not available".
  - An organ maximum that is indeterminate at the DVH resolution is no longer reported as "within" over the α/β range.
  - Uncertainty scenario files of version 3.1 are refused with a reason, because their draws were replaced. Deterministic scenario files replay as before.
- **One diagnostic gate.** `fit/gate.py` is used by every fit, the repair, the export and (for draws version 3.2) the app. All 3600 conditional DD fits now pass it, 752 after refitting with longer chains (`fit/repair_dd_ess.py`): 748 had been below the bulk-ESS criterion and 4 below the tail criterion only (the 748 first reported counted bulk ESS only; corrected 2026-10-26 from `repair_ess.json`).
- **Identity chain.** The export checks every input byte and every pair's anchor equality, and replaces `draws/` only when the whole set passes.
- **Inputs.** One organ-mapping validator for both replay paths. Malformed Eclipse DVH rows are refused with their line number. Replayed searches are bounded at the largest grid the app can request.
- **Provenance.** `data/*_provenance.csv` keep source intervals, estimators, population exceptions and prescription categories beside the unchanged fitting files.
- **Wording.** Cohort, chemotherapy sensitivity, α, tumor control, QUANTEC and mean-dose scope, acute onset prior and predictive-check statements corrected.

## Changes in version 3.1

- **What moves.** The Uncertainty tab, the report card's refit column and the refit preset now come from the verified-trial refit (45 arms, 19 trials) instead of the 35 arms of the 2018 Table 1, and every DD draw is paired with the DI draw it was fitted on. Example: HYPNO 55 Gy/20 against 35 × 2 Gy, first 50 shipped DI draws, mean ΔDI changes from +1.75 to −2.28 Gy. Deterministic results with the D18 defaults are unchanged. Mean-dose organ limits are compared on physical dose, which changes those organ statuses (stage A).
- **Fits gated (corrected in 3.2).** The DI fits passed 0 divergences, R-hat ≤ 1.01, bulk and tail ESS ≥ 400 and E-BFMI ≥ 0.3. The conditional DD fits were not checked for ESS: 177 of 1000 primary and 272 of 1000 restricted fits had bulk ESS below 400 (minimum 151). Version 3.2 refits them.
- **Units.** BED differences over draws are labeled Gy₁₀ only when α/β is 10 Gy in every draw.
- **Records.** Plan `docs/development/PLAN_codex_review_2026_10_25.md`, stage A `docs/development/2026_10_25_stage_A_app_fixes.md`, stages B–E `docs/development/2026_10_25_stages_BCDE_refit.md`, `docs/FIXES.md`.

## Changes in version 3.0

- **What moves.** For the same inputs, every BED, search, sensitivity and both-model result is identical to version 2.7 (the full version 2 test suite passes unchanged except where a default or label changed on purpose, and version 2.6/2.7 scenario files replay exactly). Two defaults changed: the evaluated regimen is now HYPNO's 55 Gy in 20 fractions (was 20 × 2.65 Gy, not a published schedule), and the both-model screen now uses the global comparison and threshold (35 × 2 Gy, +1 Gy), so it opens empty instead of listing 17, 18 and 19 fractions against HYPNO at −3 Gy. Choosing HYPNO and −3 Gy (globally or as a highlighted override) restores that list.
- **One comparison and one threshold** for every tab, in a banner (plan decision 7a).
- **Report card** and **Compare regimens** tabs; each toxicity limit's value beside its control; differences labeled with their comparison and unit; "about the same" below 0.5 Gy; days instead of weeks; colorblind-safe colors.
- **Uncertainty** tab from a Bayesian refit of the 2018 trial data (`fit/`, `draws/`), and an optional **fitted DD** model (decisions 1a and 3a; not the default).
- **Organs at risk** tab with QUANTEC and HYHOPE constraint libraries (decision 4a/5a), and organ limits optionally applied in the searches.
- **Calendars**: 6 fractions per week, a chosen first day and days without treatment (decision 8a).
- **Records**: `docs/development/2026_10_21_v3_build.md`, `docs/development/2026_10_21_v3/`.

## Changes in version 2.7

Interface changes from a colleague's comments of 2026-10-20 and an independent review of the plan (`docs/development/2026_10_20_v27_colleague_review.md`). **A fresh page now shows a different candidate table:** it opens with both models required and the smaller change used for ranking, and at the defaults no regimen qualifies (before: three regimens that met +1 Gy under DI only, with DD losses of 2.05 to 2.86 Gy₁₀). No equation, parameter default, toxicity limit or selection rule changed, and the search function's own defaults are unchanged. Compatible 2.6 scenario files replay with the same numerical results and selection rules.

- **Two-model default.** "Tumor BED criterion" defaults to both models and "Rank by" to the smaller change. The empty result explains itself and how the Model agreement tab differs. "DI or DD model" and the larger-change ranking remain available.
- **Parameter settings.** Agreement and Sensitivity counts are labeled as selected parameter settings ("15 of 15 settings") and say they are not independent confirmations, confidence intervals or probabilities. Export field names are unchanged.
- **Model limits beside the results.** A short line on the Results, Candidate and Model agreement tabs lists what is not modeled.
- **Source link.** The Model and sources page links this branch.
- **Corrected text.** Chemotherapy and treatment-gap limitations, and the history of the DD calibration anchor (below), are stated more precisely.

## Changes in version 2.6

Fixes from the external review of 2.5.1 (`docs/development/2026_10_19_v26_review_response.md`). No equation and no default changed; the default candidate and agreement rows are unchanged.

- **Ranking (result change in edge cases).** A regimen is ranked only when its ranking value can be evaluated. Before, the "smaller change (conservative)" ranking could list a regimen whose DD BED was not positive, scored by DI alone: in the review's example it listed 32 × 2.50 Gy (DD BED −0.60, score +22) instead of 32 × 2.10 Gy (score +3.31). A one-model ranking could list a row with no score. Selection version 2.6.
- **Agreement ranges** are now over the same evaluable scenarios as the counts (before, each model's range used its own evaluable scenarios). Each model's own count is in the download.
- **Replay** is strict: only files of the current versions are rerun; malformed fields (for example a Fenwick flag "true" instead of true), contradictory agreement settings, a wrong saved onset and oversized grids are refused. Older files are reanalyzed only on request with `migrate_scenario()`, which records their original versions and ID.
- **Wording.** Each analysis tab states its comparison, anchor and numerical limits; the sidebar says which tabs use its comparison; the version 1 and 2.0 anchor history is corrected; the HYPNO dose-response illustration states its extra assumptions and uses the exact logistic curve; the default narrative and preset notes match the outputs; source records are reconciled.
- **Candidate table:** fractions saved, and early and late limit minus the regimen's BED.
- **Environment:** a lockfile that restores without a compiler, used by the launcher, the tests and CI.

## Changes in version 2.5.1

Interface only; no result changes (`docs/development/2026_10_19_interface_clarity_and_input_audit.md`).

- The legacy checkbox "calibrate at the comparison regimen" is removed. To reproduce version 2.0, enter the comparison regimen as the DD anchor. Version 1 calibrated at a fixed 35 × 2 Gy, 47-day course (the default anchor), with an α/β error described below. The anchor note now explains in plain words what the anchor does.
- The preset menu labels the default (scenario D18) and explains the selected preset: its source, its values, and that D18 is not fitted.
- A browser audit changed every menu box one at a time and checked which outputs change and which must not.

## Changes in version 2.5

Fixes from the 2026-10-19 review (`docs/development/2026_10_19_review_and_plan.md`, which verifies the external review in `docs/development/2026_10_19_external_review_codex.md`). No equation and no default changed; default results are unchanged.

- **One validity rule** for the search, the Sensitivity tab and the Model agreement tab: a tumor model's difference is used only when the model is calibrated and both BEDs are positive. The agreement tab counts evaluable scenarios separately and never counts a non-evaluable one as passing.
- **Wording:** no claims of parameter uncertainty, clinical equivalence or bounds that the calculator does not compute. The numerical control is an allowed BED change, not a non-inferiority margin. The D18/HYPNO statement is conditional on a cited dose-response slope.
- **Independent tabs:** the agreement tab no longer depends on candidate-only inputs, the candidate export no longer depends on the Results regimen. The legacy coupling switch was removed on 2026-10-19 (see `docs/FIXES.md`).
- **Export and replay:** the agreement analysis has its own ZIP with every regimen under every scenario. Scenario files (schema 2) record the analysis, selection and scenario-set versions and the code identity. Replay refuses unsupported versions, hinge or clocks, and checks the saved calibration. The scenario ID no longer depends on key order.
- **Labels and records:** BED units follow the α/β in use, the fraction-size flag is named for the benchmark set, and the Model page has a parameter-origin table. Source records are corrected. New `renv.lock` and a launcher that finds R.

## Changes in version 2.4

- **Model agreement tab:** regimens whose tumor BED change meets a margin under both the DI and DD models, by default against HYPNO 55 Gy/20 fractions with a −3 Gy₁₀ margin, with each model's range over the 15 sensitivity scenarios, the number of scenarios in which both meet the margin, and the DD and DI onset days that explain the result. Defaults give 17 × 3.05, 18 × 2.90 and 19 × 2.80 Gy (23–25 days), within −3 Gy₁₀ in all 15 scenarios.

## Changes in version 2.3

- **New defaults (Igor Shuryak, 2026-10-19):** tumor scenario D18 (α 0.35 Gy⁻¹, α/β 10 Gy, DI rate 0.23/day, DD maximum rate 0.40/day, onset day 28) and the acute BED of HYPNO 55 Gy/20 fractions as the early-toxicity limit. The version 1 tumor values stay available as a preset. Default results change: see `docs/FIXES.md`.

## Changes in version 2.2

- Optional Fenwick et al. 2008 acute boundary (cell-kill BED, up to 50 days), as a fourth early-toxicity limit and as a line on the Results tab.
- Fixes from an independent review of 2.1: a model whose comparison BED is negative now shows no differences (it showed large spurious gains, although it no longer ranked or credited rows); a separate message when both models are negative; the scenario ID depends only on settings that change the search; an empty export records why it is empty; the Withers rule survives a briefly empty α/β field.
- A test-only GitHub Actions workflow (`.github/workflows/tests.yml`). It never deploys.

## Changes in version 2.1

- **Acute BED on Fowler's clock.** Fowler's acute parameters and tolerance zone count elapsed days. Acute BEDs are now 0.79 Gy₁₀ higher than in version 2.0 (35 × 2 Gy: 53.1 instead of 52.3), which makes the fixed Fowler limit stricter. Comparisons with a reference beyond the onset day do not change.
- **Fixed DD calibration anchor.** The DD model is calibrated at an anchor regimen (default 35 × 2 Gy, 47 days) that no longer moves with the comparison regimen. To reproduce version 2.0, which calibrated at the comparison regimen, enter that regimen as the anchor. Version 1 calibrated at a fixed 35 × 2 Gy, 47-day course.
- **Presets** set every value their source gives: version 1 defaults, Withers (follows the tumor α/β), Hartley 2011, the HYHOPE protocol, and scenario D18. Defaults are unchanged.
- **Search:** blocks a model whose comparison BED is negative, shows which model credits each row, flags fraction sizes above 3.1 Gy, allows a negative minimum change, and offers HYPNO 55 Gy/20 fractions as an acute and as a late limit. Default maximum dose per fraction 5 Gy.
- Optional background growth g, late BED at α/β 2 and 4 Gy, HYHOPE benchmark row, ZIP export with a rerunnable scenario, Sensitivity tab.

Details and evidence: `docs/FIXES.md`.

## Change from version 1

Version 1 calibrates the DD model so that the DD and DI tumor BEDs are equal for 35 × 2 Gy in 47 days, but hard-codes that regimen's value at a tumor α/β of 10 Gy. At any other α/β the calibration is wrong. For example, at α/β = 5 Gy the DD tumor BED is 73.8 Gy instead of 79.0 Gy. Version 2 recalculates the calibration for any α/β. At α/β = 10 Gy the two versions agree to a relative difference below 1e-8 for tumor BED. Version 2 also marks the DD model as unavailable when no calibration with a repopulation onset after the start of treatment exists, instead of showing a meaningless number.

Igor Shuryak, MD, PhD, is144@cumc.columbia.edu
