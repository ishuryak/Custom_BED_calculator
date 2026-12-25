# Version 4.8.0: the external review of 2026-12-23

**Status:** implemented on local branch `codex_review_2026_12_23` (from `81496d8`). Not pushed and not deployed when this record was written on 2026-12-23. Pushed afterwards (`4961275`, then `b2c4cfe`), never deployed.
**Correction of 2026-12-25:** the implementation audit of 2026-12-24 found 15 defects in this version. They are repaired in 4.8.1 (`2026_12_25_v481_audit_repairs.md`), and three statements below are corrected in the 4.8.1 block of `docs/FIXES.md`: the Fenwick label on 4.7.0, the joint shares as displayed against their counts, and the scope of T1.
**Changes published numbers:** no for the main list and every BED value (69 doses by default, 9 with the
trial-count early model). Yes for some Uncertainty page results and files, as listed in section 3.

## 1. What was reviewed

An external review of version 4.7.0, of the improvement plan of 2026-12-23 and of the supporting
literature was delivered on 2026-12-23. The review document, the plan and the hospital plan summaries it
discusses stay outside this repository. This record restates every finding that led to a change, without
any plan-level or patient-level value.

Igor Shuryak asked on 2026-12-23 for the review to be checked and implemented without further questions,
with local commits only. The choices in section 4 were therefore made by the implementer (Claude) under
that instruction and are open to revision.

## 2. Findings checked before any change

Each defect was reproduced on unchanged 4.7.0 code before it was repaired.

| Review item | Reproduced on 4.7.0 | Result |
|---|---|---|
| Baseline counts | 69 doses, 9 in research mode, tumor α/β 10/13.7/15/25 giving 69/68/67/66, late α/β 0.85 to 3 giving 50 to 69 | Confirmed exactly |
| 2.1 Calendar | 20 × 2.75 Gy with 27 days typed and the trial-count early model: early BED not available, report card error "missing value where TRUE/FALSE needed", Uncertainty file exported with toxicity share 0 and joint share 0, replay refused. Six fractions a week (23 days): 43.55 on the card, not available in the comparison table | Confirmed |
| 2.2 Early limits | Fowler zone with acute α/β 8 Gy: preview "exceeds", search not applicable. Fenwick at 20 × 2.90 Gy: preview "within", search refuses (cell-kill BED 74.82 above 74.2). Fowler doubling time 0.9 days: comparison early BED −1.82, preview "within", Uncertainty share 1, search unavailable. Trial-count fit with negative scores: preview "not evaluable", search eligible | Confirmed (all four) |
| 2.3 DVH | Header `Dose [cGy] (Gy)` read as cGy, so a 60 Gy curve became 0.6 Gy and "within". Default source dose 70 Gy applied to any upload | Confirmed |
| 2.4 Export | Screen showed joint shares 50.9%, 27.5% and 26.9% for DI, DD and both. The file gave 0.26875 for all three, under one scenario ID | Confirmed |
| 2.5 Search | 26 fractions, both early models drawn from the trial-count fit, requirement 90%: no row from the app, while all draws give 26 × 2.05 Gy (toxicity share 0.9015) | Confirmed |
| 2.6 Late coverage | The 4.7.0 sentence allowed a reading beyond what the algebra shows. Dose-range flags were one-sided on some pages | Confirmed |

Investigated and not changed:

- The DD posterior draws are not refitted for another tumor α/β. The sensitivity table uses point values
  only, which the review also recommends.
- The review's ranges for tumor α/β and regrowth from historical series were not turned into priors.
- No finding of the review was found to be wrong. Its corrections to the internal literature notes were
  checked against the papers (15 of 15 confirmed) and applied to those notes outside the repository.

## 3. What changed

Repairs:

- **2.1** `calendar_problem()` names an overall time that the calendar cannot give. The early BED is then
  not evaluable on the card, in the comparison table, on the Uncertainty page and in its file. Toxicity
  shares are reported as unavailable (never 0), tumor shares are kept, and no analysis file is written.
  The comparison table uses each regimen's own calendar.
- **2.2** `early_limit_eval()` is the one evaluation of an early limit for the preview and the report
  card, with the states within, exceeds, not evaluable and not applicable. `toxicity_ok_draws()` checks
  that the baseline is valid before adding the allowance.
- **2.3** A DVH header must name exactly one dose unit and one volume unit. An Eclipse table needs exactly
  one absolute dose column and one volume column. The source plan's total dose and number of fractions
  are required, with a confirmation that the curve is one whole course and an explicit choice between a
  review of that plan and a projection. A refused file clears the previous one.
- **2.4** The summary holds the joint share for DI, for DD and for both. The file records the criterion
  shown and the control baseline, which enter the scenario ID.
- **2.5** The search evaluates every grid row on all draws. A dose that scores within 0.1 Gy (lower-10%
  rule) or 0.005 (joint-share rule) of the listed one is shown as a near-tie.
- **2.6** The late-coverage sentence states the point-level condition. One helper pair checks dose and
  time on both sides of the trial data on every page.

Additions:

- **T3** With Details, the main page shows how the list changes at tumor α/β 10, 13.7, 15 and 25 Gy, with
  the DD model calibrated again each time, and names the doses lost and gained.
- **X1** Check a regimen and the main page show the late comparison under four assumptions (the setting
  in use, α/β 0.85 Gy, a time term of 0.29 Gy EQD2 per day after day 21, and both).
- **T4** The Uncertainty page shows what the tumor threshold itself would mean at the stated control rate.
- **X7** `organ_mean_bed()`, `organ_variance_bound()` and bin-by-bin BED and EQD2 intervals in
  `dvh_means()`. Research helpers with tests. No status uses them.
- **T2, X5, X6** Wording: where the tumor evidence comes from, the repair half-time and onset day as fixed
  assumptions, and what the early BED does not estimate.

What moves:

- Uncertainty search results can differ from 4.7.0, because 4.7.0 could miss an eligible dose.
- Uncertainty files have version 3.3. A 3.2 file is refused with the reason and is not replayed.
- An Uncertainty analysis with an unevaluable early model no longer gives shares of 0.
- Organ rules are 3.3. A DVH now needs its source plan before any status is shown.
- Preview statuses of early limits change in the four cases of item 2.2.

## 4. Decisions

| Decision | Options | Chosen | Reason |
|---|---|---|---|
| Uncertainty search | (a) screen plus a safety band, (b) all draws | (b) | Measured on a 4,080-row grid: about 15 to 17 s exact against 4 to 5 s screened, and the screened choice differed in both early modes. A band would need its own proof. |
| Version 3.2 Uncertainty files | (a) replay with the old screen kept, (b) refuse | (b) | Keeping the screen would keep the defect. The file's own numbers remain a record of 4.7.0. |
| Calendar mismatch | (a) correct the time silently, (b) fall back to a default calendar, (c) not evaluable | (c) | (a) and (b) would evaluate a schedule the user did not enter. |
| Low late α/β | (a) change the default, (b) widen the assumed range, (c) named scenarios | (c) | One historical endpoint with an interval that includes zero is not a basis for a default or a prior. |
| Paired recurrence and ulcer display | (a) build, (b) hold | (b) | The review shows the proposal mixed dose points and endpoints and omitted a fitted dose-squared term. |
| Organ moments (X7) | (a) show on the Organs page, (b) engine and tests only | (b) | No validated complication model is attached to them. |

Not implemented, with the reason:

- An export of the two sensitivity tables. They are recomputed from the scenario already exported.
- Hierarchical or chemotherapy-modified tumor fits (T1, T5) and the local outcome studies (X3, X4). These
  are research projects, not release work.

## 5. Browser walkthrough and user guide (same day, second commit)

Igor Shuryak asked for the browser walkthrough and a rebuilt user guide after the first commit.

- The walkthrough gave 72 of 73 on its first run. The failed check ("BED change plot below the table")
  was a timing fault of the script, not of the app: a timed probe showed the table at about 12 s after
  page load and the plot image about 4 s later. The script now waits for the image.
- Eight checks were added for this version, and three screenshots. A first version of one new check
  counted an expected prompt on the Organs at risk page as an error, and was narrowed to real errors.
- The library screenshot call captures from the top of the page, while the app scrolls inside a
  container. Screenshots of content far down a page therefore scroll that container and capture the
  visible window directly (`shot_el()` in the walkthrough script).
- Reading the first screenshot showed that the caution above the main list still said that with
  concurrent chemotherapy "shortening treatment may gain less", which the review (T2) asked to replace.
  It now uses the same sentence as the scope note.
- The user guide describes 4.8.0: its title (which still said 4.6.1), the calendar rule on every page,
  the early-limit states, the two tables under Details, the Uncertainty search and file, the late
  scenarios, the late-coverage sentence and the DVH source plan.

## 6. Measurements

- Exact search on 4,080 grid rows and 4,000 draws: about 15 to 17 s on the development machine.
- Assumed late α/β range on the Uncertainty page: 4,000 seeded draws from 1.45 to 6.01 Gy, 110 below
  2 Gy, none at or below 0.85 Gy.
- New tests: `tests/testthat/test_v48_codex_review.R`. On unchanged 4.7.0 code the file gave 55 failures
  or errors. Suite results are in `docs/FIXES.md`.
