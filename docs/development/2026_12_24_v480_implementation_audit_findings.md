# Version 4.8.0: findings of the implementation audit of 2026-12-24

**Status:** findings recorded, nothing repaired. Version 4.8.0 (branch `codex_review_2026_12_23`, commit
`4961275`) is held: it is not merged into `v4` and not deployed. The served version is still 4.7.0 (`46e6abd`).
**Changes published numbers:** this record changes nothing. The repairs it calls for will change some
Uncertainty page results with organ limits and some Both-model search results. They leave the main list
(69 doses by default, 9 with the trial-count early model) and every tumor, early and late BED value unchanged.

## 1. What this record is

An external implementation audit of 4.8.0 (commits `a6b4a2d` and `4961275` against `81496d8`) was delivered
on 2026-12-24. The full report stays outside this repository, as did the review of 2026-12-23, because it is
an internal working document that also discusses hospital plan summaries. Its SHA-256 is
`e60819d979d1a9c64902b3965d8089d5db7f353afea25020aa713979cced6889`. This record restates the software
findings, with no plan-level or patient-level value. Every example below is synthetic.

The audit changed no application code, data, fit or deployment. Igor Shuryak asked on 2026-12-24 for the
findings to be saved, committed and pushed. No decision on the repairs has been taken yet.

**Verification status.** "Read in code" means the implementer (Claude) confirmed the defect by reading the
cited lines on `4961275` on 2026-12-24. "Reported" means the audit reproduced it and it has not been checked
again here. No finding has yet been reproduced by a committed test.

## 2. Findings that hold the release (P0)

| # | Finding | Location | Evidence in the audit | Status |
|---|---|---|---|---|
| 1 | Organ uncertainty compares every draw with the first draw's maximum-dose limit. `constraint_eqd2()` uses `ifelse()` on a scalar fraction count, so a vector of organ α/β values returns one limit. | `R/oar.R:95–97`, used by `organ_meets()` and the Uncertainty search and export | 20-fraction mandible limit, 55 Gy planned: 796 of 4,000 draws counted as passing where 0 should pass. At 54.45 Gy: 2,129 where 4,000 should pass. The listed dose moves by one grid step in both cases. The result changes when the draws are reordered. | Read in code |
| 2 | A strict limit at equality can be labeled both "exceeds" and "per protocol": the pass test uses a tolerance, the protocol band uses a raw `<`. | `R/oar.R:104–108,469–484` | 20 × 3 Gy at 91% of prescription evaluates to 54.599999999999994 Gy against a limit of 54.6 Gy. | Reported |
| 3 | A dose header naming two units can still be read as one. In the Eclipse text form the second, parenthesized unit falls into the volume field, which the unit check never sees. | `R/oar.R:278–290,302–340,386–394` | Header `Dose [cGy] (Gy)` with a top bin at 60: read as 0.60 Gy and reported within the limit. A CSV headed `Dose (cGy) (GY)` and a per-fraction dose column are also accepted. | Reported (the single-field unit check was read in code) |
| 4 | Source-plan values and their confirmation are not bound to the uploaded plan. The server accepts values outside the advertised 1–200 Gy and 1–100 fractions, a replaced upload can be evaluated with the previous plan's dose and fraction count, and one curve can be mapped to several organs at once. | `R/mod_oar.R:56–67,126–178,289–318`, `R/oar.R:233–254` | 5500 typed as Gy gives a 0.01 multiplier and a false pass. One curve mapped to five mandatory structures showed all five as assessed and within. | Reported |
| 5 | Editing one organ's Gy value after a regimen change marks every other organ's old value as current. | `R/mod_oar.R:96–118,180–191` | Mandible 60 Gy entered at 20 × 2.75 Gy returns as current and within after the regimen changes to 35 × 2 Gy and only the cord value is edited. | Reported |
| 6 | The Both-model search drops the candidate and comparison calendars and falls back to Monday, five fractions a week. | `app.R:1232–1247,1260–1263,1321–1337`, `R/bed_models.R:425–455,732–753`, `R/uncertainty.R:526–566` | Six fractions a week against 35 × 2 Gy: Custom lists 0 doses, Both-model lists 5. Against the six-a-week 33 × 2 Gy control: Custom lists 6, Both-model lists 0. | Read in code (`agree_ref` keeps only fractions, dose and days) |
| 7 | An invalid early-limit baseline is not separated from a valid search with no result. | `app.R:937–951,1014–1102,1241–1285`, `R/bed_models.R:439–479`, `R/mod_uncertainty.R:125–139,250–330`, `R/export.R:298–305,691–703` | A nonpositive Fowler baseline of −1.82 is refused on the report card but printed as a limit of +8.18 in Custom and Both-model. A file can be exported that its own replay refuses. | Reported |

Findings 1, 2 and 6 are also present in the 4.7.0 source that is served now. Returning to 4.7.0 does not
remove them.

## 3. Findings to repair in the same release (P1)

| # | Finding | Location |
|---|---|---|
| 8 | Hidden inputs change a fixed analysis: an empty Fowler field or an invalid calendar on another page blocks the trial-count main list, and unrelated settings change its scenario ID. | `app.R:633–653,1035–1049,1393–1400`, `R/v4_export.R:38–62`, `R/export.R:131–144` |
| 9 | A ranking that cannot be computed is reported as "no dose reaches the toxicity requirement". A search that ran on an empty grid is exported as if no search ran. | `R/uncertainty.R:415–422,526–607`, `R/mod_uncertainty.R:265–330`, `R/export.R:775–824` |
| 10 | The instructions inside the Candidate and Agreement files omit `R/uncertainty.R`, so replay of a trial-count file fails in a clean session. | `R/export.R:162–178,465–504` |
| 11 | Replay accepts an edited file under its original scenario ID (calendar, threshold, displayed criterion, draw count, tie rule). | `R/export.R:180–215,370–392,451–462,578–753` |
| 12 | Dose and time range flags cover only the evaluated regimen and only the upper dose bound on some pages. The observed ranges are 1.15–2.55 Gy per fraction and 12–54 days. | `app.R:1124,1145,1442,1544–1549`, `R/v4_home.R:204–225`, `R/v4_export.R:59,166` |
| 13 | The tumor α/β sensitivity text misdescribes some runs: a fixed directional claim that fails under the trial-count early model, "DI only" shown where the DD calibration was infeasible, and an error turned into a zero count. | `R/v4_home.R:48–86`, `app.R:589–616,1356–1359,1870–1908`, `about.md:242` |
| 14 | Smaller wording and replay items: the zero tumor threshold illustration, the label of the late row with a time term, the transfer table in the guide, the statement of which early-fit quantities are estimated and which are fixed, and replay of the two sensitivity tables. | `R/mod_uncertainty.R:38–48,149,228–236`, `app.R:292–302,890–903`, `R/v4_export.R:90–130`, guide and `about.md` |
| 15 | Project record: the implementation record of 2026-12-23 and the last 4.8.0 block of `docs/FIXES.md` need their push status dated, the Fenwick card described as it was, and the claim of full page coverage withheld until the new tests pass. | `docs/development/2026_12_23_codex_review_implementation.md`, `docs/FIXES.md`, `README.md:1–9` |

## 4. What the audit confirmed and what stays unchanged

- An independent Python enumeration of the main grid matched all 312 regimen-by-setting records across the
  four tumor α/β settings (270 with the Fowler early model, 42 with the trial-count fit), with DI and DD
  differences below 2.3 × 10⁻¹⁴ Gy. Counts are 69/68/67/66 and 9/11/11/11.
- The conditional tumor control values, the late scenario counts (0/10/2/38 and 0/19/2/45), the acute
  exposure values, the 4,000 packaged early draws and the organ moment helpers were recomputed and matched.
- The exhaustive Uncertainty search, the three joint shares and the near-tie rule introduced in 4.8.0 work in
  the reference cases.
- No refit, new sampling, new prior or change of a biological coefficient follows from any finding. Fowler
  stays the default early model and the trial-count fit stays a labeled research scenario.

Test results reported by the audit: the new file `tests/testthat/test_v48_codex_review.R` gave 917 of 917
with the release library. A run of all 36 test files in a scratch copy gave 7,938 passes, 0 failed
assertions and 3 test errors. The audit traced two errors to an incomplete scratch fixture and one to a
Windows file-access precheck, and reran each affected case successfully in isolation. That run is not a
certification run. The certified result for `4961275` remains the one in `docs/FIXES.md`.

## 5. Order of repair proposed by the audit

1. Organ comparisons (findings 1 and 2), with tests for strict boundaries, invariance to draw order and the
   two 55 Gy in 20 fraction controls.
2. Dose import and plan state (findings 3 to 5), on synthetic files only.
3. Calendars and limit validity (findings 6 to 8).
4. Search states, files and replay (findings 9 to 11).
5. Labels, text and the project record (findings 12 to 15).
6. One clean run of the focused tests, the methods check, the strict stale-constant audit, the full suite
   and the local walkthrough on the candidate revision.

The audit proposes a patch release 4.8.1 with new rule versions for the changed organ and Uncertainty
behavior, a new regression file `tests/testthat/test_v481_release_regressions.R` in which each case is first
shown to fail on `4961275`, and recalculation, from the existing draws, of saved Uncertainty analyses that
applied a maximum-dose organ limit with variable organ α/β and of Both-model searches with a calendar other
than Monday, five fractions a week.

## 6. Interim use

Until the repairs land, the audit advises against relying on the Uncertainty page with variable organ α/β
and applied maximum-dose limits, on a DVH import whose units have not been checked outside the app, and on
the Both-model page for calendars other than Monday, five fractions a week (a matched Custom search is the
substitute). The app remains a tool for protocol exploration. A schedule that passes the BED criteria is
neither a patient risk estimate nor an acceptable treatment plan by itself.

## 7. Open decisions (Igor Shuryak)

1. Whether to implement the repairs as 4.8.1 in the order above (recommended by the audit).
2. Whether to repair findings 1, 2 and 6 on the served 4.7.0 first, or to add a notice there until 4.8.1 is
   deployed.
3. Whether saved analyses of the affected kinds exist and need recalculation.
