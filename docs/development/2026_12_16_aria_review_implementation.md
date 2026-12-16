# Version 4.7.0: implementation of the internal review of 16 December 2026

## Context

On 16 December 2026 an internal review assessed how planned dose summaries exported from the clinic's treatment-planning records could inform the calculator. It also tested the organ-at-risk (OAR) module and replay code with synthetic inputs. The review document stays outside this repository because it contains small-sample summaries of institutional plans. Nothing from those plans is in this repository, its tests or this record. Every test input below is synthetic.

Igor Shuryak asked on 16 December 2026 to "analyze, check and implement this review". This record gives the verdict on each item, what was built, what was held back and why, and how each change was verified.

## Verdicts

| Review item | Verdict after checking | Action |
|---|---|---|
| Late BED: a prescription-level pass covers an organ only when both plans give it the same fraction of their prescription | Confirmed algebraically. With different fractions in the two plans, an organ below prescription in both can have a larger BED increase than the prescription comparison. | No model change. The main list stays prescription based. A scope line now says the list does not use organ doses (P2.2). |
| Early BED: keep Fowler as default and the trial-count fit as a research option, both on prescription dose | Agreed. No organ-dose scalar from plan summaries defines mucosal exposure. | No model change. |
| Early-fit trial metadata (technique, adequate observation) | Counts confirmed from `data/early_tox`: 5 of 22 primary families (10 arms, 311 of 6,042 evaluable patients) state IMRT or VMAT, and 2 families (5 arms, 255 patients) meet the adequate-observation rule, none of them IMRT or VMAT. | Caveat added to the trial dialog, with a test that recomputes the counts. The review's fuller version (new columns in the packaged trial table) is held, see below. |
| Elective dose-level display | Agreed that it needs a confirmed target-to-prescription map first. | Not built, as the review itself recommends. |
| P1.1 replay reloads the current constraint library | Confirmed: the search settings carried no library digest and replay read `data/oar_constraints.csv` as it stood. | Implemented. |
| P1.2 one numeric field shared by % and Gy modes | Confirmed: 40% of 55 Gy (22 Gy) became 40 Gy after switching mode. | Implemented. |
| P1.3 DVH parser accepts incomplete or ambiguous files | Confirmed for all five cases (skipped block, two grouping columns, cc curve without total volume, tiny open tail, case-only duplicate names) and for raw line content in error messages. | Implemented. |
| P1.4 DVH means and status classes | Confirmed: a DVH mean got a definite status from bin midpoints, and `status_class()` read unknown text as "within". | Implemented. |
| P2.1 rule level, HYHOPE bands, α/β label, display digits | Confirmed. | Implemented. |
| P2.2 say which question each page answers | Agreed. | Main-list scope line (screen and ZIP) and organ metric counts implemented. |

## What was built

**P1.1, library identity.** `load_constraints()` parses the library from the same bytes it hashes and attaches the SHA-256. The applied organ settings of every deterministic search record it, so a search under a changed library gets a different scenario ID. On replay, `check_constraint_library()` refuses a library whose digest differs. A file written before 4.7.0 has no digest in its settings. It replays only when its own code record holds the hash of `data/oar_constraints.csv`, that hash matches, and the record says no file changed after loading. Otherwise replay is refused with the way to reanalyze. A file migrated from an older schema is a labelled reanalysis, and it records the library it was reanalyzed with. The app passes one library object, with its digest, to the custom search, the agreement search and the Uncertainty page. The uncertainty export now records that digest rather than taking a fresh one at download.

**P1.2, units.** Percent and Gy have separate fields, each showing its unit, so a number is never read in the other unit. A non-finite value is refused with its reason, and a real 0 stays a dose. Gy doses are tied to the regimen they were entered for. If the evaluated regimen changes, they are not used until re-entered or confirmed. When "apply in searches" is ticked outside percent mode, the page says that nothing is applied. In DVH mode the page shows the source and evaluated prescriptions and the scale factor. It labels a scale other than 1 as a projection.

**P1.3, DVH files.** Every `Structure:` block needs a recognized dose and volume table. A CSV with more than one structure column is refused. A cc curve must start at 0 Gy, where it gives the total volume. The last volume must be exactly zero. Names that differ only in case or spacing are duplicates. Error messages give line numbers but not line content.

**P1.4, intervals.** A DVH mean lies between the volume-weighted lower and upper bin edges. Like a DVH maximum, it gets a definite status only when both bounds agree, and is otherwise indeterminate. Rows have `planned_lo`, `planned_hi`, `margin_lo` and `margin_hi`, and `margin_gy` is blank for interval rows. An organ "binds first" only when its largest possible relative margin is below every other organ's smallest one. `status_class()` maps only "within…" to within, and everything unrecognized to "not assessed". The report card shows the interval.

**P2.1, labels.** Each row gives its rule ID and level, shown as mandatory or recommended. HYHOPE rows also have a numerical band (per protocol, minor variation or major deviation), given only when the evaluated number of fractions is a HYHOPE table's own. A converted table gets "not assigned". The α/β line says "the HYPNO assumptions" only at 2 and 3 Gy. Doses within 0.05 Gy of their limit show two decimals.

**P2.2, scope.** A line under the main list, also written into its ZIP README, says that the list does not use organ doses and estimates no patient toxicity probability. The organ summary and its CSV count the entered, definite, indeterminate and unassessed metrics, and name the mandatory metrics not entered.

**Versions.** The app version is now 4.7.0 and the organ rules version is 3.2. Deterministic percent-of-prescription organ searches give identical results under rules 3.1 and 3.2, so a 3.1 search still replays (`OAR_REPLAYABLE_VERSIONS`). The 3.2 changes affect DVH-based rows and labels, which no search uses. This compatibility decision was made during implementation, following the review's guidance that an updated DVH interpretation need not invalidate unchanged percent-only searches.

**Late coverage (decided by Igor Shuryak on 16 December 2026, "as you recommend").** One sentence under the main list, in its ZIP README and in the user guide says that the late limit also holds for an organ receiving the same fraction of the prescription dose in both plans, but not for one receiving a larger fraction in the new schedule's plan. The first half follows because the organ's late BED change, f ΔD + f² ΔQ/(α/β), is convex in f on [0, 1] when ΔQ > 0, so it is at most the larger of 0 and the prescription change. The test checks this for all 69 listed schedules.

## Held back, and why

- **Packaged trial-table columns (review section 5).** Adding technique and observation columns to `draws/early_fit_trials.csv` changes the package hash, so it needs the controlled exporter, verified inputs and a new `EARLY_FIT_EQUIVALENT_PACKAGES` entry (review section 9). The dialog caveat delivers the same information without touching the package.
- **Elective dose-level display (review section 6).** It needs a confirmed map of targets to prescriptions.
- **Explicit % to Gy conversion button, a forced choice between source-plan review and projection, and a link to the Organs at risk page that keeps the evaluated regimen (P1.2, P2.2).** These are interface additions beyond the defects. The projection is labeled instead of forced.
- **Corrections to the 4 December note to the data supplier, and the data request (review sections 2 and 8).** These are outside the code, for Igor.

## Verification

The tests are in `tests/testthat/test_v47_aria_review.R` (32 tests). On an exported copy of the unchanged revision `db3ce2c`, 29 of them fail. The other 3 are positive controls that pass both before and after: an organ-free search, a valid two-structure file and the library-uniqueness guard. With the change, all 32 pass. Suite totals, mutation checks and the combined smoke check are in `docs/FIXES.md`.

Igor Shuryak approved deployment on 16 December 2026, after the walkthrough, and 4.7.0 was deployed at `46e6abd` the same day (details in `docs/FIXES.md`).
