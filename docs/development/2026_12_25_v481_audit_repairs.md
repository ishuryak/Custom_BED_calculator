# Version 4.8.1: repairs from the implementation audit of 2026-12-24

**Status:** implemented on local branch `v481_audit_repairs_2026_12_25` (from `b2c4cfe`). Igor Shuryak authorized the push and the deployment on 2026-12-25. Pushed and deployed that day at `35088a1`. The live walkthrough passed 85 of 85 checks (`docs/development/2026_10_28_v4/walkthrough/20261225_164011_live`).
**Changes published numbers:** no for the main list and every BED value (69 doses by default, 9 with the
trial-count early model). Yes for Uncertainty results with applied maximum-dose organ limits, for
Both-model lists on other calendars and for searches with nothing evaluable. Details: `docs/FIXES.md`.

## 1. What this record covers

The implementation audit of 2026-12-24 found 15 defects in version 4.8.0, 7 of which block a release. Its
findings are restated in `2026_12_24_v480_implementation_audit_findings.md`. The audit document, the
improvement plan and the hospital plan summaries stay outside this repository. Every test input here is
synthetic or a packaged trial draw.

## 2. Decisions and who made them

| Decision | Options | Taken by Igor Shuryak, 2026-12-25 |
|---|---|---|
| 1. How to repair | A patch release 4.8.1 in the audit's order, or a larger revision | Patch release 4.8.1, in the audit's order |
| 2. The served 4.7.0, which has the organ-limit, calendar and equality defects too | A notice on the site, a patch of 4.7.0, or neither until 4.8.1 is deployed | Neither |
| 3. Saved Uncertainty analyses that used applied organ limits | Recalculate from the existing draws, or leave them | Recalculate as the audit recommends |

Igor Shuryak also asked for the work to be done without further questions, with local commits only. The
choices in section 4 were therefore made by the implementer (Claude) and are open to revision.

On decision 3: on 2026-12-25 no saved Uncertainty file, candidate file or agreement file was found in the
project folder or in the downloads folder of the working machine. The only saved analysis is the
main-list test fixture, which is unaffected. Nothing was therefore recalculated. A figure quoted elsewhere
from the Uncertainty page with applied organ limits would need to be run again in 4.8.1.

## 3. Order of work and what each package changed

The audit's order was kept: organ calculations, dose import, calendars and limits, search and export,
wording, and one release check. Each package is one commit.

| Commit | Audit items | Summary |
|---|---|---|
| `bef7c27` | 2.1 to 2.3 | One organ limit per draw; one comparison for status, band and searches |
| `9f54d70` | 3.1 to 3.3 | Whole-header validation of dose files; source plan and confirmation bound to the upload; Gy doses tied to their regimen per organ |
| `64baf1b` | 4.1 to 4.3 | Calendars of the Both-model screen and the uncertainty search; one early-limit basis; parameters from active inputs only |
| `c4a69b5` | 5.2 to 5.4 | Search states and counts; complete rerun instructions; replay only under a matching identifier |
| `f301979` | 6.1 to 6.3 | Range flags for both arms; sensitivity wording; versions |
| `c0da94a` | 7.4 | Input guards on the offline organ moment helpers |

Item 5.1 (keep the exhaustive search and the selected joint share) needed no change.

## 4. Choices made during the work

- **Rule versions.** Organ rules and Uncertainty rules move from 3.3 to 3.4, as the audit recommended.
  The equation version (3.0), the selection version (2.6) and the main-analysis version (1.0) stay, because
  the default eligibility did not change and a global bump would have stranded unchanged main-list files.
  Alternative considered: one new selection version for everything. Rejected for that reason.
- **Old files.** Uncertainty files of version 3.3 are refused with the reason, because their decision rule
  changed. Deterministic organ searches of versions 3.1 to 3.3 still replay: with one organ α/β the
  comparison is the same.
- **Equality wording.** A value equal to a strict limit is worded "does not meet". Alternative considered:
  "at the limit". Rejected because a reader could take it as a pass.
- **Edited files.** A file whose settings were changed is refused under its old identifier. It can be rerun
  with `exact = FALSE`, which labels the result as a new analysis and names both identifiers. Alternative
  considered: refuse without a rerun route. Rejected because the audit asked for a labeled recalculation.
- **Range flags.** The four bounds (1.15 to 2.55 Gy per fraction, 12 to 54 days) are read from the trial
  table behind the draws and recorded in each file outside its identifier, so an unchanged analysis keeps
  its identifier.
- **Main-list files from 4.3.1.** They still replay through a reader for the older column set.

## 5. Findings investigated and not changed

- 5.1: the exhaustive search and the selected joint share were checked and kept.
- 2.3: the three native HYHOPE tables were checked for ordered cut points. A control test was added.
- The optional display of sensitivity counts when the active list is empty was not built. It changes no
  eligibility and the audit marks it optional.
- T1, T5 and X2 to X4 are outside this patch. X2 stays held.

## 6. Checks and their results

On 2026-12-25, with Windows R 4.5.1 and the release library, on the revision that adds this entry: `tools/run_tests.R` gave **8,547 expectations, 0 failed, 0 errors, 0 skipped, 0 warnings** (baseline at `b2c4cfe`: 7,953 expectations, 0 failed, from the 4.8.0 record). `python3 -m pytest -q tests/python` gave 385 passed. `python3 tools/build_model_methods.py --check` reported the methods record as current. The strict stale-constant audit gave 0 errors and 0 warnings over 39 registered constants. The local browser walkthrough `docs/development/2026_10_28_v4/walkthrough_v4.R` gave 85 of 85 checks (81 as before, 4 new for this version), with the page title "version 4.8.1". Combined smoke: the suite and the walkthrough ran with all six packages together.

Each test block was confirmed red on an untouched copy of 4.8.0 on 2026-12-25 (119 failed expectations and
18 errors in the file there). Two shipped lines were then broken on purpose (the whole-number guard of `organ_mean_bed`, and the comparison time flag in `tumor_range_flags`): blocks 7.4 and 6.1 turned red (5 failed expectations), and both lines were restored. For packages 1 to 4 no further line was broken: their evidence is the red state on the untouched copy.

## 7. Open before a deployment

1. Igor Shuryak authorizes the push and the deployment (not requested on 2026-12-25).
2. After the deployment: confirm the served version, run the walkthrough with `--live`, and repeat the two
   organ controls and the calendar example with synthetic inputs.
3. The project documents outside this repository that the audit lists (the improvement plan, the
   corrections log, the literature folder index and the older hospital-data note) still need their status
   tables.
