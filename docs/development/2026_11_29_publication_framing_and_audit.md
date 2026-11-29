# Journal publication: audit and title and framing options

Date: 2026-11-29. Prepared for Igor Shuryak, MD, PhD. Revision reviewed: branch
`frequentist_review_2026_11_12` at `96c3f64` (version 4.6.2, live at `f3d2865`).
Target journals under consideration: International Journal of Radiation Oncology, Biology,
Physics (Red Journal) or Radiotherapy and Oncology (Green Journal).

Status: planning record. No fit was rerun, no extracted value was rechecked against a PDF, and no
literature search for competing analyses since 2018 was done for this note. The domain reviews
were done in one context, not by separate reviewers.

## 1. What is publishable (numbers from the current records)

- **Tumor fit.** 45 arms or strata from 19 randomized trials, 8,279 analyzed patients, no
  concurrent cytotoxic chemotherapy, 21 fitting units with their own baselines, so randomized
  within-trial contrasts carry the information (`refit_in_brief.md`).
- **Time factor.** Accelerated repopulation onset near day 37 (95% about 24 to 43 days). Well past
  onset about 0.53 Gy EQD2 per day, on top of about 0.23 Gy EQD2 per day from the start.
- **Identification.** Under maximum likelihood, tumor α/β has a profile 95% set from 6.6 Gy to the
  1,000 Gy computational limit, so the posterior upper limit (18.9 Gy) comes from the prior. Mucosal
  α/β is bounded only below (11.3 Gy). Background growth g is not identified (λ + g is). The
  dose-dependent (DD) repopulation model is not identified on its own
  (`2026_11_12_frequentist_comparison_results.md`).
- **HYPNO as an out-of-sample check.** HYPNO is not in the tumor fit (cisplatin allowed in both
  arms). For 55 Gy in 20 fractions (26 days) the tumor BED change is −1.95 Gy (95% −5.62 to 3.19)
  under the posterior and −3.04 Gy (profile −6.65 to 1.77) under maximum likelihood. The HYHOPE-type
  46.5 Gy in 15 fractions (19 days) loses −9.18 Gy (−13.2 to −3.46).
- **Acute mucositis.** 22 trials, 51 arms, 6,042 evaluable patients. Fitted time-loss rate 1.55 Gy of
  BED per day (90% 1.07 to 2.45), about twice Fowler's 0.79. In leave-one-trial-out validation the fit
  beat Fowler's parameters in 18 of 22 trials (+0.28 log-score units per trial, 95% 0.10 to 0.55), but
  HYPNO and ELAN-RT, the hypofractionated trials, favored Fowler (`early_fit_in_brief.md`).

## 2. Audit findings and fixes

| # | Severity | Finding | Fix | Verification |
|---|---|---|---|---|
| 1 | Blocker | Extraction and screening were AI-assisted. The early-toxicity record says each batch was "extracted twice, by two agents" (`2026_11_10_early_toxicity_step2_data.md`). The tumor "blinded second read" names no human (`2026_10_22_refit_verified_trials.md`). Screening of 715 PubMed records was done by "four parallel reviewers" (`References_refit_trials/README.md`, outside the repository). | Eric Wang and MaryLena Bleile independently re-extract every tumor-fit row (45) and a random 20% or more of the mucositis rows from the PDFs. Report agreement. Disclose the AI-assisted steps in Methods. | Human agreement table; every fitted value confirmed by a human. |
| 2 | Major | The search exists (PubMed 2026-10-22, MARCH 2017 cross-check, reference lists, Europe PMC) but has no Embase search and no PRISMA flow. Some trials were dropped as unobtainable (GORTEC 94-01, Wang 1985, JCOG0701). | Add Embase. Build a PRISMA diagram. List each trial excluded as unobtainable and bound its possible effect on the HYPNO prediction. | PRISMA counts reconcile exactly with `data/refit_trials_2026_10_25_main.csv`. |
| 3 | Major | The HYPNO check is still on the BED scale; HYPNO reported locoregional control. | Compute the posterior predictive 3-year locoregional control difference for HYPNO and compare it with the observed difference. Project notes say the observed difference was within 1.4 percentage points; verify this against the HYPNO paper before any use. | One predictive interval against the verified observed value. |
| 4 | Major | Transport: radiotherapy-alone arms, mostly pre-IMRT and pre-HPV era; HYPNO used cisplatin. Actuarial locoregional control is approximated by pseudo-counts, with mixed endpoints (local or locoregional) and time points (2 to 5 years). | Report the existing sensitivity fits (`km_only`, `effn_half`, `nominal_clock`, `chemo`, `artscan`) in one table. State the estimand explicitly. | Table generated from fit outputs, not typed. |
| 5 | Major | The acute-mucositis advantage over Fowler comes mainly from accelerated schedules, not hypofractionated ones. Only 2 of 22 primary trial families met the prespecified assessment-timing rule. | Do not lead with "twice Fowler". Present it as a secondary result with these caveats, or hold it for a second paper. | Not applicable. |
| 6 | Scope | Late toxicity is not modeled. The late-toxicity protocol is at step L0, and late BED uses an assumed α/β of 3 Gy. | Exclude late effects from the claims; schedule comparisons cover tumor control and acute effects only. | Not applicable. |
| 7 | Process | No manuscript folder or `audit_manifest.yaml` in this repository (one exists in the parent folder). Strict stale-constant audit passes (34 constants, 0 errors). No reference PDF is committed. | Freeze one revision for the paper, create the manuscript folder with `install_auditors.py --init-project`, and bind every number with a claim registry. | `audit_gate.py --release` passes. |

**Implementation order.** 7, then 1 (Eric and MaryLena, the largest step), then 2, then 4, then 3.
Then choose the journal and run the journal-compliance check against the current author
instructions (word limits and article types were not checked for this note).

## 3. Title and framing options

**A. Hypofractionation evidence, Red Journal (recommended)**

*How much tumor control does moderate hypofractionation cost in head and neck cancer? A Bayesian
meta-regression of 19 randomized fractionation trials tested against HYPNO*

Main message: the randomized trials before HYPNO predict at most a small tumor dose deficit for
55 Gy in 20 fractions, consistent with HYPNO's noninferiority, while three-week courses lose much
more. HYPNO appeared in the Red Journal in 2026, which makes this timely. Depends on findings 1
and 3.

**B. What the trials can and cannot identify, Green Journal**

*What randomized trials identify about fractionation in head and neck cancer: the time factor is
estimable, α/β is not*

Main message: within-trial randomized contrasts determine repopulation onset and the daily dose
cost, but the usual α/β values and dose-dependent repopulation come from assumptions, not data.
Follows on from Shuryak, Hall and Brenner 2018 (Radiother Oncol) and is the most original
statistical point.

**C. Tumor control and acute mucositis together, either journal**

*Fraction size and overall time in head and neck radiotherapy: re-estimating tumor and acute
mucosal effects from randomized trials*

Main message: both fits together show which shorter schedules keep tumor dose without more acute
toxicity, with the calculator as a companion tool. The broadest option, and the most exposed to
review because of finding 5.

**Recommendation.** Write paper A, with the identification results of B as their own Results
section. Keep the acute-mucositis fit for a later Green Journal paper.

## 4. Decisions for Igor

1. Framing: A, B or C (recommended A with B's results inside).
2. Journal: Red Journal for A (recommended), Green Journal for B.
3. Whether Eric and MaryLena take on the human re-extraction (recommended yes).
