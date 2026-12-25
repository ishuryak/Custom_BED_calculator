# Version 4.8.0: the external review of 2026-12-23 (HNSCC_BED_literature_ARIA_and_model_improvements_audit,
# kept outside this repository). Items 2.1-2.6 are repairs of 4.7.0 behavior; T3, T4, X1 and X7 are new
# displays or research helpers built on the existing draws. Every input here is synthetic or a packaged
# trial draw. No hospital DVH or plan value is used.
# Record: docs/development/2026_12_23_codex_review_implementation.md.

app_abs <- normalizePath(testthat::test_path("..", ".."))
for (f in c("bed_models.R", "schedule.R", "uncertainty.R", "oar.R", "export.R", "mod_oar.R", "v4_home.R", "v4_export.R"))
  source(file.path(app_abs, "R", f), local = TRUE)
in_app <- function(expr) { withr::local_dir(app_abs); force(expr) }
in_dir <- function(dir, expr) { withr::local_dir(dir); force(expr) }
unzip_to <- function(f) { td <- tempfile("v48_"); dir.create(td); zip::unzip(f, exdir = td); td }

refit_p <- in_app(modifyList(default_params(), startup_profile(refit_profile())$values))
fit <- in_app(load_early_fit())
fitted_p <- in_app(fitted_early_params(refit_p, fit))
di <- in_app(load_draws("di")); dd <- in_app(load_draws("dd"))
STD <- list(m = 35, d = 2, T = 47)
R55 <- list(m = 20, d = 2.75, T = 26)

app_inputs <- list(m = 20, d = 2.75, auto_T = TRUE, T = 26, ref_m = 35, ref_d = 2, ref_auto_T = TRUE, ref_T = 47,
  comparator = "custom", early_model = "fitted", ab_e = 10, alpha_e = .35, Tp_e = 2.5, Tk_e = 7, chemo = FALSE, ab_l = 3,
  criterion = "both", rank_by = "worst", m_range = c(25, 26), min_gain = -2, min_days = 7, d_step = "0.05", d_max = 3,
  early_mode = "reference", late_mode = "reference", tol_early = 20, tol_late = 5, skip_days = "", fx_week = "5",
  ref_fx_week = "5", start_day = "1", anchor_m = 35, anchor_d = 2, preset = "refit", dd_mode = "calibrated",
  `oar-library` = "QUANTEC", `oar-ab_cord` = 2, `oar-ab_oar` = 3, `oar-mode` = "percent", `oar-use_in_search` = FALSE,
  `oar-v_parotid` = 40, `unc-variant` = "primary", `unc-tumor_crit` = "di", `unc-tox_source` = "fixed",
  `unc-rule` = "min_q10", `unc-tox_share` = 90, `unc-tcp0` = 70)
app_inputs <- in_app(modifyList(app_inputs, startup_profile()$values))
text_of <- function(x) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(x), collapse = " ")))

# --- 2.1: a calendar that cannot give the stated time is unevaluable everywhere ---------------------

test_that("2.1: calendar_problem names a typed time the calendar cannot give, only for the trial-count fit", {
  bad <- list(m = 20, d = 2.75, T = 27, calendar = default_calendar())
  expect_match(calendar_problem(bad, fitted_p), "end on day 26, not day 27")
  expect_null(calendar_problem(modifyList(bad, list(T = 26)), fitted_p))
  expect_null(calendar_problem(bad, refit_p))                       # Fowler uses only the overall time
  six <- list(m = 20, d = 2.75, T = 23, calendar = list(fx_per_week = 6, start_weekday = 1, skip_days = integer()))
  expect_null(calendar_problem(six, fitted_p))
  expect_match(calendar_problem(modifyList(six, list(calendar = NULL)), fitted_p), "end on day 26, not day 23")
})

test_that("2.1: an unevaluable early BED gives unavailable toxicity shares, never zero, and tumor shares are kept", in_app({
  tx <- fixed_toxicity_draws(fitted_p, nrow(di)); attr(tx, "calendar") <- default_calendar()
  lim <- list(early = list(mode = "reference", tol = 20), late = list(mode = "reference", tol = 5))
  run <- function(T, ref = STD) {
    regs <- data.frame(m = 20, d = 2.75, T = T); attr(regs, "calendar") <- default_calendar()
    summarize_draws(regs, tumor_deltas(regs, ref, di, dd), toxicity_ok_draws(regs, ref, tx, lim), -5)
  }
  ok <- run(26); bad <- run(27)
  expect_equal(c(ok$share_tox, ok$share_joint), c(1, 0.8005))        # the review's valid 26-day case
  expect_identical(ok$tox_status, "evaluated")
  expect_true(is.na(bad$share_tox) && is.na(bad$share_joint) && is.na(bad$share_joint_di))
  expect_match(bad$tox_status, "^not evaluable: the regimen's early BED")
  expect_equal(bad$share_di, 0.931)                                  # the tumor part of the 27-day entry is unaffected
  bad_ref <- run(26, ref = list(m = 35, d = 2, T = 48))              # only the comparison's calendar is broken
  expect_true(is.na(bad_ref$share_tox))
  expect_match(bad_ref$tox_status, "baseline is not evaluable")
}))

test_that("2.1 in the app: 27 days is explained, has no toxicity share and no export; 26 and a 6-day week agree everywhere", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(min_gain = -5)))
    session$setInputs(auto_T = FALSE, T = 27)
    expect_true(is.na(both()$bed_early[1]))
    rep <- output$report                                             # 4.7.0: "missing value where TRUE/FALSE needed"
    expect_match(text_of(rep), "not evaluable: the regimen's 20 fractions")
    expect_match(text_of(output$`unc-unavailable`), "Toxicity shares are not available")
    expect_match(text_of(output$`unc-summary`), "not available \\(see the message above\\)")
    expect_error(output$`unc-download`, "incomplete and was not exported")
    session$setInputs(auto_T = TRUE, T = 26)
    expect_equal(both()$bed_early, c(38.88961, 20.37781), tolerance = 1e-6)
    td <- unzip_to(output$`unc-download`)
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    csv <- utils::read.csv(file.path(td, "evaluated_regimen_summary.csv"))
    expect_equal(c(csv$share_tox, csv$share_joint), c(1, 0.8005))
    expect_equal(in_dir(app_abs, rerun_uncertainty(sc))$share_joint, 0.8005)
    # six fractions a week: the card and the comparison table show the same early BED (4.7.0: NA in Compare)
    session$setInputs(fx_week = "6")
    expect_equal(both()$bed_early[1], 43.55112, tolerance = 1e-6)
    session$setInputs(cmp1_m = 30, cmp1_d = 2.2, cmp2_m = 25, cmp2_d = 2.4, cmp3_m = 20, cmp3_d = 2.75)
    cmp <- output$compare_table
    expect_match(text_of(cmp), "43\\.6")
    expect_false(grepl("not available \\(needs the treatment dates\\)", sub("Evaluated.*?HYPNO", "", text_of(cmp))))
  })
})

# --- 2.2: one early-limit evaluation ---------------------------------------------------------------

test_that("2.2: the Fowler zone is not applicable when Fowler's parameters are changed, and returns when they are restored", {
  ev <- early_limit_eval(modifyList(refit_p, list(ab_e = 8)), "fowler", R55, STD)
  expect_identical(ev$status, "not applicable")
  expect_false(ev$eligible)
  expect_match(ev$reason, "applies only with Fowler's acute values")
  ok <- early_limit_eval(refit_p, "fowler", R55, STD)
  expect_identical(ok$status, "within")
  expect_equal(c(ok$value, ok$threshold), c(55.86597, 59), tolerance = 1e-6)
  expect_equal(early_limit_eval(refit_p, "fowler", R55, STD, chemo = TRUE)$threshold, 54)
  expect_identical(early_limit_eval(fitted_p, "fowler", R55, STD)$status, "not applicable")   # the existing fitted-model block
})

test_that("2.2: the Fenwick limit tests cell-kill BED, not the time-corrected BED shown beside it", {
  r <- list(m = 20, d = 2.90, T = 26)
  ev <- early_limit_eval(refit_p, "fenwick", r, STD)
  expect_equal(ev$value, fenwick_cell_kill(20, 2.90)); expect_equal(ev$value, 74.82)
  expect_equal(round(ev$threshold, 1), 74.2)
  expect_identical(ev$status, "exceeds")
  expect_match(early_limit_text(ev), "cell-kill BED 74.82 .* above the Fenwick boundary of 74.2; the time-corrected BED in this row is not the quantity tested")
  expect_identical(early_limit_eval(refit_p, "fenwick", R55, STD)$status, "within")
  expect_identical(early_limit_eval(refit_p, "fenwick", list(m = 35, d = 2, T = 50), STD)$status, "within")
  expect_identical(early_limit_eval(refit_p, "fenwick", list(m = 35, d = 2, T = 51), STD)$status, "not applicable")
})

test_that("2.2: a Fowler comparison whose early BED is not positive cannot be a limit, on the card, under uncertainty and in the search", in_app({
  p <- modifyList(refit_p, list(lambda_e = log(2) / 0.9))             # custom doubling time 0.9 d
  r <- list(m = 32, d = 2.10, T = 44)
  b <- compute_all(c(32, 35), c(2.1, 2), c(44, 47), p, default_anchor())$bed_early
  expect_equal(b, c(2.09518, -1.81822), tolerance = 1e-5)
  ev <- early_limit_eval(p, "reference", r, STD, tol = 5)
  expect_identical(ev$status, "not evaluable")                       # 4.7.0 card: "within"
  expect_match(ev$reason, "comparison's early BED is not positive")
  tx <- fixed_toxicity_draws(p, 8)
  lim <- list(early = list(mode = "reference", tol = 5), late = list(mode = "reference", tol = 5))
  tox <- toxicity_ok_draws(data.frame(m = 32, d = 2.1, T = 44), STD, tx, lim)
  expect_false(any(tox$early_ok))                                    # 4.7.0: every draw passed (share 1)
  expect_false(tox$early_available)
  expect_identical(attr(suggest_regimens(p, STD, tol_early = 5, tol_late = 5, min_gain = -5), "reason"), "negative_reference_early")
  # positive control: with Fowler's own values the same check passes
  expect_identical(early_limit_eval(refit_p, "reference", R55, STD, tol = 5)$status, "within")
  ok <- toxicity_ok_draws(data.frame(m = 20, d = 2.75, T = 26), STD, fixed_toxicity_draws(refit_p, 8), lim)
  expect_true(all(ok$early_ok) && ok$early_available)
}))

test_that("2.2: the trial-count fit's negative scores are compared on their relative scale, as the search does", in_app({
  r <- list(m = 30, d = 1.45, T = 40, calendar = default_calendar())
  ref <- list(m = 35, d = 1.40, T = 47, calendar = default_calendar())
  ev <- early_limit_eval(fitted_p, "reference", r, ref, tol = 5)
  expect_equal(c(ev$value, ev$baseline), c(-1.2765, -6.2200), tolerance = 1e-4)
  expect_identical(ev$status, "within")
  expect_equal(ev$value - ev$baseline, 4.9434, tolerance = 1e-4)
  expect_identical(early_limit_eval(fitted_p, "reference", r, ref, tol = 4.9)$status, "exceeds")
  # the same pair under Fowler's model needs positive BEDs
  expect_identical(early_limit_eval(modifyList(refit_p, list(lambda_e = log(2) / 0.5)), "reference", r, ref, tol = 5)$status, "not evaluable")
}))

test_that("2.2 in the app: the card states the Fenwick quantity, and a negative fitted score is not called 'not evaluable'", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(early_model = "fowler", early_mode = "fenwick", d = 2.9, min_gain = -5)))
    expect_match(text_of(output$report), "cell-kill BED 74.82")
    do.call(session$setInputs, list(early_mode = "fowler", d = 2.75, ab_e = 8))
    expect_match(text_of(output$report), "not applicable: the Fowler zone applies only with Fowler")
    expect_false(grepl("exceeds \\(limit 59", text_of(output$report)))
    do.call(session$setInputs, list(early_model = "fitted", early_mode = "reference", ab_e = 10, m = 30, d = 1.45, ref_d = 1.4, tol_early = 5))
    expect_false(grepl("not evaluable", text_of(output$verdicts)))
    expect_null(output$neg_warning)
  })
})

# --- 2.3: DVH units and the source plan --------------------------------------------------------------

dvh_csv <- function(header = "Structure,Dose (Gy),Volume (%)", rows = c("Mandible,0,100", "Mandible,59,1", "Mandible,60,0")) {
  f <- tempfile(fileext = ".csv"); writeLines(c(header, rows), f); f
}
read_dvh <- function(f) read_dvh_upload(f, file.size(f))

test_that("2.3: a header naming two dose units or two volume units is refused; Gy, cGy and cc agree after conversion", {
  gy <- read_dvh(dvh_csv())$Mandible
  expect_equal(max(gy$dose), 60)
  expect_error(read_dvh(dvh_csv("Structure,Dose [cGy] (Gy),Volume (%)")), "more than one dose unit")   # 4.7.0: read as 0.6 Gy, 'within'
  expect_error(read_dvh(dvh_csv("Structure,Dose (Gy),Volume (% cc)")), "more than one volume unit")
  cgy <- read_dvh(dvh_csv("Structure,Dose (cGy),Volume (%)", c("Mandible,0,100", "Mandible,5900,1", "Mandible,6000,0")))$Mandible
  expect_equal(cgy$dose, gy$dose)
  cc <- read_dvh(dvh_csv("Structure,Dose (Gy),Volume (cc)", c("Mandible,0,50", "Mandible,59,0.5", "Mandible,60,0")))$Mandible
  expect_equal(dvh_means(cumulative_to_differential(cc$dose, cc$volume), 20, 3)$mean_dose,
               dvh_means(cumulative_to_differential(gy$dose, gy$volume), 20, 3)$mean_dose)
  expect_true(is.na(dvh_unit_scale("Dose")))
  expect_equal(c(dvh_unit_scale("Dose (Gy)"), dvh_unit_scale("Dose [cGy]")), c(1, 0.01))
  expect_error(read_dvh(dvh_csv("Structure,Dose (Gy),Dose (cGy),Volume (%)", c("Mandible,0,0,100", "Mandible,60,6000,0"))), "exactly one dose column")
})

test_that("2.3: the false pass is gone: the top bin is 59-60 Gy and exceeds, whatever the header says", in_app({
  x <- read_dvh(dvh_csv())$Mandible
  lib <- load_constraints()
  row <- oar_row(lib, "mandible", list(mode = "dvh", value = x), 20, 2.75, "HYHOPE")
  expect_equal(c(row$planned_max_lo, row$planned_max_hi), c(59, 60))
  expect_match(row$status, "^exceeds")
}))

test_that("2.3: an Eclipse table with two absolute dose columns or two volume columns is refused", {
  ecl <- function(hdr, rows) { f <- tempfile(fileext = ".txt"); writeLines(c("Structure: Mandible", hdr, rows), f); f }
  ok <- read_dvh(ecl("Dose [Gy]   Relative dose [%]   Ratio of Total Structure Volume [%]", c("0 0 100", "59 107 1", "60 109 0")))
  expect_equal(max(ok$Mandible$dose), 60)
  expect_error(read_dvh(ecl("Dose [Gy]   Dose [cGy]   Ratio of Total Structure Volume [%]", c("0 0 100", "59 5900 1", "60 6000 0"))),
               "2 absolute dose columns")
  expect_error(read_dvh(ecl("Dose [Gy]   Structure Volume [cm³]   Ratio of Total Structure Volume [%]", c("0 50 100", "59 0.5 1", "60 0 0"))),
               "2 volume columns")
})

test_that("2.3: a source review needs the plan's own dose and fractions; anything else is an explicit projection", {
  sp <- function(...) dvh_source_plan(...)
  expect_false(sp(NA, NA, TRUE, "source", 20, 2.75)$ok)
  expect_false(sp(55, NA, TRUE, "source", 20, 2.75)$ok)               # total dose alone does not identify the fractionation
  expect_false(sp(55, 20, FALSE, "source", 20, 2.75)$ok)              # a summed or multi-phase DVH is refused
  expect_false(sp(55, 20, TRUE, NULL, 20, 2.75)$ok)                   # the use must be chosen
  s <- sp(55, 20, TRUE, "source", 20, 2.75)
  expect_true(s$ok); expect_identical(s$mode, "source"); expect_equal(s$scale, 1)
  expect_false(sp(55, 20, TRUE, "source", 25, 2.2)$ok)                # same 55 Gy at 25 fractions is NOT the source plan
  p <- sp(55, 20, TRUE, "projection", 25, 2.2)
  expect_true(p$ok); expect_identical(p$mode, "projection"); expect_match(p$text, "^PROJECTION, not a measured plan")
  expect_equal(sp(70, 35, TRUE, "projection", 20, 2.75)$scale, 55 / 70)
})

test_that("2.3 in the app: no assumed 70 Gy, a 55 Gy DVH is a source review only at 20 fractions, and a refused file clears the first", {
  st <- shiny::reactiveVal(list(regimen = list(m = 20, d = 2.75, T = 26)))
  top <- dvh_csv(rows = c("Mandible,0,100", "Mandible,54,1", "Mandible,55,0"))
  up <- function(f) { g <- tempfile(fileext = ".csv"); file.copy(f, g); data.frame(name = "a.csv", size = file.size(g), type = "text/csv", datapath = g) }
  withr::local_dir(app_abs)
  shiny::testServer(oar_server, args = list(settings = st), {
    session$setInputs(library = "HYHOPE", ab_cord = 2, ab_oar = 3, mode = "dvh", use_in_search = FALSE, dvh_file = up(top))
    session$setInputs(s_mandible = "Mandible")
    expect_error(tab(), "Enter the prescription total dose and the number of fractions")    # 4.7.0: a status at an assumed 70 Gy
    session$setInputs(dvh_total = 55, dvh_fx = 20, dvh_single = TRUE, dvh_intent = "source")
    session$setInputs(dvh_confirm = 1)                                # 4.8.1 (audit item 3.2): a status needs an explicit confirmation
    r <- tab()[tab()$organ == "Mandible", ]
    expect_equal(c(r$planned_max_lo, r$planned_max_hi), c(54, 55))
    expect_identical(source_plan()$mode, "source")
    st(list(regimen = list(m = 25, d = 2.2, T = 33)))                 # the same total dose in 25 fractions
    expect_error(tab(), "not a review of the source plan")
    session$setInputs(dvh_intent = "projection")
    expect_identical(source_plan()$mode, "projection")
    session$setInputs(dvh_confirm = 2)
    expect_match(text_of(output$dvh_msg), "PROJECTION, not a measured plan")
    session$setInputs(dvh_file = up(dvh_csv("Structure,Dose [cGy] (Gy),Volume (%)")))
    expect_null(dvh())                                                # nothing of the first file is kept
    expect_match(text_of(output$dvh_msg), "more than one dose unit")
  })
})

# --- 2.4: the displayed tumor criterion survives export and replay ---------------------------------------

test_that("2.4: exact joint shares for DI, DD and both; products of marginal shares are not used", in_app({
  tx <- fixed_toxicity_draws(fitted_p, nrow(di)); attr(tx, "calendar") <- default_calendar()
  lim <- list(early = list(mode = "reference", tol = 20), late = list(mode = "reference", tol = 5))
  regs <- data.frame(m = 20, d = 2.75, T = 26); attr(regs, "calendar") <- default_calendar()
  s <- summarize_draws(regs, tumor_deltas(regs, STD, di, dd), toxicity_ok_draws(regs, STD, tx, lim), -2)
  expect_equal(4000 * c(s$share_joint_di, s$share_joint_dd, s$share_joint_both), c(2036, 1099, 1075))
  expect_identical(s$share_joint, s$share_joint_both)                # the legacy field keeps its meaning: both models
  expect_false(isTRUE(all.equal(s$share_joint_both, s$share_di * s$share_dd)))
}))

test_that("2.4 in the app: each criterion's own joint share is in the ZIP and replays; the scenario ID follows the display", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, app_inputs)
    ids <- character(); want <- c(di = 0.509, dd = 0.27475, both = 0.26875)
    for (k in names(want)) {
      session$setInputs(`unc-tumor_crit` = k)
      td <- unzip_to(output$`unc-download`)
      sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
      csv <- utils::read.csv(file.path(td, "evaluated_regimen_summary.csv"))
      expect_identical(csv$selected_criterion, k)
      expect_equal(csv$share_joint_selected, want[[k]])              # 4.7.0: 0.26875 for all three
      expect_equal(csv$share_joint, 0.26875)
      rr <- in_dir(app_abs, rerun_uncertainty(sc))
      expect_equal(rr$share_joint_selected, want[[k]]); expect_identical(rr$selected_criterion, k)
      cc <- utils::read.csv(file.path(td, "conditional_control.csv"))
      expect_equal(in_dir(app_abs, rerun_uncertainty(sc, part = "control"))$change_median, cc$change_median)
      ids <- c(ids, sc$scenario_id)
    }
    expect_equal(length(unique(ids)), 3)                             # 4.7.0: one ID for three different screens
  })
})

test_that("2.4: a display-only change does not change the search's identity, and a 3.2 file is refused with the reason", in_app({
  s <- list(p = fitted_p, regimen = c(R55, list(calendar = default_calendar())), ref = c(STD, list(calendar = default_calendar())),
            threshold = -2, early_mode = "reference", late_mode = "reference", tol_early = 20, tol_late = 5,
            calendar = default_calendar(), d_step = 0.05, d_max = 3, m_range = 25:26, min_days = 7)
  a <- uncertainty_scenario(s, "primary", "fixed", list(rule = "min_q10", tox_share = 90))
  b <- uncertainty_scenario(s, "primary", "fixed", list(rule = "min_q10", tox_share = 90), display = list(tumor_criterion = "di", control_baseline = 70))
  expect_identical(a$scenario_id, uncertainty_scenario(s, "primary", "fixed", list(rule = "min_q10", tox_share = 90))$scenario_id)
  expect_false(identical(a$scenario_id, b$scenario_id))
  expect_identical(a$search$method, "exhaustive_all_draws")
  old <- jsonlite::fromJSON(scenario_json(a)); old$uncertainty_version <- "3.2"
  expect_error(rerun_uncertainty(old), "screened the grid with a subset of the draws")
}))

# --- 2.5: the search is exact on all draws ---------------------------------------------------------------

test_that("2.5: the dose a 1,000-draw screen discarded is found, and the search equals an independent full enumeration", in_app({
  tx <- early_fit_toxicity_draws(nrow(di), fit); attr(tx, "calendar") <- default_calendar()
  lim <- list(early = list(mode = "reference", tol = 5), late = list(mode = "reference", tol = 5))
  out <- run_uncertainty_search(STD, di, dd, tx, lim, -5, "min_q10", m_range = 25:26, d_max = 3, d_step = .05,
                                min_days_saved = 7, tox_share_min = .9)
  expect_equal(nrow(out$res), 1)                                     # 4.7.0: no row
  expect_equal(c(out$res$m, out$res$d, out$res$T), c(26, 2.05, 36))
  expect_equal(c(out$res$share_tox, out$res$share_joint), c(3606, 5) / 4000)
  expect_identical(out$method, "exhaustive_all_draws")
  # the old screen: this dose fails the requirement on every fourth draw (892 of 1,000), which is why it was lost
  sub <- function(x) { y <- x[round(seq(1, nrow(x), length.out = 1000)), , drop = FALSE]; attributes(y)[c("calendar", "early_model")] <- attributes(x)[c("calendar", "early_model")]; y }
  regs <- data.frame(m = 26, d = 2.05, T = 36)
  expect_equal(sum(toxicity_ok_draws(regs, STD, sub(tx), lim)$ok), 892)
  # independent enumeration: every row one at a time, both rules, with the tie rule (higher score, then lower dose)
  for (rule in SELECTION_RULES) {
    txp <- toxicity_draws(nrow(di))
    got <- run_uncertainty_search(STD, di, dd, txp, lim, -5, rule, m_range = 25:27, d_max = 2.6, d_step = .05, min_days_saved = 7)$res
    g <- regimen_grid(STD, 25:27, .05, 2.6, 7)
    each <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
      r <- g[i, ]; summarize_draws(r, tumor_deltas(r, STD, di, dd), toxicity_ok_draws(r, STD, txp, lim), -5) }))
    each$score <- if (rule == "min_q10") each$min_q10 else each$share_joint
    each <- each[each$share_tox >= .9 & is.finite(each$score), ]
    want <- do.call(rbind, lapply(split(each, each$m), function(x) x[order(-x$score, x$d)[1], ]))
    want <- want[order(-want$score), ]
    expect_equal(got$d, want$d); expect_equal(got$m, want$m); expect_equal(got$score, want$score)
  }
}))

test_that("2.5: a near-tie is flagged with its alternative, and an exact requirement boundary is honored", in_app({
  lim <- list(early = list(mode = "reference", tol = 5), late = list(mode = "reference", tol = 5))
  txp <- toxicity_draws(nrow(di))
  out <- run_uncertainty_search(STD, di, dd, txp, lim, -5, "share_joint", m_range = 26, d_max = 3, d_step = .05, min_days_saved = 7)
  expect_equal(out$res$d, 2.35)                                      # all draws: 0.98675 at 2.35 against 0.98650 at 2.40
  expect_true(out$res$near_tie)
  expect_true(2.40 %in% out$full$d[out$full$role == "near_tie"])
  share <- out$res$share_tox
  at <- function(req) nrow(run_uncertainty_search(STD, di, dd, txp, lim, -5, "share_joint", m_range = 26, d_max = 2.35, d_step = .05,
                                                  min_days_saved = 7, tox_share_min = req)$res)
  expect_equal(at(1), as.integer(any(attr(out$res, "grid")$share_tox[attr(out$res, "grid")$d <= 2.35 + 1e-9] >= 1)))
  expect_gte(at(min(share, 1)), 1)
}))

# --- 2.6: the late-coverage statement and one two-sided range check ------------------------------------------

late_point <- function(fc, fr, cand, ref, b = 3) {
  bed <- function(f, x) f * x$m * x$d + f^2 * x$m * x$d^2 / b
  bed(fc, cand) - bed(fr, ref)
}
test_that("2.6: the late limit bounds a point at the same 0-100% of both prescriptions, and nothing wider", in_app({
  g <- v4_regimens(refit_p)$rows
  expect_equal(nrow(g), 69)                                          # the startup profile, not default_params() (60)
  for (f in c(0, 0.25, 0.5, 0.75, 1)) for (b in c(0.85, 3))
    for (i in seq_len(nrow(g))) {
      top <- max(0, late_point(1, 1, g[i, ], STD, b))
      expect_lte(late_point(f, f, g[i, ], STD, b), top + 1e-9)
    }
  # a hot spot is not covered: allowance 0, 27 x 2.40 against 35 x 2
  c27 <- list(m = 27, d = 2.4)
  expect_equal(late_point(1, 1, c27, STD), -0.02667, tolerance = 1e-4)
  expect_equal(late_point(1.05, 1.05, c27, STD), 0.24360, tolerance = 1e-4)
  # nor is a point at a larger fraction in the new plan, even below 100%
  expect_equal(late_point(0.65, 0.5, R55, STD), 10.38438, tolerance = 1e-5)
  expect_equal(late_point(1, 1, R55, STD), -11.25)
  expect_match(LATE_COVERAGE_NOTE, "same 0-100% of each prescription")
  expect_match(LATE_COVERAGE_NOTE, "Hot spots, different dose distributions and individual organ constraints need a separate plan comparison")
  expect_match(MAIN_LIST_SCOPE, LATE_COVERAGE_NOTE, fixed = TRUE)
}))

test_that("2.6: dose and time are checked on both sides of the trial data with one rule", in_app({
  sup <- tumor_data_support()
  expect_equal(c(sup$d_min, sup$d_max, sup$T_min, sup$T_max), c(1.15, 2.55, 12, 54))
  expect_identical(outside_tumor_dose(c(1, 1.15 - 1e-6, 1.15, 2.55, 2.55 + 1e-6, 2.75), sup), c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE))
  expect_identical(outside_tumor_time(c(11, 12, 54, 55), sup), c(TRUE, FALSE, FALSE, TRUE))
  expect_length(tumor_range_text(2, 47, sup), 0)
  expect_length(tumor_range_text(1, 60, sup), 2)
  g <- v4_regimens(refit_p)$rows
  expect_equal(c(sum(outside_tumor_dose(g$d, sup)), sum(g$d > PRECEDENT_MAX_D + 1e-9)), c(27, 6))
}))

test_that("2.6 in the app: 1 Gy per fraction is flagged on the card and in the comparison table alike", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(early_model = "fowler", m = 30, d = 1, ref_d = 0.9,
                                                           cmp1_m = 30, cmp1_d = 2.2, cmp2_m = 25, cmp2_d = 2.4, cmp3_m = 20, cmp3_d = 2.75)))
    expect_match(text_of(output$banner), "1 Gy per fraction is outside the tumor data")
    cmp <- output$compare_table
    expect_match(text_of(cmp), "Overall time outside the tumor data")
    row <- regmatches(text_of(cmp), regexpr("Dose per fraction outside the tumor data\\s+\\S+", text_of(cmp)))
    expect_match(row, "yes$")                                        # 4.7.0: "no" for 1 Gy
  })
})

# --- T3: the main list against the tumor alpha/beta -------------------------------------------------------

test_that("T3: listed pairs, the pairs lost and gained, both-model counts and the recalibrated DD anchor", in_app({
  s <- v4_ab_sensitivity(refit_p)
  t <- s$table
  expect_equal(t$ab, c(10, 13.7, 15, 25))
  expect_equal(t$n_pairs, c(69, 68, 67, 66))
  expect_equal(t$n_lost, c(0, 4, 5, 6)); expect_equal(t$n_added, c(0, 3, 3, 3))
  expect_equal(t$n_both, c(65, 62, 63, 65))
  expect_equal(t$c_over_alpha, c(68.36237, 64.60884, 63.72964, 60.02342), tolerance = 1e-6)
  expect_identical(t$lost[t$ab == 15], "13 × 3.65, 14 × 3.45, 15 × 3.30, 16 × 3.15, 17 × 3.00")
  expect_identical(t$added[t$ab == 25], "25 × 2.25, 26 × 2.20, 29 × 2.05")
  expect_equal(length(Reduce(intersect, lapply(c(10, 15, 25), function(b) s$pairs$key[s$pairs$ab == b]))), 63)
  expect_true(s$recalibrated)
  # A stale calibration (C/alpha held at its 10-Gy value) leaves the count at 25 Gy unchanged but moves
  # the DD differences: only the deltas and the anchor constant detect it.
  stale <- modifyList(refit_p, list(ab = 25, dd_mode = "fitted", alpha_dd = refit_p$alpha, g_dd = refit_p$g,
                                    c_over_alpha_dd = dd_setup(refit_p, default_anchor())$c_over_alpha))
  x <- v4_regimens(stale)$rows; ok <- s$pairs[s$pairs$ab == 25, ]
  expect_equal(nrow(x), nrow(ok))
  expect_gt(max(abs(x$d_dd - ok$d_dd[match(v4_pair_key(x$m, x$d, 0.05), ok$key)])), 3)
  expect_false(v4_ab_sensitivity(modifyList(refit_p, list(dd_mode = "fitted", alpha_dd = refit_p$alpha, g_dd = refit_p$g,
                                                          c_over_alpha_dd = 68.36237)))$recalibrated)
  expect_equal(nrow(v4_regimens(refit_p)$rows), 69)                  # the list itself is unchanged
  expect_equal(nrow(v4_regimens(fitted_p)$rows), 9)
}))

# --- X1: late scenarios --------------------------------------------------------------------------------

test_that("X1: the four late scenarios for 55 Gy in 20 against 70 Gy in 35, and their counts over the list", in_app({
  x <- late_scenarios(R55, STD, 3, 5)
  expect_equal(x$delta_eqd2, c(-6.75, -0.5263158, -0.66, 5.5636842), tolerance = 1e-7)
  expect_equal(x$allowance_eqd2[1:2], c(3, 5 * 0.85 / 2.85)); expect_true(all(is.na(x$allowance_eqd2[3:4])))
  expect_equal(x$allowance_eqd2[2], 1.49123, tolerance = 1e-5)
  g <- v4_regimens(refit_p)$rows
  n <- v4_late_scenario_counts(g)
  expect_equal(n$n_above_fixed, c(0, 10, 2, 38))
  expect_equal(n$n_above_allowance, c(0, 19, 2, 45))
  # classified before rounding: the two rows above +3 at alpha/beta 3 with the time term round to 3.0
  z <- late_scenario_eqd2(g$m, g$d, g$T, 3, .29) - late_scenario_eqd2(35, 2, 47, 3, .29)
  hit <- g[z > 3 + 1e-9, ]
  expect_equal(paste(hit$m, hit$d), c("28 2.35", "29 2.3"))
  expect_equal(round(z[z > 3 + 1e-9], 3), c(3.016, 3.022))
}))

test_that("X1: the time term is an exact hinge at day 21, applied to each arm in EQD2", {
  expect_equal(late_scenario_eqd2(13, 3.65, 17, 3, .29), late_scenario_eqd2(13, 3.65, 17, 3, 0))   # before onset: no term
  expect_equal(late_scenario_eqd2(13, 3.65, 17, 3, .29) - late_scenario_eqd2(35, 2, 47, 3, .29), 0.6485, tolerance = 1e-4)
  expect_equal(late_scenario_eqd2(10, 2, 21, 3, .29), 20)                                           # equality: still no term
  expect_equal(late_scenario_eqd2(10, 2, 22, 3, .29), 20 - .29)
  # a shorter course of the same dose scores HIGHER (less tolerance), never lower
  expect_gt(late_scenario_eqd2(34, 2, 40, 3, .29), late_scenario_eqd2(34, 2, 46, 3, .29))
  expect_equal(late_scenario_eqd2(34, 2, 40, 3, .29) - late_scenario_eqd2(34, 2, 46, 3, .29), 6 * .29)
  # a custom comparison replaces BOTH arms of the reference calculation
  expect_equal(late_scenarios(R55, R55, 3)$delta_eqd2, rep(0, 4))
})

# --- T4: conditional control -----------------------------------------------------------------------------

test_that("T4: the conditional control table, its margin illustration and its controls", in_app({
  regs <- data.frame(m = 20, d = 2.75, T = 26)
  td <- tumor_deltas(regs, STD, di, dd)
  x <- conditional_control(td, di$alpha, dd$alpha, 70, -5)
  expect_equal(nrow(x), 3)
  expect_equal(round(c(x$change_q10[1], x$change_median[1], x$change_q90[1]), 2), c(-5.69, -2.23, 1.10))
  expect_equal(round(c(x$change_q10[2], x$change_median[2], x$change_q90[2]), 2), c(-7.40, -3.71, -0.51))
  expect_equal(round(x$change_median[3], 2), -5.93)                  # a difference of exactly -5 Gy at 70%
  expect_equal(stats::median(exp(5 * di$alpha)), 1.248, tolerance = 5e-4)
  same <- conditional_control(tumor_deltas(data.frame(m = 35, d = 2, T = 47), STD, di, dd), di$alpha, dd$alpha, 40)
  expect_equal(c(same$change_q10, same$change_median, same$change_q90), rep(0, 6))
  up <- conditional_control(list(delta_di = matrix(5, 1, nrow(di)), delta_dd = matrix(5, 1, nrow(di))), di$alpha, dd$alpha, 70)
  expect_true(all(up$change_median > 0))                             # a higher BED raises control
  expect_error(conditional_control(td, di$alpha, dd$alpha, 0), "between 1% and 99%")
  expect_error(conditional_control(td, di$alpha, dd$alpha, 100), "between 1% and 99%")
  none <- conditional_control(list(delta_di = matrix(NA_real_, 1, 4), delta_dd = matrix(1, 1, 4)), rep(.02, 4), rep(.02, 4), 70)
  expect_true(is.na(none$change_median[1])); expect_equal(none$n_valid, c(0, 4))
}))

# --- X7: organ dose moments (research helpers; no status uses them) -----------------------------------------

test_that("X7: mean voxel BED needs the variance; summary statistics bound it but do not fix it", {
  mu <- 20; s2 <- 100                                                # two equal volumes at 10 and 30 Gy, 20 fractions
  z <- organ_mean_bed(mu, s2, 20, 3)
  expect_equal(c(z$bed, z$eqd2), c(28.33333, 17), tolerance = 1e-6)
  expect_equal(organ_mean_bed(mu, 0, 20, 3)$bed, 26.66667, tolerance = 1e-6)   # the uniform assumption is lower
  expect_equal(organ_mean_bed(70, 0, 35, 3)$eqd2, 70)               # constant dose in 2-Gy fractions
  d <- data.frame(dose = c(10, 30), volume = c(1, 1), lo = c(10, 30), hi = c(10, 30))
  expect_equal(dvh_means(d, 20, 3)$mean_bed, z$bed); expect_equal(dvh_means(d, 20, 3)$mean_eqd2, 17)
  expect_equal(organ_variance_bound(10, 20, 30), 100)
  expect_error(organ_variance_bound(10, 40, 30), "Inconsistent dose summary")
  # same minimum, mean, variance and maximum, but different distributions
  a <- c(0, 10, 40, 40, 60); b <- c(0, 20, 20, 50, 60)
  expect_equal(c(mean(a), mean((a - 30)^2)), c(mean(b), mean((b - 30)^2)))
  e <- function(x) x * (0.85 + x / 20) / 2.85
  expect_equal(c(mean(e(a)), mean(e(b))), rep(33.15789, 2), tolerance = 1e-6)
  expect_equal(c(mean(e(a)^8)^(1 / 8), mean(e(b)^8)^(1 / 8)), c(66.34016, 66.89502), tolerance = 1e-6)
})

test_that("X7: a transformed mean from a DVH is an interval, converted bin by bin before averaging", {
  d <- cumulative_to_differential(c(0, 40, 50), c(100, 1, 0))
  x <- dvh_means(d, 20, 3)
  expect_equal(c(x$mean_lo, x$mean_dose, x$mean_hi), c(0.4, 20.25, 40.1))
  expect_true(x$mean_eqd2_lo <= x$mean_eqd2 && x$mean_eqd2 <= x$mean_eqd2_hi)
  expect_true(x$mean_bed_lo <= x$mean_bed && x$mean_bed <= x$mean_bed_hi)
  expect_equal(x$mean_bed_lo, 0.01 * (40 + 40^2 / 60)); expect_equal(x$mean_bed_hi, 0.99 * (40 + 40^2 / 60) + 0.01 * (50 + 50^2 / 60))
  # Hoffmann and Nahum's inverse example (tumor Gy per fraction at equal effect), a check of the scaling algebra only
  solve_d <- function(b) (-1 + sqrt(1 + 4 * 66 * (1 + 2 / b) / (20 * b))) / (2 / b)
  expect_equal(vapply(c(3, 4.5, 5.6, 8.5), solve_d, 0), c(2.83013, 2.89903, 2.93760, 3.01034), tolerance = 1e-5)
  # a phase-wise course: the same total at a voxel gives a different sum of squares
  expect_equal(c(sum(c(5, 5)^2), sum(c(2, 8)^2)), c(50, 68))
})

# --- the new displays are live in the app ---------------------------------------------------------------------

test_that("in the app: the late scenario table and the two main-page sensitivity tables show the pinned values", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(early_model = "fowler", home_details = TRUE)))
    lt <- text_of(output$late_scenarios)
    for (v in c("-6.75", "-0.53", "-0.66", "+5.56")) expect_match(lt, v, fixed = TRUE)
    hs <- text_of(output$home_sensitivity)
    expect_match(hs, "13 × 3.65, 14 × 3.45, 15 × 3.30, 16 × 3.15, 17 × 3.00", fixed = TRUE)
    expect_match(hs, "63 of the 69 doses listed now stay listed at every value", fixed = TRUE)   # 4.8.1 wording
    for (v in c("0 of 69", "10 of 69", "19 of 69", "2 of 69", "38 of 69", "45 of 69")) expect_match(hs, v, fixed = TRUE)
    session$setInputs(home_details = FALSE)
    expect_false(grepl("13 × 3.65", text_of(output$home_sensitivity), fixed = TRUE))
  })
})

# --- wording that carries a scope statement ------------------------------------------------------------------

test_that("the main list states where its tumor evidence comes from, and the early BED what it is", {
  expect_match(MAIN_LIST_SCOPE, "Most tumor evidence here comes from radiotherapy without concurrent chemotherapy", fixed = TRUE)
  expect_match(TUMOR_EVIDENCE_NOTE, "Treatment interruptions and planned acceleration are different comparisons", fixed = TRUE)
  expect_match(EARLY_SCOPE_NOTE, "does not estimate the effect of an individual drug regimen", fixed = TRUE)
  # the caution above the main list uses the same sentence, and no longer says shortening "may gain less"
  src <- paste(readLines(file.path(app_abs, "app.R"), encoding = "UTF-8"), collapse = "\n")
  expect_match(src, 'TUMOR_EVIDENCE_NOTE, "HPV status, tumor volume', fixed = TRUE)
  expect_false(grepl("shortening treatment may gain less", src, fixed = TRUE))
  expect_identical(APP_VERSION, "4.8.1"); expect_identical(UNCERTAINTY_VERSION, "3.4"); expect_identical(OAR_VERSION, "3.4")   # 4.8.1
})
