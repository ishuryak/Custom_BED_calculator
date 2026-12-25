# Export and exact replay of the version 4 main list (review F08 of 2026-10-31).
# A Candidate ZIP records the Search page's settings (one ranked dose per number
# of fractions); it is not a record of the main list. This file writes the main
# analysis itself: every qualifying grid point at full precision, the
# per-fraction summary rows, the refit support with the draws it came from, and
# every input needed to recompute them. The biological equations are those of
# R/bed_models.R; only the display analysis gains a schema.
# Requires R/bed_models.R, R/uncertainty.R, R/export.R and R/v4_home.R.

MAIN_SCHEMA_VERSION <- "main-1"
MAIN_ANALYSIS_VERSION <- "1.0"   # v4_regimens + v4_refit_support + v4_summary, as in app 4.3.0
# From app 4.4.0 the three margins are user settings. They were already recorded (and hashed)
# in every main-1 export, so exports made with the fixed 5/5/5 replay unchanged.
MAIN_SUPPORT_VARIANT <- "primary"

# Fields that determine the result (hashed for the analysis ID). App version,
# code identity, export time and interface context (for example the Details
# toggle) are excluded.
MAIN_SCIENTIFIC_FIELDS <- c("schema_version", "main_version", "equation_version", "selection_version",
                            "analysis", "hinge", "clocks", "params", "dd", "anchor", "standard", "margins",
                            "grid", "calendar", "rule", "support", "data_domain", "trial_arms", "early")

# Draws used for refit support: list(di, dd) from load_draws(), or NULL.
main_support_block <- function(draws, margin = V4_MARGINS$tumor, threshold = V4_SUPPORT_MIN) {
  if (is.null(draws))
    return(list(status = "unavailable", reason = "the refit draws could not be read when the list was computed"))
  list(status = "available", variant = MAIN_SUPPORT_VARIANT,
       files = list(di = list(file = attr(draws$di, "file"), sha256 = attr(draws$di, "sha256")),
                    dd = list(file = attr(draws$dd, "file"), sha256 = attr(draws$dd, "sha256"))),
       n_rows = nrow(draws$di),
       pairing = "row k of the DI draws paired with row k of the conditional calibrated-DD draws; every row weighted equally",
       event = sprintf("tumor BED change >= -%g under DI or DD, each draw at its own alpha/beta", margin),
       margin = margin, flag_below = threshold, engine = "v4_refit_support",
       meaning = "share of refit draws; not a probability of tumor control, safety or non-inferiority")
}

# The scenario of the main list for the current settings. draws: as above.
main_scenario <- function(p, anchor, draws, data_domain = tumor_data_support(), context = list(),
                          code = NULL, code_root = ".", margins = V4_MARGINS) {
  pp <- lapply(setNames(PARAM_NAMES, PARAM_NAMES), function(n) if (is.null(p[[n]]) && n == "g") 0 else p[[n]])
  cal <- dd_setup(p, anchor)
  sc <- list(
    schema_version = MAIN_SCHEMA_VERSION, main_version = MAIN_ANALYSIS_VERSION,
    app_version = APP_VERSION, equation_version = EQUATION_VERSION, selection_version = SELECTION_VERSION,
    analysis = "main",
    hinge = list(type = "softplus", k_per_day = SMOOTH_K),
    clocks = list(input = "inclusive calendar days, first to last treatment day",
                  tumor = "inclusive", acute = if (is.null(p$clock_e)) "elapsed" else p$clock_e),
    params = pp, dd = dd_block(p),
    anchor = anchor[c("m", "d", "T")],
    calibration = list(status = cal$status,
                       c_over_alpha = if (is.finite(cal$c_over_alpha)) cal$c_over_alpha else NULL,
                       onset_anchor = if (is.finite(cal$onset_ref)) cal$onset_ref else NULL),
    standard = V4_STANDARD, margins = margins,
    grid = list(m_range = V4_GRID$m_range, d_step = V4_GRID$d_step, d_max = V4_GRID$d_max, min_days_saved = 1),
    calendar = list(fx_per_week = 5, start_weekday = 1),
    rule = "listed when tumor (DI or DD), early and late conditions all hold against the standard",
    support = main_support_block(draws, margin = margins$tumor),
    data_domain = list(file = data_domain$file, d_max = data_domain$d_max,
                       n_arms = data_domain$n_arms, n_studies = data_domain$n_studies),
    trial_arms = V4_TRIAL_ARMS)
  if (!is.null(early_block(p))) sc$early <- early_block(p)
  now <- code_identity(code_root)
  if (is.null(code)) code <- now
  code$changed_since_load <- !identical(code$files, now$files)
  sc$code <- code
  sc$context <- context
  sc$tumor_data_range <- tumor_range_record(data_domain)   # descriptive, outside the ID: all four bounds
  sc
}

main_id <- function(sc) {
  x <- sc[intersect(MAIN_SCIENTIFIC_FIELDS, names(sc))]
  js <- enc2utf8(as.character(scenario_json(canonicalize(x), pretty = FALSE)))
  substr(digest::digest(js, algo = "sha256", serialize = FALSE), 1, 12)
}

# The main list for given inputs: every qualifying point (with support when
# draws are given) and the summary rows.
# data: tumor_data_support(), or (earlier callers) the largest dose per fraction alone.
main_compute <- function(p, anchor, draws, data, margins = V4_MARGINS) {
  sup <- if (is.list(data)) data else list(d_min = -Inf, d_max = data, T_min = -Inf, T_max = Inf)
  h <- v4_regimens(p, anchor, margins = margins)
  pts <- h$rows
  if (is.list(data)) {      # each point's own flags, two-sided, against the standard as comparison (audit item 6.1)
    fl <- tumor_range_flags(pts$d, pts$T, h$standard, sup)
    for (k in names(fl)) pts[[k]] <- fl[[k]]
  }
  if (!is.null(draws) && nrow(pts) > 0) pts$support <- v4_refit_support(pts, draws$di, draws$dd, margin = margins$tumor)
  hy <- comparator_presets()$hypno_test
  hypno_early <- compute_all(hy$m, hy$d, hy$T, p, anchor, regimen_calendar(hy))$bed_early
  # The two sensitivity tables of the Details view, at full precision, so a file holds them and a replay
  # recomputes them (audit of 2026-12-24, item 6.3): they used to exist on the page only.
  sens <- if (is.list(data)) list(
    tumor_ab = tryCatch({ t <- v4_ab_sensitivity(p, anchor, margins = margins)$table; t$base <- t$ab == p$ab; t }, error = function(e) NULL),
    late = if (nrow(pts) > 0) v4_late_scenario_counts(pts, ab_l = p$ab_l, margins = margins))
  list(points = pts, sensitivity = sens,
       summary = if (is.list(data)) v4_summary(pts, hypno_early = hypno_early, data_support = sup) else
         v4_summary(pts, hypno_early = hypno_early, data_d_max = data),
       reason = h$reason)
}

main_readme <- function(sc, id) {
  c(sprintf("HNSCC BED calculator %s, main list (analysis %s %s), ID %s", sc$app_version,
            sc$schema_version, sc$main_version, id),
    sprintf("Standard: %g x %g Gy in %g days. DD: %s, anchor %g x %g Gy in %g days.", sc$standard$m, sc$standard$d,
            sc$standard$T, sc$dd$mode, sc$anchor$m, sc$anchor$d, sc$anchor$T),
    sprintf("Listed when tumor BED >= standard - %g under DI or DD, early BED <= standard + %g, late BED <= standard + %g;",
            sc$margins$tumor, sc$margins$early, sc$margins$late),
    sprintf("  %g-%g fractions, 5 a week from a Monday, doses above 2 Gy in %g Gy steps up to %g Gy.",
            min(sc$grid$m_range), max(sc$grid$m_range), sc$grid$d_step, sc$grid$d_max),
    MAIN_LIST_SCOPE,
    "",
    "points.csv: every qualifying (fractions, dose) point at full precision: absolute BEDs (bed_*), changes",
    "  from the standard (d_*; NA where a model is not usable), qual_di / qual_dd, and support (share of the",
    "  refit draws meeting the tumor condition under either model; absent when the draws were unavailable).",
    "  outside_dose / outside_time: the dose per fraction or overall time is outside the observed range of the tumor",
    "  data (bounds in scenario.json, tumor_data_range); ref_outside_*: the same for the standard; outside_observed_range:",
    "  any of the four. Inside both ranges does not mean that the combination of dose and time was observed.",
    "summary.csv: the rows of the main page (one per number of fractions), with the ranges as displayed.",
    "  Ranges are the lowest and highest values over the doses kept, not uncertainty intervals.",
    "scenario.json: every input, the DD calibration, the draws files used for support (SHA-256), versions.",
    if (identical(sc$support$status, "available")) "Refit support: computed from the draws named in scenario.json." else
      paste("Refit support: NOT AVAILABLE in this export:", sc$support$reason),
    "",
    RERUN_SOURCE_LINES,
    "  sc <- jsonlite::fromJSON('scenario.json', simplifyVector = TRUE); r <- main_rerun(sc)",
    "  r$points and r$summary match points.csv and summary.csv. Refused if a version, input or draws file differs.",
    "sensitivity_tumor_ab.csv and sensitivity_late.csv: the two tables of the Details view at full precision (settings in",
    "  scenario.json, sensitivity). r$sensitivity$tumor_ab and r$sensitivity$late recompute them. They are stress tests of",
    "  the model assumptions, not estimates, and they change no listed dose.",
    "",
    "Model outputs for trial design and hypothesis generation, not treatment recommendations.")
}

# Write the ZIP. r: main_compute() of exactly the inputs in sc.
write_main_zip <- function(file, sc, r) {
  id <- main_id(sc)
  sc$analysis_id <- id
  sc$result <- list(points = nrow(r$points), rows = nrow(r$summary), empty_reason = r$reason)
  sc$exported_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  dir <- tempfile("bed_main_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  utils::write.csv(r$points, file.path(dir, "points.csv"), row.names = FALSE, na = "NA")
  utils::write.csv(r$summary, file.path(dir, "summary.csv"), row.names = FALSE, na = "NA")
  files <- c("points.csv", "summary.csv", "scenario.json", "README.txt")
  for (k in names(r$sensitivity)) if (!is.null(r$sensitivity[[k]])) {
    f <- sprintf("sensitivity_%s.csv", k)
    utils::write.csv(r$sensitivity[[k]], file.path(dir, f), row.names = FALSE, na = "NA")
    files <- c(files, f)
  }
  sc$sensitivity <- list(version = "1", tumor_ab_values = V4_TUMOR_AB_SCENARIOS, late_low_ab = LATE_SCENARIO_LOW_AB,
                         late_time_term_gy_eqd2_per_day = LATE_SCENARIO_K, late_fixed_difference_gy_eqd2 = 3,
                         rule = "each tumor alpha/beta: the list rebuilt with only that value changed; late rows: the listed doses restated, classified before rounding",
                         files = as.list(setdiff(files, c("points.csv", "summary.csv", "scenario.json", "README.txt"))))
  writeLines(enc2utf8(as.character(scenario_json(sc))), file.path(dir, "scenario.json"), useBytes = TRUE)
  writeLines(main_readme(sc, id), file.path(dir, "README.txt"))
  zip::zip(file, files = files, root = dir)
  invisible(id)
}

# Strict validation of a main scenario read back with jsonlite::fromJSON().
# Returns the inputs to recompute. Refuses another version, a changed fixed
# rule, a different trial-data domain, or support draws that are not the ones
# recorded.
# exact = TRUE (a saved file): the exported analysis ID is required and must match the
# contents. exact = FALSE (main_recompute): inputs edited on purpose, no ID check.
validate_main_scenario <- function(sc, draws_loader = function() list(di = load_draws("di"), dd = load_draws("dd")),
                                   data_domain = tumor_data_support(), exact = TRUE) {
  same <- function(a, b) isTRUE(all.equal(unlist(a), unlist(b), check.attributes = FALSE, tolerance = 1e-12))
  for (k in c("schema_version", "main_version", "equation_version", "selection_version")) {
    cur <- list(schema_version = MAIN_SCHEMA_VERSION, main_version = MAIN_ANALYSIS_VERSION,
                equation_version = EQUATION_VERSION, selection_version = SELECTION_VERSION)[[k]]
    if (!identical(as.character(sc[[k]]), cur))
      replay_fail(k, " '", paste(sc[[k]], collapse = ","), "' is not this calculator's (", cur, ").")
  }
  if (!identical(sc$analysis, "main")) replay_fail("this is not a main-list export.")
  # The ID hashes the scientific fields, so an edited scenario (for example limits changed
  # by hand) no longer matches it and would not reproduce the exported files (version 4.4.0).
  # Exact replay of a saved file needs the ID: without this, deleting the ID let an edited file
  # recompute something else under the name of a replay (review 6.3, 2026-11-09).
  if (exact && (is.null(sc$analysis_id) || length(sc$analysis_id) != 1 || !nzchar(as.character(sc$analysis_id))))
    replay_fail("it has no analysis ID, so it cannot be checked against its contents. Exact replay needs the file",
                " as exported. To recompute with edited inputs on purpose, use main_recompute().")
  if (exact && !identical(as.character(sc$analysis_id), main_id(sc)))
    replay_fail("its analysis ID (", sc$analysis_id, ") does not match its contents (", main_id(sc),
                "), so the file was edited after export.")
  mg <- tryCatch(v4_check_margins(sc$margins$tumor, sc$margins$early, sc$margins$late),
                 error = function(e) replay_fail("its margins are not valid: ", conditionMessage(e)))
  if (!same(sc$standard, V4_STANDARD) ||
      !same(sc$grid[c("m_range", "d_step", "d_max")], V4_GRID[c("m_range", "d_step", "d_max")]) ||
      !same(sc$grid$min_days_saved, 1) || !same(sc$calendar, list(fx_per_week = 5, start_weekday = 1)))
    replay_fail("its fixed main-list rules (standard, grid or calendar) differ from this calculator's.")
  if (!same(sc$data_domain$d_max, data_domain$d_max) || !identical(sc$data_domain$file, data_domain$file))
    replay_fail("its trial-data domain (", sc$data_domain$file, ", largest dose ", sc$data_domain$d_max,
                " Gy) differs from this calculator's, so the notes could differ.")
  # Shared input checks (hinge, clocks, parameters, DD block, anchor, calibration).
  sc2 <- sc; sc2$comparison <- sc$standard
  sc2$search <- list(criterion = "either", rank_by = "best", m_range = V4_GRID$m_range, d_step = V4_GRID$d_step,
                     d_max = V4_GRID$d_max, tol_early = mg$early, tol_late = mg$late,
                     min_gain = -mg$tumor, min_days_saved = 1, fenwick = FALSE)
  v <- check_inputs(sc2)
  st <- check_choice(sc$support$status, "support status", c("available", "unavailable"))
  draws <- NULL
  if (st == "available") {
    draws <- tryCatch(draws_loader(), error = function(e) replay_fail("the refit draws cannot be read: ", conditionMessage(e)))
    for (m in c("di", "dd"))
      if (!identical(as.character(sc$support$files[[m]]$sha256), attr(draws[[m]], "sha256")))
        replay_fail("its ", m, " support draws (SHA-256 ", sc$support$files[[m]]$sha256,
                    ") are not the draws of this calculator, so the support could differ.")
    if (!same(sc$support$margin, mg$tumor) || !same(sc$support$flag_below, V4_SUPPORT_MIN))
      replay_fail("its support margin differs from its tumor margin, or its flag threshold from this calculator's.")
  }
  list(p = v$p, anchor = v$anchor, draws = draws, margins = mg)
}

# Exact rerun of a main export: the same points, summary and support.
main_rerun <- function(sc, ...) {
  v <- validate_main_scenario(sc, ..., exact = TRUE)
  main_compute(v$p, v$anchor, v$draws, main_data(sc), margins = v$margins)
}
# The data range a main file is replayed with: the installed data's (validate_main_scenario() has checked
# that it is the file's data). A file of 4.8.1 on records all four bounds; they must be the installed ones.
main_data <- function(sc, data_domain = tumor_data_support()) {
  rec <- sc$tumor_data_range
  # A file of 4.8.0 or earlier has no such record: it is replayed with the rule it was written under (the
  # upper dose bound alone), so its points and summary come back with the columns the file holds.
  if (is.null(rec)) return(sc$data_domain$d_max)
  if (!isTRUE(all.equal(c(unlist(rec$dose_per_fraction_gy), unlist(rec$overall_time_days)),
                                         c(data_domain$d_min, data_domain$d_max, data_domain$T_min, data_domain$T_max), tolerance = 1e-12)))
    replay_fail("its recorded dose and time range of the tumor data differs from this calculator's, so the notes could differ.")
  data_domain
}

# Intentional recomputation of a main scenario whose inputs were edited (not a replay).
# The same input checks apply. The result is a new analysis, identified by the ID of the
# edited contents (attribute "analysis_id").
main_recompute <- function(sc, ...) {
  sc$analysis_id <- NULL
  v <- validate_main_scenario(sc, ..., exact = FALSE)
  r <- main_compute(v$p, v$anchor, v$draws, main_data(sc), margins = v$margins)
  attr(r, "analysis_id") <- main_id(sc)
  r
}
