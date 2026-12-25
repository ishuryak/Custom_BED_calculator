# Export of a complete, rerunnable analysis (scenario schema 3, app 3.0).
# One ZIP download holds:
#   results.csv          the listed regimens (one per number of fractions), full precision
#   all_qualifying.csv   every grid regimen that met all criteria
#   scenario_detail.csv  agreement only: every listed regimen under every sensitivity scenario
#   scenario.json        every input, the calibration, versions, code identity and an ID
#   README.txt           what the files are and how to rerun them
# Requires R/bed_models.R to be sourced first.

SCHEMA_VERSION <- "3"
# Files that this engine replays exactly: schema 3 of this version, and
# schema 2 of versions 2.6-2.7 (selection 2.6, equations 2.2), whose
# calibrated-DD equations version 3.0 computes unchanged.
REPLAYABLE <- list(c(schema = "3", selection = "2.6", equation = "3.0"),
                   c(schema = "2", selection = "2.6", equation = "2.2"))
# Exact replay needs the engine that wrote the file. This calculator keeps
# only its own engine, so rerun_scenario() replays files of the current
# schema, equation and selection versions and refuses others.
# migrate_scenario() turns an older file (schema 1 of versions 2.1-2.4, or
# schema 2 of version 2.5) into a new scenario under the current rules,
# recording where it came from; its results may differ from the original.
MIGRATABLE_SCHEMAS <- c("1", "2", "3")
MIGRATABLE_SELECTION <- c("2.5", "2.6")   # schema 1 files carry none
# Practical bound on the search grid of a replayed file (rows evaluated).
MAX_GRID_ROWS <- 200000

# Number of raw candidate regimens a search grid holds (before the days-saved filter), shared by
# both replay checks (review 2026-10-26). The uncertainty search evaluates every draw per
# regimen, so its replay is bounded at UNC_MAX_GRID_ROWS, just above the largest grid the app can
# request: a comparison of up to 100 fractions lets the slider span 1-99 fractions, and doses run
# from 0.15 Gy (comparison 0.1 Gy) to 30 Gy in 0.05 Gy steps, 99 x 598 = 59,202 regimens.
UNC_MAX_GRID_ROWS <- 60000
grid_size <- function(ref_d, m_range, d_step, d_max) {
  d_start <- ceiling((ref_d + 1e-9) / d_step) * d_step
  n_d <- if (d_start > d_max + 1e-9) 0 else floor((d_max + 1e-9 - d_start) / d_step) + 1
  n_d * length(m_range)
}
PARAM_NAMES <- c("alpha", "ab", "lambda_di", "lambda_dd", "Tk", "g",
                 "ab_e", "alpha_e", "lambda_e", "Tk_e", "ab_l")

# SHA-256 of the source files that compute the results, plus the R and
# package versions. Provenance only: it is not part of the scenario ID.
# The bytes are read with readBin(): digest(file = ...) first calls
# file.access(), which on some Windows and OneDrive setups reports a readable
# file as unreadable. The SHA-256 is the same either way.
# Version 3 hashes every R file, the app, the About page and the data and
# draws files, so a new module cannot be invisible to the record (plan E).
code_identity_files <- function(root = ".") {
  f <- c(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = FALSE),
         list.files(file.path(root, "data"), pattern = "\\.(csv|json)$", full.names = FALSE),
         list.files(file.path(root, "draws"), pattern = "\\.(csv|json)$", full.names = FALSE))
  dirs <- c(rep("R", length(list.files(file.path(root, "R"), pattern = "\\.R$"))),
            rep("data", length(list.files(file.path(root, "data"), pattern = "\\.(csv|json)$"))),
            rep("draws", length(list.files(file.path(root, "draws"), pattern = "\\.(csv|json)$"))))
  c(file.path(dirs, f), "app.R", "about.md")
}
code_identity <- function(root = ".") {
  files <- code_identity_files(root)
  sha <- vapply(files, function(f) {
    path <- file.path(root, f)
    if (!file.exists(path)) return(NA_character_)
    bytes <- readBin(path, "raw", n = file.size(path))
    digest::digest(bytes, algo = "sha256", serialize = FALSE)
  }, character(1))
  pk <- c("shiny", "jsonlite", "zip", "digest")
  list(files = as.list(sha), r_version = R.version.string,
       packages = as.list(vapply(pk, function(x) tryCatch(as.character(utils::packageVersion(x)),
                                                          error = function(e) NA_character_), character(1))))
}

# Scientific content of an analysis. analysis: "candidate" (the candidate
# search) or "agreement" (the two-model agreement). `search` holds the
# suggest_regimens() arguments; `agreement` holds margin and ab_values;
# `context` holds interface choices that do not change the result. `code` is
# the code_identity() taken when the app loaded its R code; if the files on
# disk have changed since, code$changed_since_load is TRUE.
build_scenario <- function(p, ref, anchor, search, context, analysis = "candidate",
                           agreement = NULL, anchor_mode = "fixed", code_root = ".", code = NULL) {
  cal <- dd_setup(p, anchor)
  pp <- lapply(setNames(PARAM_NAMES, PARAM_NAMES), function(n) {
    v <- p[[n]]
    if (is.null(v) && n == "g") 0 else v
  })
  sc <- list(
    schema_version = SCHEMA_VERSION,
    app_version = APP_VERSION,
    equation_version = EQUATION_VERSION,
    selection_version = SELECTION_VERSION,
    analysis = analysis,
    hinge = list(type = "softplus", k_per_day = SMOOTH_K),
    clocks = list(input = "inclusive calendar days, first to last treatment day",
                  tumor = "inclusive", acute = if (is.null(p$clock_e)) "elapsed" else p$clock_e),
    params = pp,
    dd = dd_block(p),
    comparison = ref[c("m", "d", "T")],
    anchor = c(anchor[c("m", "d", "T")], list(mode = anchor_mode)),
    calibration = list(status = cal$status,
                       c_over_alpha = if (is.finite(cal$c_over_alpha)) cal$c_over_alpha else NULL,
                       onset_anchor = if (is.finite(cal$onset_ref)) cal$onset_ref else NULL),
    search = search)
  if (!is.null(early_block(p))) sc$early <- early_block(p, comparison = ref)
  if (analysis == "agreement") {
    abv <- if (is.null(agreement$ab_values)) SCENARIO_AB_VALUES else agreement$ab_values
    sc$agreement <- list(
      margin = agreement$margin, ab_values = abv,
      margin_meaning = "tumor BED change (Gy) at each scenario's own tumor alpha/beta",
      margin_eqd2 = as.list(setNames(agreement$margin / (1 + 2 / abv), paste0("ab_", abv))),
      selection = "one dose per fraction per number of fractions, chosen with the current parameters by the smaller of the two changes; scenarios evaluated afterwards")
    sc$scenario_set_version <- SCENARIO_SET_VERSION
    sc$scenario_set <- scenario_set(p, abv)
  }
  now <- code_identity(code_root)
  if (is.null(code)) code <- now
  code$changed_since_load <- !identical(code$files, now$files)
  sc$code <- code
  sc$context <- context
  # Descriptive, outside the ID, like the context. Absent when the tumor data cannot be read here.
  rng <- if (exists("tumor_range_record", mode = "function")) tryCatch(tumor_range_record(), error = function(e) NULL)
  if (!is.null(rng)) sc$tumor_data_range <- rng
  sc
}

# Research mode for early toxicity (version 4.6): the block that identifies the fitted model, or
# NULL in Fowler mode (so Fowler-mode files and their IDs are exactly as before).
cal_record <- function(cal) list(fx_per_week = cal$fx_per_week, start_weekday = cal$start_weekday,
                                 skip_days = as.list(if (is.null(cal$skip_days)) integer() else cal$skip_days))
cal_parse <- function(cc, what) {
  if (!is.list(cc)) replay_fail("the ", what, " calendar is missing.")
  fpw <- check_num(cc$fx_per_week, paste(what, "calendar fx_per_week"), 5, 6, TRUE)
  list(fx_per_week = fpw, start_weekday = check_num(cc$start_weekday, paste(what, "calendar start_weekday"), 1, fpw, TRUE),
       skip_days = check_skip_days(unlist(cc$skip_days)))
}

early_block <- function(p, regimen = NULL, comparison = NULL) {
  if (!early_is_relative(p)) return(NULL)
  cal <- if (is.null(p$calendar_e)) default_calendar() else p$calendar_e
  eb <- list(model = "fitted", model_id = p$early_model_id, ab_e = p$ab_e, r_e = p$r_e, Tk_e = p$Tk_e, h_e = p$h_e,
       draws_sha256 = p$early_draws_sha256, package_sha256 = p$early_package_sha256,
       evaluator = EARLY_FIT_EVALUATOR,
       row_order = "joint posterior rows in file order; row k of the early draws is used with simulation k",
       calendar = list(fx_per_week = cal$fx_per_week, start_weekday = cal$start_weekday,
                       skip_days = as.list(cal$skip_days)),
       formula = "E = D + Q/ab - r * max(0, T_elapsed - Tk), incomplete repair (half-time h_e hours), exact hinge",
       meaning = "research scenario: trial-count fit of grade >= 3 acute mucositis; Fowler 2003 is the default",
       schedule_semantics = "each regimen's repair term uses its own calendar's treatment days (version 4.6 review R3)")
  if (!is.null(regimen)) eb$regimen_calendar <- cal_record(regimen_calendar(regimen))
  if (!is.null(comparison)) eb$comparison_calendar <- cal_record(regimen_calendar(comparison))
  eb
}

# The regimen and comparison calendars recorded in an early block (NULL when not recorded).
early_calendars <- function(eb) list(
  regimen = if (is.null(eb$regimen_calendar)) NULL else cal_parse(eb$regimen_calendar, "regimen"),
  comparison = if (is.null(eb$comparison_calendar)) NULL else cal_parse(eb$comparison_calendar, "comparison"))

# Earlier package manifests that describe the SAME draws and differ only in descriptive metadata,
# each mapped to the draws sha256 it was issued with. 4.6.2 (review B03) corrected HYPNO's population
# and assessment text, which changed the trial-table hash inside the manifest and nothing else.
EARLY_FIT_EQUIVALENT_PACKAGES <- c(
  e80ecc45015651cf975d6ae7da43d26080ca7d48df539ecccdca93b4fa1a4355 =
    "a6fde4626c88a1872a84408d66e78ddd1460cdabb98734d06427ce186f07b4fd")

# Apply a recorded early block to replayed parameters: only the installed fitted model with the same
# identity and point values can reproduce it.
apply_early_block <- function(p, eb, fit = load_early_fit()) {
  if (is.null(eb)) return(p)
  check_choice(eb$model, "early model", "fitted")
  if (!isTRUE(fit$ok)) replay_fail("it used the fitted early-toxicity model, which is not available here: ", fit$reason, ".")
  if (!identical(as.character(eb$model_id), fit$model_id))
    replay_fail("it used fitted early-toxicity model ", eb$model_id, ", not this calculator's ", fit$model_id, ".")
  for (k in c("ab_e", "r_e", "Tk_e", "h_e"))
    if (!same_num(eb[[k]], fit$point[[k]])) replay_fail("its fitted early-toxicity value ", k, " differs from the installed model.")
  pkg_ok <- identical(as.character(eb$package_sha256), fit$package_sha256) ||
    (length(eb$package_sha256) == 1L && as.character(eb$package_sha256) %in% names(EARLY_FIT_EQUIVALENT_PACKAGES) &&
     identical(EARLY_FIT_EQUIVALENT_PACKAGES[[as.character(eb$package_sha256)]], fit$draws_sha256))
  if (!identical(as.character(eb$draws_sha256), fit$draws_sha256) || !pkg_ok)
    replay_fail("its early-toxicity posterior (draws or package SHA-256) is not the installed one, so exact replay is impossible.")
  if (!identical(as.character(eb$evaluator), EARLY_FIT_EVALUATOR)) replay_fail("it used an unsupported early-toxicity evaluator.")
  fitted_early_params(p, fit, calendar = cal_parse(eb$calendar, "candidate"))
}

# The DD model's settings: calibrated (default) or fitted with its own values.
dd_block <- function(p) {
  if (!identical(p$dd_mode, "fitted")) return(list(mode = "calibrated"))
  list(mode = "fitted", alpha_dd = p$alpha_dd, c_over_alpha_dd = p$c_over_alpha_dd,
       g_dd = if (is.null(p$g_dd)) p$g else p$g_dd)
}

# Canonical form for the ID: names of every named list sorted recursively,
# unnamed lists and vectors kept in order, data frames as lists of rows.
canonicalize <- function(x) {
  if (is.data.frame(x)) x <- lapply(seq_len(nrow(x)), function(i) as.list(x[i, , drop = FALSE]))
  if (is.list(x)) {
    if (!is.null(names(x)) && all(names(x) != "")) {
      x <- x[order(names(x), method = "radix")]
    }
    return(lapply(x, canonicalize))
  }
  x
}

# JSON (full precision, NULL kept as null).
scenario_json <- function(sc, pretty = TRUE) {
  jsonlite::toJSON(sc, auto_unbox = TRUE, digits = NA, null = "null", pretty = pretty)
}

# Deterministic ID from the fields that determine the result: versions,
# hinge, clocks, parameters, comparison, anchor, search, agreement and
# scenario set. App version, calibration (derived), code identity and
# interface context are excluded. SHA-256 of canonical UTF-8 JSON.
SCIENTIFIC_FIELDS <- c("schema_version", "equation_version", "selection_version", "analysis",
                       "hinge", "clocks", "params", "dd", "comparison", "anchor", "search",
                       "agreement", "scenario_set_version", "scenario_set", "early")
scenario_id <- function(sc) {
  x <- sc[intersect(SCIENTIFIC_FIELDS, names(sc))]
  js <- enc2utf8(as.character(scenario_json(canonicalize(x), pretty = FALSE)))
  substr(digest::digest(js, algo = "sha256", serialize = FALSE), 1, 12)
}

# --- strict replay -----------------------------------------------------------

# A saved file is replayed only if its recorded ID is the ID of its contents (audit of 2026-12-24, item
# 5.4). Without this, a file whose candidate week, threshold or displayed criterion had been edited was
# recomputed under the original ID. The ID is a short content hash: it detects a changed file, not who
# changed it. Reading a file with jsonlite turns an array of one value into a single value, so the one
# array-typed field the writer emits (skip_days) is restored before the ID is recomputed; without that an
# untouched file with one skipped day would be refused.
id_normal <- function(x) {
  if (!is.list(x) || is.data.frame(x)) return(x)
  for (k in seq_along(x)) {
    if (identical(names(x)[k], "skip_days")) x[[k]] <- as.list(unlist(x[[k]])) else
      if (!is.null(x[[k]])) x[[k]] <- id_normal(x[[k]])
  }
  x
}
# from_file: the object came from an exported file (it has an export time), so it must have an ID.
check_recorded_id <- function(sc, id_fun, exact = TRUE, from_file = !is.null(sc$exported_at)) {
  if (!exact) return(invisible(NULL))
  rec <- sc$scenario_id
  how <- paste(" To run changed settings on purpose, as a new analysis with its own ID, call the rerun function with exact = FALSE;",
               "its result is then not a replay of the exported one.")
  if (is.null(rec) || length(rec) != 1 || !nzchar(as.character(rec))) {
    if (from_file) replay_fail("it has no scenario ID, so it cannot be checked against its contents. Exact replay needs the file as exported.", how)
    return(invisible(NULL))
  }
  now <- id_fun(id_normal(sc))
  if (!identical(as.character(rec), now))
    replay_fail("its recorded ID (", rec, ") is not the ID of its contents (", now, "), so a field that determines the result was changed after export.", how)
  invisible(now)
}

replay_fail <- function(...) stop("Cannot rerun this scenario: ", ..., call. = FALSE)

check_num <- function(x, name, lo = -Inf, hi = Inf, integer = FALSE) {
  if (is.null(x) || length(x) != 1 || !is.numeric(x) || !is.finite(x))
    replay_fail(name, " must be one finite number.")
  if (x < lo || x > hi) replay_fail(name, " must be between ", lo, " and ", hi, ".")
  if (integer && x != round(x)) replay_fail(name, " must be a whole number.")
  x
}

check_regimen <- function(r, what) {
  if (!is.list(r)) replay_fail(what, " is missing.")
  list(m = check_num(r$m, paste(what, "m"), 1, 100, TRUE), d = check_num(r$d, paste(what, "d"), 0.01, 30),
       T = check_num(r$T, paste(what, "T"), 1, 1000))
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) replay_fail(name, " must be true or false.")
  x
}
check_choice <- function(x, name, choices) {
  if (!is.character(x) || length(x) != 1 || !x %in% choices)
    replay_fail(name, " must be one of: ", paste(choices, collapse = ", "), ".")
  x
}
same_num <- function(a, b, tol = 1e-8) length(a) == 1 && is.numeric(a) && isTRUE(abs(a - b) <= tol * max(1, abs(b)))

# Checks shared by replay and migration: hinge, clocks, parameters, regimens,
# calibration and search settings. Returns the inputs to recompute.
check_inputs <- function(sc) {
  if (!identical(sc$hinge$type, "softplus") || !isTRUE(all.equal(as.numeric(sc$hinge$k_per_day), SMOOTH_K)))
    replay_fail("hinge (", sc$hinge$type, ", k ", sc$hinge$k_per_day, ") is not the softplus hinge with k = ",
                SMOOTH_K, " that this calculator computes.")
  if (!identical(sc$clocks$tumor, "inclusive")) replay_fail("tumor clock must be 'inclusive'.")
  if (!isTRUE(sc$clocks$acute %in% c("elapsed", "inclusive")) || length(sc$clocks$acute) != 1)
    replay_fail("acute clock must be 'elapsed' or 'inclusive'.")

  pr <- sc$params
  if (!is.list(pr)) replay_fail("params are missing.")
  lim <- list(alpha = c(1e-6, 10), ab = c(0.01, 1000), lambda_di = c(0, 10), lambda_dd = c(0, 10),
              Tk = c(0, 1000), g = c(0, 1), ab_e = c(0.01, 1000), alpha_e = c(1e-6, 10),
              lambda_e = c(0, 100), Tk_e = c(0, 1000), ab_l = c(0.01, 1000))
  p <- lapply(PARAM_NAMES, function(n) check_num(pr[[n]], n, lim[[n]][1], lim[[n]][2]))
  names(p) <- PARAM_NAMES
  p$clock_e <- sc$clocks$acute
  p <- apply_early_block(p, sc$early)
  ddb <- sc$dd
  if (!is.null(ddb)) {
    mode <- check_choice(ddb$mode, "dd mode", c("calibrated", "fitted"))
    if (mode == "fitted") {
      p$dd_mode <- "fitted"
      p$alpha_dd <- check_num(ddb$alpha_dd, "alpha_dd", 1e-6, 10)
      p$c_over_alpha_dd <- check_num(ddb$c_over_alpha_dd, "c_over_alpha_dd", 1e-6, 1e6)
      p$g_dd <- check_num(ddb$g_dd, "g_dd", 0, 1)
    }
  }

  ref <- check_regimen(sc$comparison, "comparison")
  if (!is.null(sc$early)) ref$calendar <- early_calendars(sc$early)$comparison
  anchor <- check_regimen(sc$anchor, "anchor")

  # Every saved calibration field must describe the inputs.
  cal <- dd_setup(p, anchor)
  saved <- sc$calibration
  if (!is.null(saved)) {
    if (!identical(saved$status, cal$status))
      replay_fail("saved calibration status '", saved$status, "' differs from the recomputed '", cal$status, "'.")
    if (is.finite(cal$c_over_alpha) && !same_num(saved$c_over_alpha, cal$c_over_alpha))
      replay_fail("saved calibration C/alpha does not match the one recomputed from the inputs.")
    if (is.finite(cal$onset_ref) && !is.null(saved$onset_anchor) && !same_num(saved$onset_anchor, cal$onset_ref))
      replay_fail("saved calibration onset_anchor does not match the one recomputed from the inputs.")
  }

  s <- sc$search
  if (!is.list(s)) replay_fail("search settings are missing.")
  criterion <- check_choice(s$criterion, "criterion", c("either", "both", "di", "dd"))
  rank_by <- check_choice(s$rank_by, "rank_by", c("best", "worst", "di", "dd"))
  mr <- s$m_range
  if (!is.numeric(mr) || length(mr) < 1 || length(mr) > 100 || any(!is.finite(mr)) || any(mr < 1) ||
      any(mr > 100) || any(mr != round(mr)) || anyDuplicated(mr))
    replay_fail("m_range must be 1 to 100 distinct whole numbers between 1 and 100.")
  opt <- function(x, name) if (is.null(x) || length(x) == 0) NULL else check_num(x, name, 0, 1000)
  args <- list(m_range = as.integer(mr), d_step = check_num(s$d_step, "d_step", 1e-3, 30),
               d_max = check_num(s$d_max, "d_max", 0.01, 30), criterion = criterion,
               rank_by = rank_by, tol_early = check_num(s$tol_early, "tol_early", 0, 1000),
               tol_late = check_num(s$tol_late, "tol_late", 0, 1000),
               early_cap = opt(s$early_cap, "early_cap"), late_cap = opt(s$late_cap, "late_cap"),
               min_gain = check_num(s$min_gain, "min_gain", -1000, 1000),
               min_days_saved = check_num(s$min_days_saved, "min_days_saved", 0, 1000, TRUE),
               fenwick = check_flag(s$fenwick, "fenwick"))
  if (!is.null(s$calendar)) {
    fpw <- check_num(s$calendar$fx_per_week, "calendar fx_per_week", 5, 6, TRUE)
    args$calendar <- list(fx_per_week = fpw,
                          start_weekday = check_num(s$calendar$start_weekday, "calendar start_weekday", 1, fpw, TRUE))
  }
  if (!is.null(s$oar)) {
    o <- s$oar
    if (!as.character(o$oar_version)[1] %in% OAR_REPLAYABLE_VERSIONS || length(o$oar_version) != 1)
      replay_fail("its organ limits were applied under organ rules ",
                  if (is.null(o$oar_version)) "3.0" else as.character(o$oar_version)[1],
                  ". This calculator applies organ rules ", OAR_VERSION,
                  " (mean-dose limits on physical dose, strict HYHOPE limits), so the result could differ.",
                  " Run the search again in the app.")
    lib_name <- check_choice(o$library, "oar library", c("QUANTEC", "HYHOPE"))
    pct <- tryCatch(validate_oar_percents(o$percents), error = function(e) replay_fail(conditionMessage(e)))
    if (length(pct) == 0) replay_fail("the organ limits were recorded as applied but name no organ dose.")
    ab <- c(cord = check_num(o$ab$cord, "oar ab cord", 0.01, 100), oar = check_num(o$ab$oar, "oar ab", 0.01, 100))
    lib <- load_constraints()
    check_constraint_library(o, sc$code, attr(lib, "sha256"))
    args$oar_check <- build_oar_check(lib, pct, lib_name, ab)
  }
  n <- grid_size(ref$d, mr, args$d_step, args$d_max)
  if (n > MAX_GRID_ROWS)
    replay_fail("the search grid (", n, " regimens) exceeds ", MAX_GRID_ROWS, ".")
  list(p = p, ref = ref, anchor = anchor, args = args)
}

# Agreement settings: the margin, the scenario set, and the search fields the
# agreement fixes (criterion "both", rank_by "worst", min_gain = margin).
check_agreement <- function(sc, p, args) {
  ag <- sc$agreement
  if (!is.list(ag)) replay_fail("agreement settings are missing.")
  if (!identical(as.character(sc$scenario_set_version), SCENARIO_SET_VERSION))
    replay_fail("scenario set version '", sc$scenario_set_version, "' is not supported.")
  abv <- ag$ab_values
  if (!is.numeric(abv) || length(abv) < 1 || any(!is.finite(abv)) || any(abv <= 0))
    replay_fail("agreement ab_values are invalid.")
  margin <- check_num(ag$margin, "agreement margin", -1000, 1000)
  if (!identical(args$criterion, "both") || !identical(args$rank_by, "worst") ||
      !isTRUE(abs(args$min_gain - margin) <= 1e-12))
    replay_fail("an agreement file must have search criterion 'both', rank_by 'worst' and min_gain ",
                "equal to the agreement margin; this one has '", args$criterion, "', '", args$rank_by,
                "' and ", args$min_gain, " (margin ", margin, ").")
  if (!is.null(ag$margin_eqd2)) {
    want <- margin / (1 + 2 / abv)
    got <- unlist(ag$margin_eqd2)
    if (length(got) != length(want) || !isTRUE(all.equal(unname(got), want, tolerance = 1e-10)))
      replay_fail("agreement margin_eqd2 does not match the margin and ab_values.")
  }
  now <- scenario_set(p, abv)
  old <- as.data.frame(sc$scenario_set)
  cols <- c("alpha", "ab", "lambda_di", "lambda_dd", "Tk", "g")
  if (nrow(old) != nrow(now) || !all(cols %in% names(old)) || !identical(as.character(old$preset), now$preset) ||
      !isTRUE(all.equal(as.matrix(old[cols]), as.matrix(now[cols]), tolerance = 1e-10, check.attributes = FALSE)))
    replay_fail("the saved scenario set does not match the one this calculator builds from the inputs.")
  list(margin = margin, ab_values = abv)
}

# Strict validation of a scenario read back with jsonlite::fromJSON(). Only
# files of this calculator's schema, equation and selection versions are
# accepted; an older file must go through migrate_scenario() first.
validate_scenario <- function(sc, exact = TRUE) {
  schema <- as.character(sc$schema_version)
  if (length(schema) != 1 || !schema %in% MIGRATABLE_SCHEMAS)
    replay_fail("unsupported schema version '", paste(schema, collapse = ","), "'.")
  old_sel <- if (is.null(sc$selection_version)) "none (schema 1)" else as.character(sc$selection_version)
  key <- c(schema = schema, selection = old_sel, equation = as.character(sc$equation_version)[1])
  replayable <- any(vapply(REPLAYABLE, function(r) identical(unname(r), unname(key)), logical(1)))
  if (!replayable && schema == SCHEMA_VERSION && identical(old_sel, SELECTION_VERSION))
    replay_fail("equation version '", sc$equation_version, "' is not this calculator's (", EQUATION_VERSION, ").")
  if (!replayable) {
    if (schema == SCHEMA_VERSION && !old_sel %in% MIGRATABLE_SELECTION)
      replay_fail("selection version '", old_sel, "' is not supported.")
    replay_fail("this file was written by version ", sc$app_version, " (schema ", schema, ", selection ",
                old_sel, "). Exact replay needs that version's engine, which this calculator (selection ",
                SELECTION_VERSION, ") does not include. To reanalyze it with the current rules, run ",
                "rerun_scenario(migrate_scenario(sc)); its results may differ from the original export.")
  }
  analysis <- check_choice(sc$analysis, "analysis", c("candidate", "agreement"))
  v <- check_inputs(sc)
  agree <- if (analysis == "agreement") check_agreement(sc, v$p, v$args) else NULL
  if (is.null(sc$migration)) check_recorded_id(sc, scenario_id, exact)   # a migrated file is a declared reanalysis
  list(analysis = analysis, p = v$p, ref = v$ref, anchor = v$anchor, args = v$args, agreement = agree,
       migration = sc$migration)
}

# Turn an older scenario file into a new scenario under the current rules.
# The original versions and ID are recorded under `migration`; the new file
# gets its own ID. Equation 2.1 (versions 2.1) equals 2.2 without the optional
# Fenwick boundary, so only non-Fenwick 2.1 files can be migrated. Schema 1
# files (versions 2.1-2.4) hold candidate searches; a missing Fenwick flag in
# them means "not used" and is recorded in migration$defaults_filled.
migrate_scenario <- function(sc) {
  schema <- as.character(sc$schema_version)
  if (length(schema) != 1 || !schema %in% MIGRATABLE_SCHEMAS)
    replay_fail("unsupported schema version '", paste(schema, collapse = ","), "'.")
  sel <- if (is.null(sc$selection_version)) NA_character_ else as.character(sc$selection_version)
  if (schema == SCHEMA_VERSION && identical(sel, SELECTION_VERSION))
    replay_fail("this file is already of the current versions; rerun it with rerun_scenario().")
  if (schema == "3") replay_fail("schema 3 files of other selection versions cannot be migrated.")
  if (schema == "2" && !sel %in% MIGRATABLE_SELECTION)
    replay_fail("selection version '", sel, "' cannot be migrated.")
  eq <- as.character(sc$equation_version)
  filled <- character()
  if (schema == "1") {
    if (is.null(sc$search$fenwick)) { sc$search$fenwick <- FALSE; filled <- c(filled, "search$fenwick = false") }
    sc$analysis <- "candidate"
  }
  if (identical(eq, "2.1")) {
    if (!identical(sc$search$fenwick, FALSE))
      replay_fail("equation 2.1 has no Fenwick boundary; this file cannot be migrated.")
  } else if (!eq %in% c("2.2", EQUATION_VERSION)) {
    replay_fail("equation version '", eq, "' cannot be migrated.")
  }
  # A reanalysis under the current rules uses the current organ library: record which one, so the
  # migrated file replays only with it (review P1.1, 2026-12-16).
  if (is.list(sc$search$oar)) {
    sc$search$oar$constraints_sha256 <- attr(load_constraints(), "sha256")
    filled <- c(filled, "search$oar$constraints_sha256 = the current organ library (reanalysis)")
  }
  old_id <- if (!is.null(sc$scenario_id)) as.character(sc$scenario_id) else NA_character_
  from <- list(schema_version = schema, app_version = sc$app_version, equation_version = eq,
               selection_version = if (is.na(sel)) NULL else sel, scenario_id = old_id,
               result = sc$result)
  sc$schema_version <- SCHEMA_VERSION
  sc$equation_version <- EQUATION_VERSION
  sc$selection_version <- SELECTION_VERSION
  sc$app_version <- APP_VERSION
  sc$scenario_id <- NULL; sc$result <- NULL; sc$exported_at <- NULL
  if (identical(sc$analysis, "agreement") && is.null(sc$scenario_set_version)) sc$scenario_set_version <- SCENARIO_SET_VERSION
  sc$migration <- list(from = from,
                       to = list(schema_version = SCHEMA_VERSION, app_version = APP_VERSION,
                                 equation_version = EQUATION_VERSION, selection_version = SELECTION_VERSION),
                       defaults_filled = filled,
                       note = paste("Reanalysis of an older scenario with the current selection rules.",
                                    "This is not an exact replay; results may differ from the original export."))
  validate_scenario(sc)  # the migrated file must pass the strict checks
  sc$scenario_id <- scenario_id(sc)
  sc
}

# Rerun the analysis of a scenario read back with jsonlite::fromJSON(). Strict:
# files of other versions are refused (see migrate_scenario()).
# exact = FALSE reruns settings changed on purpose as a NEW analysis: the recorded ID is not checked, and
# the result names both IDs (attribute "reanalysis"), so it cannot pass for a replay of the export.
rerun_scenario <- function(sc, exact = TRUE) {
  v <- validate_scenario(sc, exact)
  out <- if (v$analysis == "agreement") {
    args <- v$args
    args$min_gain <- NULL; args$criterion <- NULL; args$rank_by <- NULL
    do.call(agreement_regimens, c(list(p = v$p, ref = v$ref, anchor = v$anchor,
                                       margin = v$agreement$margin, ab_values = v$agreement$ab_values), args))
  } else {
    do.call(suggest_regimens, c(list(p = v$p, ref = v$ref, anchor = v$anchor), v$args))
  }
  # The flag columns need R/uncertainty.R (the tumor data's range). A session that loaded only the four
  # modules named by the instructions of earlier versions still replays, without those columns.
  if (exists("add_range_flags", mode = "function") && !is.null(sc$tumor_data_range)) out <- add_range_flags(out, v$ref)
  if (!is.null(v$migration)) attr(out, "migration") <- v$migration
  if (!exact) attr(out, "reanalysis") <- list(recorded_id = sc$scenario_id, id = scenario_id(id_normal(sc)),
                                              note = "not a replay: the settings were rerun as given, under the new ID")
  out
}

# The lines every file's instructions use to load the calculator (audit of 2026-12-24, item 5.3). The
# candidate and agreement instructions omitted R/uncertainty.R, which holds the trial-count fit's loader,
# so a file made with that fit could not be rerun from its own instructions.
# Each code line is one complete R statement, indented by two spaces, so the block can be run line by line.
RERUN_SOURCE_LINES <- c(
  "To rerun in R from the app folder (the one that holds app.R; packages jsonlite, digest and zip installed):",
  "  for (f in c('bed_models', 'schedule', 'uncertainty', 'oar', 'export', 'v4_home', 'v4_export')) source(sprintf('R/%s.R', f), encoding = 'UTF-8')")

export_readme <- function(sc, id) {
  agree <- identical(sc$analysis, "agreement")
  c(sprintf("HNSCC BED calculator %s, %s analysis, scenario %s", sc$app_version,
            if (agree) "model agreement" else "candidate regimen", id),
    sprintf("Comparison: %g x %g Gy in %g days. DD anchor: %g x %g Gy in %g days (%s).",
            sc$comparison$m, sc$comparison$d, sc$comparison$T, sc$anchor$m, sc$anchor$d, sc$anchor$T,
            if (identical(sc$anchor$mode, "coupled")) "legacy: the comparison regimen" else "fixed"),
    "",
    "results.csv: the listed regimens, one per number of fractions.",
    "all_qualifying.csv: every searched regimen that met all criteria.",
    if (agree) c("scenario_detail.csv: each listed regimen under each sensitivity scenario: raw BEDs,",
                 "  validity (valid_di, valid_dd), the reason when not evaluable, differences, pass_both.",
                 sprintf("Agreement margin: %g Gy of tumor BED at each scenario's own alpha/beta (not an outcome margin).",
                         sc$agreement$margin),
                 "Scenario counts: n_valid_both evaluable scenarios, n_pass_both of them meet the margin,",
                 "  n_invalid are not evaluable (a comparison or candidate BED not positive, or DD unavailable).",
                 "  n_valid_di and n_valid_dd give each model's own count. Both ranges are the minimum and maximum",
                 "  over the n_valid_both evaluable scenarios, not confidence intervals.",
                 "scenario_detail.csv covers the listed regimens only, not every qualifying regimen."),
    "scenario.json: every input, the DD calibration, clocks, versions and code identity.",
    "",
    "Columns: m fractions, d Gy per fraction, T overall days (inclusive), bed_* absolute BEDs (Gy),",
    "d_* differences from the comparison regimen, d_min the smaller of d_di and d_dd (NA unless both),",
    "score the ranking value; all_qualifying.csv has rank_eligible (FALSE: the score needs a model",
    "  whose difference is not evaluable, so the row qualified but could not be ranked),",
    "fractions_saved, early_slack and late_slack (limit minus the regimen's BED; for the Fenwick",
    "  option, the boundary minus the cell-kill BED),",
    "qual_di / qual_dd whether that model credits the regimen,",
    "beyond_precedent d above 3.1 Gy, the largest fraction size among the app's benchmark regimens.",
    "outside_dose / outside_time: the regimen's dose per fraction or overall time is outside the observed range of the",
    "  tumor data (bounds in scenario.json, tumor_data_range). ref_outside_dose / ref_outside_time: the same for the",
    "  comparison. outside_observed_range: any of the four. Inside both ranges does not mean the combination was observed.",
    "Empty cells (NA) mean 'not available', never zero. A negative difference is a valid value.",
    "A tumor difference is not available under a model when the comparison's or the candidate's tumor BED",
    "is not positive under that model (or DD is unavailable). The early value is treated by model: under",
    "Fowler's model an early BED must be positive to be used; under the trial-count fit it is a signed",
    "exposure relative to a reference, so a negative value is valid. If no regimen qualified, scenario.json",
    "gives the reason under result$empty_reason (no value means the search ran and the limits excluded every regimen).",
    "",
    RERUN_SOURCE_LINES,
    "  sc <- jsonlite::fromJSON('scenario.json', simplifyVector = TRUE); rerun_scenario(sc)",
    "Replace 'scenario.json' with the path to the extracted file. The replay is refused if a version, the hinge,",
    "a clock, the installed early-toxicity fit or the organ library differs, or if the file's ID is not the ID of",
    "its contents (a field that determines the result was changed after export).",
    "rerun_scenario(sc, exact = FALSE) runs changed settings on purpose as a new analysis and names both IDs.",
    "A candidate or agreement file of an earlier selection or equation version is refused by rerun_scenario();",
    "rerun_scenario(migrate_scenario(sc)) reanalyzes it with the current rules and records the original versions,",
    "and its results may differ. Uncertainty and main-list files have no migration: run them again in the app.",
    "",
    "Model outputs for hypothesis generation, not treatment recommendations.")
}

# Write the ZIP to `file`. `best` comes from suggest_regimens() or
# agreement_regimens(); `feasible` is its attribute "feasible".
write_export_zip <- function(file, sc, best, feasible) {
  id <- scenario_id(sc)
  sc$scenario_id <- id
  sc$result <- list(rows_listed = nrow(best),
                    rows_qualifying = if (is.null(feasible)) nrow(best) else nrow(feasible),
                    empty_reason = attr(best, "reason"))
  sc$exported_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  dir <- tempfile("bed_export_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  files <- c("results.csv", "all_qualifying.csv", "scenario.json", "README.txt")
  write.csv(best, file.path(dir, "results.csv"), row.names = FALSE, na = "NA")
  write.csv(if (is.null(feasible)) best[0, ] else feasible,
            file.path(dir, "all_qualifying.csv"), row.names = FALSE, na = "NA")
  if (identical(sc$analysis, "agreement")) {
    det <- attr(best, "scenario_detail")
    write.csv(if (is.null(det)) data.frame() else det, file.path(dir, "scenario_detail.csv"),
              row.names = FALSE, na = "NA")
    files <- c(files, "scenario_detail.csv")
  }
  writeLines(enc2utf8(as.character(scenario_json(sc))), file.path(dir, "scenario.json"), useBytes = TRUE)
  writeLines(export_readme(sc, id), file.path(dir, "README.txt"))
  zip::zip(file, files = files, root = dir)
  invisible(id)
}

# --- uncertainty analysis (schema 3) -------------------------------------------

# Scenario of an uncertainty analysis: the deterministic settings plus an
# `uncertainty` block naming the draws files (SHA-256), the number of draws,
# the toxicity prior and seed, the random-number generator; the applied organ
# policy (`oar`); and, when a search was run with exactly these settings, the
# search. search: list(rule, tox_share) or NULL. oar: the applied organ policy
# (list(library, percents, ab)) or NULL when organ limits are not applied.
# display: list(tumor_criterion = "di" | "dd" | "both", control_baseline = percent) names what the page
# showed for the evaluated regimen (review of 2026-12-23, item 2.4). It is part of the file's identity
# when given. The search's own identity (run_key in the module) is built without it, so a display-only
# change never invalidates a search.
uncertainty_scenario <- function(s, variant, tox_source, search = NULL, oar = NULL, draws_dir = DRAWS_DIR, display = NULL) {
  man <- jsonlite::fromJSON(file.path(draws_dir, "draws_manifest.json"), simplifyVector = FALSE)
  f <- c(di = sprintf("tumor_di_%s.csv", variant), dd = sprintf("tumor_dd_%s.csv", variant))
  organ_ab <- if (is.null(oar)) c(cord = 2, oar = 3) else c(cord = oar$ab[["cord"]], oar = oar$ab[["oar"]])
  sc <- list(schema_version = SCHEMA_VERSION, app_version = APP_VERSION, equation_version = EQUATION_VERSION,
             selection_version = SELECTION_VERSION, uncertainty_version = UNCERTAINTY_VERSION,
             analysis = "uncertainty",
             regimen = s$regimen[c("m", "d", "T")], comparison = s$ref[c("m", "d", "T")],
             threshold = s$threshold,
             limits = list(early = list(mode = s$early_mode, tol = s$tol_early),
                           late = list(mode = s$late_mode, tol = s$tol_late)),
             params_fixed_toxicity = if (identical(tox_source, "fixed"))
               c(s$p[if (early_is_relative(s$p)) c("ab_e", "r_e", "Tk_e", "h_e", "ab_l") else c("ab_e", "alpha_e", "lambda_e", "Tk_e", "ab_l")],
                 list(ab_cord = organ_ab[["cord"]], ab_oar = organ_ab[["oar"]])) else NULL,
             oar = if (is.null(oar)) list(applied = FALSE) else
               list(applied = TRUE, library = oar$library, percents = oar$percents,
                    ab = list(cord = organ_ab[["cord"]], oar = organ_ab[["oar"]]),
                    organ_ab_used = if (identical(tox_source, "fixed")) "fixed: the Organs at risk tab's values" else
                      "drawn from the toxicity prior (ab_cord, ab_oar); the tab's values are not used",
                    oar_version = OAR_VERSION,
                    constraints_sha256 = if (is.null(oar$constraints_sha256)) constraints_sha256() else oar$constraints_sha256),
             tumor_data_range = tumor_range_record(),
             uncertainty = list(
               variant = variant,
               draws = lapply(f, function(x) list(file = x, sha256 = man$files[[x]]$sha256, n_draws = man$files[[x]]$n_draws)),
               toxicity = list(source = tox_source, seed = TOXICITY_SEED, rng = TOXICITY_RNG, prior = toxicity_prior()),
               wording = "shares of simulated parameter draws under the stated models and priors"))
  if (!is.null(early_block(s$p))) {
    sc$early <- early_block(s$p, s$regimen, s$ref)
    sc$uncertainty$toxicity$prior_use <- prior_use(tox_source)
  }
  if (!is.null(search)) {
    sc$search <- list(rule = search$rule, tox_share_min = search$tox_share / 100,
                      m_range = s$m_range, d_step = s$d_step, d_max = s$d_max,
                      min_days_saved = s$min_days, candidate_calendar = candidate_calendar(s$calendar),
                      method = SEARCH_METHOD, n_draws = man$files[[f[["di"]]]]$n_draws,
                      tie_rule = UNC_TIE_RULE,
                      near_tie = as.list(NEAR_TIE),
                      scope = "exact for this grid and these draws; every grid row is evaluated on all draws")
  }
  if (!is.null(display))
    sc$display <- list(tumor_criterion = display$tumor_criterion, control_baseline_percent = display$control_baseline,
                       joint_share_field = paste0("share_joint_", display$tumor_criterion),
                       note = "share_joint is the both-models joint share; the search always requires both models")
  sc$scenario_id <- uncertainty_id(sc)
  sc
}
# The ID of an uncertainty scenario: every field except the ID itself and the recorded outcome.
UNC_TIE_RULE <- "higher score, then the lower dose per fraction"
uncertainty_id <- function(sc) {
  sc$scenario_id <- NULL; sc$result <- NULL
  substr(digest::digest(enc2utf8(as.character(scenario_json(canonicalize(sc), FALSE))), algo = "sha256", serialize = FALSE), 1, 12)
}

# Replay may use the organ constraint library only if it is byte for byte the one the search used
# (review P1.1, 2026-12-16). Files from 4.7.0 on record its SHA-256 with the applied organ settings.
# An older file is accepted only through its own code record: the per-file hash of
# data/oar_constraints.csv, taken when the app loaded, with no change on disk since. Anything else
# (no hash, a different hash, or files changed after loading) is refused, with the way to reanalyze.
check_constraint_library <- function(o, code, current) {
  how <- paste(" Exact replay needs the library the search used. To reanalyze with the current library,",
               "run the search again in the app (the result may differ).")
  if (!is.null(o$constraints_sha256)) {
    if (!identical(as.character(o$constraints_sha256), current))
      replay_fail("the organ constraint library differs from the one recorded with the search (SHA-256).", how)
    return(invisible(TRUE))
  }
  rec <- code$files[["data/oar_constraints.csv"]]
  if (is.null(rec) || !identical(code$changed_since_load, FALSE))
    replay_fail("the file does not identify the organ constraint library its search used.", how)
  if (!identical(as.character(rec), current))
    replay_fail("the organ constraint library differs from the one recorded in the file's code record (SHA-256).", how)
  invisible(TRUE)
}

constraints_sha256 <- function(path = file.path("data", "oar_constraints.csv")) {
  digest::digest(readBin(path, "raw", n = file.size(path)), algo = "sha256", serialize = FALSE)
}

# Strict validation of an uncertainty scenario read back with
# jsonlite::fromJSON(): every field that changes the replay must be
# supported, or the file is refused. Returns the inputs to recompute.
# Research mode: which entries of the recorded toxicity prior the calculation used (review R8 of
# version 4.6). The early entries are replaced by the trial-count fit; fixed toxicity uses no prior.
prior_use <- function(tox_source) {
  early <- c("ab_e", "alpha_e", "Tp_e", "Tk_e")
  other <- c("ab_l", "ab_cord", "ab_oar")
  if (identical(tox_source, "fixed"))
    return(c(setNames(as.list(rep("not used: early values are the trial-count fit's posterior medians (params_fixed_toxicity)", 4)), early),
             setNames(as.list(rep("not used: fixed value in params_fixed_toxicity", 3)), other)))
  c(setNames(as.list(rep("not used: early values are the trial-count fit's joint posterior draws (see early)", 4)), early),
    setNames(as.list(rep("used: drawn from this prior, independently of the early and tumor draws", 3)), other))
}

validate_uncertainty_scenario <- function(sc, draws_dir = DRAWS_DIR, exact = TRUE) {
  if (!identical(sc$analysis, "uncertainty")) replay_fail("not an uncertainty analysis.")
  uv <- as.character(sc$uncertainty_version)
  if (identical(uv, "3.0"))
    replay_fail("uncertainty version 3.0 files did not record the applied organ limits or the fixed organ alpha/beta, ",
                "so they cannot be replayed exactly. Run the analysis again in the app.")
  if (identical(uv, "3.1"))
    replay_fail("uncertainty version 3.1 files used the version 3.1 draws, which were replaced in version 3.2 after ",
                "every conditional DD fit was brought up to the full diagnostic gate. Run the analysis again in the app.")
  if (identical(uv, "3.2"))
    replay_fail("uncertainty version 3.2 files (app 4.7.0 and earlier) came from a search that screened the grid with a subset of the draws and ",
                "could miss a qualifying dose, and they recorded the joint share for both models only, whatever criterion the page showed. ",
                "They are not replayed. Run the analysis again in the app; the file's own numbers are unchanged and remain a record of that version.")
  if (identical(uv, "3.3"))
    replay_fail("uncertainty version 3.3 files (app 4.8.0) are not replayed. With maximum-dose organ limits applied and the organ α/β drawn, ",
                "every draw was compared with the first draw's limit; a search on a calendar other than Monday, five fractions a week, could ",
                "date its candidates on that default; and a 'best' dose could be listed with no evaluable draw. Run the analysis again in the app. ",
                "The file's tumor rows (BED differences and their shares) do not depend on these and remain a record of that version.")
  if (!identical(uv, UNCERTAINTY_VERSION)) replay_fail("uncertainty version '", paste(uv, collapse = ","), "' is not this calculator's (", UNCERTAINTY_VERSION, ").")
  if (!identical(as.character(sc$schema_version), SCHEMA_VERSION)) replay_fail("schema version '", sc$schema_version, "' is not ", SCHEMA_VERSION, ".")
  if (!identical(as.character(sc$equation_version), EQUATION_VERSION)) replay_fail("equation version '", sc$equation_version, "' is not ", EQUATION_VERSION, ".")
  if (!identical(as.character(sc$selection_version), SELECTION_VERSION)) replay_fail("selection version '", sc$selection_version, "' is not ", SELECTION_VERSION, ".")
  u <- sc$uncertainty
  if (!is.list(u)) replay_fail("the uncertainty block is missing.")
  variant <- check_choice(u$variant, "draws variant", UNC_VARIANT_KEYS)
  di <- load_draws("di", variant, draws_dir); dd <- load_draws("dd", variant, draws_dir)
  man <- jsonlite::fromJSON(file.path(draws_dir, "draws_manifest.json"), simplifyVector = FALSE)
  for (model in c("di", "dd")) {
    rec <- u$draws[[model]]; x <- if (model == "di") di else dd
    if (!identical(rec$file, attr(x, "file"))) replay_fail("the ", model, " draws file '", rec$file, "' is not '", attr(x, "file"), "'.")
    if (!identical(rec$sha256, attr(x, "sha256"))) replay_fail("the draws files differ from those recorded (SHA-256).")
    if (!same_num(rec$n_draws, nrow(x)) || !same_num(man$files[[attr(x, "file")]]$n_draws, nrow(x)))
      replay_fail("the recorded number of ", model, " draws (", rec$n_draws, ") does not match the file (", nrow(x), ").")
  }
  if (nrow(di) != nrow(dd)) replay_fail("the DI and DD draws files have different numbers of draws.")
  tox <- u$toxicity
  source <- check_choice(tox$source, "toxicity source", c("prior", "fixed"))
  seed <- check_num(tox$seed, "toxicity seed", 1, .Machine$integer.max, TRUE)
  if (!identical(tox$rng, TOXICITY_RNG)) replay_fail("random-number generator '", tox$rng, "' is not ", TOXICITY_RNG, ".")
  if (!is.null(sc$early) && !identical(lapply(tox$prior_use, as.character), prior_use(source)))
    replay_fail("its record of which toxicity prior entries were used is missing or differs from this calculator's.")
  now_prior <- jsonlite::fromJSON(scenario_json(toxicity_prior()), simplifyVector = TRUE)
  if (!isTRUE(all.equal(canonicalize(now_prior), canonicalize(tox$prior), tolerance = 1e-12)))
    replay_fail("the recorded toxicity prior differs from the one this calculator draws from.")
  pf <- NULL
  pe <- apply_early_block(list(), sc$early, if (is.null(sc$early)) NULL else load_early_fit(draws_dir))   # research mode
  fitted_early <- early_is_relative(pe)
  if (source == "fixed" && fitted_early) {
    q <- sc$params_fixed_toxicity
    if (!is.list(q)) replay_fail("fixed toxicity parameters are missing.")
    for (k in c("ab_e", "r_e", "Tk_e", "h_e")) if (!same_num(q[[k]], pe[[k]])) replay_fail("fixed ", k, " differs from the fitted model.")
    pf <- c(pe, list(ab_l = check_num(q$ab_l, "ab_l", 0.01, 1000), ab_cord = check_num(q$ab_cord, "ab_cord", 0.01, 100),
                     ab_oar = check_num(q$ab_oar, "ab_oar", 0.01, 100)))
  } else if (source == "fixed") {
    q <- sc$params_fixed_toxicity
    if (!is.list(q)) replay_fail("fixed toxicity parameters are missing.")
    pf <- list(ab_e = check_num(q$ab_e, "ab_e", 0.01, 1000), alpha_e = check_num(q$alpha_e, "alpha_e", 1e-6, 10),
               lambda_e = check_num(q$lambda_e, "lambda_e", 1e-6, 100), Tk_e = check_num(q$Tk_e, "Tk_e", 0, 1000),
               ab_l = check_num(q$ab_l, "ab_l", 0.01, 1000), ab_cord = check_num(q$ab_cord, "ab_cord", 0.01, 100),
               ab_oar = check_num(q$ab_oar, "ab_oar", 0.01, 100))
  }
  reg <- check_regimen(sc$regimen, "regimen"); ref <- check_regimen(sc$comparison, "comparison")
  if (!is.null(sc$early)) {
    ec <- early_calendars(sc$early); reg$calendar <- ec$regimen; ref$calendar <- ec$comparison
    # The recorded dates must give the recorded time wherever the early exposure of that regimen is USED
    # (audit of 2026-12-24, item 4.2): always for the evaluated regimen, and for the comparison only
    # when it is the early limit's baseline. With the HYPNO limit the comparison supplies tumor and late
    # values only, which need its overall time and no dates; requiring dates made a file its own app
    # had written unreplayable.
    need_dates <- c(list(list(reg, "regimen")), if (identical(sc$limits$early$mode, "reference")) list(list(ref, "comparison")))
    for (x in need_dates)
      if (is.null(fit_treatment_days(x[[1]]$m, x[[1]]$T, regimen_calendar(x[[1]]))))
        replay_fail("the ", x[[2]], "'s recorded calendar cannot give ", x[[1]]$m, " fractions in ", x[[1]]$T, " days.")
  }
  threshold <- check_num(sc$threshold, "threshold", -1000, 1000)
  modes <- c("hypno", "reference")
  lim <- list(early = list(mode = check_choice(sc$limits$early$mode, "early limit", modes),
                           tol = check_num(sc$limits$early$tol, "early tol", 0, 1000)),
              late = list(mode = check_choice(sc$limits$late$mode, "late limit", modes),
                          tol = check_num(sc$limits$late$tol, "late tol", 0, 1000)))
  o <- sc$oar
  if (!is.list(o)) replay_fail("the organ block is missing.")
  oar <- NULL
  if (check_flag(o$applied, "oar applied")) {
    lib_name <- check_choice(o$library, "oar library", c("QUANTEC", "HYHOPE"))
    if (length(o$oar_version) != 1 || !as.character(o$oar_version) %in% OAR_REPLAYABLE_VERSIONS)
      replay_fail("organ rules version '", o$oar_version, "' is not one of ", paste(OAR_REPLAYABLE_VERSIONS, collapse = ", "), ".")
    if (!identical(o$constraints_sha256, constraints_sha256())) replay_fail("the organ constraint library differs from the one recorded (SHA-256).")
    pct <- tryCatch(validate_oar_percents(o$percents), error = function(e) replay_fail(conditionMessage(e)))
    if (length(pct) == 0) replay_fail("the organ limits were recorded as applied but name no organ dose.")
    ab <- c(cord = check_num(o$ab$cord, "oar ab cord", 0.01, 100), oar = check_num(o$ab$oar, "oar ab", 0.01, 100))
    if (!is.null(pf) && !(same_num(pf$ab_cord, ab[["cord"]]) && same_num(pf$ab_oar, ab[["oar"]])))
      replay_fail("the fixed organ alpha/beta differs from the organ block.")
    oar <- list(library = lib_name, percents = pct, ab = ab)
  }
  search <- NULL
  if (!is.null(sc$search)) {
    s <- sc$search
    mr <- s$m_range
    if (!is.numeric(mr) || length(mr) < 1 || any(!is.finite(mr)) || any(mr < 1) || any(mr > 100) ||
        any(mr != round(mr)) || anyDuplicated(mr))
      replay_fail("search m_range must be distinct whole numbers between 1 and 100.")
    cc <- s$candidate_calendar
    if (!is.list(cc)) replay_fail("the search's candidate calendar is missing.")
    fpw <- check_num(cc$fx_per_week, "candidate calendar fx_per_week", 5, 6, TRUE)
    cal <- list(fx_per_week = fpw, start_weekday = check_num(cc$start_weekday, "candidate calendar start_weekday", 1, fpw, TRUE),
                skip_days = integer())
    if (length(unlist(cc$skip_days)) > 0) replay_fail("candidate calendars have no skipped days.")
    if (!identical(as.character(s$method), SEARCH_METHOD)) replay_fail("the recorded search method is not '", SEARCH_METHOD, "'.")
    # Derived fields must state what this calculator does, whatever the ID says (audit item 5.4).
    if (!same_num(s$n_draws, nrow(di))) replay_fail("the search records ", paste(s$n_draws, collapse = ","), " draws; the draws files hold ", nrow(di), ".")
    if (!identical(as.character(s$tie_rule), UNC_TIE_RULE)) replay_fail("the recorded tie rule is not this calculator's ('", UNC_TIE_RULE, "').")
    nt <- s$near_tie
    if (!is.list(nt) || !setequal(names(nt), names(NEAR_TIE)) || !all(vapply(names(NEAR_TIE), function(k) same_num(nt[[k]], NEAR_TIE[[k]]), logical(1))))
      replay_fail("the recorded near-tie distances are not this calculator's (", paste(names(NEAR_TIE), NEAR_TIE, collapse = ", "), ").")
    search <- list(rule = check_choice(s$rule, "search rule", SELECTION_RULES),
                   tox_share_min = check_num(s$tox_share_min, "search tox_share_min", 0.5, 1),
                   m_range = as.integer(mr), d_step = check_num(s$d_step, "search d_step", 1e-3, 30),
                   d_max = check_num(s$d_max, "search d_max", 0.01, 30),
                   min_days_saved = check_num(s$min_days_saved, "search min_days_saved", 0, 1000, TRUE),
                   calendar = cal)
    n <- grid_size(ref$d, search$m_range, search$d_step, search$d_max)
    if (n > UNC_MAX_GRID_ROWS)
      replay_fail("the search grid (", n, " regimens) exceeds ", UNC_MAX_GRID_ROWS, ", the largest the app can request.")
  }
  tx <- if (source == "fixed") fixed_toxicity_draws(pf, nrow(di), c(cord = pf$ab_cord, oar = pf$ab_oar)) else
    if (fitted_early) early_fit_toxicity_draws(nrow(di), load_early_fit(draws_dir), seed) else toxicity_draws(nrow(di), seed)
  if (fitted_early) attr(tx, "calendar") <- pe$calendar_e
  oar_fun <- if (is.null(oar)) NULL else oar_draw_checker(load_constraints(), oar$percents, oar$library)
  display <- NULL
  if (!is.null(sc$display) && !identical(as.character(sc$display$joint_share_field), paste0("share_joint_", sc$display$tumor_criterion)))
    replay_fail("the displayed criterion ('", paste(sc$display$tumor_criterion, collapse = ","), "') and the joint-share field it names ('",
                paste(sc$display$joint_share_field, collapse = ","), "') do not agree.")
  if (!is.null(sc$display))
    display <- list(tumor_criterion = check_choice(sc$display$tumor_criterion, "displayed tumor criterion", c("di", "dd", "both")),
                    control_baseline = if (is.null(sc$display$control_baseline_percent) || length(sc$display$control_baseline_percent) == 0) NULL else
                      check_num(sc$display$control_baseline_percent, "control baseline", 1, 99))
  check_recorded_id(sc, uncertainty_id, exact, from_file = TRUE)
  list(reg = reg, ref = ref, threshold = threshold, limits = lim, di = di, dd = dd, tx = tx,
       oar_fun = oar_fun, search = search, display = display)
}

# Recompute an uncertainty scenario read back with jsonlite::fromJSON().
# part "summary": the evaluated-regimen summary (evaluated_regimen_summary.csv);
# part "search": the search with neighbors (search_with_neighbors.csv).
# Strict: every recorded assumption must match this calculator.
# exact = FALSE: settings changed on purpose, run as a new analysis (the recorded ID is not checked).
rerun_uncertainty <- function(sc, part = c("summary", "search", "control"), draws_dir = DRAWS_DIR, exact = TRUE) {
  part <- match.arg(part)
  v <- validate_uncertainty_scenario(sc, draws_dir, exact)
  if (part == "control") {
    if (is.null(v$display) || is.null(v$display$control_baseline)) replay_fail("this file records no control baseline for the comparison.")
    regs <- data.frame(m = v$reg$m, d = v$reg$d, T = v$reg$T)
    return(conditional_control(tumor_deltas(regs, v$ref, v$di, v$dd), v$di$alpha, v$dd$alpha, v$display$control_baseline, v$threshold))
  }
  if (part == "summary") {
    regs <- data.frame(m = v$reg$m, d = v$reg$d, T = v$reg$T)
    attr(regs, "calendar") <- regimen_calendar(v$reg)
    td <- tumor_deltas(regs, v$ref, v$di, v$dd)
    tox <- toxicity_ok_draws(regs, v$ref, v$tx, v$limits, if (is.null(v$oar_fun)) NULL else v$oar_fun(regs, v$tx))
    return(add_display(add_range_flags(summarize_draws(regs, td, tox, v$threshold), v$ref), v$display))
  }
  if (is.null(v$search)) replay_fail("this file records no search (none was run with these settings).")
  s <- v$search
  out <- run_uncertainty_search(v$ref, v$di, v$dd, v$tx, v$limits, v$threshold, s$rule, m_range = s$m_range,
                                d_step = s$d_step, d_max = s$d_max, min_days_saved = s$min_days_saved,
                                calendar = s$calendar, tox_share_min = s$tox_share_min, oar_fun = v$oar_fun)
  # An executed search that listed nothing replays as a typed frame with no rows, with its reason and
  # counts (audit of 2026-12-24, item 5.2); it used to replay as NULL, which a reader took for "never run".
  if (exact) check_search_result(sc$result$search, out)
  structure(out$full, reason = out$reason, counts = out$counts)
}

# The joint share of the criterion the page showed, beside the three recorded ones.
add_display <- function(summary, display) {
  if (is.null(display)) return(summary)
  summary$selected_criterion <- display$tumor_criterion
  summary$share_joint_selected <- summary[[paste0("share_joint_", display$tumor_criterion)]]
  summary
}

# The recorded outcome of a search must be the one the replay computes.
check_search_result <- function(rec, out) {
  if (is.null(rec)) return(invisible(TRUE))
  now <- search_result_block(out$full, out$reason, out$counts)
  if (!identical(as.character(rec$status), now$status) || !identical(as.character(unlist(rec$reason)), as.character(now$reason)))
    replay_fail("the file records a search that ", rec$status, " (", paste(unlist(rec$reason), collapse = ""), "), but the replay ", now$status,
                if (is.null(now$reason)) "" else paste0(" (", now$reason, ")"), ".")
  for (k in names(now$counts)) if (!same_num(as.numeric(rec$counts[[k]]), now$counts[[k]]))
    replay_fail("the file's search count '", k, "' (", paste(rec$counts[[k]], collapse = ","), ") differs from the replay's (", now$counts[[k]], ").")
  invisible(TRUE)
}
search_result_block <- function(full, reason, counts)
  list(status = if (sum(full$role == "listed") > 0) "listed doses" else "listed no dose", reason = reason, counts = counts,
       reason_text = search_reason_text(reason, counts))

write_uncertainty_zip <- function(file, sc, summary, search_full = NULL, control = NULL, search_result = NULL) {
  # An analysis whose toxicity part could not be evaluated is not packaged as a replayable result
  # (review of 2026-12-23, item 2.1): the replay would refuse the same file.
  if (!is.null(summary$tox_status) && any(summary$tox_status != "evaluated"))
    stop("This analysis is incomplete and was not exported: ", sub("^not evaluable: ", "", summary$tox_status[1]),
         ". Correct the treatment dates (or the comparison) and download again.", call. = FALSE)
  summary <- add_display(summary, if (is.null(sc$display)) NULL else
    list(tumor_criterion = sc$display$tumor_criterion, control_baseline = sc$display$control_baseline_percent))
  dir <- tempfile("bedunc"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  # Whether a search was run is read from the scenario, never from the number of rows (audit item 5.2).
  if (is.null(sc$search) != is.null(search_full)) stop("The search settings and the search result do not belong together; nothing was exported.", call. = FALSE)
  if (!is.null(search_full))
    sc$result <- list(search = search_result_block(search_full, search_result$reason, search_result$counts))
  empty_search <- !is.null(search_full) && nrow(search_full) == 0
  writeLines(scenario_json(sc), file.path(dir, "scenario.json"), useBytes = TRUE)
  utils::write.csv(summary, file.path(dir, "evaluated_regimen_summary.csv"), row.names = FALSE)
  if (!is.null(search_full)) utils::write.csv(search_full, file.path(dir, "search_with_neighbors.csv"), row.names = FALSE)
  if (!is.null(control)) utils::write.csv(control, file.path(dir, "conditional_control.csv"), row.names = FALSE)
  writeLines(c(sprintf("HNSCC BED calculator %s, uncertainty analysis, scenario %s", APP_VERSION, sc$scenario_id),
               "",
               "Values are shares and quantiles of simulated parameter draws under the stated models and priors,",
               "not probabilities of tumor control or of safety. DI and DD are separate models, never averaged.",
               "share_joint (= share_joint_both) requires both tumor models and every limit, draw by draw; share_joint_di and",
               "share_joint_dd require one model. selected_criterion and share_joint_selected give the one the page showed.",
               "n_invalid_early counts draws whose early BED or early baseline was not evaluable; they count as failures.",
               "outside_dose / outside_time (outside_data in the search file): the regimen's dose per fraction or overall time is outside",
               "the observed range of the tumor data; ref_outside_dose / ref_outside_time: the same for the comparison;",
               "outside_observed_range: any of the four. Bounds: scenario.json, tumor_data_range.",
               "scenario.json records the draws files (SHA-256), toxicity prior and seed, limits, threshold,",
               "the applied organ limits and, when the search was run with exactly these settings, the search.",
               if (is.null(search_full)) "No search is included: none was run with exactly these settings." else
                 "search_with_neighbors.csv: role is listed, near_tie (an eligible dose scoring within the stated near-tie distance) or neighbor.",
               if (!is.null(search_full)) "The search evaluates every grid row on all draws. It is exact for this grid and these draws, not beyond them.",
               if (!is.null(search_full)) "meets_toxicity: the required share of draws is within every limit. rankable: the ranking score exists. A dose is listed only with both.",
               if (empty_search) paste("The search ran and listed no dose, so search_with_neighbors.csv has a header and no rows.", sc$result$search$reason_text),
               if (!is.null(search_full)) "scenario.json, result$search: what the search did to the grid, filter by filter (counts), and why nothing was listed, if so.",
               RERUN_SOURCE_LINES,
               "  sc <- jsonlite::fromJSON('scenario.json')       # the path to the extracted file",
               "  rerun_uncertainty(sc)                   # evaluated_regimen_summary.csv",
               if (!is.null(search_full)) "  rerun_uncertainty(sc, part = 'search')  # search_with_neighbors.csv",
               if (!is.null(control)) "  rerun_uncertainty(sc, part = 'control') # conditional_control.csv",
               "The replay is refused if any recorded version or assumption differs, or if the file's ID is not the ID of its",
               "contents. rerun_uncertainty(sc, exact = FALSE) runs changed settings on purpose as a new analysis.",
               if (!is.null(control)) paste("conditional_control.csv: change in tumor control (percentage points) from the stated baseline, which is the user's",
                                            "assumption for the comparison at one endpoint and follow-up time. Not a forecast for a patient.")),
             file.path(dir, "README.txt"))
  zip::zip(file, list.files(dir), root = dir)
}
