# Version 4.7.0: software fixes from the internal review of 2026-12-16 (P1.1-P1.4, P2.1-P2.2 and the
# early-trial metadata caveat). Every DVH, plan and library change here is synthetic and written to a
# temporary folder; no patient plan data are used.

app_abs <- normalizePath(testthat::test_path("..", ".."))
for (f in c("bed_models.R", "schedule.R", "uncertainty.R", "oar.R", "export.R", "mod_oar.R", "v4_home.R", "v4_export.R"))
  source(file.path(app_abs, "R", f), local = TRUE)
lib_path <- file.path(app_abs, "data", "oar_constraints.csv")
lib <- load_constraints(lib_path)
sha_file <- function(p) digest::digest(readBin(p, "raw", n = file.size(p)), algo = "sha256", serialize = FALSE)

# A scratch app root holding only data/oar_constraints.csv (optionally with OAR043 changed).
scratch_root <- function(mandible_20 = NULL) {
  d <- tempfile("aria_review_"); dir.create(file.path(d, "data"), recursive = TRUE)
  file.copy(lib_path, file.path(d, "data", "oar_constraints.csv"))
  if (!is.null(mandible_20)) set_mandible_20(d, mandible_20)
  d
}
set_mandible_20 <- function(root, value) {
  p <- file.path(root, "data", "oar_constraints.csv")
  x <- readLines(p, encoding = "UTF-8")
  i <- grep("^OAR043,", x)
  x[i] <- sub("^OAR043,Mandible,Dmax,[0-9.]+,[0-9.]+,", sprintf("OAR043,Mandible,Dmax,%s,%s,", value, value), x[i])
  writeLines(x, p, useBytes = TRUE)
}
in_dir <- function(dir, expr) { old <- setwd(dir); on.exit(setwd(old)); force(expr) }

# The review's synthetic 20-fraction search: 0.05 Gy steps to 3 Gy, either model, best score,
# -5/+5/+5 margins, mandible at 99% under HYHOPE.
p0 <- default_params(); ref0 <- default_ref(); an0 <- default_anchor()
search_for <- function(lib_used) {
  chk <- build_oar_check(lib_used, list(mandible = 99), "HYHOPE")
  list(m_range = 20L, d_step = 0.05, d_max = 3, criterion = "either", rank_by = "best", min_gain = -5,
       min_days_saved = 1, tol_early = 5, tol_late = 5, early_cap = NULL, late_cap = NULL, fenwick = FALSE,
       oar = attr(chk, "settings"))
}
saved_scenario <- function(root) in_dir(root, {
  l <- load_constraints()
  sc <- build_scenario(p0, ref0, an0, search_for(l), context = list(), code_root = root)
  jsonlite::fromJSON(scenario_json(sc), simplifyVector = TRUE)
})
qualifying_d <- function(res) sort(round(attr(res, "feasible")$d, 2))

# --- P1.1: the applied organ library is part of the scenario and is enforced on replay ---------

test_that("P1.1: load_constraints() carries the SHA-256 of the bytes it parsed, and the check records it", {
  expect_identical(attr(lib, "sha256"), sha_file(lib_path))
  expect_identical(attr(build_oar_check(lib, list(mandible = 99), "HYHOPE"), "settings")$constraints_sha256,
                   sha_file(lib_path))
})

test_that("P1.1: a saved organ-limited search replays only with the library it was computed with", {
  root <- scratch_root()
  sc <- saved_scenario(root)
  orig <- in_dir(root, rerun_scenario(sc))
  expect_equal(qualifying_d(orig), c(2.65, 2.70, 2.75))
  set_mandible_20(root, "52.0")                      # same rule version, different bytes
  expect_error(in_dir(root, rerun_scenario(sc)), "constraint library")
  set_mandible_20(root, "54.6")                      # restored bytes
  expect_identical(sha_file(file.path(root, "data", "oar_constraints.csv")), sha_file(lib_path))
  expect_equal(qualifying_d(in_dir(root, rerun_scenario(sc))), c(2.65, 2.70, 2.75))
})

test_that("P1.1: a scenario computed under a changed library gets a different scenario ID", {
  a <- saved_scenario(scratch_root()); b <- saved_scenario(scratch_root("52.0"))
  expect_false(identical(scenario_id(a), scenario_id(b)))
})

test_that("P1.1: a legacy file (no library digest in its settings) replays only when its recorded file hash matches", {
  root <- scratch_root()
  sc <- saved_scenario(root)
  sc$search$oar$constraints_sha256 <- NULL
  sc$code$files[["data/oar_constraints.csv"]] <- sha_file(lib_path); sc$code$changed_since_load <- FALSE
  expect_equal(qualifying_d(in_dir(root, rerun_scenario(sc))), c(2.65, 2.70, 2.75))
  bad <- sc; bad$code$files[["data/oar_constraints.csv"]] <- strrep("0", 64)
  expect_error(in_dir(root, rerun_scenario(bad)), "constraint library")
  stale <- sc; stale$code$changed_since_load <- TRUE
  expect_error(in_dir(root, rerun_scenario(stale)), "constraint library")
  none <- sc; none$code$files[["data/oar_constraints.csv"]] <- NULL
  expect_error(in_dir(root, rerun_scenario(none)), "constraint library")
})

test_that("P1.1: a search without organ limits is unaffected by the library", {
  root <- scratch_root("52.0")
  s <- search_for(lib); s$oar <- NULL
  sc <- in_dir(root, jsonlite::fromJSON(scenario_json(build_scenario(p0, ref0, an0, s, list(), code_root = root))))
  expect_gt(nrow(attr(in_dir(root, rerun_scenario(sc)), "feasible")), 0)
})

# --- P1.2: switching units never reinterprets an entered number ---------------------------------

oar_settings <- function(m = 20, d = 2.75, T = 26) shiny::reactiveVal(list(regimen = list(m = m, d = d, T = T)))
oar_defaults <- list(library = "HYHOPE", ab_cord = 2, ab_oar = 3, mode = "percent", use_in_search = FALSE, dvh_total = 70)
row_of <- function(t, organ) t[t$organ == organ, ]

test_that("P1.2: 40% of 55 Gy is 22 Gy; switching to Gy does not turn the 40 into 40 Gy", {
  withr::local_dir(app_abs)
  st <- oar_settings()
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, modifyList(oar_defaults, list(v_parotid = 40)))
    r <- row_of(tab(), "Parotid (spared side)")
    expect_equal(r$planned_physical, 22)
    expect_match(r$status, "^within")
    session$setInputs(mode = "gy")
    r <- row_of(tab(), "Parotid (spared side)")
    expect_false(r$entered)                       # the Gy field is its own, initially blank
    expect_true(is.na(r$planned_physical))
    session$setInputs(g_parotid = 22)
    expect_equal(row_of(tab(), "Parotid (spared side)")$planned_physical, 22)
    session$setInputs(mode = "percent")           # the percent value is still its own 40
    expect_equal(row_of(tab(), "Parotid (spared side)")$planned_physical, 22)
  })
})

test_that("P1.2: a non-finite organ dose is refused with a visible reason, never treated as blank", {
  withr::local_dir(app_abs)
  st <- oar_settings()
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, modifyList(oar_defaults, list(v_parotid = Inf)))
    expect_error(tab(), "finite")
    session$setInputs(v_parotid = 0)              # zero stays a real zero
    r <- row_of(tab(), "Parotid (spared side)")
    expect_true(r$entered); expect_equal(r$planned_physical, 0)
  })
})

test_that("P1.2: Gy doses entered for one regimen must be reconfirmed when the evaluated regimen changes", {
  withr::local_dir(app_abs)
  st <- oar_settings()
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, modifyList(oar_defaults, list(mode = "gy", g_parotid = 22)))
    expect_equal(row_of(tab(), "Parotid (spared side)")$planned_physical, 22)
    st(list(regimen = list(m = 35, d = 2, T = 47)))
    session$flushReact()
    expect_error(tab(), "entered for")
    session$setInputs(gy_confirm = 1)
    expect_equal(row_of(tab(), "Parotid (spared side)")$planned_physical, 22)
  })
})

test_that("P1.2: ticking 'apply in searches' outside percent mode says plainly that nothing is applied", {
  withr::local_dir(app_abs)
  st <- oar_settings()
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, modifyList(oar_defaults, list(mode = "gy", use_in_search = TRUE, g_parotid = 22)))
    expect_false(session$returned()$search_check)
    expect_match(as.character(output$policy_note$html), "not applied")
  })
})

# --- P1.3: incomplete, ambiguous or open DVH files are refused -----------------------------------

hdr_gy <- "Dose [Gy] Ratio of Total Structure Volume [%]"
hdr_cgy <- "Dose [cGy] Ratio of Total Structure Volume [%]"
blk <- function(name, hdr, rows) c(paste("Structure:", name), "", hdr, rows)

test_that("P1.3: a valid two-structure Gy/cGy file loads both with identical doses", {
  x <- parse_dvh_eclipse(c(blk("A", hdr_gy, c("0 100", "20 50", "40 0")), blk("B", hdr_cgy, c("0 100", "2000 50", "4000 0"))))
  expect_equal(names(x), c("A", "B"))
  expect_equal(x$A$dose, x$B$dose)
})

test_that("P1.3: a block whose table header is not recognized is refused, not skipped", {
  expect_error(parse_dvh_eclipse(c(blk("A", hdr_gy, c("0 100", "20 50", "40 0")),
                                   blk("B", "Dosis [Gy] Volumen [%]", c("0 100", "20 50", "40 0")))),
               "B.*no dose and volume table")
})

test_that("P1.3: two structure-grouping columns are ambiguous and refused", {
  expect_error(parse_dvh_csv(c("Structure,Organ,Dose (Gy),Volume (%)", "A,X,0,100", "A,X,20,50", "A,Y,40,0")),
               "structure column")
})

test_that("P1.3: a cc curve that does not start at 0 Gy is refused (total volume unknown)", {
  expect_error(parse_dvh_csv(c("Dose (Gy),Volume (cc)", "21,0.8", "30,0.4", "40,0")), "start at 0 Gy")
  ok <- parse_dvh_csv(c("Dose (Gy),Volume (cc)", "0,10", "30,4", "40,0"))
  expect_equal(ok$structure$volume, c(10, 4, 0))
})

test_that("P1.3: a tiny positive tail is an open curve and is refused", {
  expect_error(parse_dvh_csv(c("Dose (Gy),Volume (%)", "0,100", "40,1", "50,0.00005")), "not zero volume")
})

test_that("P1.3: structure names that differ only in case or spacing are duplicates", {
  expect_error(parse_dvh_eclipse(c(blk("Parotid L", hdr_gy, c("0 100", "40 0")), blk("parotid  l", hdr_gy, c("0 100", "40 0")))),
               "more than once")
})

test_that("P1.3: error messages give line numbers, not the raw content of the line", {
  e <- tryCatch(parse_dvh_eclipse(blk("A", hdr_gy, c("0 100", "SECRET 50", "40 0"))), error = function(e) conditionMessage(e))
  expect_match(e, "line 5")
  expect_false(grepl("SECRET", e))
})

# --- P1.4: DVH means and maxima carry their resolution into every status -------------------------

dvh_in <- function(dose, volume) list(mode = "dvh", value = data.frame(dose = dose, volume = volume))

test_that("P1.4: a coarse DVH mean has bounds 0.40-40.10 Gy and is indeterminate against <23 Gy", {
  r <- oar_row(lib, "parotid", dvh_in(c(0, 40, 50), c(100, 1, 0)), 20, 2.75, "HYHOPE")
  expect_equal(c(r$planned_lo, r$planned_hi), c(0.40, 40.10), tolerance = 1e-12)
  expect_match(r$status, "^indeterminate")
  expect_equal(c(r$margin_lo, r$margin_hi), c(23 - 40.10, 23 - 0.40), tolerance = 1e-12)
})

test_that("P1.4: a narrow mean interval that straddles the limit is indeterminate; bins wholly below or above are definite", {
  straddle <- oar_row(lib, "parotid", dvh_in(c(0, 22.94, 23.04), c(100, 100, 0)), 20, 2.75, "HYHOPE")
  expect_match(straddle$status, "^indeterminate")
  below <- oar_row(lib, "parotid", dvh_in(c(0, 10, 20), c(100, 50, 0)), 20, 2.75, "HYHOPE")
  expect_match(below$status, "^within")
  above <- oar_row(lib, "parotid", dvh_in(c(0, 30, 40), c(100, 100, 0)), 20, 2.75, "HYHOPE")
  expect_match(above$status, "^exceeds")
  eq <- oar_row(lib, "parotid", list(mode = "gy", value = 23), 20, 2.75, "HYHOPE")   # strict <: equality fails
  expect_match(eq$status, "^does not meet the source limit \\(equal to it")   # worded so since 4.8.1 (audit item 2.2)
  expect_identical(status_class(eq$status), "exceeds")
})

test_that("P1.4: an indeterminate maximum gets a margin interval, and an unresolved ordering names no binding organ", {
  t1 <- oar_table(lib, list(mandible = dvh_in(c(0, 54, 55), c(100, 100, 0))), 20, 2.75, "HYHOPE")
  m <- row_of(t1, "Mandible")
  expect_match(m$status, "^indeterminate")
  expect_true(is.na(m$margin_gy))
  expect_lt(m$margin_lo, 0); expect_gt(m$margin_hi, 0)
  # A second organ whose definite relative margin lies inside the mandible's interval: no unique binding organ.
  t2 <- oar_table(lib, list(mandible = dvh_in(c(0, 54, 55), c(100, 100, 0)),
                            brainstem = list(mode = "gy", value = 46)), 20, 2.75, "HYHOPE")
  expect_false(any(t2$binds_first))
  # A definite, clearly tighter organ still binds first.
  t3 <- oar_table(lib, list(mandible = list(mode = "gy", value = 40), brainstem = list(mode = "gy", value = 45.9)),
                  20, 2.75, "HYHOPE")
  expect_equal(t3$organ[t3$binds_first], "Brainstem")
})

test_that("P1.4: status_class never reads unknown or 'not assessed: ...' text as within", {
  expect_equal(status_class(c("not assessed: no verified constraint in this library", "something else", NA,
                              "within", "within 5% of the source limit", "exceeds the source limit",
                              "indeterminate at this DVH resolution")),
               c("not assessed", "not assessed", "not assessed", "within", "within", "exceeds", "indeterminate"))
})

# --- P2.1: rule identity, level and numerical protocol bands -------------------------------------

test_that("P2.1: mandible maxima at 20 fractions map to per-protocol, minor and major numerical bands", {
  band <- function(v) oar_row(lib, "mandible", list(mode = "gy", value = v), 20, 2.75, "HYHOPE")$protocol_band
  expect_equal(vapply(c(54.59, 54.60, 57.19, 57.20), band, ""),
               c("per protocol", "minor variation", "minor variation", "major deviation"))
})

test_that("P2.1: an organ without a minor band goes straight to the major band; a transferred table gets no band", {
  cord <- function(v, m = 20) oar_row(lib, "cord", list(mode = "gy", value = v), m, 2.75, "HYHOPE")$protocol_band
  expect_equal(cord(39.99), "per protocol")
  expect_equal(cord(40), "major deviation")
  expect_match(cord(39, m = 21), "not assigned.*21 fractions")
  expect_true(is.na(oar_row(lib, "cord", list(mode = "gy", value = 30), 20, 2.75, "QUANTEC")$protocol_band))
})

test_that("P2.1: each row carries its rule ID and level (mandatory or recommended)", {
  m <- oar_row(lib, "mandible", list(mode = "gy", value = 50), 20, 2.75, "HYHOPE")
  expect_equal(m$rule_id, "OAR043"); expect_equal(m$rule_level, "per_protocol")
  p <- oar_row(lib, "parotid", list(mode = "gy", value = 20), 20, 2.75, "HYHOPE")
  expect_equal(p$rule_level, "recommended")
})

test_that("P2.1: the library has one per-protocol or recommended row per HYHOPE organ, metric and table", {
  h <- lib[lib$library == "HYHOPE" & lib$level %in% c("per_protocol", "recommended"), ]
  key <- paste(h$organ, h$metric, h$n_fractions, h$level)
  expect_false(anyDuplicated(key) > 0)
  b <- lib[lib$library == "HYHOPE" & lib$level == "minor_deviation", ]
  pp <- lib[lib$library == "HYHOPE" & lib$level == "per_protocol", ]
  for (i in seq_len(nrow(b))) {
    base <- pp[pp$organ == b$organ[i] & pp$metric == b$metric[i] & pp$n_fractions == b$n_fractions[i], ]
    expect_equal(nrow(base), 1, info = b$id[i])
    expect_gte(b$limit_gy[i], base$limit_gy, label = b$id[i])
  }
})

test_that("P2.1: near a limit the display keeps enough digits to show which side it is on", {
  expect_equal(fmt_dose(54.59, 54.6), "54.59")
  expect_equal(fmt_dose(54.6, 54.6), "54.60")
  expect_equal(fmt_dose(40.04, 54.6), "40.0")
})

test_that("P2.1: the alpha/beta context names HYPNO only at HYPNO's values", {
  withr::local_dir(app_abs)
  st <- oar_settings()
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, oar_defaults)
    expect_match(as.character(output$context$html), "the HYPNO assumptions")
    session$setInputs(ab_cord = 1, ab_oar = 4)
    h <- as.character(output$context$html)
    expect_false(grepl("the HYPNO assumptions", h, fixed = TRUE)); expect_match(h, "set on this page")
  })
})

# --- P2.2: each page says which question it answers ----------------------------------------------

test_that("P2.2: the main list states that it does not use organ doses, on screen and in its download", {
  expect_match(MAIN_LIST_SCOPE, "does not use organ doses")
  expect_match(MAIN_LIST_SCOPE, "No patient toxicity probability")
  sc <- list(app_version = APP_VERSION, schema_version = "x", main_version = "y",
             standard = list(m = 35, d = 2, T = 47), dd = list(mode = "calibrated"), anchor = list(m = 35, d = 2, T = 47),
             margins = list(tumor = 5, early = 5, late = 5), grid = list(m_range = 5:30, d_step = 0.05, d_max = 8),
             support = list(status = "available"))
  expect_true(any(grepl("does not use organ doses", main_readme(sc, "abc"), fixed = TRUE)))
})

test_that("P2.2: the organ summary counts applicable, assessed, indeterminate and unassessed metrics", {
  t <- oar_table(lib, list(mandible = dvh_in(c(0, 54, 55), c(100, 100, 0)), parotid = list(mode = "gy", value = 20)),
                 20, 2.75, "HYHOPE")
  s <- oar_count_text(t, oar_coverage(lib, list(mandible = 1, parotid = 1), "HYHOPE"))
  expect_match(s, "2 entered")
  expect_match(s, "1 definite")
  expect_match(s, "1 indeterminate")
  expect_match(s, "mandatory")
})

# --- Early-trial metadata: the caveat quotes counts that the coded trial data reproduce -------------

test_that("early metadata: technique and adequate-observation counts match data/early_tox", {
  m <- utils::read.csv(file.path(app_abs, "data", "early_tox", "endpoint_mapping.csv"), stringsAsFactors = FALSE)
  a <- utils::read.csv(file.path(app_abs, "data", "early_tox", "arms.csv"), stringsAsFactors = FALSE)
  o <- utils::read.csv(file.path(app_abs, "data", "early_tox", "outcomes.csv"), stringsAsFactors = FALSE)
  pr <- m[m$in_primary == 1, ]
  pr$technique <- a$technique[match(pr$arm_id, a$arm_id)]
  pr$n <- as.numeric(o$denominator[match(pr$outcome_id, o$outcome_id)])
  imrt <- pr[pr$technique %in% c("IMRT", "VMAT"), ]
  adeq <- pr[pr$adequate_ascertainment == 1, ]
  got <- c(imrt_families = length(unique(imrt$family_id)), imrt_arms = nrow(imrt), imrt_patients = sum(imrt$n),
           all_families = length(unique(pr$family_id)), all_patients = sum(pr$n),
           adequate_families = length(unique(adeq$family_id)), adequate_arms = nrow(adeq), adequate_patients = sum(adeq$n),
           adequate_imrt = sum(adeq$technique %in% c("IMRT", "VMAT")))
  expect_equal(got, unlist(EARLY_FIT_TECHNIQUE_COUNTS)[names(got)])
  expect_match(early_fit_technique_caveat(), "5 of 22")
})

# --- P1.1 live in the app: both downloads record the digest of the library the app read -------------

test_that("P1.1 in the app: the candidate and uncertainty downloads record the library digest, and the search replays", {
  source(file.path(app_abs, "R", "uncertainty.R"), local = TRUE)
  defaults <- list(m = 20, d = 2.75, fx_week = "5", start_day = "1", skip_days = "", auto_T = TRUE, T = 26,
    comparator = "custom", ref_m = 35, ref_d = 2, ref_fx_week = "5", ref_auto_T = TRUE, ref_T = 47, min_gain = -3,
    preset = "d18", alpha = 0.35, ab = 10, lambda_di = 0.23, lambda_dd = 0.4, Tk = 28, g = 0, dd_mode = "calibrated",
    anchor_m = 35, anchor_d = 2, ab_e = 10, alpha_e = 0.35, Tp_e = 2.5, Tk_e = 7, chemo = FALSE, ab_l = 3,
    criterion = "both", rank_by = "worst", m_range = c(5, 34), min_days = 7, d_step = "0.05", d_max = 5,
    early_mode = "hypno", late_mode = "reference", tol_early = 0, tol_late = 0,
    `oar-library` = "QUANTEC", `oar-ab_cord` = 2, `oar-ab_oar` = 3, `oar-mode` = "percent",
    `oar-use_in_search` = TRUE, `oar-v_cord` = 50, `unc-variant` = "primary", `unc-tumor_crit` = "di",
    `unc-tox_source` = "fixed", `unc-tcp0` = 70, `unc-rule` = "min_q10", `unc-tox_share` = 90)
  unz <- function(f) { td <- tempfile("p11_"); dir.create(td); zip::unzip(f, exdir = td); td }
  shiny::testServer(app_abs, {
    do.call(session$setInputs, defaults)
    sc <- jsonlite::fromJSON(file.path(unz(output$download), "scenario.json"))
    expect_identical(sc$search$oar$constraints_sha256, sha_file(lib_path))
    expect_equal(in_dir(app_abs, rerun_scenario(sc))$m, suggestions()$m)
    su <- jsonlite::fromJSON(file.path(unz(output$`unc-download`), "scenario.json"))
    expect_identical(su$oar$constraints_sha256, sha_file(lib_path))
  })
})

test_that("P1.1: a migrated (reanalyzed) organ-limited file records the current library and then replays only with it", {
  root <- scratch_root()
  sc <- saved_scenario(root)
  sc$search$oar$constraints_sha256 <- NULL
  sc$schema_version <- "2"; sc$selection_version <- "2.6"; sc$equation_version <- "2.2"
  set_mandible_20(root, "52.0")                       # the library changed since the file was written
  mig <- in_dir(root, migrate_scenario(sc))
  expect_identical(mig$search$oar$constraints_sha256, sha_file(file.path(root, "data", "oar_constraints.csv")))
  expect_true(any(grepl("constraints_sha256", mig$migration$defaults_filled)))
  mig <- jsonlite::fromJSON(scenario_json(mig), simplifyVector = TRUE)
  expect_equal(NROW(attr(in_dir(root, rerun_scenario(mig)), "feasible")), 0)   # reanalyzed under 52.0 Gy: nothing qualifies
  set_mandible_20(root, "54.6")
  expect_error(in_dir(root, rerun_scenario(mig)), "constraint library")
})

# --- Decision 1 (2026-12-16): the main list says when its late limit also covers an organ ------------

test_that("Late coverage: the note is on the main list, and its claim holds for every listed schedule", {
  expect_true(grepl(LATE_COVERAGE_NOTE, MAIN_LIST_SCOPE, fixed = TRUE))
  # Reworded in 4.8.0 (review of 2026-12-23, 2.6): a point-level statement, with what it does not cover.
  expect_match(LATE_COVERAGE_NOTE, "For a tissue point at the same 0-100% of each prescription")
  expect_match(LATE_COVERAGE_NOTE, "Hot spots, different dose distributions and individual organ constraints")
  ab <- 3; std <- bed_late(35, 2, ab); lim <- 5
  g <- v4_regimens(default_params())$rows
  expect_gt(nrow(g), 0)
  organ <- function(m, d, f) bed_late(m, f * d, ab)
  for (f in seq(0.05, 1, by = 0.05)) {     # same fraction in both plans: within the limit for every listed schedule
    delta <- organ(g$m, g$d, f) - organ(35, 2, f)
    expect_true(all(delta <= pmax(0, bed_late(g$m, g$d, ab) - std) + 1e-9), info = f)
    expect_true(all(delta <= lim + 1e-9), info = f)
  }
  # a larger fraction in the new plan: 0.65 of 55 Gy in 20 vs 0.5 of 70 Gy in 35 gives +10.38 Gy3
  expect_equal(organ(20, 2.75, 0.65) - organ(35, 2, 0.5), 10.384375, tolerance = 1e-9)
  expect_gt(organ(20, 2.75, 0.65) - organ(35, 2, 0.5), lim)
})
