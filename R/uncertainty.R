# Parameter uncertainty (version 3). Requires R/bed_models.R.
#
# Tumor parameters come as joint posterior draws from the Bayesian refit of
# the 2018 Table 1 data (fit/fit_refit.py, files in draws/). DI and DD are
# separate models with separate draws; they are never averaged. Toxicity
# parameters (acute mucosa, late tissue, organ alpha/beta) have no joint data
# and are drawn from stated, assumption-based priors (toxicity_prior()).
#
# Every regimen and the comparison are evaluated under the SAME draws, so a
# difference carries the parameter correlation. Matrices are regimens (rows)
# x draws (columns). A draw in which a BED is not positive is not evaluable
# for that model: it is counted, reported, and never counted as meeting a
# criterion.

# 3.1 (2026-10-25 review): conservative score over the full ensemble with
# invalid draws as failures (M3); the screen's choice re-checked on all draws
# (M4); regular candidate calendar (S5); fixed toxicity uses the organ
# alpha/beta of the Organs at risk tab (S8); the organ policy is exported (S2).
# 3.2 (2026-10-26 review): draws regenerated after every conditional DD fit met the full gate
# (ESS included, R01) with an enforced identity chain (R02); organ mappings validated (R03).
# 3.3 (2026-12-23 review): the search evaluates every grid row on ALL draws (the 1,000-draw screen
# could discard a dose that qualifies on all draws, item 2.5); a regimen or baseline whose early BED
# cannot be evaluated gives unavailable toxicity shares, never zero (2.1); Fowler's model needs a
# positive baseline before the tolerance (2.2); DI-only and DD-only joint shares are recorded (2.4).
# 3.4 (audit of 2026-12-24): organ limits are compared draw by draw (2.1); the search carries its
# candidate calendar on every chunk (4.1); meets_toxicity and rankable are separate, and a joint-share
# "best" needs at least one draw evaluable under both models (5.2); an executed search with no row is a
# typed result; the comparison's dose and time flags are recorded (6.1); replay checks the recorded ID
# and the derived fields (5.4). The draws are unchanged.
UNCERTAINTY_VERSION <- "3.4"
DRAWS_MIN_VERSION <- "3.2"
DRAWS_DIR <- "draws"
UNC_VARIANT_KEYS <- c("primary", "paper_restrictions")
TOXICITY_SEED <- 20261021
TOXICITY_RNG <- "Mersenne-Twister/Inversion/Rejection"

draws_manifest <- function(dir = DRAWS_DIR)
  jsonlite::fromJSON(file.path(dir, "draws_manifest.json"), simplifyVector = FALSE)

# Range of dose per fraction in the tumor data the draws were fitted to,
# derived from the data file named in the draws manifest (not typed), so a
# change of data moves it.
tumor_data_support <- function(path = NULL, dir = DRAWS_DIR) {
  if (is.null(path)) {
    ds <- draws_manifest(dir)$dataset
    path <- file.path("data", if (is.null(ds)) "shuryak2018_table1.csv" else ds)
  }
  x <- utils::read.csv(path)
  list(d_min = min(x$dose_per_fraction_gy), d_max = max(x$dose_per_fraction_gy),
       T_min = min(x$total_time_days), T_max = max(x$total_time_days),
       n_arms = nrow(x), n_studies = length(unique(x$first_author)), file = basename(path))
}

# One two-sided check of a regimen against the range of the tumor data (review of 2026-12-23, item
# 2.6): dose per fraction and overall time are tested separately, below as well as above, with the same
# rule on every page and in every export. Being inside both ranges does not show that the combination
# of dose and time is supported by a trial.
outside_tumor_dose <- function(d, sup = tumor_data_support()) d > sup$d_max + 1e-9 | d < sup$d_min - 1e-9
outside_tumor_time <- function(T, sup = tumor_data_support()) T > sup$T_max + 1e-9 | T < sup$T_min - 1e-9
tumor_range_text <- function(d, T, sup = tumor_data_support()) {
  c(if (outside_tumor_dose(d, sup)) sprintf("%g Gy per fraction is outside the tumor data (%g-%g Gy per fraction)", d, sup$d_min, sup$d_max),
    if (outside_tumor_time(T, sup)) sprintf("%g days is outside the tumor data (%g-%g days overall)", T, sup$T_min, sup$T_max))
}

# The flags of a set of regimens and of their comparison, from one place (audit of 2026-12-24, item 6.1):
# every page, table and file uses these five columns, so a comparison outside the data is flagged as well
# as a candidate, and overall time as well as dose. outside_observed_range is their OR. "Inside" means
# inside each marginal range; it does not mean that the combination of dose and time was observed.
tumor_range_flags <- function(d, T, ref = NULL, sup = tumor_data_support()) {
  n <- length(d)
  f <- data.frame(outside_dose = outside_tumor_dose(d, sup), outside_time = outside_tumor_time(T, sup),
                  ref_outside_dose = rep(!is.null(ref) && outside_tumor_dose(ref$d, sup), n),
                  ref_outside_time = rep(!is.null(ref) && outside_tumor_time(ref$T, sup), n))
  f$outside_observed_range <- f$outside_dose | f$outside_time | f$ref_outside_dose | f$ref_outside_time
  f
}
# The same flags in words, one text per row ("" when inside all four).
tumor_range_label <- function(f) {
  part <- function(x, txt) ifelse(x, txt, NA_character_)
  m <- cbind(part(f$outside_dose, "dose per fraction"), part(f$outside_time, "overall time"),
             part(f$ref_outside_dose, "comparison dose per fraction"), part(f$ref_outside_time, "comparison overall time"))
  if (nrow(m) == 0) return(character())
  apply(m, 1, function(r) paste(r[!is.na(r)], collapse = "; "))
}
# Adds the five columns to a table of regimens (columns d, T), keeping its attributes; an attached
# "feasible" table gets them too.
add_range_flags <- function(x, ref, sup = tumor_data_support()) {
  put <- function(y) { f <- tumor_range_flags(y$d, y$T, ref, sup); for (k in names(f)) y[[k]] <- f[[k]]; y }
  x <- put(x)
  if (!is.null(attr(x, "feasible"))) attr(x, "feasible") <- put(attr(x, "feasible"))
  x
}
# The four bounds as recorded in a file.
tumor_range_record <- function(sup = tumor_data_support()) list(
  file = sup$file, dose_per_fraction_gy = c(sup$d_min, sup$d_max), overall_time_days = c(sup$T_min, sup$T_max),
  rule = "outside when below the lowest or above the highest value among the fitted trial arms; bounds inclusive",
  meaning = "observed marginal ranges of the tumor data; a regimen inside both can still have little joint support")
RANGE_HEADER <- "Outside the observed dose or time range of the tumor data"

# The trial-fit point scenario as a complete tumor profile (draws/refit_point_values.json,
# written by fit/export_draws.py). Returns list(ok, values, dd_values, summary, why); ok is
# FALSE, with the reason in why, when the
# file is missing or any of the six values is absent or not a positive finite number
# (g may be 0), so the app can start on scenario D18 and say why instead of labeling D18
# values as the refit (review 4.1, 2026-11-09).
refit_profile <- function(dir = DRAWS_DIR) {
  fail <- function(why) list(ok = FALSE, values = NULL, dd_values = NULL, summary = NULL, why = why)
  f <- file.path(dir, "refit_point_values.json")
  v <- tryCatch(jsonlite::fromJSON(f)$values, error = function(e) NULL)
  if (is.null(v)) return(fail(paste("cannot read", f)))
  num <- function(x) if (is.numeric(x) && length(x) == 1 && is.finite(x)) x else NA_real_
  pr <- list(alpha = num(v$di$alpha), ab = num(v$di$ab), lambda_di = num(v$di$lambda),
             lambda_dd = num(v$dd$lambda), Tk = num(v$di$Tk), g = num(v$di$g))
  dd <- list(alpha_dd = num(v$dd$alpha), lambda_dd = num(v$dd$lambda),
             c_over_alpha_dd = num(v$dd$c_over_alpha), g_dd = num(v$dd$g))
  bad <- c(names(pr)[is.na(unlist(pr)) | unlist(pr) < 0 | (unlist(pr) == 0 & names(pr) != "g")],
           names(dd)[is.na(unlist(dd)) | unlist(dd) < 0])
  if (length(bad)) return(fail(paste("missing or invalid value(s):", paste(unique(bad), collapse = ", "))))
  list(ok = TRUE, values = pr, dd_values = dd, why = "",
       summary = list(loss_per_day_after_onset = num(v$di$loss_per_day_after_onset),
                      growth_loss_per_day = num(v$di$growth_loss_per_day),
                      onset_dd_at_anchor = num(v$dd$onset_at_anchor_days)))
}

# The profile the app starts with: the trial-fit point scenario when it can be read,
# else scenario D18 (with the reason, shown on the main page).
startup_profile <- function(rp = refit_profile()) {
  if (isTRUE(rp$ok)) list(name = "refit", values = rp$values, why = "")
  else list(name = "d18", values = d18_profile(), why = rp$why)
}

# Read a draws file and check its columns and SHA-256 against the manifest.
load_draws <- function(model = c("di", "dd"), variant = "primary", dir = DRAWS_DIR) {
  model <- match.arg(model)
  f <- file.path(dir, sprintf("tumor_%s_%s.csv", model, variant))
  man <- draws_manifest(dir)
  key <- basename(f)
  bytes <- readBin(f, "raw", n = file.size(f))
  sha <- digest::digest(bytes, algo = "sha256", serialize = FALSE)
  if (is.null(man$files[[key]]) || !identical(man$files[[key]]$sha256, sha))
    stop("Draws file ", key, " does not match draws/draws_manifest.json (SHA-256).")
  # Draws from version 3.1 on carry their sampling diagnostics; a file whose fit
  # failed the release gate (divergences, R-hat, ESS, E-BFMI) is never used.
  if (!is.null(man$draws_version) && !isTRUE(man$files[[key]]$diagnostics$gate_pass))
    stop("Draws file ", key, " failed the sampling-diagnostic gate and is not used.")
  # From draws version 3.2 the recorded diagnostics are checked here against the gate itself,
  # ESS included, rather than trusting the gate_pass flag (review R01, 2026-10-26).
  # Draws older than 3.2 were accepted under a gate without ESS (review R01) and are refused.
  if (is.null(man$draws_version) || numeric_version(man$draws_version) < DRAWS_MIN_VERSION)
    stop("Draws file ", key, " is from draws version ", if (is.null(man$draws_version)) "unknown" else man$draws_version,
         "; this calculator needs ", DRAWS_MIN_VERSION, " or later (full diagnostic gate, ESS included).")
  {
    why <- draws_gate_failures(man$files[[key]]$diagnostics)
    if (length(why)) stop("Draws file ", key, " does not meet the sampling-diagnostic gate: ", paste(why, collapse = "; "), ".")
  }
  x <- utils::read.csv(f)
  need <- if (model == "di") c("alpha", "ab", "lambda", "Tk", "g") else
    c("alpha", "ab", "lambda", "c_over_alpha", "g")
  if (!all(need %in% names(x))) stop("Draws file ", key, " lacks columns: ", paste(setdiff(need, names(x)), collapse = ", "))
  if (any(!is.finite(as.matrix(x[need])))) stop("Draws file ", key, " has non-finite values.")
  x <- x[need]   # subset first: subsetting a data frame drops attributes
  attr(x, "sha256") <- sha
  attr(x, "file") <- key
  # Monte Carlo benchmark size: the number of distinct DI draws (3.1 files repeat
  # each DI draw across its paired DD draws), else the fit's minimum bulk ESS.
  attr(x, "ess") <- if (!is.null(man$files[[key]]$n_distinct_di_draws)) man$files[[key]]$n_distinct_di_draws else man$files[[key]]$min_ess_bulk
  x
}

# The diagnostic gate of fit/gate.py, applied to a manifest's recorded diagnostics (DI keys,
# or the per-fit minima of the conditional DD fits). Missing values fail.
DRAWS_GATE <- list(max_rhat = 1.01, min_ess = 400, min_ebfmi = 0.3)
draws_gate_failures <- function(dg) {
  # One finite number per diagnostic, or NA (fails): +Inf ESS or -Inf R-hat used to satisfy the
  # inequalities below, and a negative count is invalid, not better (review F02 of 2026-10-26).
  g <- function(...) {
    for (k in c(...)) if (!is.null(dg[[k]])) {
      x <- suppressWarnings(as.numeric(dg[[k]]))
      return(if (length(x) == 1 && !is.logical(dg[[k]]) && is.finite(x)) x else NA_real_)
    }
    NA_real_
  }
  v <- c(divergences = g("divergences"), treedepth_hits = g("treedepth_hits"), max_rhat = g("max_rhat"),
         ess_bulk = g("min_ess_bulk", "min_ess_bulk_per_fit"), ess_tail = g("min_ess_tail", "min_ess_tail_per_fit"),
         ebfmi = g("min_ebfmi"))
  ok <- c(divergences = v[["divergences"]] == 0, treedepth_hits = v[["treedepth_hits"]] == 0,
          max_rhat = v[["max_rhat"]] > 0 && v[["max_rhat"]] <= DRAWS_GATE$max_rhat, ess_bulk = v[["ess_bulk"]] >= DRAWS_GATE$min_ess,
          ess_tail = v[["ess_tail"]] >= DRAWS_GATE$min_ess, ebfmi = v[["ebfmi"]] >= DRAWS_GATE$min_ebfmi)
  ok[is.na(ok)] <- FALSE
  sprintf("%s %s", names(ok)[!ok], format(v[!ok], digits = 4))
}

# Unit of a tumor BED difference over draws: Gy at alpha/beta 10 only when every
# draw has alpha/beta 10; otherwise the threshold applies at each draw's alpha/beta.
draws_bed_unit <- function(dr) {
  if (all(abs(dr$ab - 10) < 1e-9)) "Gy\u2081\u2080" else "Gy, \u03b1/\u03b2 varies by draw"
}

# --- vectorized BEDs: regimens (m, d, T vectors) x draws -------------------

bed_lq_mat <- function(m, d, ab) outer(m * d, rep(1, length(ab))) + outer(m * d^2, 1 / ab)

# DI tumor BED for every regimen and draw. dr: data frame with alpha, ab,
# lambda, Tk and g (one row per draw).
bed_di_draws <- function(m, d, T, dr) {
  K <- bed_lq_mat(m, d, dr$ab)
  hinge <- smooth_max0(outer(T, dr$Tk, "-"))
  K - sweep(hinge, 2, dr$lambda / dr$alpha, "*") - outer(T, dr$g / dr$alpha)
}

# DD tumor BED with the fitted onset constant c_over_alpha (= C/alpha) of each draw.
bed_dd_draws <- function(m, d, T, dr) {
  K <- bed_lq_mat(m, d, dr$ab)
  Tm <- matrix(T, nrow(K), ncol(K))
  pk <- -expm1(-sweep(K, 2, dr$alpha, "*") / Tm)
  onset <- sweep(Tm / K, 2, dr$c_over_alpha, "*")
  K - sweep(pk * smooth_max0(Tm - onset), 2, dr$lambda / dr$alpha, "*") -
    outer(T, dr$g / dr$alpha)
}

# Acute (Fowler-type) BED for every regimen and draw; T is inclusive and is
# converted to the elapsed clock as in compute_all().
bed_early_draws <- function(m, d, T, tx, cal = NULL) {
  if (!is.null(tx$r_e)) {                                   # research mode: fitted model, no hinge smoothing
    if (is.null(cal)) cal <- if (is.null(attr(tx, "calendar"))) default_calendar() else attr(tx, "calendar")
    S <- early_repair_S(m, T, cal, tx$h_e[1])
    hinge <- pmax(0, acute_model_time(T, "elapsed") - tx$Tk_e[1])
    return(matrix(m * d, length(m), nrow(tx)) + outer(S * d^2, 1 / tx$ab_e) - outer(hinge, tx$r_e))
  }
  K <- bed_lq_mat(m, d, tx$ab_e)
  K - sweep(smooth_max0(outer(acute_model_time(T), tx$Tk_e, "-")), 2, tx$lambda_e / tx$alpha_e, "*")
}

bed_late_draws <- function(m, d, ab_l) bed_lq_mat(m, d, ab_l)

# --- research mode: the trial-count fit of early toxicity (2026-11-11) --------------------------

EARLY_FIT_MANIFEST <- "early_fit_manifest.json"
EARLY_FIT_FILE <- "early_fit_draws.csv"

# The fitted model's manifest, joint draws and point values, or ok = FALSE with a reason. The
# draws file must match the sha256 in its manifest; anything else makes research mode unavailable.
EARLY_FIT_SCHEMA <- "early-fit-package-1"
EARLY_FIT_EVALUATOR <- "early-bed-fit-1"
# Gate thresholds (as in tools/early_tox/export_fit_for_app.py GATE) and the type and support each
# recorded diagnostic must have before it is compared with them (review B01, 2026-11-12).
EARLY_GATE <- list(rhat_max = 1.01, ess_min = 400, ebfmi_min = 0.3)
is_text1 <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
is_num1 <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
early_gate_problem <- function(g) {
  if (!is.list(g)) return("the recorded diagnostics are missing")
  if (!(is.logical(g$passed) && length(g$passed) == 1L && !is.na(g$passed))) return("diagnostic passed is not a boolean")
  if (!(is_num1(g$divergences) && g$divergences >= 0 && g$divergences == round(g$divergences)))
    return("diagnostic divergences is not a non-negative integer count")
  for (k in c("rhat", "ess_bulk", "ess_tail", "ebfmi_min"))
    if (!(is_num1(g[[k]]) && g[[k]] > 0)) return(paste("diagnostic", k, "is not a finite positive number"))
  ""
}

# The fitted model's package (manifest, joint draws, point values), fully validated (review R5), or
# ok = FALSE with a reason. Never throws: a malformed package makes research mode unavailable.
load_early_fit <- function(dir = DRAWS_DIR) {
  fail <- function(why) list(ok = FALSE, reason = why)
  mp <- file.path(dir, EARLY_FIT_MANIFEST); dp <- file.path(dir, EARLY_FIT_FILE)
  if (!file.exists(mp) || !file.exists(dp)) return(fail("the fitted early-toxicity files are not installed"))
  tryCatch({
    man <- jsonlite::fromJSON(mp, simplifyVector = FALSE)
    need <- function(ok, what) if (!isTRUE(ok)) stop(what, call. = FALSE)
    need(identical(man$schema, EARLY_FIT_SCHEMA), "unknown package schema")
    # The evaluator ID is the token before the first colon, matched exactly (review B01: a prefix
    # match accepted "early-bed-fit-10").
    need(is_text1(man$evaluator) && identical(sub(":.*$", "", man$evaluator), EARLY_FIT_EVALUATOR), "unsupported evaluator")
    need(is_text1(man$model_id) && grepl("^early-fit-[0-9a-f]{12}$", man$model_id), "missing or malformed model identity")
    need(is_text1(man$source_identity) && grepl("^[0-9a-f]{64}$", man$source_identity) &&
         startsWith(man$source_identity, sub("^early-fit-", "", man$model_id)), "missing or malformed source identity")
    fx <- man$fixed
    need(identical(fx$hinge, "exact") && identical(fx$clock, "elapsed days") &&
         identical(as.numeric(fx$Tk_e_elapsed_days), 7) && identical(as.numeric(fx$repair_halftime_h), 3.2),
         "unsupported evaluator settings")
    g <- man$gate
    bad <- early_gate_problem(g)
    need(!nzchar(bad), bad)
    need(isTRUE(g$passed) && g$divergences == 0 && g$rhat < EARLY_GATE$rhat_max && g$ess_bulk > EARLY_GATE$ess_min &&
         g$ess_tail > EARLY_GATE$ess_min && g$ebfmi_min >= EARLY_GATE$ebfmi_min,
         "its recorded diagnostics do not meet the gate")
    got <- digest::digest(readBin(dp, "raw", n = file.size(dp)), algo = "sha256", serialize = FALSE)
    need(identical(got, man$files[[EARLY_FIT_FILE]]$sha256), "the draws do not match their manifest")
    need(is.character(man$files[["early_fit_trials.csv"]]$sha256), "the trial list is not in the manifest")
    dr <- utils::read.csv(dp)
    cols <- c("ab_e", "r_e", "kappa")
    need(all(cols %in% names(dr)) && nrow(dr) == man$n_draws && nrow(dr) == 4000 &&
         all(is.finite(as.matrix(dr[cols]))) && all(as.matrix(dr[cols]) > 0), "the draws are incomplete or out of range")
    pt <- man$point_values
    for (k in c("ab_e", "r_e"))
      need(is.numeric(pt[[k]]) && abs(pt[[k]] - stats::median(dr[[k]])) <= 5e-4 * max(1, abs(stats::median(dr[[k]]))),
           paste("the point value", k, "is not the median of the draws"))
    list(ok = TRUE, manifest = man, draws = dr, model_id = man$model_id, draws_sha256 = got,
         package_sha256 = digest::digest(readBin(mp, "raw", n = file.size(mp)), algo = "sha256", serialize = FALSE),
         point = list(ab_e = pt$ab_e, r_e = pt$r_e, Tk_e = fx$Tk_e_elapsed_days, h_e = fx$repair_halftime_h))
  }, error = function(e) fail(paste("the fitted early-toxicity package is invalid:", conditionMessage(e))))
}

# The early-toxicity parameters of research mode (point values) merged into a parameter list.
fitted_early_params <- function(p, fit, calendar = default_calendar())
  modifyList(p, c(fit$point, list(early_model = "fitted", early_model_id = fit$model_id, calendar_e = calendar,
                                  early_draws_sha256 = fit$draws_sha256, early_package_sha256 = fit$package_sha256)))

# n toxicity draws for research mode: late and organ values from the stated priors (same seed as
# Fowler mode), early values from the fitted joint posterior (all 4,000 in order when n = 4,000,
# otherwise a seeded subsample). Each row keeps its own ab_e and r_e together.
early_fit_toxicity_draws <- function(n, fit, seed = TOXICITY_SEED) {
  base <- toxicity_draws(n, seed)
  k <- nrow(fit$draws)
  idx <- if (n == k) seq_len(k) else {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
    RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(seed + 1)
    sample.int(k, n, replace = n > k)
  }
  base$ab_e <- fit$draws$ab_e[idx]
  base$r_e <- fit$draws$r_e[idx]
  base$Tk_e <- fit$point$Tk_e
  base$h_e <- fit$point$h_e
  base$alpha_e <- NA_real_; base$lambda_e <- NA_real_; base$Tp_e <- NA_real_
  attr(base, "early_model") <- "fitted"
  attr(base, "early_model_id") <- fit$model_id
  base
}

# --- toxicity priors (assumption-based) -------------------------------------

# Stated priors for parameters without joint data. Each is lognormal or
# uniform with a source note. Organ alpha/beta values feed the OAR module.
toxicity_prior <- function() {
  list(
    ab_e = list(dist = "lognormal", median = 10, sd_log = 0.354,
                note = "Acute mucosa α/β, 95% 5-20 Gy around Fowler's 10 Gy (assumption)."),
    alpha_e = list(dist = "uniform", lo = 0.30, hi = 0.40,
                   note = "Mucosal α: Hartley 2011 used 0.3/Gy, Fowler 2003 0.35/Gy (assumed range)."),
    Tp_e = list(dist = "uniform", lo = 2.0, hi = 4.0,
                note = "Mucosal doubling time: Fowler 2003 2.5 d; range assumed."),
    Tk_e = list(dist = "uniform", lo = 7, hi = 19,
                note = "Mucosal onset (elapsed days), analyst sensitivity prior: Fowler 2003 day 7; Pardo-Montero 2021 refitted Tk 19.44 inclusive days (about 18.4 elapsed) jointly with other parameters. Neither is a direct biological range."),
    ab_l = list(dist = "lognormal", median = 3, sd_log = 0.207,
                note = "Late head and neck tissue α/β, 95% 2-4.5 Gy around 3 Gy (Stuschke 1999 reported 3.3-4.0 for grade 2+ late effects)."),
    ab_cord = list(dist = "lognormal", median = 1.32, sd_log = 0.212,
                   note = "Spinal cord and brainstem α/β, 95% 0.87-2 Gy: Kirkpatrick 2010 (QUANTEC) 0.87 Gy; HYPNO used 2 Gy."),
    ab_oar = list(dist = "lognormal", median = 3, sd_log = 0.207,
                  note = "Other organs at risk α/β, 95% 2-4.5 Gy around HYPNO's 3 Gy (assumption)."))
}

draw_from <- function(spec, n) {
  switch(spec$dist,
    lognormal = exp(log(spec$median) + spec$sd_log * stats::rnorm(n)),
    uniform = stats::runif(n, spec$lo, spec$hi),
    stop("unknown prior: ", spec$dist))
}

# n toxicity draws with a fixed seed and generator (recorded in exports).
toxicity_draws <- function(n, seed = TOXICITY_SEED, prior = toxicity_prior()) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  out <- data.frame(ab_e = draw_from(prior$ab_e, n), alpha_e = draw_from(prior$alpha_e, n),
                    Tp_e = draw_from(prior$Tp_e, n), Tk_e = draw_from(prior$Tk_e, n),
                    ab_l = draw_from(prior$ab_l, n), ab_cord = draw_from(prior$ab_cord, n),
                    ab_oar = draw_from(prior$ab_oar, n))
  out$lambda_e <- log(2) / out$Tp_e
  out
}

# Toxicity draws that reproduce one deterministic parameter set exactly
# (used for the "fixed toxicity" option and for tests). organ_ab: the organ
# alpha/beta values (cord and brainstem, other organs) of the Organs at risk
# tab, so a fixed draw gives the tab's own organ check.
fixed_toxicity_draws <- function(p, n, organ_ab = c(cord = 2, oar = 3)) {
  if (early_is_relative(p)) {
    out <- data.frame(ab_e = rep(p$ab_e, n), r_e = p$r_e, Tk_e = p$Tk_e, h_e = p$h_e, ab_l = p$ab_l,
                      ab_cord = organ_ab[["cord"]], ab_oar = organ_ab[["oar"]],
                      alpha_e = NA_real_, lambda_e = NA_real_, Tp_e = NA_real_)
    attr(out, "early_model") <- "fitted"
    return(out)
  }
  data.frame(ab_e = rep(p$ab_e, n), alpha_e = p$alpha_e, Tp_e = log(2) / p$lambda_e,
             Tk_e = p$Tk_e, ab_l = p$ab_l, ab_cord = organ_ab[["cord"]], ab_oar = organ_ab[["oar"]],
             lambda_e = p$lambda_e)
}

# --- propagation -------------------------------------------------------------

# Tumor BED differences of regimens from a comparison under each model's
# draws. Returns matrices delta_di and delta_dd (NA where not evaluable) and
# the raw BEDs. ref: list(m, d, T).
tumor_deltas <- function(regs, ref, di, dd) {
  b_di <- bed_di_draws(regs$m, regs$d, regs$T, di)
  r_di <- bed_di_draws(ref$m, ref$d, ref$T, di)[1, ]
  b_dd <- bed_dd_draws(regs$m, regs$d, regs$T, dd)
  r_dd <- bed_dd_draws(ref$m, ref$d, ref$T, dd)[1, ]
  ok <- function(b, r) is.finite(b) & b > 0 & matrix(is.finite(r) & r > 0, nrow(b), ncol(b), byrow = TRUE)
  v_di <- ok(b_di, r_di); v_dd <- ok(b_dd, r_dd)
  d_di <- sweep(b_di, 2, r_di); d_di[!v_di] <- NA
  d_dd <- sweep(b_dd, 2, r_dd); d_dd[!v_dd] <- NA
  list(delta_di = d_di, delta_dd = d_dd, valid_di = v_di, valid_dd = v_dd,
       ref_di = r_di, ref_dd = r_dd)
}

# Toxicity check per regimen and draw. limits: list(early = list(mode, tol),
# late = list(mode, tol)); modes "hypno" (55 Gy/20 under the same draw) or
# "reference" (the comparison under the same draw, plus tol). oar: optional
# matrix (regimens x draws) of logical OAR status from oar_status_draws().
toxicity_ok_draws <- function(regs, ref, tx, limits, oar = NULL) {
  hy <- comparator_presets()$hypno_test
  relative <- !is.null(tx$r_e)                             # research mode: compared with the standard only
  # The baseline of the early limit, before any tolerance. Fowler's model needs it positive (review of
  # 2026-12-23, item 2.2): a comparison whose early BED is not positive cannot be a limit, whatever is
  # added to it. The trial-count fit is a relative score and needs only a finite value.
  base_raw <- switch(limits$early$mode,
    hypno = bed_early_draws(hy$m, hy$d, hy$T, tx, regimen_calendar(hy))[1, ],
    reference = bed_early_draws(ref$m, ref$d, ref$T, tx, regimen_calendar(ref))[1, ],
    stop("Under uncertainty the early limit must be 'hypno' or 'reference' (the Fowler and Fenwick limits are tied to fixed parameter values)."))
  base_ok <- is.finite(base_raw) & (relative | base_raw > 0)
  base_early <- base_raw + if (identical(limits$early$mode, "reference")) limits$early$tol else 0
  base_late <- switch(limits$late$mode,
    hypno = bed_late_draws(hy$m, hy$d, tx$ab_l)[1, ],
    reference = bed_late_draws(ref$m, ref$d, tx$ab_l)[1, ] + limits$late$tol,
    stop("unknown late limit: ", limits$late$mode))
  e <- bed_early_draws(regs$m, regs$d, regs$T, tx, attr(regs, "calendar"))   # the regimen's own dates (review R3)
  l <- bed_late_draws(regs$m, regs$d, tx$ab_l)
  e_ok <- is.finite(e) & (relative | e > 0)
  valid_e <- e_ok & matrix(base_ok, nrow(e), ncol(e), byrow = TRUE)
  ok_e <- valid_e & sweep(e, 2, base_early + 1e-9, "<=")
  ok_e[is.na(ok_e)] <- FALSE
  ok_l <- sweep(l, 2, base_late + 1e-9, "<=")
  out <- ok_e & ok_l
  if (!is.null(oar)) out <- out & oar
  # A regimen whose early BED cannot be evaluated under ANY draw was not given a valid configuration
  # (with the trial-count fit: treatment dates that do not give the stated overall time; review item
  # 2.1). That is different from single invalid draws under a valid configuration: its toxicity
  # shares are unavailable (NA), never a measured zero.
  available <- rowSums(valid_e) > 0
  list(ok = out, early_ok = ok_e, late_ok = ok_l, early_available = available,
       n_invalid_early = rowSums(!valid_e),
       early_reason = ifelse(available, "", if (!any(base_ok)) "the early limit's baseline is not evaluable" else
         "the regimen's early BED is not evaluable"))
}

q_or_na <- function(x, p) if (all(is.na(x))) NA_real_ else unname(stats::quantile(x, p, na.rm = TRUE, type = 7))

# Lower quantile of the FULL ensemble, with not-evaluable draws (NA) counted
# as failures below every evaluable value. Type 7 interpolates between the
# sorted values at floor(h) and floor(h) + 1, h = (n - 1) p + 1. The result is
# defined only when both lie among the evaluable draws; otherwise it is NA
# ("unavailable"). Raw values, negative ones included, are never floored.
q_full_ensemble <- function(x, p) {
  n <- length(x); k <- sum(is.na(x))
  h <- (n - 1) * p + 1
  if (n == 0 || floor(h) <= k) return(NA_real_)
  v <- sort(x[!is.na(x)])
  lo <- floor(h) - k; hi <- min(lo + 1, length(v))
  v[lo] + (h - floor(h)) * (v[hi] - v[lo])
}

# Summary per regimen. threshold: minimum tumor BED change (Gy) under each
# model. Shares are over ALL draws: a draw that is not evaluable does not
# meet any criterion and is counted in n_invalid_*. min_q10, the conservative
# score, is the 10th percentile of min(dDI, dDD) over ALL draws, with a draw
# not evaluable under either model counted as a failure (q_full_ensemble);
# n_valid_both counts the draws evaluable under both models.
summarize_draws <- function(regs, td, tox = NULL, threshold = 0) {
  n <- ncol(td$delta_di)
  meet_di <- td$valid_di & td$delta_di >= threshold - 1e-9; meet_di[is.na(meet_di)] <- FALSE
  meet_dd <- td$valid_dd & td$delta_dd >= threshold - 1e-9; meet_dd[is.na(meet_dd)] <- FALSE
  both <- meet_di & meet_dd
  probs <- c(.025, .10, .5, .90, .975)
  qs <- function(x) t(apply(x, 1, function(r) if (all(is.na(r))) rep(NA_real_, length(probs)) else
    stats::quantile(r, probs, na.rm = TRUE, names = FALSE, type = 7)))
  qi <- qs(td$delta_di); qd <- qs(td$delta_dd)
  dmin <- pmin(td$delta_di, td$delta_dd)
  out <- data.frame(m = regs$m, d = regs$d, T = regs$T, n_draws = n,
    di_q025 = qi[, 1], di_q10 = qi[, 2], di_median = qi[, 3], di_q90 = qi[, 4], di_q975 = qi[, 5],
    dd_q025 = qd[, 1], dd_q10 = qd[, 2], dd_median = qd[, 3], dd_q90 = qd[, 4], dd_q975 = qd[, 5],
    min_q10 = apply(dmin, 1, q_full_ensemble, p = .10),
    share_di = rowMeans(meet_di), share_dd = rowMeans(meet_dd), share_both = rowMeans(both),
    n_invalid_di = rowSums(!td$valid_di), n_invalid_dd = rowSums(!td$valid_dd),
    n_valid_both = rowSums(td$valid_di & td$valid_dd))
  if (!is.null(tox)) {
    # Joint shares are intersections draw by draw, never products of marginal shares. share_joint is
    # the both-models share (its meaning since version 3); the DI-only and DD-only joint shares are
    # recorded beside it so a file holds the joint share of whichever criterion was shown (review of
    # 2026-12-23, item 2.4).
    avail <- if (is.null(tox$early_available)) rep(TRUE, nrow(out)) else tox$early_available
    na_if <- function(x) ifelse(avail, x, NA_real_)
    out$share_tox <- na_if(rowMeans(tox$ok))
    out$share_joint <- na_if(rowMeans(both & tox$ok))
    out$share_joint_di <- na_if(rowMeans(meet_di & tox$ok))
    out$share_joint_dd <- na_if(rowMeans(meet_dd & tox$ok))
    out$share_joint_both <- out$share_joint
    out$n_invalid_early <- if (is.null(tox$n_invalid_early)) 0L else tox$n_invalid_early
    out$tox_status <- ifelse(avail, "evaluated", paste("not evaluable:", if (is.null(tox$early_reason)) "" else tox$early_reason))
  }
  out
}

# Tumor control under each draw, CONDITIONAL on a stated control rate tcp0 for
# the comparison: with TCP = exp(-K S), a BED difference scales S by
# exp(-alpha * delta), so TCP = tcp0 ^ exp(-alpha * delta). alpha is the refit's
# (population-level) value of the same draw.
tcp_given_control <- function(delta, alpha, tcp0) {
  stopifnot(tcp0 > 0, tcp0 < 1)
  tcp0^exp(-sweep(delta, 2, alpha, "*"))
}

# The conditional control table of the Uncertainty page as numbers (review of 2026-12-23, T4), so the
# page, the download and the replay show the same values. Rows: the evaluated regimen under DI and
# under DD, each BED difference paired with the alpha of its own draw; and, when margin is given, an
# illustration of what a difference of exactly that many Gy would mean at the same baseline. Changes
# are percentage points from the stated baseline, with the central 80% range over evaluable draws.
# The baseline and its horizon are the user's assumption and are shared by both regimens; baseline,
# endpoint, residual and transfer uncertainty are not included. Not a forecast for a patient.
conditional_control <- function(td, alpha_di, alpha_dd, tcp0_percent, margin = NULL) {
  if (!is.numeric(tcp0_percent) || length(tcp0_percent) != 1 || !is.finite(tcp0_percent) || tcp0_percent < 1 || tcp0_percent > 99)
    stop("The control rate of the comparison must be between 1% and 99%.", call. = FALSE)
  one <- function(delta, alpha, label) {
    x <- 100 * tcp_given_control(delta, alpha, tcp0_percent / 100)[1, ] - tcp0_percent
    ok <- is.finite(x)
    q <- if (!any(ok)) rep(NA_real_, 3) else stats::quantile(x[ok], c(.1, .5, .9), names = FALSE, type = 7)
    data.frame(row = label, baseline_percent = tcp0_percent, change_q10 = q[1], change_median = q[2], change_q90 = q[3],
               interval = "central 80% of evaluable draws", n_valid = sum(ok), n_draws = length(x), stringsAsFactors = FALSE)
  }
  out <- rbind(one(td$delta_di, alpha_di, "DI (refit): evaluated regimen"),
               one(td$delta_dd, alpha_dd, "DD (calibrated to DI): evaluated regimen"))
  # The margin row is hypothetical: a difference of exactly `margin` Gy under every DI draw's alpha,
  # whatever the evaluated regimen does. A margin of zero is shown as what it is, no change (audit of
  # 2026-12-24, item 6.3): the row used to be dropped at zero while the page still described it.
  if (!is.null(margin) && is.finite(margin))
    out <- rbind(out, one(matrix(margin, 1, length(alpha_di)), alpha_di,
                          sprintf("Hypothetical illustration of the margin: a tumor BED difference of exactly %s Gy",
                                  if (margin == 0) "0" else sprintf("%+g", margin))))
  out
}

# Display rules: shares to 5 percentage points, "<5%" and ">95%" at the ends.
fmt_share <- function(x) {
  ifelse(is.na(x), "not available",
    ifelse(x < 0.05, "<5%", ifelse(x > 0.95, ">95%", sprintf("%d%%", as.integer(round(x * 20) * 5)))))
}
# Share within the toxicity limits for the search table. At the ends, and within 5 points of the
# required share, it also gives the count; near the requirement it gives one decimal and says which
# side of it the row is on (review M03 of 2026-10-26: 88.7% and 90.3% both displayed as "90%").
fmt_tox_share <- function(x, n, req) {
  cnt <- round(x * n)
  near <- !is.na(x) & abs(x - req) < 0.05
  ends <- !is.na(x) & (x < 0.05 | x > 0.95) & !near
  side <- ifelse(x >= req - 1e-12, "meets", "below")
  ifelse(near, sprintf("%.1f%% (%d of %d; %s the required %g%%)", 100 * x, cnt, n, side, 100 * req),
         ifelse(ends, sprintf("%s (%d of %d)", fmt_share(x), cnt, n), fmt_share(x)))
}
# BEDs in summaries to 0.5 Gy.
round_half <- function(x) round(x * 2) / 2
fmt_half <- function(x, plus = TRUE) ifelse(is.na(x), "n/a", sprintf(if (plus) "%+.1f" else "%.1f", round_half(x)))

# Monte Carlo standard error of a share with effective sample size ess.
share_mcse <- function(p, ess) sqrt(p * (1 - p) / ess)

# --- search under uncertainty ------------------------------------------------

# Candidate grid like suggest_regimens(), on the regular candidate calendar
# (candidate_calendar(): skipped days are never applied to candidates).
regimen_grid <- function(ref, m_range, d_step, d_max, min_days_saved, calendar = default_calendar()) {
  calendar <- candidate_calendar(calendar)
  d_start <- ceiling((ref$d + 1e-9) / d_step) * d_step
  if (d_start > d_max + 1e-9) return(data.frame(m = integer(), d = numeric(), T = numeric()))
  d_grid <- round(seq(d_start, d_max + 1e-9, by = d_step), 6)
  g <- expand.grid(d = d_grid, m = m_range)
  Tm <- schedule_time(m_range, calendar$fx_per_week, calendar$start_weekday, calendar$skip_days)
  g$T <- Tm[match(g$m, m_range)]
  g <- g[g$T <= ref$T - min_days_saved, c("m", "d", "T"), drop = FALSE]
  rownames(g) <- NULL
  g
}

# Selection rules, stated before the search is run:
#   "min_q10"     highest 10th percentile of the smaller of dDI and dDD (per draw)
#   "share_joint" highest share of draws meeting the tumor threshold under both
#                 models AND every toxicity limit
SELECTION_RULES <- c("min_q10", "share_joint")
# Near-ties: another eligible dose of the same fraction number whose score is within this distance of
# the listed one. With 4,000 draws (1,000 distinct DI draws) a difference this small is not a
# meaningful preference, so the listed row is flagged and its alternatives are named.
NEAR_TIE <- c(min_q10 = 0.1, share_joint = 0.005)

# Uncertainty-aware search. For each number of fractions it lists the dose per
# fraction chosen by `rule` among regimens whose share of draws meeting all
# toxicity limits is at least tox_share_min, and returns the full grid
# summary as attribute "grid" so neighbors can be shown. The per-draw maximum
# is never reported (it is optimistic by construction).
uncertain_search <- function(ref, di, dd, tx, limits, threshold = 0, rule = "min_q10",
                             m_range = 5:34, d_step = 0.05, d_max = 5, min_days_saved = 1,
                             calendar = default_calendar(), tox_share_min = 0.9, chunk = 250,
                             oar_fun = NULL, progress = NULL) {
  stopifnot(rule %in% SELECTION_RULES)
  cand_cal <- candidate_calendar(calendar)
  tx_cal <- attr(tx, "calendar")
  if (!is.null(tx_cal) && !identical(calendar_text(candidate_calendar(tx_cal)), calendar_text(cand_cal)))
    stop("The search calendar (", calendar_text(cand_cal), ") differs from the calendar carried by the toxicity draws (",
         calendar_text(candidate_calendar(tx_cal)), "). Give one candidate calendar.", call. = FALSE)
  g <- regimen_grid(ref, m_range, d_step, d_max, min_days_saved, calendar)
  if (nrow(g) == 0) {
    # An executed search with no grid is a result, with its reason and the settings to replay it (audit of
    # 2026-12-24, item 5.2): a typed frame with no rows, never NULL.
    n_dose <- nrow(regimen_grid(ref, m_range, d_step, d_max, -Inf, calendar))
    best <- empty_search_frame()
    return(structure(best, grid = best, rule = rule, reason = if (n_dose == 0) "empty_dose_range" else "no_shorter_regimen",
                     counts = search_counts(best, 0L, n_dose)))
  }
  parts <- lapply(split(seq_len(nrow(g)), ceiling(seq_len(nrow(g)) / chunk)), function(ix) {
    r <- g[ix, , drop = FALSE]
    # Each chunk carries the calendar the grid's overall times were built on (audit of 2026-12-24, item
    # 4.1). Subsetting dropped it, so the candidates' treatment dates came from a hidden attribute of the
    # toxicity draws, or from Monday, five fractions a week, when a direct caller did not set one.
    attr(r, "calendar") <- cand_cal
    td <- tumor_deltas(r, ref, di, dd)
    oar <- if (is.null(oar_fun)) NULL else oar_fun(r, tx)
    tox <- toxicity_ok_draws(r, ref, tx, limits, oar)
    if (is.function(progress)) progress(max(ix) / nrow(g))
    summarize_draws(r, td, tox, threshold)
  })
  s <- do.call(rbind, parts)
  rownames(s) <- NULL
  s$score <- if (rule == "min_q10") s$min_q10 else s$share_joint
  # Two separate questions (audit item 5.2). meets_toxicity: the required share of draws is within every
  # limit. rankable: the ranking score exists; for the joint-share rule at least one draw must be
  # evaluable under both tumor models, since a score of 0 with nothing evaluable is not "0 of 4,000".
  # A dose is listed only when both hold; a search where doses meet toxicity and none can be ranked says so.
  s$meets_toxicity <- !is.na(s$share_tox) & s$share_tox >= tox_share_min - 1e-12
  s$rankable <- is.finite(s$score) & (rule != "share_joint" | s$n_valid_both > 0)
  s$eligible <- s$meets_toxicity & s$rankable
  # outside_data is the candidate's dose per fraction (its name since 4.8.0); the comparison's two flags
  # and the OR of all four follow (audit item 6.1).
  fl <- tumor_range_flags(s$d, s$T, ref)
  s$outside_data <- fl$outside_dose
  s$outside_time <- fl$outside_time
  s$ref_outside_dose <- fl$ref_outside_dose
  s$ref_outside_time <- fl$ref_outside_time
  s$outside_observed_range <- fl$outside_observed_range
  best <- s[s$eligible, , drop = FALSE]
  best <- best[order(best$m, -best$score, best$d), , drop = FALSE]
  best <- best[!duplicated(best$m), , drop = FALSE]
  best <- best[order(-best$score), , drop = FALSE]
  rownames(best) <- NULL
  attr(best, "grid") <- s
  attr(best, "rule") <- rule
  attr(best, "counts") <- search_counts(s, nrow(best), length(unique(s$d)) * length(m_range))
  if (nrow(best) == 0) attr(best, "reason") <- if (all(is.na(s$share_tox))) "early_baseline_unavailable" else
    if (!any(s$meets_toxicity)) "no_toxicity_pass" else "toxicity_pass_not_rankable"
  best
}

# Columns of a search grid, so an executed search with no row still has a typed result.
SEARCH_COLUMNS <- list(
  integer = c("m", "n_draws"),
  numeric = c("n_invalid_di", "n_invalid_dd", "n_valid_both", "n_invalid_early", "d", "T", "di_q025", "di_q10", "di_median", "di_q90", "di_q975", "dd_q025", "dd_q10", "dd_median", "dd_q90", "dd_q975",
              "min_q10", "share_di", "share_dd", "share_both", "share_tox", "share_joint", "share_joint_di", "share_joint_dd",
              "share_joint_both", "score"),
  character = "tox_status",
  logical = c("meets_toxicity", "rankable", "eligible", "outside_data", "outside_time", "ref_outside_dose", "ref_outside_time",
              "outside_observed_range"))
SEARCH_COLUMN_ORDER <- c("m", "d", "T", "n_draws", "di_q025", "di_q10", "di_median", "di_q90", "di_q975", "dd_q025", "dd_q10",
  "dd_median", "dd_q90", "dd_q975", "min_q10", "share_di", "share_dd", "share_both", "n_invalid_di", "n_invalid_dd", "n_valid_both",
  "share_tox", "share_joint", "share_joint_di", "share_joint_dd", "share_joint_both", "n_invalid_early", "tox_status", "score",
  "meets_toxicity", "rankable", "eligible", "outside_data", "outside_time", "ref_outside_dose", "ref_outside_time",
  "outside_observed_range")
empty_search_frame <- function() {
  cols <- unlist(lapply(names(SEARCH_COLUMNS), function(type) setNames(rep(list(vector(type, 0)), length(SEARCH_COLUMNS[[type]])), SEARCH_COLUMNS[[type]])),
                 recursive = FALSE)
  as.data.frame(cols[SEARCH_COLUMN_ORDER], stringsAsFactors = FALSE)
}

# What happened to the grid, filter by filter (audit item 5.2). Every message, file and replay reads these.
search_counts <- function(grid, listed, n_before_days) list(
  doses_and_fractions_in_range = as.integer(n_before_days), grid_rows = nrow(grid),
  early_limit_evaluable = sum(!is.na(grid$share_tox)), meets_toxicity = sum(grid$meets_toxicity),
  tumor_evaluable = sum(grid$n_valid_both > 0), rankable = sum(grid$rankable),
  meets_toxicity_and_rankable = sum(grid$eligible), listed = as.integer(listed),
  outside_tumor_data = sum(grid$outside_observed_range))

# The reason a search listed nothing, in words, from its counts (NULL when it listed something).
search_reason_text <- function(reason, counts) {
  if (is.null(reason)) return(NULL)
  n <- counts
  switch(reason,
    empty_dose_range = "No dose per fraction lies between the comparison's dose per fraction and the highest dose searched, so nothing was evaluated.",
    no_shorter_regimen = sprintf("None of the %d dose and fraction combinations in range saves the required number of days on the candidate calendar, so nothing was evaluated.", n$doses_and_fractions_in_range),
    early_baseline_unavailable = sprintf("The early limit's baseline could not be evaluated, so the toxicity share of the %d doses in the grid is not available.", n$grid_rows),
    no_toxicity_pass = sprintf("All %d doses in the grid were evaluated on all draws, and none reaches the required share of draws within every toxicity limit.", n$grid_rows),
    toxicity_pass_not_rankable = sprintf(paste("%d of the %d doses in the grid meet the toxicity requirement, but none can be ranked: the ranking score needs tumor",
      "differences that are evaluable (a tumor BED is not positive in too many draws, or in all of them). This is not a toxicity failure.",
      "%d doses have at least one draw evaluable under both tumor models."), n$meets_toxicity, n$grid_rows, n$tumor_evaluable),
    paste("No dose was listed:", reason))
}

# The listed regimen's neighbors on the dose grid (one step either side).
grid_neighbors <- function(grid, m, d, d_step) {
  grid[grid$m == m & abs(grid$d - d) <= d_step + 1e-9, , drop = FALSE]
}

# The search as the app runs it (exact since uncertainty version 3.3). Every grid row is evaluated on
# ALL draws: eligibility (the required toxicity share) and the ranking score are both all-draw values,
# so no qualifying dose can be missed by a screen. Ties are broken deterministically (higher score,
# then the lower dose per fraction). A listed row is flagged near_tie when another eligible dose of the
# same fraction number scores within NEAR_TIE of it. The result is exact for this grid and this set of
# draws only. Returns list(res = listed rows, full = listed rows with their grid neighbors and near-tied
# alternatives; column role is "listed", "near_tie" or "neighbor").
SEARCH_METHOD <- "exhaustive_all_draws"
run_uncertainty_search <- function(ref, di, dd, tx, limits, threshold = 0, rule = "min_q10",
                                   m_range = 5:34, d_step = 0.05, d_max = 5, min_days_saved = 1,
                                   calendar = default_calendar(), tox_share_min = 0.9, oar_fun = NULL,
                                   progress = NULL) {
  res <- uncertain_search(ref, di, dd, tx, limits, threshold, rule,
                          m_range = m_range, d_step = d_step, d_max = d_max, min_days_saved = min_days_saved,
                          calendar = calendar, tox_share_min = tox_share_min, oar_fun = oar_fun, progress = progress)
  grid <- attr(res, "grid")
  if (nrow(res) == 0) {                         # executed, nothing listed: a typed result with no rows
    full <- cbind(empty_search_frame(), role = character(), listed = logical(), stringsAsFactors = FALSE)
    res$near_tie <- logical()
    return(list(res = res, full = full, method = SEARCH_METHOD, reason = attr(res, "reason"), counts = attr(res, "counts")))
  }
  rows <- list()
  for (i in seq_len(nrow(res))) {
    same_m <- grid[grid$m == res$m[i], , drop = FALSE]
    tie <- same_m$eligible & abs(same_m$score - res$score[i]) <= NEAR_TIE[[rule]] + 1e-12 & abs(same_m$d - res$d[i]) > 1e-9
    near <- abs(same_m$d - res$d[i]) <= d_step + 1e-9
    g <- same_m[tie | near, , drop = FALSE]
    g$role <- ifelse(abs(g$d - res$d[i]) < 1e-9, "listed", ifelse(g$eligible & abs(g$score - res$score[i]) <= NEAR_TIE[[rule]] + 1e-12, "near_tie", "neighbor"))
    rows[[length(rows) + 1]] <- g
  }
  full <- do.call(rbind, rows)
  full <- full[order(full$m, full$d), , drop = FALSE]
  rownames(full) <- NULL
  full$listed <- full$role == "listed"
  res$near_tie <- vapply(res$m, function(m) any(full$m == m & full$role == "near_tie"), logical(1))
  attr(res, "grid") <- grid; attr(res, "rule") <- rule
  list(res = res, full = full, method = SEARCH_METHOD, reason = NULL, counts = attr(res, "counts"))
}
