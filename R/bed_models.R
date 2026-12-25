# BED models for the HNSCC BED calculator (version: APP_VERSION below).
#
# Notation: m = number of fractions, d = dose per fraction (Gy),
# T = overall treatment time (days, first to last treatment day inclusive),
# ab = alpha/beta ratio (Gy), alpha = linear LQ parameter (1/Gy),
# lambda = repopulation rate (1/day), g = background tumor growth (1/day).
#
# All max(0, x) terms use the same smooth version as the v1 website,
# log(1 + exp(3x)) / 3, so v1 and v2 agree at the v1 defaults.

APP_VERSION <- "4.8.1"
EQUATION_VERSION <- "3.0"  # 2.2 + optional fitted DD model (own alpha, rate, onset constant)
# Selection rules (filtering, validity, ranking), versioned apart from the
# equations. 2.5: one validity rule for search, sensitivity and agreement.
# 2.6: a row is ranked only when its ranking score is evaluable (rank_eligible),
# d_min needs both models, agreement ranges use jointly evaluable scenarios.
SELECTION_VERSION <- "2.6"
# The sensitivity scenario set: every tumor preset at each tumor alpha/beta.
SCENARIO_SET_VERSION <- "1"
SCENARIO_AB_VALUES <- c(7, 10, 15)

SMOOTH_K <- 3  # sharpness (1/day) of the smooth max(0, x), as in v1

# Fowler et al. 2003 acute mucosal tolerance zone (Gy10, radiotherapy alone)
# and the suggested reduction with concurrent chemotherapy (Gy10). Valid only
# with Fowler's acute parameters (alpha 0.35, alpha/beta 10, Tk 7, Tp 2.5) and
# his elapsed-day clock.
FOWLER_ZONE <- c(59, 61)
FOWLER_CHEMO_REDUCTION <- c(3, 5)

# Fenwick et al. 2008 acute tolerance boundary on cell-kill BED (Gy10, no
# repopulation term): B(T) = 69.5 (T/32.2)/sin(T/32.2) - 3.5, T inclusive
# days, valid for T <= 50 days. Cell-kill BED uses alpha/beta 10 Gy and, for
# once-daily fractions, complete repair.
FENWICK <- list(b0 = 69.5, tc = 32.2, shift = 3.5, t_max = 50, ab = 10)

fenwick_limit <- function(T) {
  x <- T / FENWICK$tc
  out <- FENWICK$b0 * x / sin(x) - FENWICK$shift
  out[!(T > 0 & T <= FENWICK$t_max)] <- NA_real_
  out
}

fenwick_cell_kill <- function(m, d) bed_lq(m, d, FENWICK$ab)

# Largest dose per fraction among the benchmark regimens shown in the app
# (HYHOPE 46.5 Gy in 15 fractions, favorable-risk HPV-positive oropharynx).
# Larger fractions are flagged. The flag describes that benchmark set only.
PRECEDENT_MAX_D <- 3.1

# Smooth max(0, x); switches to x where exp() would overflow.
smooth_max0 <- function(x, k = SMOOTH_K) {
  z <- k * x
  ifelse(z > 30, x, log1p(exp(pmin(z, 30))) / k)
}

# Inverse of smooth_max0 for y > 0: the x with smooth_max0(x) = y.
inv_smooth_max0 <- function(y, k = SMOOTH_K) {
  z <- k * y
  ifelse(z > 30, y, log(expm1(z)) / k)
}

# Plain linear-quadratic BED, no repopulation.
bed_lq <- function(m, d, ab) m * d * (1 + d / ab)

# Equivalent dose in 2-Gy fractions.
eqd2 <- function(bed, ab) bed / (1 + 2 / ab)

# Overall time (days, first to last treatment day inclusive) for m fractions
# given once daily Monday to Friday, starting on a Monday.
# 35 fractions gives 47 days.
overall_time <- function(m) {
  w <- (m - 1) %/% 5
  7 * w + (m - 1) %% 5 + 1
}

# Convert the app's inclusive overall time to the clock of a tissue model.
# Fowler's acute parameters and zone count elapsed days (last day minus first
# day), the inclusive count minus 1. Fenwick's boundary uses inclusive days
# (see fenwick_limit) and is not converted.
acute_model_time <- function(T, clock = "elapsed") {
  switch(clock, elapsed = T - 1, inclusive = T, stop("unknown clock: ", clock))
}

# Mean fraction of tumor cells killed per day (2018 paper, Eq. 3).
p_kill <- function(K, T, alpha) -expm1(-alpha * K / T)

# Tumor BED, dose-independent (DI) repopulation model (2018 paper, Eq. 1):
# repopulation at fixed rate lambda_di starting at fixed time Tk, plus
# optional background growth g over the whole course.
bed_di <- function(m, d, T, alpha, ab, lambda_di, Tk, g = 0) {
  bed_lq(m, d, ab) - lambda_di * smooth_max0(T - Tk) / alpha - g * T / alpha
}

# Calibration of the dose-dependent (DD) model at a fixed anchor regimen.
# Repopulation starts when -ln(surviving fraction) reaches C, at time
# C*T/(alpha*K) with K = bed_lq(m, d, ab). C is solved so that
# BED_DD = BED_DI for the anchor. Background growth g is shared by both
# models and cancels. Returns c_over_alpha = C/alpha (Gy), the onset day at
# the anchor, and a status:
#   "ok"               calibration found, onset after treatment start
#   "no_repopulation"  DI repopulation rate is zero, so DD has none either
#   "infeasible"       no positive onset reproduces DI at the anchor, so
#                      DD values are not defined and are returned as NA.
dd_calibration <- function(anchor, alpha, ab, lambda_di, lambda_dd, Tk) {
  K0 <- bed_lq(anchor$m, anchor$d, ab)
  T0 <- anchor$T
  if (lambda_di <= 0)
    return(list(c_over_alpha = Inf, onset_ref = Inf, status = "no_repopulation"))
  if (lambda_dd <= 0)
    return(list(c_over_alpha = NA_real_, onset_ref = NA_real_, status = "infeasible"))
  y <- lambda_di * smooth_max0(T0 - Tk) / (lambda_dd * p_kill(K0, T0, alpha))
  x0 <- inv_smooth_max0(y)  # = T0 - onset time at the anchor
  onset <- T0 - x0
  if (!is.finite(onset) || onset <= 0)
    return(list(c_over_alpha = NA_real_, onset_ref = onset, status = "infeasible"))
  list(c_over_alpha = K0 * onset / T0, onset_ref = onset, status = "ok")
}

# The DD model used by every calculation. dd_mode "calibrated" (default, as in
# version 2): DD shares alpha and g with DI and its onset constant is solved
# so that DD = DI at the anchor. dd_mode "fitted" (version 3): DD has its own
# alpha_dd, lambda_dd, c_over_alpha_dd (= C/alpha) and g_dd, as fitted to
# outcome data; no calibration. Returns the calibration fields plus the alpha
# and g the DD model uses. status "fitted" for fitted values.
dd_setup <- function(p, anchor) {
  g <- if (is.null(p$g)) 0 else p$g
  if (identical(p$dd_mode, "fitted")) {
    a <- p$alpha_dd; co <- p$c_over_alpha_dd
    ok <- length(a) == 1 && length(co) == 1 && is.finite(a) && a > 0 && is.finite(co) && co > 0 &&
      is.finite(p$lambda_dd) && p$lambda_dd >= 0
    K0 <- bed_lq(anchor$m, anchor$d, p$ab)
    return(list(c_over_alpha = if (ok) co else NA_real_,
                onset_ref = if (ok) co * anchor$T / K0 else NA_real_,
                status = if (ok) "fitted" else "infeasible",
                alpha = a, g = if (is.null(p$g_dd)) g else p$g_dd))
  }
  c(dd_calibration(anchor, p$alpha, p$ab, p$lambda_di, p$lambda_dd, p$Tk), list(alpha = p$alpha, g = g))
}

# Tumor BED, DD repopulation model (2018 paper, Eq. 2-5): the repopulation
# rate is lambda_dd times the mean fraction of cells killed per day, and the
# onset is reached at a fixed level of cumulative cell killing.
bed_dd <- function(m, d, T, alpha, ab, lambda_dd, c_over_alpha, g = 0) {
  K <- bed_lq(m, d, ab)
  if (is.na(c_over_alpha)) return(rep(NA_real_, length(K)))
  growth <- g * T / alpha
  if (is.infinite(c_over_alpha)) return(K - growth)  # no accelerated repopulation
  onset <- c_over_alpha * T / K
  K - lambda_dd * p_kill(K, T, alpha) * smooth_max0(T - onset) / alpha - growth
}

# DD onset day and repopulation rate for given regimens (diagnostics).
dd_onset_rate <- function(m, d, T, alpha, ab, lambda_dd, c_over_alpha) {
  K <- bed_lq(m, d, ab)
  list(onset = c_over_alpha * T / K, rate = lambda_dd * p_kill(K, T, alpha))
}

# Early (acute mucosal) toxicity BED: LQ with mucosal repopulation at rate
# lambda_e (= ln 2 / doubling time) starting at Tk_e. T must already be on
# the model's clock (see acute_model_time); compute_all() converts once.
bed_early <- function(m, d, T, ab_e, alpha_e, lambda_e, Tk_e) {
  bed_lq(m, d, ab_e) - lambda_e * smooth_max0(T - Tk_e) / alpha_e
}

# --- Research mode (2026-11-11): the trial-count fit of early toxicity -------------------------
# docs/development/2026_11_11_early_toxicity_review_response.md. Same formula as the fitting code
# (tools/early_tox/evaluator.py; checked by tests/testthat/fixtures/early_fit_evaluator.json):
#   E = D + Q / ab - r * max(0, T_elapsed - Tk)      exact hinge, elapsed clock,
#   Q = d^2 * S, S = sum_i sum_j exp(-mu |t_i - t_j|), mu = ln 2 / h (incomplete repair between
#   fractions h hours apart; h = NULL means complete repair, S = m), t from the treatment days.
# The fitted model is relative (each trial's arms against its own control), so the app compares a
# regimen with the standard and never requires E > 0 (review F9).
EARLY_MODEL_IDS <- c("fowler", "fitted")

repair_sum <- function(days, h) {
  n <- length(days)
  if (is.null(h) || n < 2) return(n)
  t <- 24 * (days - days[1])
  dt <- abs(outer(t, t, "-"))
  sum(exp(-log(2) / h * dt))
}

# Treatment days of m once-daily fractions on calendar `cal` (review R3, v4.6): the regimen's own
# dates. They must reproduce the stated overall time T; otherwise the repair-aware early BED is not
# computed (NULL here, NA in the result) rather than inventing where extra days fell.
fit_treatment_days <- function(m, T, cal) {
  dd <- treatment_days(m, cal$fx_per_week, cal$start_weekday, if (is.null(cal$skip_days)) integer() else cal$skip_days)
  if (dd[m] == T) dd else NULL
}

# One calendar per regimen: `cal` is a single calendar (used for all) or a list of calendars.
calendars_for <- function(cal, n) if (!is.null(cal$fx_per_week)) rep(list(cal), n) else cal

early_repair_S <- function(m, T, cal, h) {
  cals <- calendars_for(cal, length(m))
  key <- paste(m, T, vapply(cals, function(c) paste(c$fx_per_week, c$start_weekday, paste(c$skip_days, collapse = ",")), ""))
  u <- !duplicated(key)
  S_u <- mapply(function(mm, TT, cc) { dd <- fit_treatment_days(mm, TT, cc); if (is.null(dd)) NA_real_ else repair_sum(dd, h) },
                m[u], T[u], cals[u])
  unname(S_u[match(key, key[u])])
}

bed_early_fit <- function(m, d, T, ab, r, Tk, h, cal = default_calendar()) {
  S <- early_repair_S(m, T, cal, h)
  m * d + S * d^2 / ab - r * pmax(0, acute_model_time(T, "elapsed") - Tk)
}

# The calendar of a regimen object (list with m, d, T and optionally calendar).
regimen_calendar <- function(r) if (is.null(r$calendar)) default_calendar() else r$calendar

early_is_relative <- function(p) identical(p$early_model, "fitted")

# One line naming the early-toxicity model and the values actually used (review R8 of version 4.6).
early_model_text <- function(p) {
  if (early_is_relative(p))
    # Only the first two values were estimated; the onset day and the repair half-time are fixed
    # assumptions of the fit (audit of 2026-12-24, section 8.1).
    return(sprintf(paste("Early toxicity: trial-count fit (research model %s; estimated, posterior medians: mucosal α/β %.2f Gy and",
                         "time-loss rate %.2f Gy of BED per day; fixed assumptions: onset day %g and %g-hour repair half-time)"),
                   p$early_model_id, p$ab_e, p$r_e, p$Tk_e, p$h_e))
  own <- isTRUE(all.equal(c(p$ab_e, p$alpha_e, p$lambda_e, p$Tk_e), c(10, 0.35, log(2) / 2.5, 7)))
  sprintf("Early toxicity: %s (mucosal α/β %g Gy, α %g per Gy, doubling time %.3g days, onset day %g)",
          if (own) "Fowler 2003 values" else "Fowler form, edited parameters", p$ab_e, p$alpha_e, log(2) / p$lambda_e, p$Tk_e)
}

# BED unit for a tissue alpha/beta: Gy with a subscript for the conventional
# 10 Gy and 3 Gy, otherwise the alpha/beta spelled out.
bed_unit <- function(ab) {
  if (isTRUE(all.equal(ab, 10))) "Gy\u2081\u2080" else if (isTRUE(all.equal(ab, 3))) "Gy\u2083" else
    sprintf("Gy (\u03b1/\u03b2 = %g Gy)", ab)
}

# Why the trial-count fit cannot evaluate a regimen's early BED, or NULL when it can (review of
# 2026-12-23, item 2.1). The fit needs the actual treatment dates: a typed overall time that the
# regimen's calendar cannot give is unevaluable everywhere (card, comparison, uncertainty, export),
# never a numerical pass or failure. Fowler's model uses only the overall time and has no such case.
calendar_problem <- function(r, p, what = "regimen") {
  if (!early_is_relative(p)) return(NULL)
  cal <- regimen_calendar(r)
  if (!is.null(fit_treatment_days(r$m, r$T, cal))) return(NULL)
  sprintf(paste("the %s's %d fractions on its calendar (%s) end on day %g, not day %g, and the trial-count fit",
                "needs the actual treatment dates"),
          what, as.integer(r$m), calendar_text(cal),
          schedule_time(r$m, cal$fx_per_week, cal$start_weekday, cal$skip_days), r$T)
}

# One evaluation of the early-toxicity limit of a regimen (review of 2026-12-23, item 2.2). The limit
# preview, the report card and the tests that compare them with the searches all read this, so a limit
# is never compared across scales or against an invalid baseline.
#   mode "reference": the comparison's early BED plus tol, under the same model;
#        "hypno":     HYPNO's 55 Gy in 20 fractions under the same model;
#        "fowler":    the fixed Fowler 2003 zone (Gy10), only with Fowler's own parameter values;
#        "fenwick":   Fenwick's boundary on cell-kill BED (Gy10), which is a different quantity from the
#                     time-corrected early BED shown beside it.
# Fowler's model needs positive BEDs (regimen and baseline, the baseline before the tolerance is added);
# the trial-count fit is a relative score and may be negative. Returns list(model, quantity, unit, value,
# baseline, threshold, eligible, status, reason): status is "within", "exceeds", "not evaluable" or
# "not applicable", and reason says why for the last two.
early_limit_eval <- function(p, mode, r, ref, tol = 0, chemo = FALSE, anchor = default_anchor()) {
  eps <- 1e-9
  relative <- early_is_relative(p)
  b <- early_limit_basis(p, mode, ref, tol, chemo, anchor)
  out <- list(model = if (relative) "fitted" else "fowler", mode = mode, quantity = "early BED", unit = bed_unit(p$ab_e),
              value = NA_real_, baseline = b$baseline, threshold = NA_real_, eligible = FALSE,
              status = "not evaluable", reason = "")
  stop_at <- function(status, reason) { out$status <- status; out$reason <- reason; out }
  if (identical(mode, "fenwick")) {
    out$quantity <- "cell-kill BED (Fenwick, no time term)"; out$unit <- "Gy₁₀"
    out$value <- fenwick_cell_kill(r$m, r$d); out$threshold <- fenwick_limit(r$T)
    if (is.na(out$threshold))
      return(stop_at("not applicable", sprintf("the Fenwick boundary is defined up to %g days", FENWICK$t_max)))
  } else {
    out$value <- compute_all(r$m, r$d, r$T, p, anchor, regimen_calendar(r))$bed_early
    if (!b$usable) return(stop_at(if (identical(b$code, "incompatible_model")) "not applicable" else "not evaluable", b$reason))
    out$threshold <- b$cap
    why <- calendar_problem(r, p)
    if (!is.null(why)) return(stop_at("not evaluable", why))
    if (!(is.finite(out$value) && (relative || out$value > 0))) return(stop_at("not evaluable", "the regimen's early BED is not positive"))
  }
  out$eligible <- TRUE
  out$status <- if (out$value <= out$threshold + eps) "within" else "exceeds"
  out
}

# Whether an early limit EXISTS for a comparison, decided once (audit of 2026-12-24, item 4.2). The
# report card, the limits text, both searches, their downloads and the replay read this, so a limit is
# never built from an invalid baseline in one place and refused in another. The baseline is judged
# BEFORE any allowance is added: a Fowler baseline of -1.82 with an allowance of 10 is no limit, not a
# limit of +8.18. Returns list(mode, usable, code, reason, baseline, tol, cap, unit); code is "ok",
#   "incompatible_model"  the Fowler zone with the trial-count fit or with changed Fowler values,
#   "missing_dates"       the trial-count fit needs treatment dates the baseline's calendar cannot give,
#   "invalid_baseline"    the baseline's early BED is not a positive number under Fowler's model.
# The Fenwick boundary has no baseline (its limit depends on each regimen's overall time): usable, cap NA.
early_limit_basis <- function(p, mode, ref, tol = 0, chemo = FALSE, anchor = default_anchor()) {
  relative <- early_is_relative(p)
  out <- list(mode = mode, usable = FALSE, code = "", reason = "", baseline = NA_real_, tol = 0, cap = NA_real_,
              unit = bed_unit(p$ab_e))
  no <- function(code, reason) { out$code <- code; out$reason <- reason; out }
  yes <- function() { out$usable <- TRUE; out$code <- "ok"; out }
  if (identical(mode, "fenwick")) { out$unit <- "Gy₁₀"; return(yes()) }
  if (identical(mode, "fowler")) {
    if (relative) return(no("incompatible_model", "the Fowler zone belongs to Fowler's model, not to the trial-count fit"))
    if (!isTRUE(all.equal(c(p$ab_e, p$alpha_e, p$lambda_e, p$Tk_e), c(10, 0.35, log(2) / 2.5, 7))))
      return(no("incompatible_model", "the Fowler zone applies only with Fowler's acute values (α/β 10 Gy, α 0.35 per Gy, doubling time 2.5 days, onset day 7), which have been changed"))
    out$cap <- fowler_zone(chemo)[1]
    return(yes())
  }
  if (!mode %in% c("hypno", "reference")) stop("unknown early limit: ", mode)
  base <- if (identical(mode, "hypno")) comparator_presets()$hypno_test else ref
  what <- if (identical(mode, "hypno")) "HYPNO schedule" else "comparison"
  why <- calendar_problem(base, p, what)
  if (!is.null(why)) return(no("missing_dates", why))
  out$baseline <- compute_all(base$m, base$d, base$T, p, anchor, regimen_calendar(base))$bed_early
  if (!(is.finite(out$baseline) && (relative || out$baseline > 0)))
    return(no("invalid_baseline", sprintf("the %s's early BED is not positive, so it cannot serve as a limit", what)))
  out$tol <- if (identical(mode, "reference")) tol else 0
  out$cap <- out$baseline + out$tol
  yes()
}

# The text of an early_limit_eval() result for the report card.
early_limit_text <- function(e) {
  if (!e$eligible) return(sprintf("%s: %s", e$status, e$reason))
  if (identical(e$mode, "fenwick"))
    return(sprintf("cell-kill BED %.2f %s (no time term) is %s the Fenwick boundary of %.1f; the time-corrected BED in this row is not the quantity tested",
                   e$value, e$unit, if (e$status == "within") "within" else "above", e$threshold))
  sprintf("%s (limit %.1f)", e$status, e$threshold)
}

# Late toxicity BED: LQ only, no repopulation. alpha does not enter.
bed_late <- function(m, d, ab_l) bed_lq(m, d, ab_l)

# Late toxicity under other published assumptions (review of 2026-12-23, X1). The calculator's late
# BED uses one alpha/beta (3 Gy by default) and no time term. Two historical series suggest that some
# late endpoints behave differently: a low alpha/beta for severe bone injury (0.85 Gy, 95% CI -0.48 to
# 2.40, Withers 1995, PMID 7558944) and a loss of late tolerance when the course is shortened (about
# 0.29 Gy EQD2 per day beyond day 21, converted from 0.25 Gy per day at 2.5-Gy equivalents in
# Maciejewski 1990, PMID 2298613). Each scenario gives, for both arms,
#     L = D (b + D/n) / (b + 2) - k max(0, T - 21)        Gy EQD2, exact hinge at day 21,
# and their difference. The time term is subtracted from EQD2, for each arm, never from BED before the
# conversion. These are stress tests of the comparison: they do not estimate the incidence of injury,
# they do not bound every plausible injury, and no limit or search uses them. Applying k to the low
# alpha/beta is a synthetic combination that neither series estimated.
LATE_SCENARIO_ONSET <- 21
LATE_SCENARIO_LOW_AB <- 0.85
LATE_SCENARIO_K <- 0.29
late_scenario_eqd2 <- function(m, d, T, b, k = 0) m * d * (b + d) / (b + 2) - k * pmax(0, T - LATE_SCENARIO_ONSET)
late_scenarios <- function(r, ref, ab_l = 3, tol_bed = NULL) {
  sc <- data.frame(
    scenario = c("Active setting", "Low α/β (historical severe bone endpoint)", "α/β 3 Gy plus a time term (shorter course, less late tolerance)",
                 "Combined exploratory scenario (synthetic)"),
    b = c(ab_l, LATE_SCENARIO_LOW_AB, 3, LATE_SCENARIO_LOW_AB), k = c(0, 0, LATE_SCENARIO_K, LATE_SCENARIO_K),
    active = c(TRUE, FALSE, FALSE, FALSE), stringsAsFactors = FALSE)
  sc$eqd2 <- late_scenario_eqd2(r$m, r$d, r$T, sc$b, sc$k)
  sc$eqd2_ref <- late_scenario_eqd2(ref$m, ref$d, ref$T, sc$b, sc$k)
  sc$delta_eqd2 <- sc$eqd2 - sc$eqd2_ref
  # The allowance of +tol Gy of BED at alpha/beta b equals tol * b / (b + 2) Gy EQD2. It is the app's
  # own question only where there is no time term; with a time term no production limit exists.
  sc$allowance_eqd2 <- if (is.null(tol_bed)) NA_real_ else ifelse(sc$k == 0, tol_bed * sc$b / (sc$b + 2), NA_real_)
  sc
}

# Every quantity for one or more regimens (vectorized over m, d, T; T is the
# inclusive calendar count). p: list with alpha, ab, lambda_di, lambda_dd, Tk,
# g, ab_e, alpha_e, lambda_e, Tk_e, clock_e, ab_l. anchor: list(m, d, T), the
# regimen at which the DD model is calibrated.
compute_all <- function(m, d, T, p, anchor, early_cal = NULL) {
  g <- if (is.null(p$g)) 0 else p$g
  clock_e <- if (is.null(p$clock_e)) "elapsed" else p$clock_e
  cal <- dd_setup(p, anchor)
  early <- if (early_is_relative(p))
    bed_early_fit(m, d, T, p$ab_e, p$r_e, p$Tk_e, p$h_e,
                  if (!is.null(early_cal)) early_cal else if (!is.null(p$calendar_e)) p$calendar_e else default_calendar())
  else bed_early(m, d, acute_model_time(T, clock_e), p$ab_e, p$alpha_e, p$lambda_e, p$Tk_e)
  late <- bed_late(m, d, p$ab_l)
  data.frame(
    m = m, d = d, T = T, total_dose = m * d,
    bed_di = bed_di(m, d, T, p$alpha, p$ab, p$lambda_di, p$Tk, g),
    bed_dd = bed_dd(m, d, T, cal$alpha, p$ab, p$lambda_dd, cal$c_over_alpha, cal$g),
    bed_early = early, eqd2_early = eqd2(early, p$ab_e),
    bed_late = late, eqd2_late = eqd2(late, p$ab_l)
  )
}

# Fowler tolerance zone (Gy10), lowered with concurrent chemotherapy by the
# suggested 3-5 Gy10 (lower edge minus 5, upper edge minus 3).
fowler_zone <- function(chemo = FALSE) {
  if (chemo) FOWLER_ZONE - rev(FOWLER_CHEMO_REDUCTION) else FOWLER_ZONE
}

# One validity rule for a tumor-model comparison, used by the search, the
# sensitivity table and the agreement tab. A model's difference from the
# comparison is used only when the model is available (DD calibrated), the
# comparison BED is finite and positive, and the candidate BED is finite and
# positive. Otherwise delta is NA and reason says why: "dd_unavailable",
# "negative_reference" or "negative_candidate". Raw BEDs are kept by callers.
tumor_endpoint <- function(cand_bed, ref_bed, available = TRUE) {
  ref_ok <- isTRUE(available) && length(ref_bed) == 1 && is.finite(ref_bed) && ref_bed > 0
  cand_ok <- is.finite(cand_bed) & cand_bed > 0
  valid <- ref_ok & cand_ok
  reason <- if (!isTRUE(available)) rep("dd_unavailable", length(cand_bed)) else
    if (!ref_ok) rep("negative_reference", length(cand_bed)) else
      ifelse(cand_ok, "ok", "negative_candidate")
  list(valid = valid, reason = reason, ref_valid = ref_ok,
       delta = ifelse(valid, cand_bed - ref_bed, NA_real_))
}

# Search for hypofractionated regimens, given once daily Monday to Friday
# (or on `calendar`: list(fx_per_week, start_weekday); skipped days are not
# applied to candidates).
# Dose per fraction runs over multiples of d_step above the comparison dose
# per fraction, up to d_max. Overall time must be at least min_days_saved
# shorter than the comparison regimen `ref`. The DD model is calibrated at
# `anchor`, never at `ref` unless the caller passes anchor = ref (legacy).
# A regimen is kept when
#   early BED <= early_cap (default: comparison early BED + tol_early),
#   late BED  <= late_cap  (default: comparison late BED + tol_late),
#   or, with fenwick = TRUE, cell-kill BED <= fenwick_limit(T) instead,
#   tumor BED change >= min_gain (negative = allowed loss) under the
#   criterion "either" (DI or DD), "both", "di" or "dd".
# A model whose comparison BED is negative or not finite cannot credit any
# regimen, and a candidate with a negative BED cannot qualify on it.
# For each number of fractions, the dose per fraction with the highest score
# is listed (rank_by: "best" = larger of dDI and dDD, "worst" = smaller,
# "di", "dd"). A qualifying row is ranked only when its score is evaluable
# (rank_eligible): "worst" needs both differences, "di" and "dd" need that
# model's, and "best" uses whichever differences are evaluable (the documented
# optimistic fallback). Column next_step says what the next dose step would
# break. All qualifying grid rows, rankable or not, are attached as attribute
# "feasible" with column rank_eligible.
# Empty results carry attribute "reason":
#   "dd_unavailable" / "negative_reference_di" / "negative_reference_dd" /
#   "negative_reference_both" /
#   "negative_reference_early" / "negative_reference_late": the criterion,
#     ranking or toxicity limit needs a model that is unavailable;
#   "empty_dose_range": no dose per fraction between the comparison dose and d_max;
#   "no_shorter_regimen": no fraction number saves enough days;
#   "no_rankable_row": regimens qualified, but none has an evaluable score
#     for the chosen ranking (they are still in attribute "feasible").
suggest_regimens <- function(p, ref, anchor = default_anchor(), m_range = 5:34,
                             d_step = 0.05, d_max = 8,
                             criterion = "either", rank_by = "best",
                             tol_early = 0, tol_late = 0, early_cap = NULL,
                             late_cap = NULL, min_gain = 0, min_days_saved = 1,
                             fenwick = FALSE, calendar = NULL, oar_check = NULL) {
  eps <- 1e-9
  out <- empty_suggestions()
  blocked <- function(reason) { attr(out, "reason") <- reason; out }
  cal <- dd_setup(p, anchor)
  r0 <- compute_all(ref$m, ref$d, ref$T, p, anchor, regimen_calendar(ref))
  # candidates' dates matter only to the research model's repair term (Fowler needs none)
  cand_cal <- if (!early_is_relative(p)) NULL else if (is.null(calendar)) default_calendar() else
    list(fx_per_week = calendar$fx_per_week, start_weekday = calendar$start_weekday, skip_days = integer())
  dd_available <- cal$status != "infeasible"
  di_usable <- tumor_endpoint(1, r0$bed_di)$ref_valid
  dd_usable <- tumor_endpoint(1, r0$bed_dd, dd_available)$ref_valid
  needs_di <- criterion %in% c("both", "di") || rank_by %in% c("worst", "di")
  needs_dd <- criterion %in% c("both", "dd") || rank_by %in% c("worst", "dd")
  if (cal$status == "infeasible" && needs_dd) return(blocked("dd_unavailable"))
  if (!dd_usable && needs_dd) return(blocked("negative_reference_dd"))
  if (!di_usable && needs_di) return(blocked("negative_reference_di"))
  if (!di_usable && !dd_usable) return(blocked("negative_reference_both"))
  relative <- early_is_relative(p)       # research mode: no positivity requirement (review F9)
  if (!fenwick && is.null(early_cap) && !(is.finite(r0$bed_early) && (relative || r0$bed_early > 0)))
    return(blocked("negative_reference_early"))
  if (is.null(late_cap) && !(is.finite(r0$bed_late) && r0$bed_late > 0))
    return(blocked("negative_reference_late"))
  # A fixed early cap is a limit only if it is one (audit of 2026-12-24, item 4.2): a cap that is not
  # finite, or not positive under Fowler's model, used to give a "valid" empty search whose own file
  # the replay then refused.
  if (!fenwick && !is.null(early_cap) && !(length(early_cap) == 1 && is.finite(early_cap) && (relative || early_cap > 0)))
    return(blocked("invalid_early_cap"))
  cap_early <- if (is.null(early_cap)) r0$bed_early + tol_early else early_cap
  cap_late <- if (is.null(late_cap)) r0$bed_late + tol_late else late_cap

  d_start <- ceiling((ref$d + 1e-9) / d_step) * d_step
  if (d_start > d_max + eps) return(blocked("empty_dose_range"))
  d_grid <- round(seq(d_start, d_max + eps, by = d_step), 6)
  g <- expand.grid(d = d_grid, m = m_range)
  # Candidate overall times: the Mon-Fri calendar from a Monday (versions 1-2),
  # or a version 3 calendar (R/schedule.R: fractions per week, start day).
  default_cal <- is.null(calendar) || (calendar$fx_per_week == 5 && calendar$start_weekday == 1)
  g$T <- if (default_cal) overall_time(g$m) else
    schedule_time(m_range, calendar$fx_per_week, calendar$start_weekday)[match(g$m, m_range)]
  g <- g[g$T <= ref$T - min_days_saved, , drop = FALSE]
  if (nrow(g) == 0) return(blocked("no_shorter_regimen"))

  evaluate <- function(m, d, T) {
    a <- compute_all(m, d, T, p, anchor, cand_cal)
    e_di <- tumor_endpoint(a$bed_di, r0$bed_di)
    e_dd <- tumor_endpoint(a$bed_dd, r0$bed_dd, dd_available)
    a$d_di <- e_di$delta
    a$d_dd <- e_dd$delta
    a$d_early <- a$bed_early - r0$bed_early
    a$d_late <- a$bed_late - r0$bed_late
    a$qual_di <- e_di$valid & a$d_di >= min_gain - eps
    a$qual_dd <- e_dd$valid & a$d_dd >= min_gain - eps
    a$qual_di[is.na(a$qual_di)] <- FALSE
    a$qual_dd[is.na(a$qual_dd)] <- FALSE
    a$tumor_ok <- switch(criterion,
      either = a$qual_di | a$qual_dd, both = a$qual_di & a$qual_dd,
      di = a$qual_di, dd = a$qual_dd,
      stop("unknown criterion: ", criterion))
    a$early_ok <- if (fenwick) {
      lim <- fenwick_limit(T)
      !is.na(lim) & fenwick_cell_kill(m, d) <= lim + eps
    } else is.finite(a$bed_early) & (relative | a$bed_early > 0) & a$bed_early <= cap_early + eps
    a$late_ok <- a$bed_late <= cap_late + eps
    a$oar_ok <- if (is.null(oar_check)) rep(TRUE, length(m)) else oar_check(m, d)
    # Ranking score: evaluable only when the endpoints it needs are evaluable.
    ok_di <- is.finite(a$d_di); ok_dd <- is.finite(a$d_dd)
    a$score <- switch(rank_by,
      best = ifelse(ok_di & ok_dd, pmax(a$d_di, a$d_dd), ifelse(ok_di, a$d_di, a$d_dd)),
      worst = ifelse(ok_di & ok_dd, pmin(a$d_di, a$d_dd), NA_real_),
      di = a$d_di,
      dd = a$d_dd,
      stop("unknown rank_by: ", rank_by))
    a$rank_eligible <- is.finite(a$score)
    a
  }
  a <- evaluate(g$m, g$d, g$T)
  a <- a[a$tumor_ok & a$early_ok & a$late_ok & a$oar_ok, , drop = FALSE]
  if (nrow(a) == 0) return(out)

  # d_min is the smaller of the two differences, defined only when both are.
  a$d_min <- ifelse(is.finite(a$d_di) & is.finite(a$d_dd), pmin(a$d_di, a$d_dd), NA_real_)
  a$credited_by <- ifelse(a$qual_di & a$qual_dd, "DI and DD",
                          ifelse(a$qual_di, "DI only", "DD only"))
  a$beyond_precedent <- a$d > PRECEDENT_MAX_D + eps
  a$weeks_saved <- (ref$T - a$T) / 7
  a$fractions_saved <- ref$m - a$m
  a$early_slack <- if (fenwick) fenwick_limit(a$T) - fenwick_cell_kill(a$m, a$d) else cap_early - a$bed_early
  a$late_slack <- cap_late - a$bed_late
  feasible <- a[order(a$m, !a$rank_eligible, -a$score), setdiff(names(a), c("tumor_ok", "early_ok", "late_ok", "oar_ok")),
                drop = FALSE]
  rownames(feasible) <- NULL

  a <- a[a$rank_eligible, , drop = FALSE]
  if (nrow(a) == 0) {
    out <- blocked("no_rankable_row")
    attr(out, "feasible") <- feasible
    return(out)
  }
  a <- a[order(a$m, -a$score), , drop = FALSE]
  a <- a[!duplicated(a$m), , drop = FALSE]
  a <- a[order(-a$score), , drop = FALSE]

  # What would the next dose step break?
  nxt_d <- round(a$d + d_step, 6)
  nx <- evaluate(a$m, nxt_d, a$T)
  broken <- mapply(function(e, l, t, r, o) {
    parts <- c(if (!e) "early toxicity", if (!l) "late toxicity", if (!o) "organ-at-risk limit", if (!t) "tumor criterion")
    if (length(parts) == 0 && !r) return("ranking not evaluable (a tumor BED is not positive)")
    if (length(parts) == 0) "none (a higher dose ranks lower)" else paste(parts, collapse = " and ")
  }, nx$early_ok, nx$late_ok, nx$tumor_ok, nx$rank_eligible, nx$oar_ok)
  a$next_step <- ifelse(nxt_d > d_max + eps, "end of dose search range", broken)
  a$tumor_ok <- NULL
  a$early_ok <- NULL
  a$late_ok <- NULL
  a$oar_ok <- NULL
  a$rank_eligible <- NULL
  rownames(a) <- NULL
  a <- a[, names(empty_suggestions()), drop = FALSE]
  attr(a, "feasible") <- feasible
  a
}

empty_suggestions <- function() {
  data.frame(m = integer(), d = numeric(), T = numeric(), total_dose = numeric(),
             bed_di = numeric(), bed_dd = numeric(), bed_early = numeric(),
             eqd2_early = numeric(), bed_late = numeric(), eqd2_late = numeric(),
             d_di = numeric(), d_dd = numeric(), d_early = numeric(),
             d_late = numeric(), d_min = numeric(), qual_di = logical(),
             qual_dd = logical(), credited_by = character(),
             beyond_precedent = logical(), score = numeric(),
             next_step = character(), weeks_saved = numeric(),
             fractions_saved = numeric(), early_slack = numeric(), late_slack = numeric())
}

# Regimen at which the DD model is calibrated, unless the user changes it.
default_anchor <- function() list(m = 35, d = 2, T = 47)

# Comparison (control) regimens offered as presets. HYPNO (Bentzen et al.,
# IJROBP 2026): 55 Gy/20 fx at 5 fx/week and 66 Gy/33 fx at 6 fx/week, with
# overall times for a Monday start.
comparator_presets <- function() {
  list(
    hypno_test = list(m = 20, d = 2.75, T = 26, calendar = list(fx_per_week = 5, start_weekday = 1, skip_days = integer()),
                      label = "HYPNO test arm: 55 Gy in 20 fractions, 5 fractions/week (26 days)"),
    hypno_control = list(m = 33, d = 2, T = 38, calendar = list(fx_per_week = 6, start_weekday = 1, skip_days = integer()),
                         label = "HYPNO control arm: 66 Gy in 33 fractions, 6 fractions/week (38 days)"))
}

# Published regimens shown for comparison. Differences are shown against the
# user's comparison regimen. Overall times are inclusive, Monday start; the
# HYPNO control arm is 6 fractions/week.
benchmark_regimens <- function() {
  data.frame(
    name = c("HYPNO test arm: 55 Gy in 20 fractions, 5 fractions/week",
             "HYPNO control arm: 66 Gy in 33 fractions, 6 fractions/week",
             "HYHOPE: 46.5 Gy in 15 fractions (favorable-risk HPV-positive oropharynx)"),
    m = c(20, 33, 15), d = c(2.75, 2, 3.1), T = c(26, 38, 19), fx_per_week = c(5, 6, 5),
    stringsAsFactors = FALSE)
}

# The calendars of benchmark rows (Monday start, their own fractions per week).
benchmark_calendars <- function(bm) lapply(bm$fx_per_week, function(f) list(fx_per_week = f, start_weekday = 1, skip_days = integer()))

# Withers et al. 1988: about 0.6 Gy per day, in 2-Gy fractions, compensates
# repopulation after about 4 weeks. In BED at tumor alpha/beta ab this is
# 0.6 * (1 + 2/ab) Gy per day, so lambda_di = alpha * 0.6 * (1 + 2/ab).
withers_lambda <- function(alpha, ab) alpha * 0.6 * (1 + 2 / ab)

# Tumor parameter presets (alpha in 1/Gy, ab in Gy, lambda in 1/day, Tk in
# inclusive days). Each preset sets only the fields it lists; a preset
# without lambda_dd leaves the DD maximum rate unchanged.
#   calculator: the version 1 website defaults (all five values)
#   withers:    a rule, lambda_di = withers_lambda(alpha, ab), with alpha 0.2
#               and Tk 28 days; lambda_di below is the value at ab = 10
#   hartley:    Hartley et al. 2011, alpha 0.3, ab 10, Tp 3 d, Tk 22 elapsed
#               days (23 inclusive)
#   hyhope:     HYHOPE protocol, alpha 0.35, ab 10, Tp 3 d, Tk 21 d
#   d18:        analyst scenario proposed 2026-10-18 (not a fitted set)
tumor_presets <- function() {
  list(
    calculator = list(alpha = 0.2, ab = 10, lambda_di = 0.2, lambda_dd = 0.5, Tk = 28),
    withers = list(alpha = 0.2, lambda_di = withers_lambda(0.2, 10), Tk = 28, rule = "withers"),
    hartley = list(alpha = 0.3, ab = 10, lambda_di = log(2) / 3, Tk = 23),
    hyhope = list(alpha = 0.35, ab = 10, lambda_di = log(2) / 3, Tk = 21),
    d18 = list(alpha = 0.35, ab = 10, lambda_di = 0.23, lambda_dd = 0.40, Tk = 28))
}

# Numeric values a preset sets, given the current tumor alpha/beta (needed
# by the Withers rule).
resolve_preset <- function(name, ab = 10) {
  pr <- tumor_presets()[[name]]
  if (identical(pr$rule, "withers")) pr$lambda_di <- withers_lambda(pr$alpha, ab)
  pr$rule <- NULL
  pr
}

# Defaults (version 2.3, chosen by Igor Shuryak on 2026-10-19): tumor values
# are scenario D18; toxicity values are literature defaults (see
# References/README.md). The default early-toxicity limit is the acute BED of
# HYPNO's 55 Gy in 20 fractions.
default_params <- function() {
  list(alpha = 0.35, ab = 10, lambda_di = 0.23, lambda_dd = 0.40, Tk = 28, g = 0,
       ab_e = 10, alpha_e = 0.35, lambda_e = log(2) / 2.5, Tk_e = 7,
       clock_e = "elapsed", ab_l = 3)
}

# Version 1 tumor values with the same toxicity values (the "calculator" preset).
legacy_params <- function() modifyList(default_params(), resolve_preset("calculator"))

DEFAULT_EARLY_MODE <- "hypno"
# The tumor profile the app starts with (version 4.5.0): the trial-fit point scenario,
# or scenario D18 when the trial-fit point values cannot be read (startup_profile()).
DEFAULT_PRESET <- "refit"

# The six tumor fields. A complete profile (D18, trial-fit point) sets all six, so
# choosing it never keeps a value of the previous profile (review 4.1, 2026-11-09).
TUMOR_FIELDS <- c("alpha", "ab", "lambda_di", "lambda_dd", "Tk", "g")
COMPLETE_PROFILES <- c("d18", "refit")
d18_profile <- function() modifyList(tumor_presets()$d18, list(g = 0))

# Name of the profile or preset the six tumor values match, or "custom". Complete
# profiles must match all six fields. The partial literature presets keep their
# documented meaning: they match on the fields they set (g and, for some, the DD
# rate are not part of them).
profile_matching <- function(vals, refit = NULL, tol = 1e-6) {
  v <- vals[TUMOR_FIELDS]
  if (any(vapply(v, function(x) !is.numeric(x) || length(x) != 1 || !is.finite(x), logical(1)))) return("custom")
  # Field by field (all.equal on the vector would average the six relative differences).
  near <- function(a, b) all(abs(a - b) <= tol * pmax(abs(b), 1e-3))
  same <- function(pr) near(unlist(v[TUMOR_FIELDS]), unlist(pr[TUMOR_FIELDS]))
  if (!is.null(refit) && same(refit)) return("refit")
  if (same(d18_profile())) return("d18")
  for (nm in setdiff(names(tumor_presets()), COMPLETE_PROFILES)) {
    pr <- resolve_preset(nm, v$ab)
    keys <- intersect(names(pr), TUMOR_FIELDS)
    if (near(unlist(v[keys]), unlist(pr[keys]))) return(nm)
  }
  "custom"
}

default_ref <- function() list(m = 35, d = 2, T = 47)

# Fraction search range shown after the reference number of fractions
# changes: from 5 (or fewer, if the reference is very short) up to one
# fraction below the reference.
search_range_for_ref <- function(ref_m) {
  hi <- max(1, ref_m - 1)
  c(min(5, hi), hi)
}

# Definitions of the sensitivity scenarios: every tumor preset at each tumor
# alpha/beta. Values a preset does not set (lambda_dd for the DI-only presets,
# g, the toxicity values) are inherited from p; the anchor is shared. These
# are selected scenarios, not a probability distribution.
scenario_set <- function(p, ab_values = SCENARIO_AB_VALUES) {
  rows <- list()
  for (nm in names(tumor_presets())) for (ab in ab_values) {
    pr <- resolve_preset(nm, ab)
    q <- modifyList(p, pr)
    q$ab <- ab
    rows[[length(rows) + 1]] <- data.frame(
      preset = nm, ab = ab, alpha = q$alpha, lambda_di = q$lambda_di, lambda_dd = q$lambda_dd,
      Tk = q$Tk, g = if (is.null(q$g)) 0 else q$g, lambda_dd_inherited = is.null(pr$lambda_dd),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

# Deterministic sensitivity: tumor BED differences of one regimen from the
# comparison regimen over scenario_set(). Raw BEDs are kept; a difference is
# shown only when tumor_endpoint() finds it evaluable (valid_di, valid_dd),
# otherwise it is NA with the reason.
sensitivity_table <- function(reg, ref, anchor, p, ab_values = SCENARIO_AB_VALUES) {
  ss <- scenario_set(p, ab_values)
  rows <- lapply(seq_len(nrow(ss)), function(i) {
    q <- modifyList(p, as.list(ss[i, c("alpha", "ab", "lambda_di", "lambda_dd", "Tk", "g")]))
    cal <- dd_setup(q, anchor)
    a <- compute_all(c(reg$m, ref$m), c(reg$d, ref$d), c(reg$T, ref$T), q, anchor)
    e_di <- tumor_endpoint(a$bed_di[1], a$bed_di[2])
    e_dd <- tumor_endpoint(a$bed_dd[1], a$bed_dd[2], cal$status != "infeasible")
    data.frame(dd_status = cal$status,
               ref_di = a$bed_di[2], cand_di = a$bed_di[1], valid_di = e_di$valid,
               reason_di = e_di$reason, d_di = e_di$delta,
               ref_dd = a$bed_dd[2], cand_dd = a$bed_dd[1], valid_dd = e_dd$valid,
               reason_dd = e_dd$reason, d_dd = e_dd$delta, stringsAsFactors = FALSE)
  })
  out <- cbind(ss, do.call(rbind, rows))
  out$anchor_m <- anchor$m; out$anchor_d <- anchor$d; out$anchor_T <- anchor$T
  out
}

# Counts and ranges over sensitivity scenarios for one regimen. A scenario is
# evaluable when both models' differences are valid. Counts and both ranges
# use the same population, the evaluable scenarios (ranges NA when there are
# none). n_valid_di and n_valid_dd give each model's own count for reference.
scenario_summary <- function(st, margin) {
  both <- st$valid_di & st$valid_dd
  rng <- function(x, ok) if (any(ok)) range(x[ok]) else c(NA_real_, NA_real_)
  di <- rng(st$d_di, both); dd <- rng(st$d_dd, both)
  data.frame(d_di_min = di[1], d_di_max = di[2], d_dd_min = dd[1], d_dd_max = dd[2],
             n_scenarios = nrow(st), n_valid_di = sum(st$valid_di), n_valid_dd = sum(st$valid_dd),
             n_valid_both = sum(both), n_invalid = nrow(st) - sum(both),
             n_pass_both = sum(both & st$d_di >= margin - 1e-9 & st$d_dd >= margin - 1e-9))
}

# Two-model agreement: regimens whose tumor BED change from the comparison is
# at least `margin` under BOTH models with the current parameters (one dose
# per fraction per number of fractions, ranked by the smaller change), plus
# how that holds over the sensitivity scenarios (scenario_summary()). The
# margin is a BED margin applied at each scenario's tumor alpha/beta.
# dd_onset is the DD repopulation onset day with the current parameters (Inf
# when there is no accelerated repopulation); before_di_onset says whether
# the course ends before the DI onset day. The candidate-by-scenario table is
# attached as attribute "scenario_detail".
# `...` passes toxicity limits and the search grid to suggest_regimens().
agreement_regimens <- function(p, ref, anchor, margin = -3, ab_values = SCENARIO_AB_VALUES, ...) {
  s <- suggest_regimens(p, ref, anchor = anchor, criterion = "both", rank_by = "worst",
                        min_gain = margin, ...)
  if (nrow(s) == 0) return(s)
  feasible <- attr(s, "feasible")
  s <- s[order(s$m), , drop = FALSE]
  cal <- dd_setup(p, anchor)
  s$dd_onset <- dd_onset_rate(s$m, s$d, s$T, cal$alpha, p$ab, p$lambda_dd, cal$c_over_alpha)$onset
  s$before_di_onset <- s$T < p$Tk
  detail <- list()
  rob <- lapply(seq_len(nrow(s)), function(i) {
    st <- sensitivity_table(list(m = s$m[i], d = s$d[i], T = s$T[i]), ref, anchor, p, ab_values)
    detail[[i]] <<- cbind(m = s$m[i], d = s$d[i], T = s$T[i], st,
                          pass_both = st$valid_di & st$valid_dd &
                            st$d_di >= margin - 1e-9 & st$d_dd >= margin - 1e-9)
    scenario_summary(st, margin)
  })
  s <- cbind(s, do.call(rbind, rob))
  rownames(s) <- NULL
  det <- do.call(rbind, detail)
  rownames(det) <- NULL
  attr(s, "scenario_detail") <- det
  attr(s, "feasible") <- feasible
  s
}
