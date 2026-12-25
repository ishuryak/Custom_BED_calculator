# Organ-at-risk (OAR) module (version 3).
#
# Constraints stated for one fractionation are converted to another with the
# linear-quadratic isoeffect and an organ alpha/beta, as the HYPNO trial
# describes (Bentzen et al. 2026: alpha/beta 3 Gy, 2 Gy for spinal cord and
# brainstem; for mean doses, ideally bin by bin over the dose-volume
# histogram). Every constraint in data/oar_constraints.csv carries its source,
# page and a verbatim quote. Nothing here is a statement that a plan is safe:
# the output is "within" or "exceeds the converted constraint under the
# stated alpha/beta".
#
# Version 3.1 (2026-10-25 review, OAR-01 to OAR-05):
# - A mean-dose limit is a physical mean from its source. It is compared with
#   the planned physical mean, with the source fractionation stated. The mean
#   EQD2 is shown for illustration only and never decides a status.
# - Maximum-dose limits keep the LQ conversion (the HYPNO method); the cord's
#   2-Gy-per-fraction anchor stays an EQD2 comparison.
# - Each limit has its source operator: HYHOPE's limits are strict ("<").
# - HYHOPE's mandatory PRVs (cord + 5 mm, brainstem + 5 mm) are organs of
#   their own, and unassessed mandatory metrics are listed.
# - A DVH maximum is the interval of the highest occupied bin, never a bin
#   midpoint; a bin that straddles the limit is "indeterminate".
# - An entered organ without a verified constraint is never a pass.

# Version 3.2 (internal review of 2026-12-16, P1.1-P1.4 and P2.1): the constraint library's SHA-256 is
# recorded with every applied search and enforced on replay; a DVH mean, like a maximum, is an
# interval and a status is definite only when both bounds agree; structured status classes; rule ID,
# level and HYHOPE numerical bands are carried with each row. Percent-of-prescription searches give
# the same results under 3.1 and 3.2, so 3.1 searches still replay (OAR_REPLAYABLE_VERSIONS).
# 3.3 (review of 2026-12-23, item 2.3): a DVH header must name exactly one dose unit and one volume
# unit, and an Eclipse table exactly one absolute dose and one volume column; a DVH needs its source
# plan's prescription and number of fractions and an explicit choice between a review of that plan and
# a projection. Percent-of-prescription searches are unchanged, so 3.1 and 3.2 searches still replay.
# 3.4 (audit of 2026-12-24, sections 2 and 3): every draw is compared with its own converted limit (3.3
# reused the first draw's limit for every draw); a value equal to a strict limit has one status
# everywhere; the HYHOPE bands use the source's operators at both cut points; a dose-file header is
# validated whole; the source plan's dose and fractions are bounded; an uploaded curve needs an explicit
# confirmation of plan and mapping. With ONE organ alpha/beta (every deterministic search) the limit
# comparison is the one 3.1 to 3.3 made, so those searches still replay. Uncertainty files are governed
# by UNCERTAINTY_VERSION, and 3.3 files are refused there.
OAR_VERSION <- "3.4"
OAR_REPLAYABLE_VERSIONS <- c("3.1", "3.2", "3.3", "3.4")
NEAR_FRACTION <- 0.05          # "within 5% of" the converted limit
LQ_POINT_DOSE_FLAG_GY <- 5     # dose per fraction above which a point-dose conversion is flagged

# The library is parsed from the same bytes whose SHA-256 is attached (attribute "sha256"), so the
# digest recorded with a result names exactly the rules that produced it (review P1.1, 2026-12-16).
load_constraints <- function(path = file.path("data", "oar_constraints.csv")) {
  bytes <- readBin(path, "raw", n = file.size(path))
  txt <- rawToChar(bytes); Encoding(txt) <- "UTF-8"
  x <- utils::read.csv(text = sub("^\ufeff", "", txt), stringsAsFactors = FALSE, encoding = "UTF-8")
  stopifnot(all(c("id", "organ", "metric", "limit_gy", "limit_lo_gy", "n_fractions", "level",
                  "ab_class", "library", "source_short", "page", "quote", "operator", "scope_note") %in% names(x)))
  x$scope_note[is.na(x$scope_note)] <- ""
  stopifnot(all(x$operator %in% c("<", "\u2264")))
  attr(x, "sha256") <- digest::digest(bytes, algo = "sha256", serialize = FALSE)
  x
}

# Version and clinical scope of each library, shown with the results.
OAR_LIBRARY_META <- list(
  QUANTEC = list(version = "QUANTEC 2010 (Int J Radiat Oncol Biol Phys 76(3) Suppl)",
                 scope = paste("Conventional fractionation (about 1.8-2 Gy per fraction to the target).",
                               "Mean-dose limits are physical means from those courses.")),
  HYHOPE = list(version = "HYHOPE protocol v4.2 (30 Jan 2024), sec. 4.1.4.2; body headers say v4.1",
                scope = paste("Tables for 12, 15 and 20 fractions. The 12-fraction level was removed by",
                              "amendment and is kept as historical modeling context.")))

# Organs offered in the app, each tied to the constraint used by default in
# each library. QUANTEC values are stated in 2-Gy fractions (n_fractions 0).
# HYHOPE values are stated for 12, 15 and 20 fractions. Organs whose
# conventional constraint was not found in a verified source have no QUANTEC
# entry (NA) and can be assessed with the HYHOPE library only.
OAR_ORGANS <- data.frame(
  key = c("cord", "cord_prv", "brainstem", "brainstem_prv", "mandible", "parotid", "submandibular",
          "constrictors", "larynx", "oral_cavity", "esophagus", "cochlea", "plexus"),
  label = c("Spinal cord", "Spinal cord + 5 mm", "Brainstem", "Brainstem + 5 mm", "Mandible",
            "Parotid (spared side)", "Submandibular gland (spared side)",
            "Pharyngeal constrictors", "Larynx", "Oral cavity (outside target)", "Cervical esophagus",
            "Cochlea", "Brachial plexus"),
  metric = c("Dmax", "Dmax", "Dmax", "Dmax", "Dmax", "Dmean", "Dmean", "Dmean", "Dmean", "Dmean", "Dmean", "Dmean", "Dmax"),
  ab_class = c("cord", "cord", "cord", "cord", "oar", "oar", "oar", "oar", "oar", "oar", "oar", "oar", "oar"),
  quantec_id = c("OAR079", NA, "OAR089", NA, NA, "OAR086", "OAR088", NA, "OAR094", NA, NA, "OAR099", NA),
  hyhope_organ = c("Spinal cord", "Spinal cord + 5 mm", "Brainstem", "Brainstem + 5 mm", "Mandible",
                   "Contralateral parotid", "Contralateral submandibular gland", "Pharyngeal constrictors", "Larynx",
                   "Oral cavity (excluding PTV)", "Cervical esophagus", "Cochlea", "Brachial plexus"),
  stringsAsFactors = FALSE)

# Default organ alpha/beta (Gy) by class, as used by HYPNO.
default_oar_ab <- function() c(cord = 2, oar = 3)

# --- LQ conversion -----------------------------------------------------------

# EQD2 of a uniform physical dose D given in n fractions.
eqd2_physical <- function(D, n, ab) D * (D / n + ab) / (2 + ab)

# Physical dose in n fractions with the given EQD2 (inverse of eqd2_physical).
physical_from_eqd2 <- function(E, n, ab) n / 2 * (-ab + sqrt(ab^2 + 4 * E * (2 + ab) / n))

# EQD2 of a constraint row: limits stated in 2-Gy fractions (n_fractions 0)
# are EQD2 already; others are converted from their own fractionation.
#
# n_fractions is ONE source number of fractions (a constraint row has one); limit_gy and ab may be
# vectors, and the result has one value per alpha/beta. Version 3.4 (audit of 2026-12-24, item 2.1):
# this used ifelse(n_fractions == 0, ...), whose result is as short as its scalar test, so a vector of
# drawn alpha/beta values returned only the FIRST draw's limit and every draw was compared with it.
constraint_eqd2 <- function(limit_gy, n_fractions, ab) {
  if (length(n_fractions) != 1 || !is.finite(n_fractions) || n_fractions < 0 || n_fractions != round(n_fractions))
    stop("constraint_eqd2: the source number of fractions must be one whole number, 0 or more.", call. = FALSE)
  if (n_fractions == 0) return(rep_len(limit_gy, max(length(limit_gy), length(ab))))
  eqd2_physical(limit_gy, n_fractions, ab)
}

# Physical limit at m fractions of a constraint (limit_gy at n_fractions).
convert_limit <- function(limit_gy, n_fractions, m, ab) {
  physical_from_eqd2(constraint_eqd2(limit_gy, n_fractions, ab), m, ab)
}

# Does a planned value meet a limit under the source operator? Strict "<"
# fails at equality; a 1e-9 Gy tolerance absorbs rounding only.
limit_met <- function(planned, limit, op = "\u2264") {
  if (identical(op, "<")) planned < limit - 1e-9 else planned <= limit + 1e-9
}

# The one organ check shared by the table and both searches. row: a constraint
# row; metric: "Dmax" or "Dmean"; phys: planned physical dose in m fractions
# (vector over draws or regimens); ab: organ alpha/beta (same length or 1).
# A mean-dose limit is a physical mean: compared on physical dose, whatever
# alpha/beta. A maximum is compared as EQD2 (LQ conversion).
#
# Version 3.4 (audit of 2026-12-24, item 2.2): at a table's OWN number of fractions a maximum is
# compared as the physical dose against the tabulated limit. E(D, n, b) increases with D for b > 0, so
# E(D) < E(L) at the same n is exactly D < L whatever the alpha/beta, and comparing the physical doses
# keeps the status, the protocol band and the searches on one decision at equality.
# organ_compare() returns list(met, equal): equal marks a value within the rounding tolerance of the
# limit (it fails a strict "<" and passes "≤").
native_table <- function(row, m) row$n_fractions > 0 && isTRUE(all.equal(as.numeric(row$n_fractions), as.numeric(m)))
organ_compare <- function(row, metric, phys, m, ab) {
  if (metric == "Dmean" || native_table(row, m)) { x <- phys; L <- row$limit_gy }
  else { x <- eqd2_physical(phys, m, ab); L <- constraint_eqd2(row$limit_gy, row$n_fractions, ab) }
  list(met = limit_met(x, L, row$operator), equal = abs(x - L) <= 1e-9)
}
organ_meets <- function(row, metric, phys, m, ab) organ_compare(row, metric, phys, m, ab)$met

no_constraint_error <- function(organ_key, library) {
  stop(sprintf("%s has no verified constraint in the %s library. Clear its dose or choose another library.",
               OAR_ORGANS$label[OAR_ORGANS$key == organ_key], library), call. = FALSE)
}

# The constraint row an organ uses for a library at m fractions. HYHOPE:
# the per-protocol (mandatory) row or the recommended row, from the table
# with the nearest number of fractions (12, 15 or 20; ties go to the larger).
pick_constraint <- function(lib, organ_key, library = c("QUANTEC", "HYHOPE"), m = 20, metric = NULL) {
  library <- match.arg(library)
  o <- OAR_ORGANS[OAR_ORGANS$key == organ_key, ]
  if (nrow(o) != 1) stop("unknown organ: ", organ_key)
  met <- if (is.null(metric)) o$metric else metric
  if (library == "QUANTEC") {
    if (is.na(o$quantec_id)) return(NULL)
    return(lib[lib$id == o$quantec_id, , drop = FALSE])
  }
  rows <- lib[lib$library == "HYHOPE" & lib$organ == o$hyhope_organ & lib$metric == met &
                lib$level %in% c("per_protocol", "recommended"), , drop = FALSE]
  if (nrow(rows) == 0) return(NULL)
  ns <- sort(unique(rows$n_fractions))
  n_use <- ns[which.min(abs(ns - m) - 1e-6 * ns)]
  rows[rows$n_fractions == n_use, , drop = FALSE][1, , drop = FALSE]
}

# --- dose-volume histograms --------------------------------------------------

DVH_MAX_DOSE_GY <- 300   # a larger dose means a unit error (cGy read as Gy)

# Shared validator of a cumulative DVH, before any arithmetic (files and the
# public functions). dose: bin edges in Gy, strictly increasing; volume:
# cumulative volume at or above each dose, non-increasing, ending at zero (a
# closed tail). unit "%" also requires the curve to start at 100%.
validate_dvh <- function(dose, volume, unit = NA, name = "The DVH") {
  fail <- function(...) stop(name, ": ", ..., call. = FALSE)
  if (!is.numeric(dose) || !is.numeric(volume) || length(dose) != length(volume))
    fail("dose and volume must be numbers of the same length.")
  if (length(dose) < 2) fail("at least two rows are needed.")
  if (any(!is.finite(dose)) || any(!is.finite(volume))) fail("every dose and volume must be a finite number.")
  if (any(dose < 0) || any(volume < 0)) fail("doses and volumes must not be negative.")
  if (any(diff(dose) <= 0)) fail("doses must increase from row to row (no repeated or unordered doses).")
  if (any(diff(volume) > 1e-9 * max(1, max(volume)))) stop("A cumulative DVH must not increase with dose.", call. = FALSE)
  if (volume[1] <= 0) fail("the total volume must be positive.")
  # Any positive residual volume leaves a dose tail beyond the last row, so no finite maximum (review P1.3).
  if (volume[length(volume)] != 0)
    fail(sprintf("the curve ends at %g (not zero volume), so its maximum dose is unknown. Export the full curve.",
                 volume[length(volume)]))
  if (identical(unit, "cc") && dose[1] != 0)
    fail(sprintf(paste("a cc DVH must start at 0 Gy, where it gives the structure's total volume; this one starts",
                       "at %g Gy, so the total volume is unknown. Export the full curve from 0 Gy."), dose[1]))
  if (identical(unit, "%") && abs(volume[1] - 100) > 0.5)
    fail(sprintf(paste("a %% DVH must start at 100%% of the structure (within 0.5 percentage points, for rounding in the",
                       "export); this one starts at %g%%."), volume[1]))
  if (max(dose) > DVH_MAX_DOSE_GY) fail(sprintf("doses above %g Gy: check the dose unit (Gy or cGy).", DVH_MAX_DOSE_GY))
  invisible(TRUE)
}

# Differential DVH from a cumulative one (validated first). Returns, per
# occupied bin, its lower and upper dose edges, its midpoint (for mean-dose
# quadrature only) and its volume.
cumulative_to_differential <- function(dose, volume) {
  validate_dvh(dose, volume)
  k <- length(dose)
  v <- volume[-k] - volume[-1]
  keep <- v > 0
  data.frame(dose = ((dose[-k] + dose[-1]) / 2)[keep], volume = v[keep],
             lo = dose[-k][keep], hi = dose[-1][keep])
}

# Mean physical dose and mean EQD2 (bin by bin, midpoint quadrature) of a
# differential DVH whose doses were delivered in n fractions, and the
# maximum as the interval [max_lo, max_hi] of the highest occupied bin: the
# histogram does not locate the maximum inside that bin.
dvh_means <- function(diff_dvh, n, ab) {
  if (!nrow(diff_dvh) || !is.finite(sum(diff_dvh$volume)) || sum(diff_dvh$volume) <= 0)
    stop("A differential DVH needs a positive total volume.", call. = FALSE)   # audit 7.4: w was NaN
  w <- diff_dvh$volume / sum(diff_dvh$volume)
  top <- which.max(diff_dvh$hi)
  bed <- function(x) x + x^2 / (n * ab)          # voxel BED of a course dose x in n equal fractions; zero at zero dose
  # The mean lies between the volume-weighted lower and upper bin edges (review P1.4): the midpoint is
  # one value inside that interval, not the mean itself. The same holds for a mean of a transformed
  # dose (review of 2026-12-23, X7): BED and EQD2 increase with dose, so each bin is converted at its
  # lower and upper edge BEFORE averaging. Converting the mean dose instead would drop the variance
  # term of Hoffmann and Nahum 2013 (appendix A): mean voxel BED = mu + (mu^2 + sigma^2) / (n ab).
  list(mean_dose = sum(w * diff_dvh$dose),
       mean_lo = sum(w * diff_dvh$lo), mean_hi = sum(w * diff_dvh$hi),
       mean_eqd2 = sum(w * eqd2_physical(diff_dvh$dose, n, ab)),
       mean_eqd2_lo = sum(w * eqd2_physical(diff_dvh$lo, n, ab)), mean_eqd2_hi = sum(w * eqd2_physical(diff_dvh$hi, n, ab)),
       mean_bed = sum(w * bed(diff_dvh$dose)),
       mean_bed_lo = sum(w * bed(diff_dvh$lo)), mean_bed_hi = sum(w * bed(diff_dvh$hi)),
       max_lo = diff_dvh$lo[top], max_hi = diff_dvh$hi[top])
}

# Mean voxel BED and EQD2 of an organ from the moments of its dose distribution (Hoffmann and Nahum
# 2013, appendix A, equations A.1-A.4): mu = mean course dose, sigma2 = dose-volume weighted POPULATION
# variance (Gy^2), n equal fractions, complete repair, one tissue alpha/beta. Minimum, mean and maximum
# do not give sigma2: if they are true bounds, 0 <= sigma2 <= (max - mu)(mu - min), and
# organ_variance_bound() returns that upper end. Research helpers; no status uses them.
organ_mean_bed <- function(mu, sigma2, n, ab) {
  # Audit of 2026-12-24, item 7.4: n = 20.5, an infinite variance and vectors of unequal length passed.
  fin <- function(x) is.numeric(x) && length(x) >= 1 && all(is.finite(x))
  if (!fin(mu) || !fin(sigma2) || !fin(n) || !fin(ab))
    stop("Organ moments, fractions and alpha/beta must be finite numbers.", call. = FALSE)
  if (length(n) != 1 || n < 1 || n != round(n)) stop("The number of fractions must be one whole number, 1 or more.", call. = FALSE)
  len <- c(length(mu), length(sigma2), length(ab))
  if (any(len != 1 & len != max(len))) stop("Organ moment vectors must have one length (or length 1).", call. = FALSE)
  if (any(mu < 0) || any(sigma2 < -1e-12) || any(ab <= 0))
    stop("The mean dose and its variance cannot be negative, and alpha/beta must be positive.", call. = FALSE)
  bed <- mu + (mu^2 + sigma2) / (n * ab)
  list(bed = bed, eqd2 = bed / (1 + 2 / ab))
}
organ_variance_bound <- function(min_dose, mean_dose, max_dose) {
  x <- list(min_dose, mean_dose, max_dose); len <- lengths(x)
  if (!all(vapply(x, function(v) is.numeric(v) && length(v) >= 1 && all(is.finite(v)), logical(1))))
    stop("The dose summary must be finite numbers.", call. = FALSE)
  if (any(len != 1 & len != max(len))) stop("Dose summary vectors must have one length (or length 1).", call. = FALSE)
  if (any(min_dose < 0)) stop("A physical dose cannot be negative.", call. = FALSE)
  if (any(!(min_dose <= mean_dose + 1e-9 & mean_dose <= max_dose + 1e-9)))
    stop("Inconsistent dose summary: the mean must lie between the minimum and the maximum.", call. = FALSE)
  pmax(0, (max_dose - mean_dose) * (mean_dose - min_dose))
}

# What an uploaded DVH can be used for (review of 2026-12-23, item 2.3). A source-plan comparison
# needs the plan's own prescription AND number of fractions, delivered as one course with the same
# number of fractions throughout: the file does not record them, and total dose alone cannot identify
# the fractionation. Anything else is a projection (doses multiplied by the ratio of prescriptions and
# evaluated at the new number of fractions), which must be chosen explicitly. Returns list(ok, mode
# "source" | "projection", scale, text) or list(ok = FALSE, text = what is missing).
DVH_SOURCE_TOTAL_GY <- c(1, 200)
DVH_SOURCE_FRACTIONS <- c(1L, 100L)
dvh_source_plan <- function(src_total, src_n, single_course, intent, m, d) {
  num <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x) && x > 0
  if (!num(src_total) || !num(src_n) || src_n != round(src_n))
    return(list(ok = FALSE, text = "Enter the prescription total dose and the number of fractions of the plan the DVH comes from. Until then no organ status is given."))
  # The limits the page advertises are enforced here too (audit of 2026-12-24, item 3.2): 5500 typed as
  # Gy gave a scale of 0.01 and a false pass. These are input limits of the calculator, not clinical ones.
  if (src_total < DVH_SOURCE_TOTAL_GY[1] || src_total > DVH_SOURCE_TOTAL_GY[2])
    return(list(ok = FALSE, text = sprintf(paste(
      "The source plan's prescription must be between %g and %g Gy, in Gy for the whole course; %g was entered.",
      "If that is a dose in cGy, divide it by 100 and enter it again. No organ status is given until then."),
      DVH_SOURCE_TOTAL_GY[1], DVH_SOURCE_TOTAL_GY[2], src_total)))
  if (src_n < DVH_SOURCE_FRACTIONS[1] || src_n > DVH_SOURCE_FRACTIONS[2])
    return(list(ok = FALSE, text = sprintf("The source plan's number of fractions must be a whole number from %d to %d; %g was entered.",
                                           DVH_SOURCE_FRACTIONS[1], DVH_SOURCE_FRACTIONS[2], src_n)))
  if (!isTRUE(single_course))
    return(list(ok = FALSE, text = paste("A DVH summed over a sequential boost, a replan or phases with different numbers of fractions cannot be",
                                         "converted with one number of fractions. Confirm that the DVH is one plan delivered in one course, or assess each phase separately.")))
  scale <- m * d / src_total
  same <- isTRUE(all.equal(src_total, m * d)) && isTRUE(all.equal(src_n, m))
  src <- sprintf("%g Gy in %d fractions", src_total, as.integer(src_n)); ev <- sprintf("%g Gy in %d fractions", m * d, as.integer(m))
  if (identical(intent, "source")) {
    if (!same) return(list(ok = FALSE, text = sprintf(paste(
      "The source plan (%s) is not the evaluated regimen (%s), so this is not a review of the source plan.",
      "Set the evaluated regimen to the source plan, or choose the projection."), src, ev)))
    return(list(ok = TRUE, mode = "source", scale = 1, text = sprintf("Review of the source plan: %s, doses as exported.", src)))
  }
  if (!identical(intent, "projection"))
    return(list(ok = FALSE, text = "Choose how the DVH is used: a review of the source plan, or a projection to the evaluated regimen."))
  list(ok = TRUE, mode = "projection", scale = scale, text = sprintf(paste(
    "PROJECTION, not a measured plan: source plan %s, evaluated %s. Doses are multiplied by %.4f and evaluated at %d fractions.",
    "It assumes the dose distribution scales with the prescription, which a replan need not do%s."),
    src, ev, scale, as.integer(m), if (same) "; the prescriptions are equal, so the factor is 1" else ""))
}

# --- DVH files ---------------------------------------------------------------

DVH_MAX_BYTES <- 2 * 1024^2
ID_PATTERN <- "(patient\\s*name|patient\\s*id|\\bmrn\\b|medical\\s*record|date\\s*of\\s*birth|\\bdob\\b|birth\\s*date)\\s*[:=,;\\t]\\s*\\S"

# Refuse text that carries a patient identifier with a value. Returns the
# offending line numbers (never the content) or integer(0).
identifier_lines <- function(lines) which(grepl(ID_PATTERN, lines, ignore.case = TRUE, perl = TRUE))

# CSV columns whose header names an identifier, whatever its quoting, byte
# order mark, case, spacing or separators ("Patient ID", " patient_id ", MRN).
identifier_columns <- function(header) {
  n <- tolower(gsub("[^A-Za-z0-9]", "", gsub("\ufeff", "", header, fixed = TRUE)))
  which(grepl("patientname|patientid|medicalrecord|dateofbirth|birthdate", n) |
          n %in% c("mrn", "dob", "id", "name", "patient", "birthday"))
}

# Dose and volume column headers (version 3.4, audit of 2026-12-24, item 3.1). A header is validated
# as a WHOLE against the supported spellings before any value is read; nothing is inferred from the
# size of the numbers. Refused: a second dose or volume unit anywhere in the header (in any letter
# case), a dose per fraction, a biological or relative dose used as the dose axis, and any text that is
# not part of a supported header. Versions up to 3.3 looked for the unit inside the dose field only, so
# "Dose [cGy] (Gy)" in an Eclipse table and "Dose (cGy) (GY)" in a CSV were read as cGy and turned a
# 60 Gy maximum into 0.60 Gy, "within" its limit.
dose_unit_tokens <- function(text)
  regmatches(text, gregexpr("(?<![A-Za-z])c?gy(?![A-Za-z])", text, perl = TRUE, ignore.case = TRUE))[[1]]
volume_unit_tokens <- function(text)
  regmatches(text, gregexpr("%|(?<![A-Za-z])(cc|cm3|cm\u00b3)(?![A-Za-z0-9])", text, perl = TRUE, ignore.case = TRUE))[[1]]
squish <- function(x) gsub("\\s+", " ", trimws(gsub("\ufeff", "", x, fixed = TRUE)))
DOSE_HEADER <- "^(?i)(?:(?:cumulative|absolute|total|physical) )?dose ?[\\[(] ?(?-i)(cGy|Gy)(?i) ?[\\])]$"
VOLUME_HEADER <- "^(?i)(?:[a-z][a-z ]* )?vol(?:ume)? ?[\\[(] ?(?-i)(%|cc|cm3|cm\u00b3)(?i) ?[\\])]$"

# The scale to Gy of a dose column header: 1 (Gy), 0.01 (cGy), NA when it names no unit at all.
dvh_unit_scale <- function(header) {
  h <- squish(header)
  tok <- dose_unit_tokens(h)
  if (length(tok) == 0) return(NA_real_)
  if (length(tok) > 1)
    stop("The dose column header names more than one dose unit. Give exactly one, Gy or cGy.", call. = FALSE)
  m <- regmatches(h, regexec(DOSE_HEADER, h, perl = TRUE))[[1]]
  if (length(m) == 0)
    stop(paste("The dose column header is not a supported cumulative course dose, such as 'Dose (Gy)' or 'Dose [cGy]'",
               "(units spelled exactly Gy or cGy). A dose per fraction, a biological dose or a relative dose is not read as the dose axis."),
         call. = FALSE)
  if (m[2] == "cGy") 0.01 else 1
}
# The volume unit of a column header: exactly one of % or cc/cm3, in a supported header.
dvh_volume_unit <- function(header) {
  h <- squish(header)
  tok <- volume_unit_tokens(h)
  if (length(tok) == 0) return(NA_character_)
  if (length(tok) > 1) stop("The volume column header names more than one volume unit. Give exactly one, % or cc.", call. = FALSE)
  m <- regmatches(h, regexec(VOLUME_HEADER, h, perl = TRUE))[[1]]
  if (length(m) == 0)
    stop("The volume column header is not a supported cumulative volume, such as 'Volume (%)' or 'Volume (cc)'.", call. = FALSE)
  if (m[2] == "%") "%" else "cc"
}

# Parse an Eclipse-style text DVH export (one or more structures, each with a
# "Structure:" line and a table whose header contains "Dose [Gy]" or
# "Dose [cGy]" and a volume column in [%] or [cm³]/[cc]). Written to the
# layout of Eclipse text exports and tested on synthetic files; check the
# first real export against the planning system's own mean and maximum.
parse_dvh_eclipse <- function(lines) {
  starts <- grep("^\\s*Structure\\s*:", lines)
  if (length(starts) == 0) stop("No 'Structure:' line found: this does not look like an Eclipse DVH text export.")
  ends <- c(starts[-1] - 1, length(lines))
  out <- list(); first_line <- integer()
  for (k in seq_along(starts)) {
    blk <- lines[starts[k]:ends[k]]
    name <- gsub("\\s+", " ", trimws(sub("^\\s*Structure\\s*:", "", blk[1])))
    # The table header names both columns; metadata lines such as "Max Dose [cGy]: ..." do not.
    # Found loosely (any letter case, any bracketing) so that a malformed header is REFUSED below with its
    # reason, not skipped (audit of 2026-12-24, item 3.1).
    h <- which(grepl("dose", blk, ignore.case = TRUE) & grepl("vol", blk, ignore.case = TRUE) & !grepl(":", blk, fixed = TRUE))
    # A blank or repeated structure name is refused before anything is stored (review F01 of
    # 2026-10-26): a second block of the same name used to replace the first silently. Names that
    # differ only in case or spacing are the same structure (review P1.3, 2026-12-16).
    if (!nzchar(name)) stop("Line ", starts[k], ": the structure has no name.")
    # Every advertised structure must have its table: a block whose header is not recognized used to
    # be skipped, leaving the other structures to load as if the file were complete (review P1.3).
    if (length(h) == 0)
      stop("Structure '", name, "' (line ", starts[k], "): no dose and volume table header was recognized. ",
           "Export each structure with a 'Dose [Gy]' or 'Dose [cGy]' column and a 'Volume [%]' or 'Volume [cm\u00b3]' column.")
    seen <- match(tolower(name), tolower(names(out)))
    if (!is.na(seen))
      stop("Structure '", name, "' appears more than once (lines ", first_line[[names(out)[seen]]], " and ", starts[k],
           "). Export each structure once, or rename one of them.")
    first_line[[name]] <- starts[k]
    hdr <- blk[h[1]]
    # Columns are the header's bracketed units, in order: "Dose [Gy]", optional "Relative dose [%]",
    # "... Volume [%]". Every data row must have exactly that many fields (review F01).
    cols <- regmatches(hdr, gregexpr("[^\\[\\]]*\\[[^]]*\\]", hdr, perl = TRUE))[[1]]
    n_fields <- length(cols)
    at <- sprintf("Structure '%s' (line %d)", name, starts[k] + h[1] - 1)
    # Every character of the header belongs to a recognized column (audit item 3.1): text outside the
    # bracketed columns, such as a second unit in parentheses, used to fall into the next column unread.
    if (!identical(gsub("\\s+", "", paste(cols, collapse = "")), gsub("\\s+", "", hdr)))
      stop(at, ": the table header has text that is not part of a column. Export 'Dose [Gy]' or 'Dose [cGy]', ",
           "optionally 'Relative dose [%]', and one cumulative volume column.")
    col <- squish(cols)
    # Exactly one absolute dose column and one cumulative volume column (review of 2026-12-23, item
    # 2.3): with two of either, the first used to be taken silently, whatever the second said. Eclipse's
    # optional "Relative dose [%]" column is the only other column accepted.
    is_dose <- grepl("^Dose \\[(Gy|cGy)\\]$", col)
    is_rel <- grepl("^Relative dose \\[%\\]$", col)
    is_vol <- grepl("^(Ratio of Total Structure |Structure |Cumulative |Absolute )?Volume \\[(%|cm\u00b3|cm3|cc)\\]$", col)
    dcol <- which(is_dose); vcol <- which(is_vol)
    if (length(dcol) > 1)
      stop(at, ": the table header has ", length(dcol), " absolute dose columns. Export exactly one, in Gy or in cGy.")
    if (length(dose_unit_tokens(hdr)) > 1)
      stop(at, ": the table header names more than one dose unit. Export exactly one absolute dose column, in Gy or in cGy.")
    if (any(!(is_dose | is_rel | is_vol)))
      stop(at, ": column ", which(!(is_dose | is_rel | is_vol))[1], " of the table header is not supported. Supported columns are ",
           "'Dose [Gy]' or 'Dose [cGy]' (the whole-course dose), 'Relative dose [%]' and a cumulative volume in [%] or [cm\u00b3].")
    if (length(dcol) != 1)
      stop(at, ": the table header has ", length(dcol), " absolute dose columns. Export exactly one, in Gy or in cGy.")
    if (length(vcol) != 1)
      stop(at, ": the table header has ", length(vcol), " volume columns. Export exactly one cumulative volume column, in % or in cm\u00b3.")
    if (sum(is_rel) > 1) stop(at, ": the table header has more than one relative dose column.")
    scale <- if (grepl("cGy", col[dcol], fixed = TRUE)) 0.01 else 1
    vol_unit <- if (grepl("[%]", col[vcol], fixed = TRUE)) "%" else "cc"
    # Every non-blank line after the column header is a data row (review R10): a malformed or
    # non-finite row is refused with its line number, never dropped.
    idx <- if (h[1] < length(blk)) (h[1] + 1):length(blk) else integer()
    rows <- blk[idx]; keep <- nzchar(trimws(rows)); rows <- rows[keep]; line_no <- starts[k] - 1 + idx[keep]
    for (i in seq_along(rows)) {
      tok <- strsplit(trimws(rows[i]), "\\s+")[[1]]
      v <- suppressWarnings(as.numeric(tok))
      # Messages give the line number, never the line's content (review P1.3): a malformed line can hold anything.
      if (length(tok) < 2 || any(is.na(v)) || any(!is.finite(v)))
        stop("Structure '", name, "', line ", line_no[i], ": not a row of finite numbers.")
      if (length(tok) != n_fields)
        stop("Structure '", name, "', line ", line_no[i], ": ", length(tok), " fields where the column header has ",
             n_fields, " fields.")
    }
    if (length(rows) < 2) stop("Structure '", name, "': fewer than two DVH rows.")
    num <- matrix(as.numeric(unlist(strsplit(trimws(rows), "\\s+"))), ncol = n_fields, byrow = TRUE)
    out[[name]] <- data.frame(dose = num[, dcol] * scale, volume = num[, vcol])
    validate_dvh(out[[name]]$dose, out[[name]]$volume, vol_unit, sprintf("Structure '%s'", name))
    attr(out[[name]], "volume_unit") <- vol_unit
  }
  if (length(out) == 0) stop("No DVH table found.")
  out
}

# Parse a two-column CSV (dose, cumulative volume), optionally with a
# structure column. Units come from the header: "cGy" or "Gy"; "%" or
# "cc"/"cm3". A generic format for exports from any planning system.
parse_dvh_csv <- function(lines) {
  # Every line must have the header's field count: read.csv would otherwise pad a short row with NA or
  # wrap a long one into a new row (review F01 of 2026-10-26).
  body <- lines[nzchar(trimws(lines))]
  nf <- utils::count.fields(textConnection(body), sep = ",", quote = "\"", blank.lines.skip = FALSE)
  bad <- which(is.na(nf) | nf != nf[1])
  if (length(bad))
    stop(sprintf("Line %d has %s fields where the header has %d.", which(nzchar(trimws(lines)))[bad[1]],
                 if (is.na(nf[bad[1]])) "an unreadable number of" else nf[bad[1]], nf[1]))
  x <- utils::read.csv(text = paste(lines, collapse = "\n"), check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = "character")
  nm <- names(x)
  idc <- identifier_columns(nm)
  idc <- idc[vapply(idc, function(j) any(nzchar(trimws(x[[j]]))), logical(1))]
  if (length(idc))
    stop(sprintf(paste("The file has patient identifier columns with values (column%s %s). It was not read.",
                       "Remove the column, or use the local version of the calculator."),
                 if (length(idc) > 1) "s" else "", paste(idc, collapse = ", ")))
  dcol <- grep("dose", nm, ignore.case = TRUE)
  vcol <- grep("vol", nm, ignore.case = TRUE)
  scol <- grep("struct|roi|organ", nm, ignore.case = TRUE)
  # A unit named anywhere else in the header line is a competing unit (audit of 2026-12-24, item 3.1).
  if (length(dcol) != 1 || length(vcol) != 1 || length(intersect(dcol, vcol)))
    stop("The CSV needs exactly one dose column and one volume column (headers containing 'dose' and 'vol').")
  if (length(dose_unit_tokens(paste(nm, collapse = " | "))) > 1)
    stop("The dose column header names more than one dose unit. Give exactly one, Gy or cGy.", call. = FALSE)
  # Every column is accounted for: dose, volume, at most one structure column, and identifier-named
  # columns that are empty. Any other column is refused, never ignored.
  other <- setdiff(seq_along(nm), c(dcol, vcol, scol, identifier_columns(nm)))
  if (length(other))
    stop(sprintf("Column %d of the CSV is not a dose, volume or structure column. Remove it: every column must be accounted for.", other[1]))
  scale <- dvh_unit_scale(nm[dcol])
  if (is.na(scale)) stop("The dose column header must give the unit, Gy or cGy (e.g. 'Dose (Gy)').")
  vol_unit <- dvh_volume_unit(nm[vcol])
  if (is.na(vol_unit)) stop("The volume column header must give the unit, % or cc (e.g. 'Volume (%)').")
  if (length(scol) > 1)
    stop(sprintf("The CSV has more than one structure column (%s), so its rows cannot be grouped unambiguously. Keep exactly one.",
                 paste(sprintf("'%s'", nm[scol]), collapse = ", ")))
  if (length(scol) == 1) {
    s <- gsub("\\s+", " ", trimws(x[[scol]]))
    if (any(!nzchar(s))) stop("Data row ", which(!nzchar(s))[1], ": the structure has no name.")
    if (anyDuplicated(tolower(unique(s))))
      stop("Structure '", unique(s)[anyDuplicated(tolower(unique(s)))], "' appears more than once (names differ only in case). ",
           "Export each structure once, or rename one of them.")
    runs <- rle(s)$values
    dup <- unique(runs[duplicated(runs)])
    if (length(dup)) stop("Structure '", dup[1], "' appears more than once, in separate blocks of rows. ",
                          "Export each structure once, or rename one of them.")
    groups <- split(seq_len(nrow(x)), factor(s, levels = unique(s)))
  } else groups <- list(structure = seq_len(nrow(x)))
  lapply(stats::setNames(names(groups), names(groups)), function(g) {
    ix <- groups[[g]]
    d <- suppressWarnings(data.frame(dose = as.numeric(x[[dcol]][ix]) * scale, volume = as.numeric(x[[vcol]][ix])))
    if (anyNA(d)) stop("The DVH contains non-numeric values.")
    validate_dvh(d$dose, d$volume, vol_unit, if (length(groups) > 1) sprintf("Structure '%s'", g) else "The DVH")
    attr(d, "volume_unit") <- vol_unit
    d
  })
}

# Read an uploaded DVH file: size limit, identifier refusal, format choice,
# curve validation. Shiny stores an upload as a temporary file on the server;
# this function writes nothing and logs nothing, and the caller deletes the
# temporary file at once and keeps only the parsed curves in memory.
read_dvh_upload <- function(path, size) {
  if (size > DVH_MAX_BYTES) stop("The file is larger than 2 MB.")
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  bad <- identifier_lines(lines)
  if (length(bad))
    stop(sprintf(paste("The file has patient identifier fields with values (line%s %s). It was not read.",
                       "Remove or blank the patient name and ID fields, or use the local version of the calculator."),
                 if (length(bad) > 1) "s" else "", paste(utils::head(bad, 5), collapse = ", ")))
  if (any(grepl("^\\s*Structure\\s*:", lines))) parse_dvh_eclipse(lines) else parse_dvh_csv(lines)
}

# --- feasibility ---------------------------------------------------------------

# Status of a planned value against a limit, in words. basis "EQD2": a
# maximum compared with its LQ-converted constraint; "physical": a mean
# compared with the source's physical mean limit.
# met and equal come from organ_compare() where a constraint row is at hand, so the status follows the
# same decision as the band and the searches. A value equal to a strict limit is not "exceeds": it is
# reported as not meeting the strict "<" (audit of 2026-12-24, item 2.2). Its class is still "exceeds".
oar_status <- function(planned, limit, op = "≤", basis = "EQD2", met = limit_met(planned, limit, op),
                       equal = abs(planned - limit) <= 1e-9) {
  what <- if (identical(basis, "physical")) "the source limit" else "the converted constraint"
  ifelse(is.na(planned), "not assessed",
    ifelse(!met, ifelse(equal, paste("does not meet", what, "(equal to it; the source requires strictly below)"),
                        paste("exceeds", what)),
      ifelse(planned > limit * (1 - NEAR_FRACTION), paste("within 5% of", what), "within")))
}
status_exceeds <- function(status) grepl("^(exceeds|does not meet)", status)
# Four-way class of a status (review R05): an indeterminate or unassessed status is never "within".
# Only a status that says "within" is within (review P1.4, 2026-12-16): unknown text, NA and every
# "not assessed: ..." variant are "not assessed", never a pass.
status_class <- function(status) {
  ifelse(is.na(status), "not assessed",
    ifelse(grepl("^(exceeds|does not meet)", status), "exceeds",
      ifelse(grepl("^indeterminate", status), "indeterminate",
        ifelse(grepl("^within", status), "within", "not assessed"))))
}

# A dose for display: one decimal, or two within 0.05 Gy of its limit so that a value just below a
# strict limit never shows as equal to it (review P2.1).
fmt_dose <- function(x, limit = NA_real_) {
  near <- !is.na(limit) & !is.na(x) & abs(x - limit) < 0.05
  ifelse(is.na(x), "", ifelse(near, sprintf("%.2f", x), sprintf("%.1f", x)))
}

# The HYHOPE numerical band of a physical dose (review P2.1): per protocol (below the per-protocol
# limit), minor variation (up to the minor-deviation limit, where the table gives one) or major
# deviation. Given only when the evaluated number of fractions is a HYHOPE table's own; a converted
# table gets no band. NA for organs without deviation rows and for other libraries. This is numerical
# context conditional on the metric definitions matching, not a protocol judgement.
protocol_band <- function(lib, organ_key, library, m, lo, hi = lo) {
  if (!identical(library, "HYHOPE") || is.na(lo)) return(NA_character_)
  o <- OAR_ORGANS[OAR_ORGANS$key == organ_key, ]
  h <- lib[lib$library == "HYHOPE" & lib$organ == o$hyhope_organ & lib$metric == o$metric, , drop = FALSE]
  if (!any(h$level %in% c("minor_deviation", "major_deviation"))) return(NA_character_)
  row <- pick_constraint(lib, organ_key, library, m)
  if (is.null(row) || row$level != "per_protocol") return(NA_character_)
  if (row$n_fractions != m)
    return(sprintf("not assigned: the nearest HYHOPE table (%d fractions) is converted to %g fractions",
                   as.integer(row$n_fractions), m))
  at <- h[h$n_fractions == m, , drop = FALSE]
  minor <- at$limit_gy[at$level == "minor_deviation"]
  # The stored operator of every row is the PASS-side comparison (the protocol's own event trigger for a
  # deviation is the complement, at or above the value). Both cut points use limit_met(), the routine
  # the status uses, so equality gives one answer everywhere (audit of 2026-12-24, item 2.2).
  minor_op <- at$operator[at$level == "minor_deviation"]
  band <- function(v) if (limit_met(v, row$limit_gy, row$operator)) "per protocol" else
    if (length(minor) == 1 && minor > row$limit_gy && limit_met(v, minor, minor_op)) "minor variation" else "major deviation"
  a <- band(lo); b <- band(hi)
  if (identical(a, b)) a else sprintf("indeterminate: %s to %s at this DVH resolution", a, b)
}

# Description of a source's fractionation and metric.
source_fractionation_text <- function(row) {
  if (row$n_fractions == 0) "conventional fractionation (about 1.8-2 Gy per fraction)" else
    sprintf("%d fractions", as.integer(row$n_fractions))
}
source_metric_text <- function(row, metric) {
  if (metric == "Dmean") return("Mean dose (physical)")
  if (identical(row$library, "HYHOPE")) "Max (volume definition not specified by the protocol)" else "Max"
}

# One organ at one regimen (m fractions, prescription dose per fraction d).
# input: list(mode = "percent" | "gy" | "dvh", value = number or DVH data frame)
#   percent: planned dose as % of the prescription total dose (plan scales
#            linearly with the prescription)
#   gy:      planned physical max or mean dose (Gy) in m fractions
#   dvh:     cumulative DVH (Gy) from a plan of m fractions; mean bin by bin,
#            maximum as the interval of the highest occupied bin
# A maximum is compared as EQD2 with the LQ-converted constraint. A mean is
# compared as a physical dose with the source's physical mean limit; its EQD2
# is shown for illustration only. ab: organ alpha/beta; ab_range: c(lo, hi)
# for the status-flip check.
oar_row <- function(lib, organ_key, input, m, d, library = "QUANTEC", ab = NULL,
                    ab_range = NULL) {
  o <- OAR_ORGANS[OAR_ORGANS$key == organ_key, ]
  if (nrow(o) != 1) stop("unknown organ: ", organ_key)
  if (is.null(ab)) ab <- default_oar_ab()[[o$ab_class]]
  row <- pick_constraint(lib, organ_key, library, m)
  entered <- !(is.null(input) || is.null(input$value) || (is.numeric(input$value) && length(input$value) == 1 && is.na(input$value)))
  base <- data.frame(organ = o$label, metric = o$metric, library = library, ab = ab,
                     source = NA_character_, source_structure = NA_character_, source_metric = NA_character_, source_fractionation = NA_character_,
                     basis = NA_character_, operator = NA_character_, source_n = NA_real_,
                     limit_eqd2 = NA_real_, limit_physical = NA_real_, planned_physical = NA_real_, planned_eqd2 = NA_real_,
                     planned_max_lo = NA_real_, planned_max_hi = NA_real_, planned_lo = NA_real_, planned_hi = NA_real_,
                     margin_gy = NA_real_, margin_lo = NA_real_, margin_hi = NA_real_,
                     status = "not assessed", flags = "", flip = "", entered = entered,
                     rule_id = NA_character_, rule_level = NA_character_, protocol_band = NA_character_,
                     stringsAsFactors = FALSE)
  if (is.null(row)) {
    base$status <- if (entered) "not assessed: no verified constraint in this library" else "no verified constraint in this library"
    return(base)
  }
  mean_metric <- o$metric == "Dmean"
  basis <- if (mean_metric) "physical" else "EQD2"
  base$source <- sprintf("%s (%s, %s)", row$source_short, row$id, row$page)
  base$source_structure <- row$organ                # the constraint's own structure name; the app's organ label can be looser
  base$source_metric <- source_metric_text(row, o$metric)
  base$source_fractionation <- source_fractionation_text(row)
  base$basis <- if (mean_metric) "physical mean (source metric)" else sprintf("EQD2 (LQ-converted, α/β %g Gy)", ab)
  base$operator <- row$operator
  base$source_n <- row$n_fractions
  base$rule_id <- row$id
  base$rule_level <- row$level
  if (mean_metric) {
    base$limit_physical <- row$limit_gy
  } else {
    base$limit_eqd2 <- constraint_eqd2(row$limit_gy, row$n_fractions, ab)
    base$limit_physical <- convert_limit(row$limit_gy, row$n_fractions, m, ab)
  }
  flags <- character()
  if (row$limit_lo_gy < row$limit_gy)
    flags <- c(flags, sprintf("source gives a range %g-%g Gy; the upper end is this calculator's choice, not a single source limit",
                              row$limit_lo_gy, row$limit_gy))
  if (mean_metric) {
    flags <- c(flags, sprintf(paste("source physical mean stated for %s; physical source comparison only: the effect of",
                                    "changed fractionation is not validated and may understate hypofractionation toxicity"),
                              base$source_fractionation))
    if (row$n_fractions > 0 && row$n_fractions != m)
      flags <- c(flags, sprintf("the selected HYHOPE table is for %d fractions, not %g", row$n_fractions, m))
  } else if (row$n_fractions > 0 && row$n_fractions != m) {
    flags <- c(flags, sprintf("converted from HYHOPE's %d-fraction table", row$n_fractions))
  }
  if (identical(row$library, "HYHOPE") && row$n_fractions == 12)
    flags <- c(flags, "the 12-fraction level was removed by amendment (historical modeling context)")
  if (nzchar(row$scope_note)) flags <- c(flags, row$scope_note)
  if (!entered) {
    base$flags <- paste(flags, collapse = "; ")
    return(base)
  }
  lim <- if (mean_metric) base$limit_physical else base$limit_eqd2
  pl <- switch(input$mode,
    percent = list(phys = input$value / 100 * m * d, eqd2 = eqd2_physical(input$value / 100 * m * d, m, ab), uniform = TRUE),
    gy = list(phys = input$value, eqd2 = eqd2_physical(input$value, m, ab), uniform = TRUE),
    dvh = {
      dd <- cumulative_to_differential(input$value$dose, input$value$volume)
      mm <- dvh_means(dd, m, ab)
      if (o$metric == "Dmax") list(phys = mm$max_hi, eqd2 = eqd2_physical(mm$max_hi, m, ab), uniform = FALSE,
                                   lo = mm$max_lo, hi = mm$max_hi)
      else list(phys = mm$mean_dose, eqd2 = mm$mean_eqd2, uniform = FALSE, lo = mm$mean_lo, hi = mm$mean_hi)
    },
    stop("unknown input mode: ", input$mode))
  if (mean_metric) {
    flags <- c(flags, if (pl$uniform) "mean EQD2 shown for illustration only, converted as if uniform (it understates a non-uniform dose)" else
      "mean EQD2 (bin by bin) shown for illustration only")
  }
  if (o$metric == "Dmax" && pl$phys / m > LQ_POINT_DOSE_FLAG_GY)
    flags <- c(flags, sprintf("dose per fraction above %g Gy: LQ conversion is an extrapolation", LQ_POINT_DOSE_FLAG_GY))
  base$planned_physical <- pl$phys
  base$planned_eqd2 <- pl$eqd2
  q <- function(x) if (mean_metric) x else eqd2_physical(x, m, ab)    # the compared quantity
  planned <- if (mean_metric) pl$phys else pl$eqd2
  # A residual below the rounding tolerance is shown as zero, after the decision is taken.
  tidy <- function(x) ifelse(abs(x) <= 1e-9, 0, x)
  cmp <- function(x) organ_compare(row, o$metric, x, m, ab)          # x: a physical dose in m fractions
  status_at <- function(x) { k <- cmp(x); oar_status(q(x), lim, row$operator, basis, k$met, k$equal) }
  base$margin_gy <- base$margin_lo <- base$margin_hi <- tidy(lim - planned)
  base$planned_lo <- base$planned_hi <- pl$phys
  base$status <- status_at(pl$phys)
  if (!is.null(pl$lo)) {
    # A DVH maximum lies somewhere in its top bin, and a DVH mean between the volume-weighted lower and
    # upper bin edges: [lo, hi]. The status is definite only when both bounds give the same answer, and
    # the margin is the interval [limit - q(hi), limit - q(lo)] (review P1.4, 2026-12-16).
    base$planned_lo <- pl$lo; base$planned_hi <- pl$hi
    base$margin_lo <- tidy(lim - q(pl$hi)); base$margin_hi <- tidy(lim - q(pl$lo)); base$margin_gy <- NA_real_
    if (mean_metric) {
      flags <- c(flags, sprintf(paste("mean from DVH bins lies between %.2f and %.2f Gy (bin midpoints give %.2f Gy);",
                                      "the status uses both bounds"), pl$lo, pl$hi, pl$phys))
    } else {
      base$planned_max_lo <- pl$lo; base$planned_max_hi <- pl$hi
      flags <- c(flags, sprintf("maximum lies in the DVH bin %g-%g Gy; the status uses both bounds", pl$lo, pl$hi))
    }
    base$status <- if (cmp(pl$hi)$met) status_at(pl$hi)
      else if (!cmp(pl$lo)$met) status_at(pl$lo)
      else "indeterminate at this DVH resolution"
  }
  base$protocol_band <- protocol_band(lib, organ_key, library, m, base$planned_lo, base$planned_hi)
  if (!is.null(ab_range)) {
    if (mean_metric) {
      base$flip <- "physical mean: α/β does not change the status"
    } else {
      grid <- seq(ab_range[1], ab_range[2], length.out = 41)
      st <- vapply(grid, function(a) {
        r <- oar_row(lib, organ_key, input, m, d, library, a, NULL)
        status_class(r$status)
      }, character(1))
      base$flip <- flip_text(grid, st)
    }
  }
  base$flags <- paste(flags, collapse = "; ")
  base
}

# The status over an alpha/beta grid, in words. st: status classes per grid value ("within",
# "exceeds", "indeterminate", "not assessed"); a logical st is read as exceeds (TRUE) / within.
# "within at every" is said only when every value is definitively within (review R05).
flip_text <- function(grid, st) {
  if (is.logical(st)) st <- ifelse(st, "exceeds", "within")
  rng <- sprintf("%.2g to %.2g Gy", min(grid), max(grid))
  if (length(unique(st)) == 1) {
    return(switch(st[1],
      within = paste("within at every α/β from", rng),
      exceeds = paste("exceeds at every α/β from", rng),
      indeterminate = paste("indeterminate at this DVH resolution at every α/β from", rng),
      paste("not assessed at any α/β from", rng)))
  }
  r <- rle(st); hi <- cumsum(r$lengths); lo <- hi - r$lengths + 1
  seg <- function(cls) {
    k <- which(r$values == cls)
    if (!length(k)) return(NULL)
    paste(cls, "for α/β", paste(sprintf("%.2g-%.2g Gy", grid[lo[k]], grid[hi[k]]), collapse = " and "))
  }
  parts <- unlist(lapply(c("exceeds", "indeterminate", "not assessed"), seg))
  paste0(paste(parts, collapse = "; "), if (any(st == "within")) " (within otherwise)" else "")
}

# Feasibility table over organs. inputs: named list organ_key -> input.
oar_table <- function(lib, inputs, m, d, library = "QUANTEC", ab = default_oar_ab(), ab_ranges = NULL) {
  rows <- lapply(OAR_ORGANS$key, function(k) {
    a <- ab[[OAR_ORGANS$ab_class[OAR_ORGANS$key == k]]]
    rng <- if (is.null(ab_ranges)) NULL else ab_ranges[[OAR_ORGANS$ab_class[OAR_ORGANS$key == k]]]
    oar_row(lib, k, inputs[[k]], m, d, library, a, rng)
  })
  out <- do.call(rbind, rows)
  # Which assessed constraint binds first: the smallest margin relative to the
  # limit, each in its own basis (EQD2 for maxima, physical for means).
  # A row from a DVH has a margin interval: an organ binds first only when its largest possible relative
  # margin is below every other organ's smallest one, so an unresolved ordering names no organ (review P1.4).
  lim <- ifelse(out$metric == "Dmean", out$limit_physical, out$limit_eqd2)
  lo <- out$margin_lo / lim; hi <- out$margin_hi / lim
  ok <- is.finite(lo) & is.finite(hi)
  out$binds_first <- FALSE
  if (any(ok)) {
    if (all(lo[ok] == hi[ok])) {
      out$binds_first[which.min(ifelse(ok, lo, Inf))] <- TRUE
    } else {
      i <- which.min(ifelse(ok, hi, Inf))
      others <- ok & seq_along(ok) != i
      if (!any(others) || hi[i] < min(lo[others])) out$binds_first[i] <- TRUE
    }
  }
  out
}

# Counts of the organ metrics behind a table, for every place that summarizes it (review P2.2).
oar_count_text <- function(t, cov) {
  ent <- t$entered
  ver <- ent & !is.na(t$source)
  cls <- status_class(t$status[ver])
  s <- sprintf(paste("Organ metrics: %d entered; %d with a verified constraint in this library (%d definite status,",
                     "%d indeterminate at the DVH resolution, %d not assessed); %d without one (not assessed)."),
               sum(ent), sum(ver), sum(cls %in% c("within", "exceeds")), sum(cls == "indeterminate"),
               sum(cls == "not assessed"), sum(ent & is.na(t$source)))
  if (length(cov$mandatory_unassessed))
    s <- paste(s, sprintf("Of the mandatory metrics, not entered: %s.", paste(cov$mandatory_unassessed, collapse = ", ")))
  s
}

# What a selection of entered organs leaves unassessed in a library: the
# source's mandatory metrics (HYHOPE per-protocol limits) not entered, and
# source metrics this calculator does not offer. complete is FALSE while a
# mandatory metric is unassessed, so no result may be read as "all met".
oar_coverage <- function(lib, entered, library = "QUANTEC") {
  keys <- names(entered)[!vapply(entered, function(v) is.null(v) || (is.atomic(v) && length(v) == 1 && is.na(v)), logical(1))]
  if (library == "HYHOPE") {
    h <- lib[lib$library == "HYHOPE", ]
    mand <- unique(h$organ[h$level == "per_protocol"])
    mand_labels <- OAR_ORGANS$label[match(mand, OAR_ORGANS$hyhope_organ)]
    mandatory_unassessed <- mand_labels[!OAR_ORGANS$key[match(mand, OAR_ORGANS$hyhope_organ)] %in% keys]
    offered <- paste(OAR_ORGANS$hyhope_organ, OAR_ORGANS$metric)
    extra <- unique(h[!paste(h$organ, h$metric) %in% offered & h$level %in% c("per_protocol", "recommended"), c("organ", "metric")])
    other <- sprintf("%s (%s)", extra$organ, ifelse(extra$metric == "Dmax", "maximum", "mean"))
  } else {
    mandatory_unassessed <- character()
    other <- c("Larynx V50Gy ≤ 27% (only the mean is checked)",
               "Parotid: both glands below about 25 Gy (the one-gland limit is used)",
               "Cochlea: the more conservative 35 Gy mean")
  }
  list(entered = OAR_ORGANS$label[OAR_ORGANS$key %in% keys], mandatory_unassessed = mandatory_unassessed,
       other_unassessed = other, complete = length(mandatory_unassessed) == 0)
}

# One sentence on coverage, for every place that reports organ limits.
oar_coverage_text <- function(cov) {
  s <- "These are selected constraint metrics, not full protocol compliance."
  if (length(cov$mandatory_unassessed))
    s <- paste(s, sprintf("Mandatory metrics not assessed: %s, so the limits cannot all be called met.",
                          paste(cov$mandatory_unassessed, collapse = ", ")))
  if (length(cov$other_unassessed))
    s <- paste(s, sprintf("Other source metrics not assessed here: %s.", paste(cov$other_unassessed, collapse = "; ")))
  s
}

# For the search under uncertainty: organs entered as % of the prescription.
# Returns a function(regs, tx) giving a logical regimens x draws matrix that
# is TRUE where every entered organ meets its limit: a maximum under that
# draw's organ alpha/beta (tx$ab_cord or tx$ab_oar), a mean on physical dose.
# An entered organ without a constraint is an error, never a pass.
# One organ-mapping validator (review R03, 2026-10-26), used by both replay paths and the
# direct checkers: a named mapping of unique, nonblank, supported organ keys to one finite
# percent of the prescription (0-200) each. An unnamed list, a duplicate or unknown key, or a
# non-scalar value is refused, never read as "no organ limit". NULL or NA values are organs left
# blank (not assessed) and are dropped after the names are checked.
validate_oar_percents <- function(percents) {
  if (is.null(percents) || length(percents) == 0) return(list())
  nm <- names(percents)
  if (is.null(nm) || any(is.na(nm) | !nzchar(trimws(nm))))
    stop("organ limits must name each organ (an unnamed or blank organ key was given).", call. = FALSE)
  if (anyDuplicated(nm)) stop("organ '", nm[anyDuplicated(nm)], "' is given more than once.", call. = FALSE)
  bad <- setdiff(nm, OAR_ORGANS$key)
  if (length(bad)) stop("unknown organ key(s): ", paste(bad, collapse = ", "), ".", call. = FALSE)
  out <- lapply(nm, function(k) {
    v <- percents[[k]]
    if (is.null(v) || (length(v) == 1 && is.na(v) && !is.nan(v))) return(NULL)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 0 || v > 200)
      stop("organ '", k, "': the dose must be one number from 0 to 200% of the prescription.", call. = FALSE)
    v
  })
  names(out) <- nm
  out[!vapply(out, is.null, logical(1))]
}

oar_draw_checker <- function(lib, percents, library = "QUANTEC") {
  percents <- validate_oar_percents(percents)
  if (length(percents) == 0) return(NULL)
  function(regs, tx) {
    ok <- matrix(TRUE, nrow(regs), nrow(tx))
    for (k in names(percents)) {
      o <- OAR_ORGANS[OAR_ORGANS$key == k, ]
      ab <- if (o$ab_class == "cord") tx$ab_cord else tx$ab_oar
      phys <- percents[[k]] / 100 * regs$m * regs$d
      for (i in seq_len(nrow(regs))) {
        row <- pick_constraint(lib, k, library, regs$m[i])
        if (is.null(row)) no_constraint_error(k, library)
        ok[i, ] <- ok[i, ] & organ_meets(row, o$metric, phys[i], regs$m[i], ab)
      }
    }
    ok
  }
}

# Deterministic organ check for suggest_regimens(): organs entered as % of the
# prescription, fixed alpha/beta per class. Returns function(m, d) -> logical
# (TRUE where every entered organ meets its limit), with its settings attached
# for the scenario record, or NULL when nothing is entered.
build_oar_check <- function(lib, percents, library = "QUANTEC", ab = default_oar_ab()) {
  percents <- validate_oar_percents(percents)
  if (length(percents) == 0) return(NULL)
  f <- function(m, d) {
    ok <- rep(TRUE, length(m))
    for (k in names(percents)) {
      o <- OAR_ORGANS[OAR_ORGANS$key == k, ]
      a <- ab[[o$ab_class]]
      for (i in seq_along(m)) {
        row <- pick_constraint(lib, k, library, m[i])
        if (is.null(row)) no_constraint_error(k, library)
        ok[i] <- ok[i] && organ_meets(row, o$metric, percents[[k]] / 100 * m[i] * d[i], m[i], a)
      }
    }
    ok
  }
  attr(f, "settings") <- list(library = library, ab = as.list(ab), percents = percents, oar_version = OAR_VERSION,
                              constraints_sha256 = attr(lib, "sha256"))
  f
}
