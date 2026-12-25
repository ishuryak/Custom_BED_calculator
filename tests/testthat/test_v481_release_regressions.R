# Version 4.8.1: repairs from the implementation audit of 2026-12-24 (kept outside this repository; its
# findings are restated in docs/development/2026_12_24_v480_implementation_audit_findings.md). Every
# input here is synthetic or a packaged trial draw. No hospital DVH or plan value is used.
# Each block names the audit item it pins. Record: docs/development/2026_12_25_v481_audit_repairs.md.

app_abs <- normalizePath(testthat::test_path("..", ".."))
for (f in c("bed_models.R", "schedule.R", "uncertainty.R", "oar.R", "export.R", "mod_oar.R", "v4_home.R", "v4_export.R"))
  source(file.path(app_abs, "R", f), local = TRUE)
in_app <- function(expr) { withr::local_dir(app_abs); force(expr) }
L <- in_app(load_constraints())

# --- 2.1: every draw is compared with its own maximum-dose limit --------------------------------------

test_that("2.1: constraint_eqd2 returns one limit per alpha/beta and refuses a non-scalar source fraction count", {
  b <- c(2, 3, 4, 4.5)
  z <- constraint_eqd2(54.6, 20, b)
  expect_length(z, 4)
  expect_lt(max(abs(z - 54.6 * (54.6 / 20 + b) / (2 + b))), 1e-10)
  expect_equal(constraint_eqd2(50, 0, b), rep(50, 4))                 # a limit already in EQD2 is broadcast
  expect_error(constraint_eqd2(54.6, c(20, 15), b), "one whole number")
  expect_error(constraint_eqd2(54.6, 20.5, b), "one whole number")
  expect_error(constraint_eqd2(54.6, -1, b), "one whole number")
})

test_that("2.1: the HYHOPE mandible check does not depend on the order of the drawn organ alpha/beta", {
  b <- c(2, 3, 4, 4.5)
  f <- oar_draw_checker(L, list(mandible = 100), "HYHOPE")
  check <- function(D, bs) as.logical(f(data.frame(m = 20, d = D / 20),
                                        data.frame(ab_cord = rep(2, length(bs)), ab_oar = bs)))
  for (bs in list(b, rev(b), b[c(3, 1, 4, 2)])) {
    expect_true(all(check(54.5, bs)))
    expect_false(any(check(54.6, bs)))
    expect_false(any(check(55, bs)))                                  # was FALSE, TRUE, TRUE, TRUE in draw order b
  }
})

test_that("2.1: a converted (non-native) maximum is compared draw by draw, in either order", {
  # 25 fractions uses the 20-fraction mandible table, converted. Independent control: E(D, 25, b) against
  # E(54.6, 20, b), each from the closed form, not from the app's conversion.
  b <- c(2, 3, 4, 4.5); D <- 58.5
  f <- oar_draw_checker(L, list(mandible = 100), "HYHOPE")
  want <- D * (D / 25 + b) / (2 + b) < 54.6 * (54.6 / 20 + b) / (2 + b)
  expect_true(any(want) && !all(want))                                # the control itself discriminates
  got <- function(bs) as.logical(f(data.frame(m = 25, d = D / 25), data.frame(ab_cord = 2, ab_oar = bs)))
  expect_identical(got(b), want)
  expect_identical(got(rev(b)), rev(want))
  # Unaffected controls: a QUANTEC limit already in EQD2 (cord) and a physical mean (parotid).
  q <- oar_draw_checker(L, list(cord = 60, parotid = 30), "QUANTEC")
  tx <- data.frame(ab_cord = c(0.87, 2, 1.5), ab_oar = c(2, 3, 4.5))
  r <- data.frame(m = 20, d = 2.75)
  one <- vapply(1:3, function(i) as.logical(q(r, tx[i, ])), logical(1))
  expect_identical(as.logical(q(r, tx)), one)
  expect_identical(as.logical(q(r, tx[3:1, ])), rev(one))
})

# --- 2.2: equality gives one answer in the status, the band and the searches ---------------------------

test_that("2.2: HYHOPE mandible bands and statuses agree at and around both cut points", {
  band <- function(D) protocol_band(L, "mandible", "HYHOPE", 20, D)
  expect_identical(band(54.59), "per protocol")
  expect_identical(band(54.60), "minor variation")
  expect_identical(band(57.19), "minor variation")
  expect_identical(band(57.20), "major deviation")
  expect_identical(protocol_band(L, "mandible", "HYHOPE", 20, 54.59, 54.61), "indeterminate: per protocol to minor variation at this DVH resolution")
  expect_identical(protocol_band(L, "mandible", "HYHOPE", 20, 57.19, 57.21), "indeterminate: minor variation to major deviation at this DVH resolution")
  # 20 x 3 Gy, mandible at 91%: 0.91 * 20 * 3 evaluates to 54.599999999999994, a value equal to the limit.
  r <- oar_row(L, "mandible", list(mode = "percent", value = 91), 20, 3, "HYHOPE", 3)
  expect_lt(r$planned_physical, 54.6)                                 # the floating value really is below 54.6
  expect_match(r$status, "^does not meet the converted constraint \\(equal to it")
  expect_identical(status_class(r$status), "exceeds")
  expect_true(status_exceeds(r$status))
  expect_identical(r$protocol_band, "minor variation")                # was "per protocol" beside "exceeds"
  expect_identical(r$margin_gy, 0)                                    # was about 1.4e-14
  # The same decision whatever the order of the multiplication, and for a typed 54.6 Gy.
  for (v in list(list(mode = "gy", value = 54.6), list(mode = "gy", value = 3 * 20 * 0.91), list(mode = "gy", value = 0.91 * 60))) {
    g <- oar_row(L, "mandible", v, 20, 3, "HYHOPE", 3)
    expect_identical(g$protocol_band, "minor variation")
    expect_identical(status_class(g$status), "exceeds")
  }
  # Search and table agree at equality, for every alpha/beta.
  chk <- build_oar_check(L, list(mandible = 91), "HYHOPE")
  expect_false(chk(20, 3))
  dc <- oar_draw_checker(L, list(mandible = 91), "HYHOPE")
  expect_false(any(dc(data.frame(m = 20, d = 3), data.frame(ab_cord = 2, ab_oar = c(2, 3, 4.5)))))
  # Just below: within, per protocol; a DVH bin that straddles the limit stays indeterminate.
  lo <- oar_row(L, "mandible", list(mode = "gy", value = 54.59), 20, 3, "HYHOPE", 3)
  expect_identical(status_class(lo$status), "within"); expect_identical(lo$protocol_band, "per protocol")
  dv <- data.frame(dose = c(0, 54.59, 54.61), volume = c(100, 1, 0))
  x <- oar_row(L, "mandible", list(mode = "dvh", value = dv), 20, 3, "HYHOPE", 3)
  expect_match(x$status, "^indeterminate")
  # No band at a converted number of fractions.
  expect_match(protocol_band(L, "mandible", "HYHOPE", 25, 50), "^not assigned")
})

test_that("2.3: the three native HYHOPE tables have ordered cut points and a major band that is the complement", {
  h <- L[L$library == "HYHOPE" & L$level %in% c("per_protocol", "minor_deviation", "major_deviation"), ]
  keys <- unique(h[, c("organ", "metric", "n_fractions")])
  expect_identical(sort(unique(keys$n_fractions)), c(12L, 15L, 20L))
  for (i in seq_len(nrow(keys))) {
    g <- h[h$organ == keys$organ[i] & h$metric == keys$metric[i] & h$n_fractions == keys$n_fractions[i], ]
    pp <- g$limit_gy[g$level == "per_protocol"]; mi <- g$limit_gy[g$level == "minor_deviation"]
    ma <- g$limit_gy[g$level == "major_deviation"]
    expect_length(pp, 1); expect_length(ma, 1)
    expect_true(all(g$operator == "<"))
    # The major row repeats the last passing cut point: per-protocol limit, or the minor limit if there is one.
    expect_equal(ma, if (length(mi)) mi else pp)
    if (length(mi)) expect_gt(mi, pp)
    key <- OAR_ORGANS$key[OAR_ORGANS$hyhope_organ == keys$organ[i] & OAR_ORGANS$metric == keys$metric[i]]
    if (length(key) == 1) {
      n <- keys$n_fractions[i]
      expect_identical(protocol_band(L, key, "HYHOPE", n, pp - 0.01), "per protocol")
      expect_identical(protocol_band(L, key, "HYHOPE", n, pp), if (length(mi)) "minor variation" else "major deviation")
      expect_identical(protocol_band(L, key, "HYHOPE", n, ma), "major deviation")
    }
  }
})
