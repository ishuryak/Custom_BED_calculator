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

# --- 3.1: the whole dose header is validated before any value is read ---------------------------------

tmp_file <- function(lines, ext = ".txt") { f <- tempfile(fileext = ext); writeLines(lines, f, useBytes = TRUE); f }
read_dvh <- function(f) read_dvh_upload(f, file.size(f))
ecl_file <- function(hdr, rows = c("0 100", "59 1", "60 0")) tmp_file(c("Structure: Mandible", hdr, rows))
csv_file <- function(hdr, rows = c("Mandible,0,100", "Mandible,59,1", "Mandible,60,0")) tmp_file(c(hdr, rows), ".csv")

test_that("3.1: an Eclipse header with a second, parenthesized dose unit is refused (was read as 0.60 Gy, within)", {
  expect_error(read_dvh(ecl_file("Dose [cGy] (Gy)   Ratio of Total Structure Volume [%]")), "more than one dose unit")
  expect_error(read_dvh(ecl_file("Dose [cGy] (GY)   Ratio of Total Structure Volume [%]")), "more than one dose unit")
  expect_error(read_dvh(ecl_file("Dose [Gy] total   Ratio of Total Structure Volume [%]")), "not supported|not part of a column")
  expect_error(read_dvh(ecl_file("Dose [Gy]   Ratio of Total Structure Volume [%] approx")), "not part of a column")
  expect_error(read_dvh(ecl_file("Dose per fraction [Gy]   Ratio of Total Structure Volume [%]", c("0 100", "2.95 1", "3 0"))), "not supported")
  expect_error(read_dvh(ecl_file("Dose [GY]   Ratio of Total Structure Volume [%]")), "not supported")
  expect_error(read_dvh(ecl_file("BED [Gy]   Ratio of Total Structure Volume [%]")), "table header|not supported")
  expect_error(read_dvh(ecl_file("Relative dose [%]   Ratio of Total Structure Volume [%]", c("0 100", "98 1", "100 0"))), "0 absolute dose columns")
  # Valid controls: Gy and cGy give the same curve; the relative-dose column is accepted in any position.
  gy <- read_dvh(ecl_file("Dose [Gy]   Ratio of Total Structure Volume [%]"))$Mandible
  cgy <- read_dvh(ecl_file("Dose [cGy]   Ratio of Total Structure Volume [%]", c("0 100", "5900 1", "6000 0")))$Mandible
  expect_equal(gy$dose, c(0, 59, 60)); expect_equal(cgy$dose, gy$dose)
  rel <- read_dvh(ecl_file("Relative dose [%]   Dose [Gy]   Ratio of Total Structure Volume [%]", c("0 0 100", "107 59 1", "109 60 0")))$Mandible
  expect_equal(rel$dose, gy$dose)
  cc <- read_dvh(ecl_file("Dose [Gy]   Structure Volume [cm\u00b3]", c("0 50", "59 0.5", "60 0")))$Mandible
  expect_identical(attr(cc, "volume_unit"), "cc")
  # The valid 59-60 Gy top bin fails the 20-fraction mandible limit and is in the major band.
  row <- oar_row(L, "mandible", list(mode = "dvh", value = gy), 20, 2.75, "HYHOPE", 3)
  expect_equal(c(row$planned_max_lo, row$planned_max_hi), c(59, 60))
  expect_identical(status_class(row$status), "exceeds"); expect_identical(row$protocol_band, "major deviation")
})

test_that("3.1: a CSV header with two dose units, a per-fraction dose or an unaccounted column is refused", {
  expect_error(read_dvh(csv_file("Structure,Dose (cGy) (GY),Volume (%)")), "more than one dose unit")
  expect_error(read_dvh(csv_file("Structure,Dose (cGy),Volume (%) Gy")), "more than one dose unit")
  expect_error(read_dvh(csv_file("Structure,Dose per fraction (Gy),Volume (%)", c("Mandible,0,100", "Mandible,2.95,1", "Mandible,3,0"))),
               "not a supported cumulative course dose")
  expect_error(read_dvh(csv_file("Structure,Dose (GY),Volume (%)")), "not a supported cumulative course dose")
  expect_error(read_dvh(csv_file("Structure,BED dose (Gy),Volume (%)")), "not a supported cumulative course dose")
  expect_error(read_dvh(csv_file("Structure,Dose (Gy),Volume (%),Comment", c("Mandible,0,100,a", "Mandible,59,1,b", "Mandible,60,0,c"))),
               "every column must be accounted for")
  expect_error(read_dvh(csv_file("Structure,Dose (Gy),Volume (ml)")), "unit")
  ok <- read_dvh(csv_file("Structure,Dose (cGy),Volume (%)", c("Mandible,0,100", "Mandible,5900,1", "Mandible,6000,0")))$Mandible
  expect_equal(ok$dose, c(0, 59, 60))
  expect_equal(read_dvh(csv_file("Structure,Cumulative dose [Gy],Volume [%]"))$Mandible$dose, c(0, 59, 60))
})

# --- 3.2: source plan values and their confirmation are bound to the uploaded plan ---------------------

text_of <- function(x) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(x), collapse = " ")))
up <- function(f) { g <- tempfile(fileext = ".csv"); file.copy(f, g); data.frame(name = "a.csv", size = file.size(g), type = "text/csv", datapath = g) }
oar_base <- list(library = "HYHOPE", ab_cord = 2, ab_oar = 3, mode = "dvh", use_in_search = FALSE)
blank_maps <- stats::setNames(as.list(rep("", nrow(OAR_ORGANS))), paste0("s_", OAR_ORGANS$key))
mand <- function(t) t[t$organ == "Mandible", ]

test_that("3.2: the source plan's dose and fractions are held to the advertised limits before any scaling", {
  sp <- function(...) dvh_source_plan(...)
  bad <- sp(5500, 20, TRUE, "projection", 20, 2.75)                    # 5500 typed as Gy gave a scale of 0.01
  expect_false(bad$ok); expect_match(bad$text, "between 1 and 200 Gy"); expect_match(bad$text, "cGy")
  expect_false(sp(0.5, 20, TRUE, "projection", 20, 2.75)$ok)
  expect_false(sp(70, 200, TRUE, "projection", 20, 2.75)$ok)
  expect_match(sp(70, 101, TRUE, "projection", 20, 2.75)$text, "from 1 to 100")
  expect_false(sp(Inf, 20, TRUE, "projection", 20, 2.75)$ok)
  expect_false(sp(c(55, 70), 20, TRUE, "projection", 20, 2.75)$ok)
  expect_true(sp(200, 100, TRUE, "projection", 20, 2.75)$ok)           # the limits themselves are accepted
  expect_true(sp(1, 1, TRUE, "projection", 20, 2.75)$ok)
})

test_that("3.2 in the app: a status needs an explicit confirmation, and any change of what was confirmed withdraws it", {
  st <- shiny::reactiveVal(list(regimen = list(m = 20, d = 2.75, T = 26)))
  f1 <- csv_file("Structure,Dose (Gy),Volume (%)", c("Mandible,0,100", "Mandible,59,1", "Mandible,60,0"))
  withr::local_dir(app_abs)
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, c(oar_base, blank_maps, list(dvh_file = up(f1))))
    expect_false(download_ready())                                     # a loaded file with nothing assigned gives no file
    session$setInputs(s_mandible = "Mandible", dvh_total = 5500, dvh_fx = 35, dvh_single = TRUE, dvh_intent = "projection")
    expect_error(tab(), "between 1 and 200 Gy")                        # was a 0.01 multiplier and "within"
    session$setInputs(dvh_total = 70)
    expect_error(tab(), "Not confirmed")                               # valid inputs alone give no status
    expect_false(download_ready())
    expect_match(text_of(output$dvh_msg), "Confirm: this file")
    session$setInputs(dvh_confirm = 1)
    r <- mand(tab())
    expect_equal(c(r$planned_max_lo, r$planned_max_hi), c(59, 60) * 55 / 70)
    expect_true(download_ready())
    expect_identical(r$source_structure, "Mandible")
    # Each element of what was confirmed, changed alone, withdraws the confirmation.
    for (ch in list(list(dvh_total = 66), list(dvh_fx = 33), list(library = "QUANTEC"), list(s_cord = "Mandible", s_mandible = ""))) {
      back <- lapply(stats::setNames(names(ch), names(ch)), function(n) input[[n]])
      do.call(session$setInputs, ch)
      expect_false(dvh_state()$ok, info = names(ch)[1]); expect_false(download_ready(), info = names(ch)[1])
      do.call(session$setInputs, back)
      expect_true(dvh_state()$ok, info = names(ch)[1])                 # the confirmed set, restored exactly, is still confirmed
    }
    st(list(regimen = list(m = 25, d = 2.2, T = 33))); session$flushReact()
    expect_error(tab(), "Not confirmed")                               # a new evaluated prescription is a new projection
    session$setInputs(dvh_confirm = 2)
    expect_equal(mand(tab())$planned_max_hi, 60 * 55 / 70)
  })
})

test_that("3.2 in the app: a replaced upload never borrows the previous plan's dose, fractions, use or confirmation", {
  st <- shiny::reactiveVal(list(regimen = list(m = 20, d = 2.75, T = 26)))
  f1 <- csv_file("Structure,Dose (Gy),Volume (%)", c("Mandible,0,100", "Mandible,59,1", "Mandible,60,0"))
  f2 <- csv_file("Structure,Dose (Gy),Volume (%)", c("Mandible,0,100", "Mandible,60,1", "Mandible,61,0"))
  withr::local_dir(app_abs)
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, c(oar_base, blank_maps, list(dvh_file = up(f1))))
    session$setInputs(s_mandible = "Mandible", dvh_total = 70, dvh_fx = 35, dvh_single = TRUE, dvh_intent = "projection")
    session$setInputs(dvh_confirm = 1)
    expect_equal(mand(tab())$planned_max_hi, 60 * 55 / 70)
    # The second file arrives while the browser still holds 70 Gy, 35 fractions, the mapping and the use
    # (testServer does not apply the server's field resets, which is the case to protect against).
    session$setInputs(dvh_file = up(f2))
    expect_identical(input$dvh_total, 70); expect_identical(input$s_mandible, "Mandible")
    expect_error(tab(), "Not confirmed")                               # was evaluated as 47.14-47.93 Gy with the old plan
    expect_false(download_ready())
    session$setInputs(dvh_confirm = 2)                                 # explicit reconfirmation for the new file
    expect_equal(c(mand(tab())$planned_max_lo, mand(tab())$planned_max_hi), c(60, 61) * 55 / 70)
    # valid -> invalid: nothing of the valid file survives
    session$setInputs(dvh_file = up(csv_file("Structure,Dose (cGy) (GY),Volume (%)")))
    expect_null(dvh()); expect_false(download_ready())
    expect_match(text_of(output$dvh_msg), "more than one dose unit")
    expect_true(all(is.na(tab()$planned_physical)))                    # no status from the earlier curve
    expect_null(session$returned()$dvh_use)
    # A file with the same name and content is still a new generation.
    session$setInputs(dvh_file = up(f2))
    expect_error(tab(), "Not confirmed")
  })
})

test_that("3.2 in the app: one curve cannot stand for several organs; five distinct curves are assessed", {
  st <- shiny::reactiveVal(list(regimen = list(m = 20, d = 2.75, T = 26)))
  nm <- c("Cord", "CordPRV", "Stem", "StemPRV", "Mandible")
  five <- csv_file("Structure,Dose (Gy),Volume (%)", unlist(lapply(nm, function(s) sprintf("%s,%s", s, c("0,100", "24,1", "25,0")))))
  keys <- c("cord", "cord_prv", "brainstem", "brainstem_prv", "mandible")
  withr::local_dir(app_abs)
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, c(oar_base, blank_maps, list(dvh_file = up(five), dvh_total = 55, dvh_fx = 20, dvh_single = TRUE, dvh_intent = "source")))
    do.call(session$setInputs, stats::setNames(as.list(rep("Mandible", 5)), paste0("s_", keys)))
    expect_error(tab(), "assigned to more than one organ")             # was: five mandatory metrics assessed and within
    expect_error(coverage(), "assigned to more than one organ")
    expect_false(isTRUE(dvh_state()$confirmable)); expect_false(download_ready())
    session$setInputs(dvh_confirm = 1)                                 # a confirmation cannot override it
    expect_error(tab(), "assigned to more than one organ")
    do.call(session$setInputs, stats::setNames(as.list(nm), paste0("s_", keys)))
    session$setInputs(dvh_confirm = 2)
    t <- tab()
    expect_identical(sum(t$entered), 5L)
    expect_true(all(status_class(t$status[t$entered]) == "within"))
    expect_length(coverage()$mandatory_unassessed, 0)
    session$setInputs(s_cord_prv = "")                                 # a missing organ is unassessed, never a pass
    session$setInputs(dvh_confirm = 3)
    expect_identical(coverage()$mandatory_unassessed, "Spinal cord + 5 mm")
  })
})

# --- 3.3: an edited Gy field does not reconfirm another organ -------------------------------------------

test_that("3.3 in the app: after a regimen change, editing or clearing one Gy field leaves the other organs stale", {
  st <- shiny::reactiveVal(list(regimen = list(m = 20, d = 2.75, T = 26)))
  blank_g <- stats::setNames(as.list(rep(NA_real_, nrow(OAR_ORGANS))), paste0("g_", OAR_ORGANS$key))
  withr::local_dir(app_abs)
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, c(modifyList(oar_base, list(mode = "gy")), blank_g))
    session$setInputs(g_mandible = 60, g_cord = 42)
    expect_equal(mand(tab())$planned_physical, 60)
    st(list(regimen = list(m = 35, d = 2, T = 47))); session$flushReact()
    expect_error(tab(), "entered for another regimen")
    session$setInputs(g_cord = 43)                                     # only the cord is re-entered
    expect_identical(gy_stale_organs(), "mandible")                    # was: the old mandible value current and within
    expect_error(tab(), "Mandible \\(entered for 20 x 2.75 Gy\\)")
    expect_false(download_ready())
    session$setInputs(g_cord = NA)                                     # clearing one field leaves the other stale
    expect_identical(gy_stale_organs(), "mandible")
    session$setInputs(g_cord = 43, gy_confirm = 1)                     # the explicit whole-set confirmation
    expect_equal(mand(tab())$planned_physical, 60)
    st(list(regimen = list(m = 20, d = 2.75, T = 26))); session$flushReact()
    expect_setequal(gy_stale_organs(), c("mandible", "cord"))          # now tagged for 35 x 2 Gy
    st(list(regimen = list(m = 35, d = 2, T = 47))); session$flushReact()
    expect_length(gy_stale_organs(), 0)                                # back at the regimen they were confirmed for
    session$setInputs(mode = "percent"); expect_length(gy_stale_organs(), 0)
    expect_true(all(is.na(tab()$planned_physical)))                    # Gy values never enter percent mode
    session$setInputs(mode = "gy"); expect_equal(mand(tab())$planned_physical, 60)
  })
})

test_that("3.3 in the app: a Gy value present when the session starts is tagged with its regimen too", {
  st <- shiny::reactiveVal(list(regimen = list(m = 20, d = 2.75, T = 26)))
  withr::local_dir(app_abs)
  shiny::testServer(oar_server, args = list(settings = st), {
    do.call(session$setInputs, c(modifyList(oar_base, list(mode = "gy")), list(g_mandible = 60)))
    st(list(regimen = list(m = 35, d = 2, T = 47))); session$flushReact()
    expect_identical(gy_stale_organs(), "mandible")
  })
})

# --- 4.1: the Both-model screen uses the comparison's and the candidates' own calendars ----------------

refit_p <- in_app(modifyList(default_params(), startup_profile(refit_profile())$values))
fit <- in_app(load_early_fit())
fitted_p <- in_app(fitted_early_params(refit_p, fit))
di <- in_app(load_draws("di")); dd <- in_app(load_draws("dd"))
STD <- list(m = 35, d = 2, T = 47)
keys_of <- function(x) if (nrow(x) == 0) character() else sort(sprintf("%d x %.2f in %g", as.integer(x$m), x$d, x$T))
app_inputs <- list(m = 20, d = 2.75, auto_T = TRUE, T = 26, ref_m = 35, ref_d = 2, ref_auto_T = TRUE, ref_T = 47,
  comparator = "custom", early_model = "fitted", ab_e = 10, alpha_e = .35, Tp_e = 2.5, Tk_e = 7, chemo = FALSE, ab_l = 3,
  criterion = "both", rank_by = "worst", m_range = c(1, 34), min_gain = -5, min_days = 7, d_step = "0.05", d_max = 5,
  early_mode = "reference", late_mode = "reference", tol_early = 5, tol_late = 5, skip_days = "", fx_week = "5",
  ref_fx_week = "5", start_day = "1", anchor_m = 35, anchor_d = 2, preset = "refit", dd_mode = "calibrated",
  agree_cmp = "global", agree_threshold_mode = "global", agree_days = 7, agree_margin = -5,
  `oar-library` = "QUANTEC", `oar-ab_cord` = 2, `oar-ab_oar` = 3, `oar-mode` = "percent", `oar-use_in_search` = FALSE,
  `unc-variant` = "primary", `unc-tumor_crit` = "di", `unc-tox_source` = "fixed",
  `unc-rule` = "min_q10", `unc-tox_share` = 90, `unc-tcp0` = 70)
app_inputs <- in_app(modifyList(app_inputs, startup_profile()$values))

test_that("4.1 engine: early exposure at 26 x 2.25 Gy depends on the candidate calendar (T 36 against T 30)", in_app({
  five <- compute_all(26, 2.25, 36, fitted_p, default_anchor(), default_calendar())$bed_early
  six <- compute_all(26, 2.25, 30, fitted_p, default_anchor(), list(fx_per_week = 6, start_weekday = 1, skip_days = integer()))$bed_early
  std <- compute_all(35, 2, 47, fitted_p, default_anchor(), default_calendar())$bed_early
  expect_equal(c(std, five, six), c(20.377810, 25.309518, 34.636785), tolerance = 1e-6)
  expect_true(five <= std + 5 && six > std + 5)                       # the same dose passes on one calendar only
}))

test_that("4.1 in the app: Custom and Both-model list the same regimens for the same comparison, calendar and criteria", {
  shiny::testServer(app_abs, {
    # Case 1: standard comparison, candidates six fractions a week, at least 7 days saved.
    do.call(session$setInputs, modifyList(app_inputs, list(fx_week = "6", auto_T = TRUE)))
    expect_identical(agree_ref()$calendar$fx_per_week, 5L)            # the comparison keeps its own week
    expect_identical(agree_args()$calendar$fx_per_week, 6L)           # the candidates use the entered one
    cu <- suggestions(); ag <- agreement()
    expect_identical(nrow(cu), 0L)
    expect_identical(nrow(ag), 0L)                                    # was 5 listed (26 x 2.25 Gy scored at T 36, not T 30)
    expect_match(text_of(output$agree_context), "Candidates: 6 fractions/week, starting Monday")
    expect_match(text_of(output$search_note), "6 fractions/week, starting Monday")
    # Case 2: the six-a-week HYPNO control as comparison, candidates five a week, at least 1 day saved.
    session$setInputs(comparator = "hypno_control", fx_week = "5", m_range = c(1, 32), min_days = 1, agree_days = 1)
    want <- c("22 x 2.60 in 30", "23 x 2.55 in 31", "24 x 2.50 in 32", "25 x 2.45 in 33", "26 x 2.40 in 36", "27 x 2.35 in 37")
    expect_identical(agree_ref()$calendar$fx_per_week, 6)
    expect_identical(keys_of(suggestions()), want)
    expect_identical(keys_of(agreement()), want)                      # was 0 listed: "nonpositive early reference"
    expect_identical(keys_of(attr(agreement(), "feasible")), keys_of(attr(suggestions(), "feasible")))
    # The agreement file records the candidate calendar and replays to the same rows.
    sc <- jsonlite::fromJSON(scenario_json(scenario_agree()))
    expect_identical(sc$search$calendar$fx_per_week, 5L)
    expect_identical(sc$early$comparison_calendar$fx_per_week, 6L)
    session$setInputs(fx_week = "6", m_range = c(1, 32))
    sc6 <- jsonlite::fromJSON(scenario_json(scenario_agree()))
    expect_identical(sc6$search$calendar$fx_per_week, 6L)
    expect_identical(sc6$early$calendar$fx_per_week, 6L)              # one calendar in the file, not 6 beside a missing one
    expect_identical(keys_of(rerun_scenario(sc6)), keys_of(agreement()))
  })
})

test_that("4.1 uncertainty search: an explicit candidate calendar is enough, and a conflicting one is refused", in_app({
  tx <- early_fit_toxicity_draws(nrow(di), fit)                       # no calendar attribute: a direct caller
  lim <- list(early = list(mode = "reference", tol = 20), late = list(mode = "reference", tol = 5))
  six_wed <- list(fx_per_week = 6, start_weekday = 3, skip_days = integer())
  run <- function(chunk, tx0 = tx) uncertain_search(STD, di, dd, tx0, lim, -5, "min_q10", m_range = 24:25, d_step = .05,
                                                    d_max = 2.5, min_days_saved = 7, calendar = six_wed, tox_share_min = .9, chunk = chunk)
  a <- run(250); g <- attr(a, "grid")
  expect_gt(nrow(a), 0)                                               # was: no winners (candidates dated Monday, five a week)
  row <- function(m, d) g[g$m == m & abs(g$d - d) < 1e-9, ]
  expect_equal(c(row(25, 2.10)$T, row(24, 2.10)$T), c(29, 28))
  expect_equal(c(row(25, 2.10)$share_tox, row(24, 2.10)$share_tox), c(0.90475, 0.908))
  b <- run(1)                                                         # the chunk size changes nothing
  expect_equal(attr(b, "grid")[, c("m", "d", "T", "share_tox", "share_joint", "min_q10")], g[, c("m", "d", "T", "share_tox", "share_joint", "min_q10")])
  tx5 <- tx; attr(tx5, "calendar") <- default_calendar()
  expect_error(run(250, tx5), "differs from the calendar carried by the toxicity draws")
  tx6 <- tx; attr(tx6, "calendar") <- c(six_wed[1:2], list(skip_days = 9L))   # skipped days never apply to candidates
  expect_equal(attr(run(250, tx6), "grid")$share_tox, g$share_tox)
}))

# --- 4.2: an invalid early limit is not a valid search with no result -----------------------------------

unzip_to <- function(f) { td <- tempfile("v481_"); dir.create(td); zip::unzip(f, exdir = td); td }
fowler_inputs <- modifyList(app_inputs, list(early_model = "fowler", m_range = c(25, 34), agree_days = 7, min_days = 7))

test_that("4.2 engine: the basis of an early limit is decided before the allowance is added", in_app({
  bad <- modifyList(refit_p, list(lambda_e = log(2) / 0.9))            # Fowler form, doubling time 0.9 days
  b <- early_limit_basis(bad, "reference", STD, tol = 10)
  expect_false(b$usable); expect_identical(b$code, "invalid_baseline")
  expect_equal(b$baseline, -1.82, tolerance = 5e-3); expect_true(is.na(b$cap))   # never -1.82 + 10 = +8.18
  h <- early_limit_basis(modifyList(refit_p, list(lambda_e = log(2) / 0.5)), "hypno", STD)
  expect_false(h$usable); expect_equal(h$baseline, -1.170139, tolerance = 1e-5)
  d <- early_limit_basis(fitted_p, "reference", list(m = 35, d = 2, T = 48, calendar = default_calendar()), tol = 5)
  expect_identical(d$code, "missing_dates"); expect_match(d$reason, "end on day 47, not day 48")
  ok <- early_limit_basis(fitted_p, "reference", STD, tol = 5)
  expect_true(ok$usable); expect_equal(ok$cap, 25.377810, tolerance = 1e-6)
  expect_true(early_limit_basis(fitted_p, "hypno", list(m = 35, d = 2, T = 48))$usable)   # the HYPNO limit needs no comparison dates
  expect_identical(early_limit_basis(fitted_p, "fowler", STD)$code, "incompatible_model")
  expect_true(early_limit_basis(refit_p, "fenwick", STD)$usable)
  # The search engine refuses an invalid fixed cap by itself, so a direct caller cannot get a "valid" empty result.
  s <- suggest_regimens(modifyList(refit_p, list(lambda_e = log(2) / 0.5)), STD, early_cap = -1.170139, tol_late = 5, min_gain = -5, min_days_saved = 7)
  expect_identical(attr(s, "reason"), "invalid_early_cap")
  # A signed trial-count baseline is a valid limit, and a valid search may still list nothing.
  e <- early_limit_eval(fitted_p, "reference", list(m = 30, d = 1.45, T = 40), list(m = 35, d = 1.4, T = 47), tol = 5)
  expect_true(e$eligible); expect_lt(e$baseline, 0); expect_identical(e$status, "within")
  none <- suggest_regimens(refit_p, STD, tol_early = 5, tol_late = 5, min_gain = 50, min_days_saved = 7)
  expect_identical(nrow(none), 0L); expect_null(attr(none, "reason"))
}))

test_that("4.2 in the app: a nonpositive Fowler baseline blocks both searches, their files and the limits text", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(fowler_inputs, list(Tp_e = 0.9, tol_early = 10)))
    expect_true(search()$blocked)
    expect_match(text_of(output$suggest_msg), "early BED is not positive")
    expect_match(text_of(output$suggest_msg), "A calendar change does not correct this")
    expect_match(text_of(output$search_context), "Early toxicity limit: not available")
    expect_false(grepl("8\\.18", text_of(output$search_context)))     # was printed as the limit
    expect_error(scenario(), "Nothing to export")
    expect_identical(nrow(agreement()), 0L)
    expect_match(text_of(output$agree_msg), "early BED is not positive")
    expect_false(grepl("8\\.18", text_of(output$agree_context)))
    expect_error(scenario_agree(), "Nothing to export")
    expect_error(output$download_agree)
    expect_error(output$download)
    u <- text_of(output$`unc-unavailable`)
    expect_match(u, "A calendar change does not correct this")
    expect_false(grepl("skipped days", u))                            # was: advice to enter skipped days
    # The fixed HYPNO cap is negative at a doubling time of 0.5 days: blocked before any scenario exists.
    session$setInputs(Tp_e = 0.5, early_mode = "hypno", tol_early = 0)
    expect_true(search()$blocked)                                     # was a "valid" empty result whose file the replay refused
    expect_match(text_of(output$suggest_msg), "HYPNO schedule's early BED is not positive")
    expect_error(scenario(), "Nothing to export")
    # Control: Fowler's own values give a limit, a search and a file; an impossible threshold is a valid empty result.
    session$setInputs(Tp_e = 2.5, early_mode = "reference", tol_early = 5)
    expect_false(search()$blocked); expect_gt(nrow(suggestions()), 0)
    session$setInputs(min_gain = 30)
    expect_false(search()$blocked); expect_identical(nrow(suggestions()), 0L)
    expect_null(attr(suggestions(), "reason"))
    td <- unzip_to(output$download)
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    expect_identical(nrow(rerun_scenario(sc)), 0L)                    # the valid empty search replays as empty
  })
})

test_that("4.2 in the app: a typed comparison time the dates cannot give is named, and only what depends on it is withheld", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(ref_auto_T = FALSE, ref_T = 48, m_range = c(25, 34))))
    expect_true(search()$blocked)
    expect_match(text_of(output$suggest_msg), "end on day 47, not day 48")   # was: "toxicity BED is not positive"
    expect_match(text_of(output$suggest_msg), "Correct the overall time or the calendar")
    expect_null(output$hypno_cap_note)                                # was an error on a missing value
    expect_error(scenario(), "Nothing to export")
    expect_true(is.finite(both()$bed_di[2]))                          # tumor values at the stated time are kept
    # With the HYPNO early limit the comparison's own early exposure is not needed: the search runs, and the
    # Uncertainty file replays to the values it holds (was: the replay refused the comparison calendar).
    session$setInputs(early_mode = "hypno", min_gain = -2, `unc-tumor_crit` = "di", `unc-tox_source` = "fixed")
    expect_false(search()$blocked)
    td <- unzip_to(output$`unc-download`)
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    csv <- utils::read.csv(file.path(td, "evaluated_regimen_summary.csv"))
    expect_equal(c(csv$share_tox, csv$share_joint_both, csv$share_joint_selected), c(1, 0.31475, 0.68))
    r <- rerun_uncertainty(sc, "summary")
    expect_equal(c(r$share_tox, r$share_joint_both, r$share_joint_selected), c(1, 0.31475, 0.68))
    # In reference mode the same typed time is refused by the page and by the replay alike.
    sc$limits$early$mode <- "reference"
    expect_error(rerun_uncertainty(sc, "summary"), "comparison's recorded calendar cannot give")
  })
})

# --- 4.3: inputs a calculation does not use neither block it nor change its identity ---------------------

test_that("4.3 in the app: with the trial-count fit, unused Fowler fields and another page's calendar leave the main list alone", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, app_inputs)
    pts0 <- home_points(); sum0 <- home_rows(); id0 <- home_snapshot()$id
    expect_identical(nrow(pts0), 9L)
    same <- function(label) {
      expect_identical(home_points(), pts0, label = label); expect_identical(home_rows(), sum0, label = label)
      expect_identical(home_snapshot()$id, id0, label = label)
      expect_identical(home_snapshot()$sc$early$calendar$fx_per_week, home_snapshot()$sc$calendar$fx_per_week, label = label)
    }
    session$setInputs(ab_e = NA); same("empty mucosal alpha/beta")     # was: the main list, card and Uncertainty were blocked
    expect_true(is.finite(both()$bed_early[1]))
    session$setInputs(ab_e = 12, alpha_e = 0.2, Tp_e = 4, Tk_e = 9); same("edited Fowler fields")   # was: a new ID
    session$setInputs(fx_week = "6"); same("six-a-week candidates")    # was: a new ID, and 5 beside 6 in one file
    session$setInputs(fx_week = "5", start_day = "6"); same("an invalid start day on Check a regimen")   # was: blocked
    expect_error(params())                                            # the page that uses the calendar still refuses it
    session$setInputs(start_day = "1", skip_days = "1"); same("an invalid skipped day")
    expect_error(regimen())
    # On Check a regimen a valid change of week does change the fitted early score.
    session$setInputs(skip_days = "", m = 26, d = 2.25, auto_T = TRUE, fx_week = "5"); e5 <- both()$bed_early[1]
    session$setInputs(fx_week = "6"); e6 <- both()$bed_early[1]
    expect_equal(c(e5, e6), c(25.309518, 34.636785), tolerance = 1e-6)
    # An early limit that does not apply no longer blanks the late value.
    session$setInputs(fx_week = "5", early_mode = "fowler")
    expect_match(text_of(output$late_limit_value), "Value now: 121\\.67")
    expect_match(text_of(output$early_limit_value), "Not available")
    # Back on Fowler's model the same empty field must be corrected.
    session$setInputs(early_mode = "reference", early_model = "fowler", ab_e = NA)
    expect_error(params(), "Enter a number")
    expect_error(home_rows(), "Enter a number")
    session$setInputs(ab_e = 10, alpha_e = 0.35, Tp_e = 2.5, Tk_e = 7)
    expect_identical(nrow(home_points()), 69L)
  })
})

# --- 5.2: an unavailable ranking is not a toxicity failure; an executed empty search is a result ---------

hyp <- list(early = list(mode = "hypno", tol = 0), late = list(mode = "hypno", tol = 0))
ref55 <- list(early = list(mode = "reference", tol = 5), late = list(mode = "reference", tol = 5))

test_that("5.2 engine: doses that meet toxicity and cannot be ranked are reported as that, with counts", in_app({
  tx <- toxicity_draws(nrow(di))
  out <- run_uncertainty_search(list(m = 20, d = 2, T = 70), di, dd, tx, hyp, -5, "min_q10", m_range = 15:16, d_step = .05,
                                d_max = 2.5, min_days_saved = 7, tox_share_min = .9)
  g <- attr(out$res, "grid")
  expect_identical(nrow(out$res), 0L)
  expect_identical(out$reason, "toxicity_pass_not_rankable")         # was "no_eligible_regimen": "no dose reaches the toxicity requirement"
  expect_identical(nrow(g), 20L)
  expect_true(all(g$share_tox == 1) && all(g$meets_toxicity) && !any(g$rankable))
  expect_true(all(g$n_valid_both == 3436L) && all(g$n_invalid_di == 564L) && all(is.na(g$min_q10)))
  expect_identical(out$counts[c("grid_rows", "meets_toxicity", "rankable", "listed")], list(grid_rows = 20L, meets_toxicity = 20L, rankable = 0L, listed = 0L))
  expect_match(search_reason_text(out$reason, out$counts), "20 of the 20 doses in the grid meet the toxicity requirement, but none can be ranked")
  expect_identical(names(g), SEARCH_COLUMN_ORDER)                     # the typed empty frame matches a real grid
  expect_identical(names(out$full), c(SEARCH_COLUMN_ORDER, "role", "listed"))
  expect_identical(vapply(g, class, ""), vapply(empty_search_frame(), class, ""))
  # The full-ensemble 10th percentile of 4,000 values: 399 unevaluable keeps it, 400 loses it.
  expect_identical(q_full_ensemble(c(rep(NA, 399), rep(1, 3601)), .10), 1)
  expect_true(is.na(q_full_ensemble(c(rep(NA, 400), rep(1, 3600)), .10)))
}))

test_that("5.2 engine: a 'best' dose is withheld when no draw is evaluable; a true zero share is kept", in_app({
  tx <- toxicity_draws(nrow(di))
  far <- run_uncertainty_search(list(m = 35, d = 0.5, T = 100), di, dd, tx, hyp, -5, "share_joint", m_range = 25:26, d_step = .25,
                                d_max = 2, min_days_saved = 7, tox_share_min = .9)
  g <- attr(far$res, "grid")
  expect_true(any(g$meets_toxicity) && all(g$n_valid_both == 0L))
  expect_identical(nrow(far$res), 0L)                                 # was: "best" doses with a score of 0 and nothing evaluable
  expect_identical(far$reason, "toxicity_pass_not_rankable")
  expect_identical(far$counts$tumor_evaluable, 0L)
  # Zero successes among evaluable draws is a valid score of 0 and is listed.
  zero <- run_uncertainty_search(STD, di, dd, tx, ref55, 60, "share_joint", m_range = 30:30, d_step = .05, d_max = 2.1,
                                 min_days_saved = 5, tox_share_min = .9)
  expect_gt(nrow(zero$res), 0); expect_true(all(zero$res$score == 0) && all(zero$res$n_valid_both > 0))
  # No dose can pass an early limit nothing meets: a toxicity failure, named as one.
  none <- run_uncertainty_search(STD, di, dd, tx, list(early = list(mode = "reference", tol = 0), late = list(mode = "reference", tol = 0)),
                                 -5, "min_q10", m_range = 20:20, d_step = .5, d_max = 5, min_days_saved = 7, tox_share_min = 1)
  expect_identical(none$reason, "no_toxicity_pass"); expect_identical(none$counts$meets_toxicity, 0L)
}))

test_that("5.2 in the app: an executed search with no grid is exported and replayed as an executed search", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(fowler_inputs, list(m_range = c(24, 25), d_max = 2.2, min_days = 25, `unc-tox_source` = "fixed",
                                                              tol_early = 5, tol_late = 5, min_gain = -5, `unc-run` = 0)))
    session$setInputs(`unc-run` = 1)
    expect_match(text_of(output$`unc-search_msg`), "The search ran and listed no dose")
    expect_match(text_of(output$`unc-search_msg`), "saves the required number of days")
    td <- unzip_to(output$`unc-download`)
    expect_true(file.exists(file.path(td, "search_with_neighbors.csv")))            # was absent: "No search is included"
    readme <- paste(readLines(file.path(td, "README.txt")), collapse = " ")
    expect_false(grepl("No search is included", readme)); expect_match(readme, "The search ran and listed no dose")
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    expect_identical(sc$result$search$status, "listed no dose"); expect_identical(sc$result$search$reason, "no_shorter_regimen")
    back <- rerun_uncertainty(sc, "search")
    expect_s3_class(back, "data.frame"); expect_identical(nrow(back), 0L)           # was NULL
    expect_identical(attr(back, "reason"), "no_shorter_regimen")
    expect_identical(names(utils::read.csv(file.path(td, "search_with_neighbors.csv"))), names(back))
    bad <- sc; bad$result$search$status <- "listed doses"
    expect_error(rerun_uncertainty(bad, "search"), "records a search that listed doses")
    # The populated control: seven days saved lists 2.20 Gy at both fraction numbers, with 2.15 Gy neighbors.
    session$setInputs(min_days = 7)
    expect_match(text_of(output$`unc-search_msg`), "settings changed after the search")
    session$setInputs(`unc-run` = 2)
    td <- unzip_to(output$`unc-download`)
    csv <- utils::read.csv(file.path(td, "search_with_neighbors.csv"))
    expect_equal(csv$d[csv$role == "listed"], c(2.2, 2.2)); expect_equal(sort(unique(csv$d[csv$role != "listed"])), 2.15)
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    expect_identical(sc$result$search$status, "listed doses")
    back <- rerun_uncertainty(sc, "search")
    expect_equal(back[, c("m", "d", "share_tox", "score")], csv[, c("m", "d", "share_tox", "score")], ignore_attr = TRUE)
    # A file with no search says so, and a search claim without a result is refused at export.
    session$setInputs(min_days = 8)
    td <- unzip_to(output$`unc-download`)
    expect_false(file.exists(file.path(td, "search_with_neighbors.csv")))
    expect_match(paste(readLines(file.path(td, "README.txt")), collapse = " "), "No search is included")
  })
})

# --- 5.3: a download can be rerun from its own instructions, in a clean R process -----------------------

# Runs the R lines of an extracted README (those indented by two spaces under "To rerun"), then `tail`, in
# Rscript --vanilla from the app folder, with only the library path passed on. Never used on an archive
# the test did not just write itself.
clean_rerun <- function(td, tail) {
  rd <- readLines(file.path(td, "README.txt"))
  src <- rd[grepl("^  for \\(f in", rd)]
  expect_length(src, 1L)
  js <- gsub("\\\\", "/", file.path(td, "scenario.json"))
  script <- tempfile(fileext = ".R")
  writeLines(c(src, sprintf("sc <- jsonlite::fromJSON('%s', simplifyVector = TRUE)", js), tail), script)
  out <- withr::with_dir(app_abs, withr::with_envvar(c(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)),
    suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script)), stdout = TRUE, stderr = TRUE))))
  paste(out, collapse = "\n")
}

test_that("5.3: fitted candidate and agreement ZIPs rerun from their README alone and give the CSV's rows", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(comparator = "hypno_control", m_range = c(1, 32), min_days = 1, agree_days = 1)))
    for (dl in c("download", "download_agree")) {
      td <- unzip_to(output[[dl]])
      csv <- utils::read.csv(file.path(td, "results.csv"))
      expect_identical(nrow(csv), 6L)
      out <- clean_rerun(td, "r <- rerun_scenario(sc); cat('ROWS', paste(sprintf('%d:%.2f:%.6f', r$m, r$d, r$d_di), collapse = ' '), '\\n')")
      expect_false(grepl("could not find function", out), label = dl)              # was: load_early_fit not found
      expect_match(out, paste("ROWS", paste(sprintf("%d:%.2f:%.6f", csv$m, csv$d, csv$d_di), collapse = " ")), fixed = TRUE, label = dl)
      readme <- paste(readLines(file.path(td, "README.txt")), collapse = " ")
      expect_match(readme, "A negative difference is a valid value"); expect_match(readme, "signed exposure")
      expect_false(grepl("candidate BED that is not positive is NA", readme))
    }
  })
})

# --- 5.4: a changed file is not replayed as the original analysis ---------------------------------------

test_that("5.4: candidate and agreement files replay untouched, and refuse any changed field under the old ID", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(fx_week = "6", m_range = c(1, 34))))
    td <- unzip_to(output$download)
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    expect_identical(nrow(rerun_scenario(sc)), 0L)                                 # the exported result: nothing listed
    edit <- sc; edit$search$calendar$fx_per_week <- 5L
    expect_error(rerun_scenario(edit), "is not the ID of its contents")            # was: silently returned 5 rows
    re <- rerun_scenario(edit, exact = FALSE)                                      # the labeled reanalysis route
    expect_identical(nrow(re), 5L)
    expect_identical(attr(re, "reanalysis")$recorded_id, sc$scenario_id)
    expect_false(identical(attr(re, "reanalysis")$id, sc$scenario_id))
    for (f in list(function(x) { x$search$min_gain <- -9; x }, function(x) { x$comparison$T <- 46; x },
                   function(x) { x$params$ab <- 9; x }, function(x) { x$search$tol_late <- 6; x },
                   function(x) { x$early$calendar$fx_per_week <- 5L; x }))
      expect_error(rerun_scenario(f(sc)), "Cannot rerun this scenario")
    noid <- sc; noid$scenario_id <- NULL
    expect_error(rerun_scenario(noid), "has no scenario ID")                       # deleting the ID is not a way round
    ctx <- sc; ctx$context$note <- "a remark"; ctx$exported_at <- "later"
    expect_identical(nrow(rerun_scenario(ctx)), 0L)                                # context is outside the identity, as documented
    # Agreement, on the default calendar.
    session$setInputs(fx_week = "5", agree_days = 7)
    td <- unzip_to(output$download_agree)
    ag <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    n <- nrow(rerun_scenario(ag)); expect_identical(n, nrow(utils::read.csv(file.path(td, "results.csv")))); expect_gt(n, 0)
    e <- ag; e$agreement$margin <- 3; e$search$min_gain <- 3
    expect_error(rerun_scenario(e), "margin_eqd2 does not match")                  # a derived field contradicts the edit
    e <- ag; e$search$calendar$fx_per_week <- 6L
    expect_error(rerun_scenario(e), "is not the ID of its contents")
  })
})

test_that("5.4: uncertainty files replay untouched with 0, 1 and 2 skipped days, and refuse edits and impossible claims", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(m_range = c(25, 26), d_max = 2.2, min_gain = -2, tol_early = 20, `unc-run` = 0)))
    for (skip in c("", "2", "2, 9")) {
      session$setInputs(skip_days = skip, auto_T = TRUE)
      td <- unzip_to(output$`unc-download`)
      sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
      expect_length(unlist(sc$early$regimen_calendar$skip_days), length(parse_skip_days(skip)))
      csv <- utils::read.csv(file.path(td, "evaluated_regimen_summary.csv"))
      r <- rerun_uncertainty(sc, "summary")                                        # one skipped day reads back as a single value
      expect_equal(r$share_joint_selected, csv$share_joint_selected, label = paste("skipped days:", skip))
    }
    session$setInputs(skip_days = "", `unc-run` = 1)
    td <- unzip_to(output$`unc-download`)
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    csv <- utils::read.csv(file.path(td, "search_with_neighbors.csv"))
    expect_equal(rerun_uncertainty(sc, "search")$score, csv$score)
    reid <- function(x) { x$scenario_id <- uncertainty_id(id_normal(x)); x }
    expect_identical(reid(sc)$scenario_id, sc$scenario_id)
    # An edited displayed criterion under the original ID (was accepted: 0.509 became 0.27475).
    e <- sc; e$display$tumor_criterion <- "dd"; e$display$joint_share_field <- "share_joint_dd"
    expect_error(rerun_uncertainty(e, "summary"), "is not the ID of its contents")
    expect_equal(rerun_uncertainty(e, "summary", exact = FALSE)$selected_criterion, "dd")
    for (f in list(function(x) { x$threshold <- -3; x }, function(x) { x$search$tox_share_min <- 0.8; x },
                   function(x) { x$search$candidate_calendar$fx_per_week <- 6L; x }, function(x) { x$limits$early$tol <- 5; x }))
      expect_error(rerun_uncertainty(f(sc), "search"), "Cannot rerun this scenario")
    # Impossible claims are refused even when the ID is recomputed around them.
    expect_error(rerun_uncertainty(reid({ x <- sc; x$search$n_draws <- 5L; x }), "search"), "records 5 draws")
    expect_error(rerun_uncertainty(reid({ x <- sc; x$search$near_tie$min_q10 <- 20; x }), "search"), "near-tie distances")
    expect_error(rerun_uncertainty(reid({ x <- sc; x$search$tie_rule <- "lower score first"; x }), "search"), "tie rule")
    expect_error(rerun_uncertainty(reid({ x <- sc; x$display$joint_share_field <- "share_joint_dd"; x }), "summary"), "do not agree")
    noid <- sc; noid$scenario_id <- NULL
    expect_error(rerun_uncertainty(noid, "summary"), "has no scenario ID")
  })
})

# --- 6.1: dose and time are flagged for both arms, on every page and in every file ----------------------

test_that("6.1 helper: inclusive bounds 1.15-2.55 Gy and 12-54 days, for the regimen and the comparison", in_app({
  sup <- tumor_data_support()
  expect_equal(unlist(sup[c("d_min", "d_max", "T_min", "T_max")]), c(d_min = 1.15, d_max = 2.55, T_min = 12, T_max = 54))
  f <- tumor_range_flags(c(1.14, 1.15, 2.55, 2.56, 2, 2), c(30, 30, 30, 30, 11, 12), list(d = 2, T = 47))
  expect_identical(f$outside_dose, c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_identical(f$outside_time, c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
  expect_identical(tumor_range_flags(2, c(54, 55), NULL)$outside_time, c(FALSE, TRUE))
  expect_false(any(f$ref_outside_dose | f$ref_outside_time))
  expect_identical(f$outside_observed_range, c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE))
  g <- tumor_range_flags(2.4, 25, list(d = 2, T = 55))                 # only the comparison's time is outside
  expect_identical(unlist(g[1, ]), c(outside_dose = FALSE, outside_time = FALSE, ref_outside_dose = FALSE, ref_outside_time = TRUE, outside_observed_range = TRUE))
  expect_identical(tumor_range_label(g), "comparison overall time")
  expect_identical(tumor_range_label(tumor_range_flags(2.6, 11, list(d = 1.1, T = 47))), "dose per fraction; overall time; comparison dose per fraction")
  expect_identical(tumor_range_label(tumor_range_flags(2, 30, list(d = 2, T = 47))), "")
}))

test_that("6.1 in the app: the custom list, its files and replay flag an overall time below the data", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(fowler_inputs, list(ref_m = 10, ref_d = 2, ref_auto_T = TRUE, m = 9, d = 2.35, m_range = c(9, 9),
      criterion = "both", rank_by = "worst", min_gain = -5, d_max = 2.5, min_days = 1, tol_early = 5, tol_late = 5)))
    s <- suggestions()
    expect_identical(c(s$m, s$T), c(9, 11)); expect_equal(s$d, 2.35)
    expect_true(s$outside_time && !s$outside_dose && s$outside_observed_range)
    expect_identical(pretty_suggestions()[[RANGE_HEADER]], "overall time")          # was a blank "Outside the tumor data" cell
    td <- unzip_to(output$download)
    csv <- utils::read.csv(file.path(td, "results.csv")); all_q <- utils::read.csv(file.path(td, "all_qualifying.csv"))
    expect_true(all(c("outside_dose", "outside_time", "ref_outside_dose", "ref_outside_time", "outside_observed_range") %in% names(csv)))
    expect_true(csv$outside_time); expect_true(all(all_q$outside_time))             # were absent from both files
    sc <- jsonlite::fromJSON(file.path(td, "scenario.json"))
    expect_equal(c(sc$tumor_data_range$dose_per_fraction_gy, sc$tumor_data_range$overall_time_days), c(1.15, 2.55, 12, 54))
    back <- rerun_scenario(sc)
    expect_identical(back$outside_time, csv$outside_time); expect_identical(names(back), names(csv))
    expect_match(text_of(output$banner), "11 days is outside the tumor data")
    # The comparison is checked too: 20 x 2.4 Gy in 26 days against a custom 35 x 2 Gy in 55 days.
    session$setInputs(ref_m = 35, ref_auto_T = FALSE, ref_T = 55, m = 20, d = 2.4, auto_T = TRUE, m_range = c(20, 20))
    expect_match(text_of(output$banner), "comparison: 55 days is outside the tumor data")     # was: no warning
    expect_match(text_of(output$report_notes), "comparison: 55 days is outside the tumor data")
    expect_false(grepl("Gy per fraction is outside", text_of(output$banner)))
    u <- unzip_to(output$`unc-download`)
    usum <- utils::read.csv(file.path(u, "evaluated_regimen_summary.csv"))
    expect_true(usum$ref_outside_time && !usum$outside_time && !usum$outside_dose && usum$outside_observed_range)
    usc <- jsonlite::fromJSON(file.path(u, "scenario.json"))
    expect_true(rerun_uncertainty(usc, "summary")$ref_outside_time)
    expect_equal(usc$tumor_data_range$overall_time_days, c(12, 54))
  })
})

test_that("6.1 main list: two-sided dose and time flags per point; unchanged at the default limits", in_app({
  sup <- tumor_data_support()
  r <- main_compute(refit_p, default_anchor(), NULL, sup)
  expect_identical(nrow(r$points), 69L)
  expect_identical(sum(r$points$outside_dose), 27L); expect_identical(sum(r$points$outside_time), 0L)
  old <- main_compute(refit_p, default_anchor(), NULL, sup$d_max)
  expect_identical(r$summary$notes, old$summary$notes)                 # no default note moves
  wide <- main_compute(refit_p, default_anchor(), NULL, sup, margins = modifyList(V4_MARGINS, list(tumor = 10)))
  expect_identical(nrow(wide$points), 147L); expect_identical(sum(wide$points$T < 12), 14L)
  expect_identical(sum(wide$points$outside_time), 14L)                 # were not flagged anywhere
  short <- wide$summary[wide$summary$T < 12, ]
  expect_true(nrow(short) > 0 && all(grepl("overall time outside trial data (12-54 days)", short$notes, fixed = TRUE)) && all(short$outside_time))
  expect_false(any(grepl("overall time outside", wide$summary$notes[wide$summary$T >= 12])))
}))

# --- 6.2: the tumor alpha/beta sensitivity describes what ran -------------------------------------------

test_that("6.2: counts are computed, an uncalibrated DD is 'not available', and a direct DD still moves with alpha/beta", in_app({
  b <- v4_ab_sensitivity(fitted_p)
  expect_identical(b$table$n_pairs, c(9L, 11L, 11L, 11L)); expect_true(all(b$table$n_lost == 0)); expect_length(b$survive_all, 9L)
  expect_true(all(b$table$d_max == 2.25))                              # higher alpha/beta removes no large fraction here
  z <- v4_ab_sensitivity(modifyList(refit_p, list(lambda_dd = 0.08)))$table
  expect_identical(z$dd_status, c("ok", "ok", "infeasible", "infeasible"))
  expect_equal(z$c_over_alpha[1:2], c(4.280, 0.639), tolerance = 2e-3)
  expect_identical(z$n_pairs[3:4], c(67L, 66L))
  txt <- mapply(v4_models_text, z$n_both, z$n_di_only, z$n_dd_only, z$dd_available)
  expect_identical(unname(txt[3:4]), c("67 listed by DI; DD not available", "66 listed by DI; DD not available"))   # was "0 / 67 / 0": "DI only"
  expect_match(v4_dd_state_text("infeasible", NA), "not available: the calibration has no solution")
  expect_match(v4_dd_state_text("ok", 68.36237), "C/α 68.36 Gy")
  # A DD model entered directly keeps its constants, and its result still changes with the tumor alpha/beta.
  direct <- modifyList(refit_p, list(dd_mode = "fitted", alpha_dd = refit_p$alpha, c_over_alpha_dd = dd_setup(refit_p, default_anchor())$c_over_alpha, g_dd = refit_p$g))
  ddd <- vapply(c(7, 10, 15), function(ab) { q <- modifyList(direct, list(ab = ab))
    compute_all(20, 2.75, 26, q, default_anchor())$bed_dd - compute_all(35, 2, 47, q, default_anchor())$bed_dd }, 0)
  expect_equal(ddd, c(-2.244, -2.626, -4.105), tolerance = 1e-3)
}))

test_that("6.2 in the app: the Details text states computed counts and drops the two unsupported claims", {
  shiny::testServer(app_abs, {
    do.call(session$setInputs, modifyList(app_inputs, list(home_details = TRUE)))
    t1 <- text_of(output$home_sensitivity)
    expect_false(grepl("Higher values remove the largest fractions", t1))          # false under the trial-count fit
    expect_false(grepl("inside published confidence ranges", t1))
    expect_match(t1, "0 to 0 doses are no longer listed and 2 to 2 are newly listed; 9 of the 9 doses listed now stay listed")
    expect_match(t1, "Only the tumor α/β changes")
    session$setInputs(early_model = "fowler", lambda_dd = 0.08)
    t2 <- text_of(output$home_sensitivity)
    expect_match(t2, "listed by DI; DD not available"); expect_match(t2, "the calibration has no solution")
    session$setInputs(lambda_dd = app_inputs$lambda_dd, alpha = NA)
    expect_error(output$home_sensitivity)                              # an invalid setting is an error, never a table of zeros
  })
})

# --- 6.3: the threshold illustration and the late labels say what they are -------------------------------

test_that("6.3: a zero threshold is shown as no change; the third late row is named for its two differences", in_app({
  regs <- data.frame(m = 20, d = 2.75, T = 26)
  td <- tumor_deltas(regs, STD, di, dd)
  for (mg in c(-5, 0, 5)) {
    cc <- conditional_control(td, di$alpha, dd$alpha, 70, mg)
    expect_identical(nrow(cc), 3L, label = paste("margin", mg))        # at 0 the row was dropped, and the page described the DD row as the margin
    expect_match(cc$row[3], "Hypothetical illustration of the margin")
    if (mg == 0) expect_equal(unlist(cc[3, c("change_q10", "change_median", "change_q90")], use.names = FALSE), c(0, 0, 0))
    if (mg < 0) expect_lt(cc$change_median[3], 0)
    if (mg > 0) expect_gt(cc$change_median[3], 0)
  }
  expect_identical(nrow(conditional_control(td, di$alpha, dd$alpha, 70, NULL)), 2L)
  expect_error(conditional_control(td, di$alpha, dd$alpha, 100, -5), "between 1% and 99%")
  ls <- late_scenarios(list(m = 20, d = 2.75, T = 26), STD, ab_l = 2)
  expect_identical(ls$scenario[3], "α/β 3 Gy plus a time term (shorter course, less late tolerance)")
  expect_identical(ls$b, c(2, LATE_SCENARIO_LOW_AB, 3, LATE_SCENARIO_LOW_AB))
  expect_equal(ls$delta_eqd2[c(1, 3)], c(-4.6875, -0.6600), tolerance = 1e-4)
}))

# --- 6.3 (5) and versions: the Details tables are in the file and replay; the rule versions moved ---------

test_that("6.3: the main ZIP holds both sensitivity tables at full precision, and the replay recomputes them", in_app({
  sup <- tumor_data_support()
  r <- main_compute(refit_p, default_anchor(), NULL, sup)
  expect_identical(r$sensitivity$tumor_ab$n_pairs, c(69L, 68L, 67L, 66L))
  expect_identical(r$sensitivity$late$n_above_fixed, c(0L, 10L, 2L, 38L)); expect_identical(r$sensitivity$late$n_above_allowance, c(0L, 19L, 2L, 45L))
  sc <- main_scenario(refit_p, default_anchor(), NULL, sup)
  zf <- tempfile(fileext = ".zip"); write_main_zip(zf, sc, r); td <- unzip_to(zf)
  expect_true(all(file.exists(file.path(td, c("sensitivity_tumor_ab.csv", "sensitivity_late.csv")))))   # were on the page only
  back <- main_rerun(jsonlite::fromJSON(file.path(td, "scenario.json"), simplifyVector = TRUE))
  ab <- utils::read.csv(file.path(td, "sensitivity_tumor_ab.csv"))
  expect_equal(back$sensitivity$tumor_ab$c_over_alpha, ab$c_over_alpha, tolerance = 1e-12)
  expect_equal(ab$c_over_alpha, c(68.36237, 64.60884, 63.72964, 60.02342), tolerance = 1e-6)
  expect_equal(back$sensitivity$late$delta_max, utils::read.csv(file.path(td, "sensitivity_late.csv"))$delta_max, tolerance = 1e-12)
  expect_null(main_compute(refit_p, default_anchor(), NULL, sup$d_max)$sensitivity)     # the earlier rule set is unchanged
}))

# --- 7.4: the offline organ moment helpers refuse inputs that have no meaning ---------------------------
test_that("7.4: moment helpers refuse fractional n, nonfinite moments, a negative minimum, unequal lengths, no volume", in_app({
  expect_equal(organ_mean_bed(25, 0, 25, 3)$bed, 25 + 625 / 75)                # the retained anchor: 33.3333
  expect_equal(organ_mean_bed(25, 625, 25, 3)$bed, 25 + 1250 / 75)             # 0 and 50 Gy in equal volumes: 41.6667
  expect_error(organ_mean_bed(25, 0, 20.5, 3), "whole number")
  expect_error(organ_mean_bed(25, Inf, 25, 3), "finite")
  expect_error(organ_mean_bed(c(20, 25), c(0, 1, 2), 25, 3), "one length")
  expect_error(organ_mean_bed(25, 0, c(20, 25), 3), "whole number")
  expect_equal(organ_variance_bound(0, 25, 50), 625)
  expect_error(organ_variance_bound(-40, 25, 50), "negative")
  expect_error(organ_variance_bound(0, NaN, 50), "finite")
  expect_error(organ_variance_bound(c(0, 1), 25, c(50, 51, 52)), "one length")
  empty <- data.frame(dose = 5, volume = 0, lo = 0, hi = 10)
  expect_error(dvh_means(empty, 25, 3), "positive total volume")
}))

test_that("versions: app 4.8.1, organ and uncertainty rules 3.4; a 3.3 uncertainty file is refused with the reason", in_app({
  expect_identical(c(APP_VERSION, OAR_VERSION, UNCERTAINTY_VERSION), c("4.8.1", "3.4", "3.4"))
  expect_identical(c(EQUATION_VERSION, SELECTION_VERSION, MAIN_ANALYSIS_VERSION), c("3.0", "2.6", "1.0"))   # unchanged on purpose
  expect_true(all(c("3.1", "3.2", "3.3", "3.4") %in% OAR_REPLAYABLE_VERSIONS))
  expect_error(validate_uncertainty_scenario(list(analysis = "uncertainty", uncertainty_version = "3.3")), "first draw's limit")
  expect_match(early_model_text(fitted_p), "fixed assumptions: onset day 7 and 3.2-hour repair half-time")
  expect_match(early_model_text(modifyList(refit_p, list(alpha_e = 0.3))), "Fowler form, edited parameters")
  expect_match(early_model_text(refit_p), "Fowler 2003 values")
}))
