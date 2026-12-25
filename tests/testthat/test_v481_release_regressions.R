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
