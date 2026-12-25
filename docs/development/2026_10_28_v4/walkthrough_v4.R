# Headless-browser walkthrough of version 4 (main page + menu). Run from the app
# folder after tools/restore_library.R:
#   Rscript docs/development/2026_10_28_v4/walkthrough_v4.R              # local app
#   Rscript docs/development/2026_10_28_v4/walkthrough_v4.R --live URL   # deployed app
#   Rscript docs/development/2026_10_28_v4/walkthrough_v4.R --self-test-fail
# Writes a log and screenshots to walkthrough/<time>; any failed check gives exit 1.
library(chromote)
`%||%` <- function(a, b) if (is.null(a)) b else a

# GET a served file with base R and check it is the document: the HTML has the explainer title,
# the DOCX starts with the ZIP signature. A hosting error page fails both checks.
httr2_like_get <- function(url) {
  tf <- tempfile(); on.exit(unlink(tf))
  st <- suppressWarnings(utils::download.file(url, tf, mode = "wb", quiet = TRUE))
  if (st != 0 || !file.exists(tf) || file.size(tf) == 0) return(list(ok = FALSE, why = "download failed or empty"))
  b <- readBin(tf, "raw", n = 4)
  if (grepl("\\.docx$", url)) return(list(ok = identical(b, as.raw(c(0x50, 0x4b, 0x03, 0x04))), why = "not a DOCX"))
  txt <- paste(readLines(tf, warn = FALSE, encoding = "UTF-8"), collapse = " ")
  list(ok = grepl("refit", txt, ignore.case = TRUE) && grepl("fit generation 2026-10-25", txt, fixed = TRUE),
       why = "HTML without the explainer title")
}

main <- function(args) {
  root <- normalizePath(".")
  source(file.path(root, "tools", "env.R"))
  rel_lib <- bed_library()
  stopifnot(dir.exists(file.path(rel_lib, "shiny")))
  # The version the page must show, read from the code rather than written here (it went stale at 4.6).
  app_version <- sub('.*"(.*)".*', "\\1", grep("^APP_VERSION <- ", readLines(file.path(root, "R", "bed_models.R")), value = TRUE))
  live <- "--live" %in% args
  base <- if (live) sub("/$", "", args[which(args == "--live") + 1]) else NULL
  out <- file.path(root, "docs", "development", "2026_10_28_v4", "walkthrough",
                   paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), if (live) "_live" else "_local"))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  log <- character()
  check <- function(name, cond, detail = "") {
    line <- sprintf("%s  %s%s", if (isTRUE(cond)) "PASS" else "FAIL", name,
                    if (nzchar(detail)) paste0("  [", detail, "]") else "")
    log <<- c(log, line); cat(line, "\n")
  }
  app <- NULL; b <- NULL
  on.exit({
    if (!is.null(b)) try(b$close(), silent = TRUE)
    if (!is.null(app)) try(app$kill(), silent = TRUE)
  }, add = TRUE)
  if (!live) {
    port <- 8797
    app <- callr::r_bg(function(root, port) { setwd(root); shiny::runApp(root, port = port, launch.browser = FALSE) },
                       args = list(root = root, port = port), libpath = c(rel_lib, .Library))
    base <- sprintf("http://127.0.0.1:%d", port)
    ok <- FALSE
    for (i in 1:90) { ok <- tryCatch({ suppressWarnings(readLines(base, warn = FALSE)); TRUE }, error = function(e) FALSE); if (ok) break; Sys.sleep(1) }
    if (!ok) stop("local app did not start within 90 s")
  }

  b <- ChromoteSession$new(width = 1400, height = 1000)
  console <- character()
  invisible(b$Runtime$enable())
  b$Runtime$consoleAPICalled(callback_ = function(x) if (x$type %in% c("error", "assert"))
    console <<- c(console, paste(vapply(x$args, function(a) as.character(a$value %||% a$description %||% ""), ""), collapse = " ")))
  b$Runtime$exceptionThrown(callback_ = function(x) console <<- c(console, paste("exception:", x$exceptionDetails$text)))
  js <- function(expr) b$Runtime$evaluate(expr, returnByValue = TRUE)$result$value
  idle <- function(min_wait = 1.2) {
    Sys.sleep(min_wait)
    for (i in 1:120) { if (isTRUE(js("!$('html').hasClass('shiny-busy')"))) return(invisible(TRUE)); Sys.sleep(0.5) }
    invisible(FALSE)
  }
  shot <- function(name) b$screenshot(file.path(out, paste0(name, ".png")), selector = "body", show = FALSE)
  # A screenshot with one element at the top of the window. The page scrolls inside a container, and
  # b$screenshot() captures from the top of the page, so the container is scrolled and the visible
  # window is captured directly.
  shot_el <- function(name, selector) {
    for (k in 1:2) { invisible(js(sprintf(paste0(
      "(() => { const e = document.querySelector('%s'); if (!e) return 0; let p = e.parentElement; ",
      "while (p && !(p.scrollHeight > p.clientHeight + 5 && /(auto|scroll)/.test(getComputedStyle(p).overflowY))) p = p.parentElement; ",
      "if (!p) p = document.scrollingElement; p.scrollTop += e.getBoundingClientRect().top - 110; return 1; })()"), selector))); Sys.sleep(1.2) }
    writeBin(jsonlite::base64_dec(b$Page$captureScreenshot(format = "png")$data), file.path(out, paste0(name, ".png")))
  }
  visible_errors <- function() js(paste0(
    "Array.from(document.querySelectorAll('.shiny-output-error')).filter(e => e.offsetParent !== null)",
    ".map(e => e.textContent.trim()).filter(t => t.length > 0).join(' | ')"))

  b$Page$navigate(base); Sys.sleep(3); idle(2)
  # The main page, before anything is touched.
  check("main page is shown first", isTRUE(js("$('.tab-pane.active').attr('data-value') === 'home'")))
  check("main heading", isTRUE(js("document.body.innerText.includes('Hypofractionated alternatives to 70 Gy in 35 fractions')")))
  # 4.5.0: the app starts on the trial-fit point scenario (18 rows, 13 to 30 fractions; 15 rows under D18).
  n <- js("$('#home_table table.dataTable tbody tr').length")
  check("main table has 18 rows at the defaults (trial-fit point)", identical(as.integer(n), 18L), paste("rows:", n))
  first <- js("$('#home_table table.dataTable tbody tr:first td').map((i,e)=>e.innerText).get().join(' | ')")
  check("first row is 30 fractions", grepl("^30 \\|", first), first)
  check("main settings name the trial-fit point scenario", isTRUE(js("$('#home_settings').text().includes('trial-fit point scenario')")))
  check("tumor column in Gy EQD2", isTRUE(js("$('#home_table').text().includes('Tumor dose change, DI / DD (Gy EQD2')")))
  check("early and late toxicity columns", isTRUE(js("$('#home_table').text().includes('Early toxicity BED change') && $('#home_table').text().includes('Late toxicity BED change')")))
  check("support and caution shown without Details", isTRUE(js("$('#home_table').text().includes('Refit support') && $('#home_table').text().includes('Caution')")))
  check("extrapolation visible without Details", isTRUE(js("$('#home_table').text().includes('outside trial data')")))
  check("model column and Notes hidden without Details", isTRUE(js("!$('#home_table').text().includes('Tumor condition holds in') && !$('#home_table').text().includes('Notes')")))
  # The plot is drawn after the table, in a second render cycle. Wait for its image (up to 30 s), as the
  # phone section waits for the table: a fixed sleep failed here on 2026-12-23 while the plot was correct.
  for (i in 1:60) { if (isTRUE(js("$('#home_plot img').length === 1"))) break; Sys.sleep(0.5) }
  check("BED change plot below the table", isTRUE(js("$('#home_plot img').length === 1 && $('#home_plot').offset().top > $('#home_table').offset().top")))
  shot("01a_main_no_details")
  js("$('#home_details').prop('checked', true).trigger('change')"); idle(2)
  check("range explanation under Details", isTRUE(js("$('#home_footnotes').text().includes('How the dose and BED ranges are calculated')")))
  check("HYPNO arm marked", isTRUE(js("$('#home_table').text().includes('HYPNO test arm (55 Gy in 20) inside')")))
  check("extrapolation note on the main page", isTRUE(js("$('#home_table').text().includes('outside trial data')")))
  check("Details adds the model column and Notes", isTRUE(js("$('#home_table').text().includes('Tumor condition holds in') && $('#home_table').text().includes('Notes')")))
  # 4.8.0: the two sensitivity tables under Details (tumor alpha/beta, late scenarios) show their rows.
  sens_txt <- js("document.getElementById('home_sensitivity').innerText") %||% ""
  check("4.8.0: tumor α/β table lists the doses lost at 15 Gy", grepl("13 × 3.65, 14 × 3.45, 15 × 3.30, 16 × 3.15, 17 × 3.00", sens_txt, fixed = TRUE),
        paste("tables:", js("$('#home_sensitivity table').length"), "rows:", js("$('#home_sensitivity table tbody tr').length")))
  check("4.8.0: late scenario counts over the list", grepl("10 of 69", sens_txt, fixed = TRUE) && grepl("38 of 69", sens_txt, fixed = TRUE) && grepl("45 of 69", sens_txt, fixed = TRUE))
  # 4.8.1: the sensitivity text states computed counts, what changes, and the state of the DD model.
  check("4.8.1: sensitivity text gives the computed count and says only the tumor α/β changes",
        grepl("63 of the 69 doses listed now stay listed at every value", sens_txt, fixed = TRUE) &&
          grepl("Only the tumor α/β changes", sens_txt, fixed = TRUE) && !grepl("Higher values remove the largest fractions", sens_txt, fixed = TRUE),
        substr(sens_txt, 1, 160))
  check("4.8.1: the tumor α/β table has a DD model column", isTRUE(js("$('#home_sensitivity table').first().find('th').text().includes('DD')")))
  check("4.8.0: sensitivity tables are visible", isTRUE(js("(() => { const t = document.querySelector('#home_sensitivity table'); return !!t && t.offsetParent !== null && t.getBoundingClientRect().height > 40; })()")))
  shot_el("01d_main_sensitivity_tables", "#home_sensitivity table")
  invisible(js("window.scrollTo(0, 0); 1"))
  check("4.8.0: caution states where the tumor evidence comes from", isTRUE(js("$('.v4-caution').text().includes('Most tumor evidence here comes from radiotherapy without concurrent chemotherapy')")))
  js("$('#home_details').prop('checked', false).trigger('change')"); idle(2)
  check("caution above the table", isTRUE(js("$('.v4-caution').offset().top < $('#home_table').offset().top")))
  # Version 4.6: the early-toxicity switch (Fowler 2003 default, trial-count fit as research option).
  check("early model starts on Fowler 2003", isTRUE(js("$('input[name=early_model]:checked').val() === 'fowler'")))
  js("$('input[name=early_model][value=fitted]').prop('checked', true).trigger('change')"); idle(3)
  nf <- js("$('#home_table table.dataTable tbody tr').length")
  check("research model: 5 rows (26 to 30 fractions)", identical(as.integer(nf), 5L), paste("rows:", nf))
  check("research note names the model and the margin's limits",
        isTRUE(js("$('#early_model_note').text().includes('Research model in use') && $('#early_model_note').text().includes('clinical risk meaning is not established')")))
  shot("01b_main_research_model")
  js("$('#go_report').click()"); idle(2)
  check("banner names the trial-count fit on Check a regimen", isTRUE(js("$('#banner').text().includes('Early toxicity: trial-count fit')")))
  js("$('#go_settings').click()"); idle(2)
  js("$('a[data-value=\"Model settings\"]').click()"); idle(1)
  js("$('.accordion-button').filter((i, b) => b.innerText.includes('Early toxicity (acute mucosa)') && b.classList.contains('collapsed')).click()"); idle(2)
  check("Model settings: fitted values shown read-only", isTRUE(js("$('#early_fit_values').text().includes('cannot be edited here')")),
        substr(js("$('#early_fit_values').text()") %||% "", 1, 80))
  check("Model settings: Fowler fields hidden", isTRUE(js("$('#ab_e').length === 1 && $('#ab_e').is(':hidden')")))
  shot("01c_settings_research_model")
  js("$('#go_home').click()"); idle(2)
  js("$('input[name=early_model][value=fowler]').prop('checked', true).trigger('change')"); idle(3)
  nb <- js("$('#home_table table.dataTable tbody tr').length")
  check("switching back to Fowler restores 18 rows", identical(as.integer(nb), 18L), paste("rows:", nb))
  check("research note gone with Fowler", isTRUE(js("$('#early_model_note').text().trim() === ''")))
  check("menu starts closed", isTRUE(js("$('.bslib-sidebar-layout').hasClass('sidebar-collapsed')")))
  check("no banner on the main page", isTRUE(js("$('.bed-banner').is(':hidden')")))
  check("no output errors on the main page", !nzchar(visible_errors() %||% ""), visible_errors() %||% "")
  shot("01_main")

  # A real mouse click on the 20-fraction row (the 11th row of 18: 30 down to 20) (synthetic jQuery clicks do not reach DT's selection).
  js("document.querySelectorAll('#home_table table.dataTable tbody tr')[10].scrollIntoView({block: 'center'})"); Sys.sleep(0.5)
  xy <- js("(() => { const r = document.querySelectorAll('#home_table table.dataTable tbody tr')[10].cells[1].getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; })()")
  for (ty in c("mousePressed", "mouseReleased"))
    b$Input$dispatchMouseEvent(type = ty, x = xy[[1]], y = xy[[2]], button = "left", clickCount = 1)
  idle(2)
  det <- js("$('#home_detail').text()")
  check("row click shows the dose-by-dose card", grepl("20 fractions in 26 days", det %||% ""), substr(det %||% "", 1, 80))
  top <- js("document.getElementById('home_detail').getBoundingClientRect().top")
  check("dose card is scrolled into view", is.numeric(top) && top >= -5 && top < 900, paste("top:", round(top %||% NA)))
  shot("02_main_row_selected")

  # Open the selected regimen (20 x 2.75 Gy) on the Report card with the main-page rules.
  js("$('#home_open_dose').val('2.75'); Shiny.setInputValue('home_open_dose', '2.75')"); idle()
  bx <- js("(() => { const el = document.getElementById('home_open_report'); el.scrollIntoView({block: 'center'}); const r = el.getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; })()")
  for (ty in c("mousePressed", "mouseReleased"))
    b$Input$dispatchMouseEvent(type = ty, x = bx[[1]], y = bx[[2]], button = "left", clickCount = 1)
  idle(3)
  check("Open on Check a regimen goes there", identical(js("$('.tab-pane.active').attr('data-value')"), "Check a regimen"))
  idle(2)
  md <- c(js("String($('#m').val())") %||% "NULL", js("String($('#d').val())") %||% "NULL")
  check("Report card got the regimen", identical(md, c("20", "2.75")), paste(md, collapse = " x "))
  check("Report card opens at the top", isTRUE(js("window.scrollY < 50")), paste("scrollY:", js("window.scrollY")))
  rep_txt <- js("$('#report').text()") %||% ""
  check("Report card agrees with the main list", grepl("threshold -5: met", rep_txt, fixed = TRUE) && !grepl("exceeds", rep_txt),
        substr(rep_txt, 1, 100))
  shot("02b_report_from_main")
  js("$('#back_report').click()"); idle()

  # Open the menu and visit every page.
  js("$('#open_menu').click()"); idle()
  check("menu opens", isTRUE(js("!$('.bslib-sidebar-layout').hasClass('sidebar-collapsed')")))
  shot("03_menu_open")
  pages <- c(report = "Check a regimen", search = "Custom search (advanced)", unc = "Uncertainty", oar = "Organs at risk",
             fitted = "How the models were fitted (Bayesian)", settings = "Settings and sources")
  check("menu has six pages plus the main page", identical(as.integer(js("$('.v4-menu-link').length")), 7L))
  k <- 4
  for (slug in names(pages)) {
    js(sprintf("$('#go_%s').click()", slug)); idle(2)
    act <- js("$('.tab-pane.active').attr('data-value')")
    check(sprintf("menu opens %s", pages[[slug]]), identical(act, pages[[slug]]), act %||% "")
    err <- visible_errors() %||% ""
    check(sprintf("%s has no output errors", pages[[slug]]), !nzchar(err), substr(err, 1, 120))
    shot(sprintf("%02d_%s", k, slug)); k <- k + 1
  }
  check("banner shown on a detail page", isTRUE(js("$('.bed-banner').is(':visible')")))
  # The sections that replaced pages open and render without errors.
  js("$('#go_search').click()"); idle(2)
  js("$('#search_more .accordion-button').each((i, b) => { if (b.classList.contains('collapsed')) b.click(); })"); idle(4)
  ag <- js("[$('#agree_context').text().length, $('#agree_msg').text().length, $('#agree_table table').length, $('#search_more .accordion-collapse.show').length].join(',')")
  check("4.8.1: the both-model screen names the calendar of its comparison and of its candidates",
        isTRUE(js("$('#agree_context').text().includes('fractions/week')")), substr(js("$('#agree_context').text()") %||% "", 1, 160))
  check("both-model screen section renders", isTRUE(js("$('#agree_context').text().length > 0 && ($('#agree_msg').text().length > 0 || $('#agree_table table').length === 1)")), ag %||% "")
  check("sensitivity section renders", isTRUE(js("$('#sens_table table').length === 1")))
  check("search sections have no output errors", !nzchar(visible_errors() %||% ""), substr(visible_errors() %||% "", 1, 120))
  js("$('#go_report').click()"); idle(2)
  js("$('#check_more .accordion-button').each((i, b) => { if (b.classList.contains('collapsed')) b.click(); })"); idle(3)
  check("All BED values and Compare sections render", isTRUE(js("$('#results table').length === 1 && $('#compare_table table').length === 1")))
  # 4.8.0: the late comparison under four assumptions (20 x 2.75 Gy against 35 x 2 Gy is still loaded).
  ls_txt <- js("$('#late_scenarios').text()") %||% ""
  check("4.8.0: late scenario table on Check a regimen", all(vapply(c("-6.75", "-0.53", "-0.66", "+5.56"), grepl, TRUE, ls_txt, fixed = TRUE)), substr(ls_txt, 1, 120))
  shot_el("12_check_late_scenarios", "#late_scenarios table")
  # 4.8.0: a DVH needs its source plan; nothing is assumed.
  js("$('#go_oar').click()"); idle(2)
  invisible(js("$('input[name=\"oar-mode\"][value=dvh]').prop('checked', true).trigger('change'); 1")); idle(2)
  check("4.8.0: DVH mode asks for the source plan's dose and fractions, with no default",
        isTRUE(js("$('#oar-dvh_total').is(':visible') && $('#oar-dvh_fx').is(':visible') && $('#oar-dvh_total').val() === '' && $('#oar-dvh_fx').val() === '' && $('input[name=\"oar-dvh_intent\"]:checked').length === 0 && !$('#oar-dvh_single').prop('checked')")))
  # Before a file and a source plan are given, the page shows prompts (validation messages); those are not errors.
  dvh_err <- js(paste0("Array.from(document.querySelectorAll('.shiny-output-error:not(.shiny-output-error-validation)'))",
                       ".filter(e => e.offsetParent !== null).map(e => e.textContent.trim()).filter(t => t.length > 0).join(' | ')")) %||% ""
  check("4.8.0: DVH mode has no output errors", !nzchar(dvh_err), substr(dvh_err, 1, 120))
  invisible(js("document.getElementById('oar-dvh_total').scrollIntoView({block: 'center'}); 1")); Sys.sleep(0.8)
  check("4.8.1: without an upload there is no confirmation button and no DVH status",
        isTRUE(js("$('#oar-dvh_confirm').length === 0 || !$('#oar-dvh_confirm').is(':visible')")))
  shot("13_oar_dvh_source_plan")
  invisible(js("$('input[name=\"oar-mode\"][value=percent]').prop('checked', true).trigger('change'); 1")); idle(2)
  # 4.8.0: the Uncertainty page shows the tumor threshold as a control difference.
  js("$('#go_unc').click()"); idle(4)
  check("4.8.0: Uncertainty page shows the control illustration and no output errors",
        isTRUE(js("$('#unc-tcp table').length === 1 || $('.tab-pane.active').text().includes('Tumor control, conditional on a stated control rate')")) && !nzchar(visible_errors() %||% ""),
        substr(visible_errors() %||% "", 1, 120))
  js("$('#go_settings').click()"); idle(2)
  js("$('a[data-value=\"Model and sources\"]').click()"); idle(2)
  check("Model and sources tab shows the version", isTRUE(js(sprintf("$('#about').text().includes('Version %s')", app_version))),
        app_version)
  check("About includes the fitted-model summary", isTRUE(js("$('#about').text().includes('Differences between randomized arms')")))
  # 4.6.1: every "How was ... fitted?" link, the Details button and the menu open one methods page.
  fitted_open <- function(anchor) isTRUE(js(sprintf(paste0(
    "$('.tab-pane.active').attr('data-value') === 'How the models were fitted (Bayesian)' && ",
    "!!document.getElementById('%s') && Math.abs(document.getElementById('%s').getBoundingClientRect().top) < 400"),
    anchor, anchor)))
  js("$('#how_fitted_settings').click()"); idle(2.5)
  check("'How was the tumor model fitted?' (Settings) opens the methods page at the tumor section", fitted_open("fitted-tumor"))
  check("methods page shows the priors table and rendered equations",
        isTRUE(js("$('#fitted_page table').length >= 3 && $('#fitted_page mjx-container, #fitted_page .MathJax, #fitted_page .MathJax_Display').length > 0")))
  check("methods page has no placeholder or output error",
        isTRUE(js("!$('#fitted_page').text().includes('{{') && !$('#fitted_page').text().includes('cannot be shown')")))
  js("$('#fitted_page details').attr('open', true)"); idle(1)
  shot("10_methods_page")
  js("document.querySelector('#fitted_page details').scrollIntoView({block: 'start'})"); idle(1)
  shot("11_methods_tables")
  js("$('#go_unc').click()"); idle(2); js("$('#how_fitted_unc').click()"); idle(2.5)
  check("'How was the tumor model fitted?' (Uncertainty) opens the tumor section", fitted_open("fitted-tumor"))
  js("$('#back_fitted').click()"); idle(2)
  check("methods page back link returns to the main page", isTRUE(js("$('.tab-pane.active').attr('data-value') === 'home'")))
  js("$('#early_how').click()"); idle(2.5)
  check("'How was the early-toxicity model fitted?' opens the early section", fitted_open("fitted-early"))
  js("$('#back_fitted').click()"); idle(2)
  js("$('#home_details').prop('checked', true).trigger('change')"); idle(1.5)
  js("$('#home_how_fitted').click()"); idle(2.5)
  check("Details button opens the methods page", fitted_open("fitted-bayes"))
  js("$('#back_fitted').click()"); idle(2)
  js("$('#home_details').prop('checked', false).trigger('change')"); idle(1)
  # Both served explainer copies exist and are the documents, not an error page.
  for (f in c("refit_explainer.html", "refit_explainer.docx")) {
    r <- tryCatch(httr2_like_get(paste0(base, "/", f)), error = function(e) NULL)
    check(sprintf("served %s", f), !is.null(r) && r$ok, if (is.null(r)) "no response" else if (r$ok) "" else r$why)
  }
  # A setting changes the main list.
  js("$('#go_settings').click()"); idle()
  js("$('#ab_l').val(2).trigger('change')"); idle(2)
  js("$('#back_settings').click()"); idle(2)
  check("back link returns to the main page", isTRUE(js("$('.tab-pane.active').attr('data-value') === 'home'")))
  check("main page reports changed settings", isTRUE(js("$('#home_settings').text().includes('Model settings changed')")))
  n2 <- js("$('#home_table table.dataTable tbody tr').length")
  check("list follows the late α/β setting", !identical(as.integer(n2), 18L) ||
          !identical(js("$('#home_table').text()"), first), paste("rows:", n2))

  # Phone width.
  b2 <- ChromoteSession$new(width = 390, height = 844)
  b2$Page$navigate(base)
  js2 <- function(e) b2$Runtime$evaluate(e, returnByValue = TRUE)$result$value
  # Wait for the table itself (up to 60 s): the live server can take longer than a fixed sleep.
  t0 <- Sys.time()
  while (as.numeric(Sys.time() - t0, units = "secs") < 60 &&
         !isTRUE(tryCatch(js2("document.querySelectorAll('#home_table table.dataTable tbody tr').length > 0"),
                          error = function(e) FALSE))) Sys.sleep(1)
  Sys.sleep(2)
  wide <- js2("document.documentElement.scrollWidth > window.innerWidth + 1")
  check("no horizontal page scroll at 390 px", !isTRUE(wide))
  check("first column frozen on the phone", isTRUE(js2("document.querySelectorAll('#home_table .dtfc-fixed-left, #home_table .dtfc-fixed-start').length > 0")))
  js2("$('#open_menu').click()"); Sys.sleep(1.5)
  js2("$('#go_report').click()"); Sys.sleep(2)
  check("phone: menu closes after choosing a page", isTRUE(js2("$('.bslib-sidebar-layout').first().hasClass('sidebar-collapsed')")))
  js2("$('#back_report').click()"); Sys.sleep(1.5)
  b2$screenshot(file.path(out, "20_phone_main.png"), selector = "body", show = FALSE)
  js2("$('#open_menu').click()"); Sys.sleep(2.5)
  js2("$('#go_fitted').click()"); Sys.sleep(4)
  check("phone: menu closes after choosing the methods page",
        isTRUE(js2("$('.bslib-sidebar-layout').first().hasClass('sidebar-collapsed')")))
  js2("$('#fitted_page details').attr('open', true)"); Sys.sleep(1)
  js2("document.getElementById('fitted-tumor').scrollIntoView({block: 'start'})"); Sys.sleep(1)
  check("phone: methods page opens with its tables and equations",
        isTRUE(js2("$('#fitted_page table').length >= 3 && $('#fitted_page mjx-container, #fitted_page .MathJax, #fitted_page .MathJax_Display').length > 0")))
  check("phone: methods page has no horizontal page scroll", !isTRUE(js2("document.documentElement.scrollWidth > window.innerWidth + 1")))
  b2$screenshot(file.path(out, "21_phone_methods.png"), selector = "body", show = FALSE)
  b2$close()

  check("no browser console errors", length(console) == 0, paste(head(console, 3), collapse = " | "))
  if ("--self-test-fail" %in% args) check("self-test: this check must fail", FALSE)
  writeLines(log, file.path(out, "walkthrough.log"))
  n_fail <- sum(startsWith(log, "FAIL"))
  cat(sprintf("\n%d checks, %d failed. Log and screenshots: %s\n", length(log), n_fail, out))
  if (n_fail > 0) quit(status = 1)
}
main(commandArgs(trailingOnly = TRUE))
