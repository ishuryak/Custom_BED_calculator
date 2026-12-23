# Organs-at-risk tab (Shiny module). Requires R/oar.R.
# settings(): list(regimen = list(m, d, T), ref, label_ref).
# Returns a reactive list: table (feasibility for the evaluated regimen),
# percents (organ -> % of prescription, or NULL), search_check (TRUE when the
# entered percentages should also limit the searches), library, ab.

oar_ui <- function(id) {
  ns <- NS(id)
  organ_inputs <- lapply(seq_len(nrow(OAR_ORGANS)), function(i) {
    k <- OAR_ORGANS$key[i]
    div(class = "oar-organ", style = "display:flex; gap:0.5rem; align-items:end; flex-wrap:wrap;",
        div(style = "min-width:15rem;", tags$label(class = "form-label", `for` = ns(paste0("v_", k)),
                                                   sprintf("%s (%s)", OAR_ORGANS$label[i],
                                                           if (OAR_ORGANS$metric[i] == "Dmax") "maximum" else "mean"))),
        # Separate fields for % and Gy (review P1.2, 2026-12-16): a number typed in one unit is never
        # read in the other. Each field shows its own unit.
        conditionalPanel(sprintf("input['%s'] == 'percent'", ns("mode")),
          div(style = "width:11rem; display:flex; align-items:center; gap:0.25rem;",
              numericInput(ns(paste0("v_", k)), NULL, value = NA, min = 0, max = 200, step = 1), span("%"))),
        conditionalPanel(sprintf("input['%s'] == 'gy'", ns("mode")),
          div(style = "width:11rem; display:flex; align-items:center; gap:0.25rem;",
              numericInput(ns(paste0("g_", k)), NULL, value = NA, min = 0, max = 500, step = 0.1), span("Gy"))),
        conditionalPanel(sprintf("input['%s'] == 'dvh'", ns("mode")),
          div(style = "width:14rem;", selectInput(ns(paste0("s_", k)), NULL, choices = c("(not assessed)" = "")))))
  })
  tagList(
    div(class = "alert alert-secondary",
        "Maximum-dose constraints from conventional fractionation (QUANTEC) or from the HYHOPE protocol's",
        "hypofractionated tables are converted to the evaluated regimen's number of fractions with the linear-quadratic",
        "model and an organ α/β, the method the HYPNO trial describes. Mean-dose limits are physical means from their",
        "source: they are compared with the planned physical mean, and the mean EQD2 is shown for illustration only.",
        "A status is a statement about the source limit, not about safety. Organs left blank are not assessed. These are",
        "selected constraint metrics, not full protocol compliance. No normal-tissue complication probability is calculated."),
    layout_columns(col_widths = c(4, 4, 4),
      radioButtons(ns("library"), "Constraint source",
                   c("QUANTEC 2010 (2-Gy fractions): maximum-dose limits converted to this schedule as EQD2; mean-dose limits compared as physical means" = "QUANTEC",
                     "HYHOPE protocol tables (12, 15, 20 fractions): maximum-dose limits converted from the nearest tabulated schedule; mean-dose limits physical" = "HYHOPE")),
      div(numericInput(ns("ab_cord"), "α/β, spinal cord and brainstem (Gy)", 2, 0.5, 10, 0.1),
          helpText("HYPNO used 2 Gy. 0.87 Gy is the QUANTEC estimate for the spinal cord (Kirkpatrick 2010); no separate brainstem estimate is used, so it is applied to the brainstem too. The status is also checked from 0.87 to 2 Gy.")),
      div(numericInput(ns("ab_oar"), "α/β, other organs (Gy)", 3, 0.5, 20, 0.5),
          helpText("HYPNO used 3 Gy. The status is also checked from 2 to 4.5 Gy."))),
    radioButtons(ns("mode"), "Enter organ doses as", inline = TRUE,
                 c("% of the prescription dose (from a reference plan)" = "percent",
                   "Gy, in the evaluated regimen" = "gy",
                   "a dose-volume histogram (DVH) file" = "dvh")),
    conditionalPanel(sprintf("input['%s'] == 'percent'", ns("mode")),
      helpText("Assumes the plan scales linearly with the prescription: an organ at 70% of the prescription receives",
               "70% of every fraction. Suited to a planning study, not to a specific patient's plan.")),
    conditionalPanel(sprintf("input['%s'] == 'dvh'", ns("mode")),
      div(class = "alert alert-warning",
          tags$strong("Do not upload identifiable patient data to the public website. "),
          "Files containing patient name or ID fields with values are refused. The upload is saved as a temporary file on the server,",
          "read into memory and deleted at once. It is not kept, logged or included in downloads. For real patient plans",
          "use the local version (run_app.bat).",
          "Use of real plans in a study may need institutional review board approval."),
      fileInput(ns("dvh_file"), "Cumulative DVH: Eclipse-style text export, or a CSV with dose and volume columns (max 2 MB)",
                accept = c(".txt", ".csv", ".dvh")),
      # No default source prescription (review of 2026-12-23, item 2.3): 70 Gy used to be assumed, and the
      # plan's number of fractions was not asked for, so a 55 Gy plan could be labelled a source review.
      layout_columns(col_widths = c(4, 4, 4),
        numericInput(ns("dvh_total"), "Source plan: prescription total dose (Gy)", NA, 1, 200, 0.5),
        numericInput(ns("dvh_fx"), "Source plan: number of fractions", NA, 1, 100, 1),
        radioButtons(ns("dvh_intent"), "Use the DVH as", selected = character(0),
                     c("a review of the source plan (same dose and fractions as the evaluated regimen)" = "source",
                       "a projection to the evaluated regimen (doses scaled by the prescription)" = "projection"))),
      checkboxInput(ns("dvh_single"), "The DVH is one plan delivered in one course, with the same number of fractions throughout (no sequential boost or summed replan)", FALSE),
      helpText("A review compares the plan as exported. A projection multiplies every dose by the evaluated total dose divided by",
               "the plan's and evaluates it at the evaluated number of fractions: it assumes the dose distribution scales with the",
               "prescription, which a replan need not do. Mean-dose limits are compared with the physical mean of the DVH.",
               "A mean in EQD2 computed bin by bin, where shown, is illustrative and does not set the status.",
               "A % DVH must start at 100% (within 0.5 percentage points); a cc DVH must start at 0 Gy with the structure's total volume.",
               "Check the first export against the planning system's own mean, maximum and total volume before relying on it."),
      uiOutput(ns("dvh_msg"))),
    h5("Organ doses"),
    helpText(textOutput(ns("unit_hint"), inline = TRUE)),
    uiOutput(ns("gy_stale")),
    do.call(tagList, organ_inputs),
    checkboxInput(ns("use_in_search"),
                  "Also apply the entered organ limits in the custom search and on the Uncertainty page (% of prescription only)", FALSE),
    uiOutput(ns("policy_note")),
    uiOutput(ns("context")),
    h5("Feasibility for the evaluated regimen"),
    div(style = "overflow-x:auto;", tableOutput(ns("table"))),
    uiOutput(ns("binding")),
    h5("The same organ doses under published hypofractionated regimens"),
    helpText("Only for doses entered as % of the prescription."),
    div(style = "overflow-x:auto;", tableOutput(ns("bench"))),
    downloadButton(ns("download"), "Download the feasibility table (CSV, protocol-style)"))
}

oar_server <- function(id, settings) {
  moduleServer(id, function(input, output, session) {
    lib <- load_constraints()
    dvh <- reactiveVal(NULL)
    dvh_error <- reactiveVal(NULL)
    # Gy doses describe one regimen: the one evaluated when they were last edited or confirmed. When the
    # evaluated regimen changes they are not reused until confirmed (review P1.2, 2026-12-16).
    reg_key <- function(r) sprintf("%d x %g Gy", as.integer(r$m), r$d)
    gy_regimen <- reactiveVal(NULL)
    # An observer must not stop the session while the app's settings are still incomplete.
    tag_gy <- function() {
      r <- tryCatch(settings()$regimen, error = function(e) NULL)
      if (!is.null(r)) gy_regimen(reg_key(r))
    }
    observeEvent(lapply(OAR_ORGANS$key, function(k) input[[paste0("g_", k)]]), tag_gy(), ignoreInit = FALSE)
    observeEvent(input$gy_confirm, tag_gy())
    gy_entered <- function() any(vapply(OAR_ORGANS$key, function(k) {
      v <- input[[paste0("g_", k)]]; !is.null(v) && length(v) == 1 && !(is.na(v) && !is.nan(v))
    }, logical(1)))
    gy_stale <- reactive(identical(input$mode, "gy") && gy_entered() && !is.null(gy_regimen()) &&
                           !identical(gy_regimen(), reg_key(settings()$regimen)))
    output$gy_stale <- renderUI({
      if (!gy_stale()) return(NULL)
      div(class = "alert alert-warning",
          sprintf("The Gy doses below were entered for %s; the evaluated regimen is now %s. They are not used until you",
                  gy_regimen(), reg_key(settings()$regimen)),
          "re-enter them or confirm that they describe the new regimen.",
          actionButton(session$ns("gy_confirm"), "They describe the new regimen", class = "btn-sm ms-2"))
    })
    output$policy_note <- renderUI({
      if (isTRUE(input$use_in_search) && !identical(input$mode, "percent"))
        div(class = "alert alert-warning", "Organ limits are not applied to the searches: they are applied only to doses",
            "entered as % of the prescription. Switch to % to apply them, or untick the box.")
    })

    observeEvent(input$dvh_file, {
      f <- input$dvh_file
      res <- tryCatch(read_dvh_upload(f$datapath, f$size), error = function(e) e)
      unlink(f$datapath)  # delete Shiny's temporary upload file at once
      # A refused file leaves nothing of the previous one: curves, structure mapping and the confirmation
      # of how the DVH is used are all cleared, and a new file starts unmapped and unconfirmed.
      ch <- c("(not assessed)" = "", if (!inherits(res, "error")) stats::setNames(names(res), names(res)))
      for (k in OAR_ORGANS$key) updateSelectInput(session, paste0("s_", k), choices = ch, selected = "")
      updateRadioButtons(session, "dvh_intent", selected = character(0))
      updateCheckboxInput(session, "dvh_single", value = FALSE)
      if (inherits(res, "error")) { dvh(NULL); dvh_error(conditionMessage(res)); return() }
      dvh(res); dvh_error(NULL)
    })
    source_plan <- reactive({
      r <- settings()$regimen
      dvh_source_plan(input$dvh_total, input$dvh_fx, input$dvh_single, input$dvh_intent, r$m, r$d)
    })
    output$dvh_msg <- renderUI({
      if (!is.null(dvh_error())) return(div(class = "alert alert-danger", dvh_error()))
      if (!is.null(dvh())) {
        sp <- source_plan()
        tagList(helpText(sprintf("Read %d structure%s: %s. Assign them to organs below.", length(dvh()),
                                 if (length(dvh()) > 1) "s" else "", paste(names(dvh()), collapse = ", "))),
                div(class = if (!sp$ok) "alert alert-warning" else if (identical(sp$mode, "projection")) "alert alert-warning" else "alert alert-info",
                    sp$text))
      }
    })
    output$unit_hint <- renderText(switch(input$mode,
      percent = "Enter each organ's maximum or mean dose as a percentage of the prescription total dose.",
      gy = "Enter each organ's physical maximum or mean dose in Gy, for the evaluated regimen.",
      dvh = "Choose the DVH structure for each organ."))

    ab <- reactive({
      validate(need(is.numeric(input$ab_cord) && is.finite(input$ab_cord) && input$ab_cord > 0, "Enter the cord α/β."),
               need(is.numeric(input$ab_oar) && is.finite(input$ab_oar) && input$ab_oar > 0, "Enter the organ α/β."))
      c(cord = input$ab_cord, oar = input$ab_oar)
    })

    inputs_for <- function(m, d) {
      out <- list()
      for (k in OAR_ORGANS$key) {
        v <- input[[paste0("v_", k)]]
        if (input$mode == "dvh") {
          s <- input[[paste0("s_", k)]]
          if (is.null(dvh()) || is.null(s) || !nzchar(s) || is.null(dvh()[[s]])) next
          # The use of the DVH is settled for the evaluated regimen (source review or explicit projection)
          # before any status is calculated. For another schedule (the published regimens table, which is
          # % mode only) the same explicit projection applies.
          sp <- dvh_source_plan(input$dvh_total, input$dvh_fx, input$dvh_single, input$dvh_intent, m, d)
          validate(need(sp$ok, sp$text))
          x <- dvh()[[s]]
          scale <- sp$scale
          out[[k]] <- list(mode = "dvh", value = data.frame(dose = x$dose * scale, volume = x$volume))
        } else {
          if (input$mode == "gy") v <- input[[paste0("g_", k)]]
          # Blank (NA) is "not assessed"; a genuine 0 is a dose; anything else non-finite is refused
          # with its reason, never dropped as if blank (review P1.2).
          if (is.null(v) || (length(v) == 1 && is.na(v) && !is.nan(v))) next
          lab <- OAR_ORGANS$label[OAR_ORGANS$key == k]
          validate(need(is.numeric(v) && length(v) == 1 && is.finite(v),
                        sprintf("%s: the dose must be a finite number.", lab)))
          validate(need(v >= 0 && v <= if (input$mode == "percent") 200 else 500,
                        sprintf("%s: organ doses must be between 0 and 200%% (or 500 Gy).", lab)))
          if (input$mode == "gy")
            validate(need(!gy_stale(), sprintf("The Gy doses were entered for %s; confirm or re-enter them for %s.",
                                               gy_regimen(), reg_key(settings()$regimen))))
          out[[k]] <- list(mode = input$mode, value = v)
        }
      }
      out
    }

    table_for <- function(r) oar_table(lib, inputs_for(r$m, r$d), r$m, r$d, input$library, ab(),
                                       ab_ranges = list(cord = c(0.87, 2), oar = c(2, 4.5)))
    tab <- reactive(table_for(settings()$regimen))

    pretty <- function(t, m) {
      num <- function(x) ifelse(is.na(x), "", sprintf("%.1f", x))
      mean_m <- t$metric == "Dmean"
      interval <- !is.na(t$planned_lo) & t$planned_lo != t$planned_hi
      lim_phys <- t$limit_physical
      planned_phys <- ifelse(interval, sprintf("%s to %s (%s)", fmt_dose(t$planned_lo, lim_phys), fmt_dose(t$planned_hi, lim_phys),
                                               ifelse(mean_m, "bounds of the DVH mean", "DVH bin")),
                             fmt_dose(t$planned_physical, lim_phys))
      margin <- ifelse(!is.na(t$margin_gy), num(t$margin_gy),
                       ifelse(is.na(t$margin_lo), "", sprintf("%.2f to %.2f", t$margin_lo, t$margin_hi)))
      data.frame(Organ = t$organ, Metric = ifelse(t$metric == "Dmax", "maximum", "mean"),
                 `Source constraint` = ifelse(is.na(t$source), "none verified",
                                              sprintf("%s [%s]", t$source, ifelse(t$rule_level == "per_protocol", "mandatory",
                                                                                 gsub("_", " ", t$rule_level)))),
                 `Source metric and fractionation` = ifelse(is.na(t$source_metric), "",
                                                            sprintf("%s; %s", t$source_metric, t$source_fractionation)),
                 `Compared as` = ifelse(is.na(t$basis), "", t$basis),
                 `α/β (Gy)` = sprintf("%g", t$ab),
                 `Limit, EQD2 (Gy)` = num(t$limit_eqd2),
                 `Limit, physical (Gy)` = ifelse(is.na(t$limit_physical), "",
                                                 sprintf("%s%s %s", t$operator, fmt_dose(t$limit_physical, t$limit_physical),
                                                         ifelse(mean_m, "(source fractionation)", "(converted to this regimen)"))),
                 `Planned, physical (Gy)` = planned_phys,
                 `Planned, EQD2 (Gy)` = ifelse(mean_m & !is.na(t$planned_eqd2), paste(num(t$planned_eqd2), "(illustration)"), num(t$planned_eqd2)),
                 `Margin (Gy, in the compared quantity)` = margin,
                 Status = t$status,
                 `HYHOPE numerical band (if metrics match)` = ifelse(is.na(t$protocol_band), "", t$protocol_band),
                 `Over the α/β range` = t$flip, Notes = t$flags,
                 check.names = FALSE)
    }
    coverage <- reactive({
      t <- tab()
      oar_coverage(lib, stats::setNames(as.list(ifelse(t$entered, 1, NA)), OAR_ORGANS$key), input$library)
    })
    output$context <- renderUI({
      r <- settings()$regimen
      div(class = "alert alert-light", style = "padding:0.5rem 0.75rem;",
          sprintf("Evaluated regimen: %d × %g Gy (%g Gy) in %g days. Constraint source: %s. %s α/β: %g Gy (cord, brainstem), %g Gy (other organs), %s.",
                  r$m, r$d, r$m * r$d, r$T, OAR_LIBRARY_META[[input$library]]$version,
                  OAR_LIBRARY_META[[input$library]]$scope, ab()[["cord"]], ab()[["oar"]],
                  if (isTRUE(all.equal(unname(ab()), c(2, 3)))) "the HYPNO assumptions" else
                    "set on this page (HYPNO used 2 and 3 Gy)"))
    })
    output$table <- renderTable(pretty(tab(), settings()$regimen$m), striped = TRUE, bordered = TRUE)
    output$binding <- renderUI({
      t <- tab()
      cov <- helpText(oar_coverage_text(coverage()))
      unver <- t$organ[t$entered & is.na(t$source)]
      unver_txt <- if (length(unver)) helpText(sprintf("Not assessed: %s %s no verified constraint in this library.",
                                                       paste(unver, collapse = ", "), if (length(unver) > 1) "have" else "has"))
      if (!any(t$entered & !is.na(t$source))) {
        return(tagList(helpText(if (any(t$entered)) "No entered organ has a verified constraint in this library, so nothing is assessed." else
          "No organ dose is entered, so nothing is assessed."), unver_txt, cov))
      }
      counts <- helpText(oar_count_text(t, coverage()))
      if (!any(t$binds_first))
        return(tagList(helpText("No single organ can be named as binding first: a DVH-based margin is an interval that",
                                "overlaps another organ's margin."), counts, unver_txt, cov))
      b <- t[t$binds_first, ]
      lim <- if (b$metric == "Dmean") b$limit_physical else b$limit_eqd2
      what <- if (b$metric == "Dmean") "physical mean" else sprintf("EQD2 under α/β %g Gy", b$ab)
      txt <- if (b$margin_lo == b$margin_hi)
        sprintf("Binds first: %s, with a margin of %.1f Gy (%s, %.0f%% of its limit).", b$organ, b$margin_lo, what,
                100 * b$margin_lo / lim) else
        sprintf("Binds first: %s, with a margin between %.2f and %.2f Gy (%s; DVH resolution).", b$organ,
                b$margin_lo, b$margin_hi, what)
      tagList(helpText(txt), counts, unver_txt, cov)
    })
    output$bench <- renderTable({
      validate(need(input$mode == "percent", "Enter organ doses as % of the prescription to compare regimens."))
      bm <- benchmark_regimens()
      rows <- lapply(seq_len(nrow(bm)), function(i) {
        t <- table_for(list(m = bm$m[i], d = bm$d[i], T = bm$T[i]))
        t <- t[t$entered & !is.na(t$source), ]
        if (nrow(t) == 0) return(NULL)
        mean_m <- t$metric == "Dmean"
        data.frame(Regimen = bm$name[i], Organ = t$organ,
                   `Compared as` = ifelse(mean_m, "physical mean", "EQD2"),
                   `Planned (Gy)` = sprintf("%.1f", ifelse(mean_m, t$planned_physical, t$planned_eqd2)),
                   `Limit (Gy)` = sprintf("%s%.1f", t$operator, ifelse(mean_m, t$limit_physical, t$limit_eqd2)),
                   Status = t$status,
                   `Over the α/β range / note` = ifelse(mean_m, "physical source limit; changed fractionation not validated", t$flip),
                   check.names = FALSE)
      })
      do.call(rbind, rows)
    }, striped = TRUE, bordered = TRUE)

    output$download <- downloadHandler(
      filename = function() sprintf("oar_feasibility_v%s_%s.csv", APP_VERSION, format(Sys.Date())),
      content = function(file) {
        r <- settings()$regimen
        t <- tab()
        hdr <- c(sprintf("# HNSCC BED calculator %s, organ-at-risk feasibility. Regimen %d x %g Gy in %g days.",
                         APP_VERSION, r$m, r$d, r$T),
                 sprintf("# Library %s; alpha/beta cord %g Gy, other %g Gy. Organ rules %s. Maxima are compared as EQD2; mean-dose limits as physical means (EQD2 for illustration only). Status is not a statement of safety.",
                         OAR_LIBRARY_META[[input$library]]$version, ab()[["cord"]], ab()[["oar"]], OAR_VERSION),
                 paste("#", oar_coverage_text(coverage())),
                 paste("#", oar_count_text(t, coverage())),
                 sprintf("# Organ doses entered as: %s.", c(percent = "% of the prescription", gy = "Gy in the evaluated regimen", dvh = "a dose-volume histogram")[[input$mode]]),
                 if (identical(input$mode, "dvh")) {
                   sp <- source_plan()
                   c(sprintf("# DVH use: %s", if (sp$ok) sp$text else "not settled"),
                     sprintf("# Source plan %g Gy in %g fractions; evaluated %g Gy in %d fractions; dose scale %s; projection: %s.",
                             input$dvh_total, input$dvh_fx, r$m * r$d, as.integer(r$m),
                             if (sp$ok) sprintf("%.6f", sp$scale) else "not available",
                             if (sp$ok) c(source = "no", projection = "YES")[[sp$mode]] else "not available"))
                 },
                 sprintf("# Constraint library SHA-256 %s. Column source_n is the constraint's own number of fractions, not the plan's.", attr(lib, "sha256")),
                 "# Uploaded DVH content is not included in this file.")
        writeLines(hdr, file)
        suppressWarnings(utils::write.table(t, file, sep = ",", row.names = FALSE, append = TRUE))
      })

    reactive(list(
      table = tab(), library = input$library, ab = ab(), coverage = coverage(),
      dvh_use = if (identical(input$mode, "dvh") && !is.null(dvh())) source_plan() else NULL,
      percents = if (input$mode == "percent") {
        p <- lapply(stats::setNames(OAR_ORGANS$key, OAR_ORGANS$key), function(k) input[[paste0("v_", k)]])
        p[vapply(p, function(v) is.numeric(v) && length(v) == 1 && is.finite(v), logical(1))]
      } else NULL,
      search_check = isTRUE(input$use_in_search) && identical(input$mode, "percent")))
  })
}
