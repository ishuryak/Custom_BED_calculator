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
        numericInput(ns("dvh_total"), "Source plan: prescription total dose (Gy, whole course; not cGy)", NA, 1, 200, 0.5),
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
      helpText("Assign each structure to at most one organ, and only where its definition matches the constraint's own structure,",
               "shown in the table as the source structure. HYHOPE's gland limits are for the contralateral gland (the actual side,",
               "not the less irradiated one), its oral cavity excludes the planning target volume, and the cord and brainstem are",
               "separate from their 5 mm planning volumes. The protocol does not define its maximum as a point or a small volume."),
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
    uiOutput(ns("download_ui")))
}

oar_server <- function(id, settings) {
  moduleServer(id, function(input, output, session) {
    lib <- load_constraints()
    dvh <- reactiveVal(NULL)
    dvh_error <- reactiveVal(NULL)
    # Gy doses describe one regimen: the one evaluated when each was last edited or confirmed. When the
    # evaluated regimen changes they are not reused until confirmed (review P1.2, 2026-12-16). The
    # regimen is recorded PER ORGAN (audit of 2026-12-24, item 3.3): one shared tag meant that editing
    # the cord value after a regimen change marked the old mandible value as current too.
    reg_key <- function(r) sprintf("%d x %g Gy", as.integer(r$m), r$d)
    gy_tag <- reactiveValues()
    gy_value <- function(k) input[[paste0("g_", k)]]
    gy_has <- function(k) { v <- gy_value(k); !is.null(v) && length(v) == 1 && !(is.na(v) && !is.nan(v)) }
    # An observer must not stop the session while the app's settings are still incomplete.
    current_key <- function() { r <- tryCatch(settings()$regimen, error = function(e) NULL); if (is.null(r)) NULL else reg_key(r) }
    lapply(OAR_ORGANS$key, function(k) observeEvent(gy_value(k), {
      gy_tag[[k]] <- if (gy_has(k)) current_key() else NULL       # only the edited organ is retagged; a cleared one loses its tag
    }, ignoreNULL = FALSE))   # not ignoreInit: a value already present when the session starts is tagged too
    observeEvent(input$gy_confirm, for (k in OAR_ORGANS$key) if (gy_has(k)) gy_tag[[k]] <- current_key())
    gy_stale_organs <- reactive({
      if (!identical(input$mode, "gy")) return(character())
      now <- reg_key(settings()$regimen)
      Filter(function(k) gy_has(k) && !is.null(gy_tag[[k]]) && !identical(gy_tag[[k]], now), OAR_ORGANS$key)
    })
    gy_stale <- reactive(length(gy_stale_organs()) > 0)
    gy_stale_text <- function() {
      k <- gy_stale_organs()
      sprintf("%s (entered for %s)", OAR_ORGANS$label[match(k, OAR_ORGANS$key)], vapply(k, function(x) gy_tag[[x]], ""))
    }
    output$gy_stale <- renderUI({
      if (!gy_stale()) return(NULL)
      div(class = "alert alert-warning",
          sprintf("These Gy doses were entered for another regimen: %s. The evaluated regimen is now %s. No Gy dose is used until you",
                  paste(gy_stale_text(), collapse = "; "), reg_key(settings()$regimen)),
          "re-enter each of them or confirm that they all describe the new regimen.",
          actionButton(session$ns("gy_confirm"), "They all describe the new regimen", class = "btn-sm ms-2"))
    })
    output$policy_note <- renderUI({
      if (isTRUE(input$use_in_search) && !identical(input$mode, "percent"))
        div(class = "alert alert-warning", "Organ limits are not applied to the searches: they are applied only to doses",
            "entered as % of the prescription. Switch to % to apply them, or untick the box.")
    })

    # Every upload event, valid or not, starts a new generation and discards the server-side approval
    # FIRST (audit of 2026-12-24, item 3.2). The browser fields are cleared as well, but the gate is the
    # generation held here: until the current file, source plan, use, structure assignments, library and
    # evaluated regimen are confirmed together, no organ status, count or download is produced, whatever
    # values the browser still holds from the previous file.
    dvh_gen <- reactiveVal(0L)
    dvh_confirmed <- reactiveVal(NULL)
    observeEvent(input$dvh_file, {
      dvh(NULL); dvh_error(NULL); dvh_confirmed(NULL); dvh_gen(dvh_gen() + 1L)
      f <- input$dvh_file
      res <- tryCatch(read_dvh_upload(f$datapath, f$size), error = function(e) e)
      unlink(f$datapath)  # delete Shiny's temporary upload file at once
      # A refused file leaves nothing of the previous one: curves, structure mapping, the source plan and
      # the confirmation of how the DVH is used are all cleared, and a new file starts unmapped and unconfirmed.
      ch <- c("(not assessed)" = "", if (!inherits(res, "error")) stats::setNames(names(res), names(res)))
      for (k in OAR_ORGANS$key) updateSelectInput(session, paste0("s_", k), choices = ch, selected = "")
      updateRadioButtons(session, "dvh_intent", selected = character(0))
      updateCheckboxInput(session, "dvh_single", value = FALSE)
      updateNumericInput(session, "dvh_total", value = NA)
      updateNumericInput(session, "dvh_fx", value = NA)
      if (inherits(res, "error")) { dvh_error(conditionMessage(res)); return() }
      dvh(res)
    })
    source_plan <- reactive({
      r <- settings()$regimen
      dvh_source_plan(input$dvh_total, input$dvh_fx, input$dvh_single, input$dvh_intent, r$m, r$d)
    })
    dvh_mapping <- function() {
      m <- vapply(OAR_ORGANS$key, function(k) { x <- input[[paste0("s_", k)]]; if (is.null(x) || length(x) != 1) "" else x }, "")
      m[nzchar(m)]
    }
    # What the confirmation covers. Anything in it that changes afterwards needs a new confirmation.
    dvh_key <- function() {
      r <- settings()$regimen; mp <- dvh_mapping()
      paste(dvh_gen(), format(input$dvh_total, digits = 15), format(input$dvh_fx, digits = 15), isTRUE(input$dvh_single),
            if (is.null(input$dvh_intent)) "" else input$dvh_intent, input$library, r$m, format(r$d, digits = 15),
            paste(names(mp), mp, sep = "=", collapse = ";"), sep = "|")
    }
    # One decision for the table, the counts, the Check page and the download.
    # list(ok, any, confirmable, text): any = a structure is assigned; ok = statuses may be computed.
    dvh_state <- reactive({
      no <- function(text, confirmable = FALSE, any = TRUE) list(ok = FALSE, any = any, confirmable = confirmable, text = text)
      if (is.null(dvh())) return(no("No DVH file is loaded.", any = FALSE))
      mp <- dvh_mapping()
      if (!length(mp)) return(no("Assign a structure to at least one organ.", any = FALSE))
      if (!all(mp %in% names(dvh()))) return(no("A structure assigned below is not in the loaded file. Assign the structures again."))
      dup <- unique(mp[duplicated(mp)])
      if (length(dup))
        return(no(sprintf(paste("Structure '%s' is assigned to more than one organ (%s). One curve cannot stand for several organs:",
                                "assign each structure to one organ only. No organ status is given until then."), dup[1],
                          paste(OAR_ORGANS$label[match(names(mp)[mp == dup[1]], OAR_ORGANS$key)], collapse = ", "))))
      sp <- source_plan()
      if (!sp$ok) return(no(sp$text))
      if (!identical(dvh_confirmed(), dvh_key()))
        return(no(paste("Not confirmed for the current file, source plan, use, structure assignments, constraint source and evaluated",
                        "regimen. Check them, then confirm. No organ status is given until then."), confirmable = TRUE))
      list(ok = TRUE, any = TRUE, confirmable = FALSE, text = sp$text, plan = sp)
    })
    observeEvent(input$dvh_confirm, {
      st <- dvh_state()
      if (isTRUE(st$confirmable)) dvh_confirmed(dvh_key())
    })
    output$dvh_msg <- renderUI({
      if (!is.null(dvh_error())) return(div(class = "alert alert-danger", dvh_error()))
      if (!is.null(dvh())) {
        st <- dvh_state()
        tagList(helpText(sprintf("Read %d structure%s: %s. Assign them to organs below.", length(dvh()),
                                 if (length(dvh()) > 1) "s" else "", paste(names(dvh()), collapse = ", "))),
                div(class = if (!st$ok || identical(st$plan$mode, "projection")) "alert alert-warning" else "alert alert-info",
                    st$text,
                    if (isTRUE(st$confirmable))
                      actionButton(session$ns("dvh_confirm"), paste("Confirm: this file, this source plan and use, and that each assigned",
                                                                   "structure matches its organ's source definition"), class = "btn-sm ms-2")))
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
          if (is.null(dvh()) || is.null(s) || !nzchar(s)) next
          # The use of the DVH is settled and confirmed for the evaluated regimen (source review or explicit
          # projection) before any status is calculated. The DVH describes that regimen only: another
          # schedule (the published regimens table) is offered in % mode only.
          st <- dvh_state()
          validate(need(st$ok, st$text))
          r0 <- settings()$regimen
          validate(need(isTRUE(all.equal(c(m, d), c(r0$m, r0$d))), "A DVH is assessed for the evaluated regimen only."))
          sp <- st$plan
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
            validate(need(!gy_stale(), sprintf("Gy doses entered for another regimen: %s. Confirm or re-enter them for %s.",
                                               paste(gy_stale_text(), collapse = "; "), reg_key(settings()$regimen))))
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
                 `Source structure` = ifelse(is.na(t$source_structure), "", t$source_structure),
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

    # The file exists only for a current, valid set of inputs: the button is withheld otherwise, and the
    # handler checks again, so a hidden or stale button cannot produce a file (audit item 3.2).
    download_ready <- reactive({
      t <- tryCatch(tab(), error = function(e) NULL)
      !is.null(t) && (!identical(input$mode, "dvh") || isTRUE(dvh_state()$ok))
    })
    output$download_ui <- renderUI({
      if (download_ready()) downloadButton(session$ns("download"), "Download the feasibility table (CSV, protocol-style)")
      else helpText(if (identical(input$mode, "dvh"))
        "The feasibility table can be downloaded once a DVH is loaded, at least one structure is assigned and its use is confirmed."
        else "The feasibility table can be downloaded once the organ inputs above are valid and current.")
    })
    output$download <- downloadHandler(
      filename = function() sprintf("oar_feasibility_v%s_%s.csv", APP_VERSION, format(Sys.Date())),
      content = function(file) {
        validate(need(download_ready(), "The organ inputs are not valid and current, so no file is written."))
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
                   c(sprintf("# DVH use, confirmed on the page for these inputs (%d structure%s assigned): %s", length(dvh_mapping()),
                             if (length(dvh_mapping()) == 1) "" else "s", if (sp$ok) sp$text else "not settled"),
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
      dvh_use = if (identical(input$mode, "dvh") && !is.null(dvh())) { st <- dvh_state(); if (st$ok) st$plan else list(ok = FALSE, text = st$text) } else NULL,
      percents = if (input$mode == "percent") {
        p <- lapply(stats::setNames(OAR_ORGANS$key, OAR_ORGANS$key), function(k) input[[paste0("v_", k)]])
        p[vapply(p, function(v) is.numeric(v) && length(v) == 1 && is.finite(v), logical(1))]
      } else NULL,
      search_check = isTRUE(input$use_in_search) && identical(input$mode, "percent")))
  })
}
