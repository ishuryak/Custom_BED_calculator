library(shiny)
library(bslib)
library(ggplot2)
library(DT)

source("R/bed_models.R", local = TRUE)
source("R/schedule.R", local = TRUE)
source("R/uncertainty.R", local = TRUE)
source("R/oar.R", local = TRUE)
source("R/export.R", local = TRUE)
source("R/mod_oar.R", local = TRUE)
source("R/mod_uncertainty.R", local = TRUE)
source("R/v4_home.R", local = TRUE)
source("R/v4_export.R", local = TRUE)
source("R/methods_page.R", local = TRUE)
# Identity of the code as loaded, so an export made after the files on disk
# have changed says so (code$changed_since_load).
CODE_AT_LOAD <- code_identity()

# link to deployed code
deployed_revision_text <- function(path = "deployed_revision.txt") {
  rev <- if (file.exists(path)) trimws(readLines(path, n = 1, warn = FALSE)) else character()
  if (length(rev) != 1 || !grepl("^[0-9a-f]{40}$", rev))
    return("Local copy (not deployed).")
  sprintf("Deployed revision [%s](https://github.com/ishuryak/Custom_BED_calculator/tree/%s) (source code).",
          substr(rev, 1, 7), rev)
}

num <- function(id, label, value, min, max, step) {
  numericInput(id, label, value = value, min = min, max = max, step = step)
}

# Allowed range and readable name of every numeric input, and whether it must
# be a whole number. Checked on the server, because numericInput min/max do
# not stop typed values.
LIMITS <- list(
  m = list("Number of fractions", 1, 100, TRUE),
  d = list("Dose per fraction", 0.1, 30, FALSE),
  T = list("Overall treatment time", 1, 150, FALSE),
  ref_m = list("Comparison number of fractions", 2, 100, TRUE),
  ref_d = list("Comparison dose per fraction", 0.1, 30, FALSE),
  ref_T = list("Comparison overall time", 1, 150, FALSE),
  anchor_m = list("Anchor number of fractions", 2, 100, TRUE),
  anchor_d = list("Anchor dose per fraction", 0.1, 30, FALSE),
  alpha = list("Tumor α", 0.01, 2, FALSE),
  ab = list("Tumor α/β", 0.5, 100, FALSE),
  lambda_di = list("DI repopulation rate", 0, 2, FALSE),
  lambda_dd = list("DD maximum repopulation rate", 0, 5, FALSE),
  Tk = list("DI repopulation onset", 0, 100, FALSE),
  g = list("Background tumor growth rate", 0, 0.1, FALSE),
  ab_e = list("Mucosa α/β", 0.5, 100, FALSE),
  alpha_e = list("Mucosa α", 0.01, 2, FALSE),
  Tp_e = list("Mucosal doubling time", 0.1, 50, FALSE),
  Tk_e = list("Mucosal repopulation onset", 0, 100, FALSE),
  ab_l = list("Late-tissue α/β", 0.5, 20, FALSE),
  tol_early = list("Allowed early BED above the comparison", 0, 30, FALSE),
  tol_late = list("Allowed late BED above the comparison", 0, 30, FALSE),
  min_gain = list("Minimum tumor BED change", -20, 30, FALSE),
  min_days = list("Minimum days saved", 1, 140, TRUE),
  d_max = list("Highest dose per fraction searched", 2, 30, FALSE),
  agree_margin = list("Own threshold for the both-model screen", -20, 30, FALSE),
  alpha_dd = list("DD α (fitted)", 0.001, 2, FALSE),
  c_over_alpha_dd = list("DD onset constant C/α (fitted)", 0.01, 1e5, FALSE),
  g_dd = list("DD background growth (fitted)", 0, 0.1, FALSE),
  cmp1_m = list("Regimen A fractions", 1, 100, TRUE), cmp1_d = list("Regimen A dose per fraction", 0.1, 30, FALSE),
  cmp2_m = list("Regimen B fractions", 1, 100, TRUE), cmp2_d = list("Regimen B dose per fraction", 0.1, 30, FALSE),
  cmp3_m = list("Regimen C fractions", 1, 100, TRUE), cmp3_d = list("Regimen C dose per fraction", 0.1, 30, FALSE),
  agree_days = list("Minimum days saved (agreement)", 1, 140, TRUE))

# Point values of the trial refit (fit/export_draws.py): medians of the identified DI
# quantities, and the calibrated-DD rate median (DD is calibrated to DI at the anchor, as
# in the default DD mode). From version 4.5.0 this "trial-fit point scenario" is the
# startup profile; it is not part of the sensitivity set. When the file cannot be read
# the app starts on scenario D18 and says why (review 4.1, 2026-11-09).
REFIT_PROFILE <- refit_profile()
STARTUP <- startup_profile(REFIT_PROFILE)
# Research mode for early toxicity (version 4.6): the trial-count fit, loaded and hash-checked once.
EARLY_FIT <- load_early_fit()
EARLY_MODEL_CHOICES <- c("Fowler 2003 (default)" = "fowler", "Trial-count fit (research)" = "fitted")
REFIT_OK <- isTRUE(REFIT_PROFILE$ok)
PRESET_LABELS <- c(
  if (REFIT_OK) c("Trial-fit point scenario (default): medians of the Bayesian refit to randomized trials" = "refit"),
  "Scenario D18: α 0.35/Gy, doubling time 3 d, onset day 28, g 0 (chosen by the developer, not fitted)" = "d18",
  "Version 1 values (partial: sets α, α/β, both rates and onset)" = "calculator",
  "Withers et al. 1988 rule: 0.6 Gy/day in 2-Gy fractions after 4 weeks (partial: α 0.2 chosen, follows α/β)" = "withers",
  "Hartley et al. 2011: α 0.3/Gy, doubling time 3 d, onset day 22 elapsed (partial)" = "hartley",
  "HYHOPE protocol: α 0.35/Gy, doubling time 3 d, onset day 21 (partial)" = "hyhope",
  "Custom (edited values)" = "custom")
# Short names of the active tumor profile, for banners and the main page.
PROFILE_NAMES <- c(refit = "trial-fit point scenario", d18 = "scenario D18", calculator = "version 1 values",
                   withers = "Withers 1988 rule", hartley = "Hartley 2011", hyhope = "HYHOPE protocol",
                   custom = "custom values")
# The refit explainer (docs/refit_explainer, built into www/ and served at the site root).
REFIT_EXPLAINER_HTML <- "refit_explainer.html"
REFIT_EXPLAINER_DOCX <- "refit_explainer.docx"
# The short clinician texts on how the tumor and early models were fitted (review 3, 2026-11-09)
# are sections of the page "How the models were fitted (Bayesian)" from version 4.6.1
# (R/methods_page.R); the links on the main page, Uncertainty and Settings open it there.
MODEL_METHODS <- load_model_methods()
how_fitted_link <- function(id) actionLink(id, "How was the tumor model fitted?", class = "v4-how-fitted")
# The values a complete profile sets (all six tumor fields).
profile_values <- function(name) switch(name, refit = REFIT_PROFILE$values, d18 = d18_profile(), NULL)
# Values of the directly entered ("fitted") DD mode: the refit's DD point values, or, if
# they cannot be read, the D18 rate with a neutral onset constant (the mode is then hidden).
DD_DIRECT <- if (REFIT_OK) REFIT_PROFILE$dd_values else
  list(alpha_dd = 0.35, lambda_dd = 0.4, c_over_alpha_dd = 50, g_dd = 0)

WEEKDAYS_IN <- c("Monday" = 1, "Tuesday" = 2, "Wednesday" = 3, "Thursday" = 4, "Friday" = 5, "Saturday" = 6)

# Short names for the sensitivity table.
PRESET_SHORT <- c(calculator = "Version 1 defaults", withers = "Withers 1988 (rule)",
                  hartley = "Hartley 2011", hyhope = "HYHOPE protocol", d18 = "Scenario D18")

COMPARATOR_LABELS <- c(
  "Enter below (default 35 × 2 Gy)" = "custom",
  "HYPNO test arm: 55 Gy in 20 fractions (26 days)" = "hypno_test",
  "HYPNO control arm: 66 Gy in 33 fractions, 6 fractions/week (38 days)" = "hypno_control")

# Startup values: toxicity values from default_params(), tumor values from the startup profile.
DEF <- modifyList(default_params(), STARTUP$values)
# A difference smaller than this is reported as "about the same" in words
# (plan workstream C, item 7); tables keep full values.
VERDICT_TOL <- 0.5
# Benchmark fraction-size flag, derived from the constant (not typed).
PRECEDENT_HEADER <- sprintf("Above benchmark fraction sizes (> %g Gy)", PRECEDENT_MAX_D)

# Download file name: version, analysis, scenario ID and date.
export_filename <- function(analysis, id, date = Sys.Date()) {
  sprintf("bed_v%s_%s_%s_%s.zip", APP_VERSION, analysis, id, format(date))
}

# Explanation of an empty search, shared by the candidate and agreement tabs.
reason_text <- function(reason, criterion = "either") {
  if (is.null(reason)) return(NULL)
  txt <- switch(reason,
    dd_unavailable = c("The DD model is unavailable with these parameters, so DD-based criteria and rankings",
                       "(including 'smaller of \u0394DI and \u0394DD' and the two-model agreement) cannot be used."),
    negative_reference_di = , negative_reference_dd = , negative_reference_both =
      c("The comparison regimen's tumor BED is not positive under the",
        switch(reason, negative_reference_di = "DI model", negative_reference_dd = "DD model",
               negative_reference_both = "DI and DD models"),
        "with these parameters, so that model cannot credit any regimen. Check the repopulation settings."),
    negative_reference_early = , negative_reference_late =
      c("The comparison regimen's toxicity BED is not positive, so a limit relative to it is not meaningful.",
        "Check the toxicity parameters or choose an absolute limit."),
    invalid_early_cap = c("The fixed early-toxicity limit is not a positive, finite value with these parameters,",
                          "so no early limit exists. Check the early-toxicity parameters or choose another early limit."),
    empty_dose_range = "No dose per fraction lies between the comparison dose per fraction and the highest dose searched.",
    fowler_params_changed = c("The Fowler tolerance zone applies only with Fowler's acute parameters",
                              "(the defaults: \u03b1/\u03b2 10 Gy, \u03b1 0.35/Gy, doubling time 2.5 d, onset day 7 elapsed).",
                              "Restore them or use another early limit."),
    no_shorter_regimen = "No number of fractions in the searched range saves the minimum number of days.",
    no_rankable_row = c("Some regimens meet every limit, but none can be ranked as chosen: the ranking needs a",
                        "tumor model whose difference is not evaluable for them (a tumor BED is not positive, or DD",
                        "is unavailable). They are listed in the ZIP download (all_qualifying.csv, rank_eligible",
                        "FALSE). Rank by the larger change or by the other model, or check the repopulation settings."),
    paste("No search was possible:", reason))
  paste(txt, collapse = " ")
}

# Short list of what the model leaves out, shown beside the main results.
# Defined at top level because the UI uses it.
caveat_strip <- function(id) {
  div(id = id, class = "bed-caveat alert alert-light", style = "padding: 0.5rem 0.75rem;",
      tags$strong("Model limits: "),
      "Chemotherapy effects, HPV status, stage, tumor volume and hypoxia are not modeled; the tumor parameters come",
      "mostly from pre-HPV-era trials without chemotherapy. Overall duration is included, but individual gap timing",
      "is not modeled separately. Organ-at-risk doses count only where entered on the Organs at risk page.",
      "Parameter uncertainty is shown on the Uncertainty page. Default tumor parameters are exploratory.",
      "See Model and sources.")
}

# Five-line orientation card (plan workstream C, item 12).
how_to_read <- function() {
  div(class = "alert alert-info", style = "padding: 0.6rem 0.9rem;",
      tags$strong("How to read this. "),
      tags$ol(style = "margin-bottom:0;",
        tags$li("Every difference (Δ) is the evaluated regimen minus the comparison regimen named in the banner above."),
        tags$li("Tumor BED is shown under two repopulation models, DI and DD; they can disagree, and neither is averaged."),
        tags$li("Toxicity limits are model quantities (acute and late BED, organ EQD2), with their values shown next to them."),
        tags$li("'Within' and 'exceeds' refer to the stated limit under the stated parameters, never to safety."),
        tags$li("Outputs generate hypotheses for a trial; they are not treatment recommendations.")))
}

# Title of a menu page, with a link back to the main page.
page_head <- function(title, slug, intro = NULL) {
  div(class = "v4-page-head",
      actionLink(paste0("back_", slug), "← Back to suggested regimens", class = "v4-back"),
      h3(title),
      if (!is.null(intro)) p(class = "text-muted", intro))
}

# Inputs of the regimen being checked and its comparison (Report card page).
V3_REGIMEN_PANELS <- list(
      accordion_panel("Regimen to evaluate",
        num("m", "Number of fractions", 18, 1, 100, 1),
        num("d", "Dose per fraction (Gy)", 2.9, 0.1, 30, 0.05),
        helpText("Default: 18 × 2.9 Gy (52.2 Gy), an example schedule chosen by the developer. It is not a published or",
                 "trial-tested regimen and not a recommendation. HYPNO's tested 55 Gy in 20 fractions is a benchmark under All BED values below."),
        radioButtons("fx_week", "Fractions per week", c("5 (Mon-Fri)" = 5, "6 (Mon-Sat)" = 6), inline = TRUE),
        selectInput("start_day", "First treatment day", WEEKDAYS_IN, selected = 1),
        textInput("skip_days", "Days without treatment (holidays, gaps): calendar day numbers, day 1 = first treatment", ""),
        helpText("Skipped days apply to the evaluated regimen only. Both searches build candidate schedules on the",
                 "regular calendar (fractions per week and first day), without skipped days."),
        checkboxInput("auto_T", "Compute overall time from this calendar", TRUE),
        conditionalPanel("!input.auto_T",
          num("T", "Overall treatment time (days)", 24, 1, 150, 1)),
        uiOutput("T_shown")),
      accordion_panel("Comparison and tumor threshold",
        selectInput("comparator", "Compare with (used by every page except the main list)", COMPARATOR_LABELS),
        conditionalPanel("input.comparator == 'custom'",
          num("ref_m", "Number of fractions", 35, 2, 100, 1),
          num("ref_d", "Dose per fraction (Gy)", 2, 0.1, 30, 0.05),
          radioButtons("ref_fx_week", "Fractions per week", c("5" = 5, "6" = 6), inline = TRUE),
          checkboxInput("ref_auto_T", "Compute overall time (starting Monday)", TRUE),
          conditionalPanel("!input.ref_auto_T",
            num("ref_T", "Overall treatment time (days)", 47, 1, 150, 1))),
        uiOutput("ref_T_shown"),
        num("min_gain", "Tumor threshold: minimum tumor BED change from the comparison (Gy; negative = allowed loss)", 1, -20, 30, 0.5),
        helpText("One comparison and one threshold for every page except the main list, which always uses 35 × 2 Gy. The both-model screen can override them explicitly;",
                 "an override is highlighted. The HYPNO, Fowler and Fenwick toxicity limits are fixed values.",
                 "The comparison does not change the DD model, which is calibrated at the anchor (or fitted).")))

# Model parameters (Model settings page).
V3_SETTINGS_PANELS <- list(
      accordion_panel("Tumor (DI and DD models)",
        selectInput("preset", "Parameter preset", PRESET_LABELS, selected = STARTUP$name),
        uiOutput("preset_note"),
        num("alpha", "α, tumor cell killing (1/Gy)", DEF$alpha, 0.01, 2, 0.01),
        num("ab", "α/β, tumor (Gy)", DEF$ab, 0.5, 100, 1),
        num("lambda_di", "Repopulation rate, DI model (1/day)", DEF$lambda_di, 0, 2, 0.001),
        num("lambda_dd", "Maximum repopulation rate, DD model (1/day)", DEF$lambda_dd, 0, 5, 0.01),
        num("Tk", "Onset of accelerated repopulation, DI model (days)", DEF$Tk, 0, 100, 1),
        num("g", "Background tumor growth rate g (1/day, 0 = off)", DEF$g, 0, 0.1, 0.001),
        radioButtons("dd_mode", "DD model",
                     c("Calibrated to DI at the anchor (versions 1-2; default)" = "calibrated",
                       if (REFIT_OK) c("Refit point values, entered directly (no calibration)" = "fitted"))),
        conditionalPanel("input.dd_mode == 'fitted'",
          num("alpha_dd", "DD α (1/Gy)", DD_DIRECT$alpha_dd, 0.001, 2, 0.001),
          num("c_over_alpha_dd", "DD onset constant C/α (Gy)", DD_DIRECT$c_over_alpha_dd, 0.01, 1e5, 1),
          num("g_dd", "DD background growth (1/day)", DD_DIRECT$g_dd, 0, 0.1, 0.001),
          helpText("This mode uses its own α, onset constant and growth, and the maximum rate above; no calibration.",
                   "The values shown are the refit's: its DD rate median with the onset constant that makes DD equal DI",
                   "at 35 × 2 Gy in 47 days under the refit's DI medians. Changing the DI values does not change them.")),
        uiOutput("tumor_note")),
      accordion_panel("DD calibration anchor",
        num("anchor_m", "Anchor number of fractions", 35, 2, 100, 1),
        num("anchor_d", "Anchor dose per fraction (Gy)", 2, 0.1, 30, 0.05),
        uiOutput("anchor_note")),
      accordion_panel("Early toxicity (acute mucosa)",
        conditionalPanel("input.early_model == 'fitted'", uiOutput("early_fit_values")),
        conditionalPanel("input.early_model != 'fitted'",
          helpText("Fowler 2003 model (the default). These values are used only while Fowler 2003 is selected on the main page."),
          num("ab_e", "α/β, mucosa (Gy)", 10, 0.5, 100, 1),
          num("alpha_e", "α, mucosa (1/Gy)", 0.35, 0.01, 2, 0.01),
          num("Tp_e", "Mucosal doubling time during repopulation (days)", 2.5, 0.1, 50, 0.1),
          num("Tk_e", "Onset of mucosal repopulation (days, elapsed)", 7, 0, 100, 1),
          uiOutput("lambda_e_shown")),
        checkboxInput("chemo", "Concurrent chemotherapy: lower the Fowler zone only (no BED changes)", FALSE),
        helpText("This box has one effect: it lowers the Fowler acute zone by 3-5 Gy₁₀ where that zone is shown or used",
                 "as the early limit. It changes nothing under the default (HYPNO) early limit. No BED includes a",
                 "chemotherapy effect."),
        uiOutput("cisplatin_context")),
      accordion_panel("Late toxicity",
        num("ab_l", "α/β, late-responding tissue (Gy)", 3, 0.5, 20, 0.5),
        helpText("A coarse screen at the prescription dose: late BED = n d (1 + d/(α/β)), no repopulation.",
                 "Organ doses are assessed on the Organs at risk page.")))

# The pages opened from the menu (version 4.5.0, review 5 of 2026-11-09): six destinations
# including the main page. The regimen pages of version 3 (Report card, Results, Compare) are
# one page, and the both-model screen and the sensitivity table are sections of the advanced
# search. Every input and output keeps its id. The page value is its title.
V45_PAGES <- list(
    nav_panel("Check a regimen",
      page_head("Check a regimen", "report", paste("Checks one regimen against a comparison regimen. Set both on the left;",
                "the full BED values and up to three more regimens are in the sections below. Uncertainty, Organs at",
                "risk and the advanced search use the same two regimens.")),
      layout_columns(col_widths = breakpoints(sm = 12, lg = c(4, 8)),
        do.call(accordion, c(V3_REGIMEN_PANELS, list(id = "regimen_inputs", open = TRUE))),
        div(how_to_read(),
            uiOutput("dd_warning0"),
            div(style = "overflow-x:auto;", tableOutput("report")),
            uiOutput("report_notes"),
            caveat_strip("caveat-report"))),
      accordion(id = "check_more", open = "results", multiple = TRUE,
        accordion_panel("All BED values and published regimens", value = "results",
      uiOutput("dd_warning"),
      uiOutput("neg_warning"),
      helpText("Tumor BED is shown under two repopulation models: dose-independent (DI),",
               "with a fixed onset and rate, and dose-dependent (DD), where onset and rate",
               "depend on cell killing. EQD2 is the equivalent dose in 2-Gy fractions.",
               "Model outputs for hypothesis generation, not treatment recommendations."),
      div(class = "table-scroll", style = "overflow-x: auto;", tableOutput("results")),
      h5("Late toxicity under other published assumptions (illustration)"),
      div(class = "table-scroll", style = "overflow-x: auto;", tableOutput("late_scenarios")),
      helpText("Only the first row is used by the calculator's limits. The others ask how the same comparison would look if a late",
               "endpoint had a low α/β (0.85 Gy was estimated for severe bone injury in one historical series, 95% CI −0.48 to 2.40),",
               "or if shortening the course cost late tolerance (about 0.29 Gy EQD2 per day beyond day 21, from one historical series",
               "of oral cavity and oropharynx treatments). The last row applies both at once, which neither series estimated.",
               "A positive difference means the evaluated regimen scores higher than the comparison. These rows are stress tests of a",
               "prescription-level comparison. They do not estimate how often injury occurs, they do not bound every plausible",
               "outcome, and organ constraints are not adjusted for time."),
      caveat_strip("caveat-results"),
      uiOutput("verdicts"),
      uiOutput("acute_zone"),
      h5("Published regimens, recomputed with the current parameters"),
      div(class = "table-scroll", style = "overflow-x: auto;", tableOutput("benchmarks")),
      uiOutput("hypno_note")),
        accordion_panel("Compare up to three more regimens", value = "compare",
      helpText("Up to three further regimens side by side with the evaluated regimen and the published benchmarks,",
               "all on 5 fractions/week from a Monday unless they are benchmarks with their own calendar."),
      layout_columns(col_widths = c(4, 4, 4),
        div(num("cmp1_m", "Regimen A: fractions", 17, 1, 100, 1), num("cmp1_d", "Gy per fraction", 3.05, 0.1, 30, 0.05)),
        div(num("cmp2_m", "Regimen B: fractions", 15, 1, 100, 1), num("cmp2_d", "Gy per fraction", 3.1, 0.1, 30, 0.05)),
        div(num("cmp3_m", "Regimen C: fractions", 30, 1, 100, 1), num("cmp3_d", "Gy per fraction", 2, 0.1, 30, 0.05))),
      div(style = "overflow-x:auto;", tableOutput("compare_table"))))),
    nav_panel("Custom search (advanced)",
      page_head("Custom search (advanced)", "search", paste("A search with your own tumor criterion, toxicity limits",
                "and ranking, for the comparison set on Check a regimen. The main page uses its own three limits",
                "against 35 × 2 Gy instead. Two further analyses are in the sections below the results.")),
      uiOutput("dd_warning2"),
      div(class = "alert alert-secondary",
          "These are model outputs for hypothesis generation, not treatment recommendations.",
          "A BED difference is not a difference in tumor control. A listed regimen is not shown to be safe or effective.",
          "Any trial regimen needs clinical precedent, organ-at-risk planning and toxicity stopping rules."),
      caveat_strip("caveat-candidates"),
      layout_columns(
        col_widths = c(4, 4, 4),
        selectInput("criterion", "Tumor threshold applied under",
                    c("both models (the both-model screen)" = "both", "DI or DD model" = "either",
                      "DI model" = "di", "DD model" = "dd"), selected = "both"),
        selectInput("rank_by", "Rank by",
                    c("larger of ΔDI and ΔDD (optimistic)" = "best",
                      "smaller of ΔDI and ΔDD (conservative)" = "worst",
                      "ΔBED DI" = "di", "ΔBED DD" = "dd"), selected = "worst"),
        sliderInput("m_range", "Number of fractions searched", 5, 34, c(5, 34), step = 1),
        num("min_days", "Minimum days saved", 7, 1, 140, 1),
        selectInput("d_step", "Dose-per-fraction step (Gy)", c(0.05, 0.1, 0.2, 0.25, 0.5), selected = 0.05),
        num("d_max", "Highest dose per fraction searched (Gy)", 5, 2, 30, 0.5),
        div(radioButtons("early_mode", "Early toxicity limit",
                         c("Comparison regimen, plus allowed excess" = "reference",
                           "Lower edge of the Fowler tolerance zone" = "fowler",
                           "Acute BED of HYPNO 55 Gy/20 fractions" = "hypno",
                           "Fenwick et al. 2008 boundary (cell-kill BED, no repopulation; up to 50 days)" = "fenwick"),
                         selected = DEFAULT_EARLY_MODE),
            uiOutput("early_limit_value")),
        conditionalPanel("input.early_mode == 'reference'",
          num("tol_early", "Allowed early BED above the comparison (Gy)", 0, 0, 30, 0.5)),
        div(radioButtons("late_mode", "Late toxicity limit (coarse screen at the prescription dose)",
                         c("Comparison regimen, plus allowed excess" = "reference",
                           "Late BED of HYPNO 55 Gy/20 fractions" = "hypno")),
            uiOutput("late_limit_value")),
        conditionalPanel("input.late_mode == 'reference'",
          num("tol_late", "Allowed late BED above the comparison (Gy)", 0, 0, 30, 0.5))),
      uiOutput("search_context"),
      uiOutput("search_note"),
      uiOutput("hypno_cap_note"),
      uiOutput("suggest_msg"),
      DTOutput("suggest_table", fill = FALSE),
      br(),
      downloadButton("download", "Download results and scenario (ZIP)"),
      plotOutput("suggest_plot", height = "380px"),
      helpText("Each point is the listed regimen for that number of fractions, so the dose per fraction",
               "changes from point to point. The plot is not a dose-response curve, and a model's point is",
               "missing where its difference is not evaluable."),
      accordion(id = "search_more", open = FALSE, multiple = TRUE,
        accordion_panel("Both models must meet the threshold (both-model screen)", value = "agree",
      helpText("Regimens whose tumor BED change from the comparison is at least the threshold under DI and under DD,",
               "with the toxicity limits chosen above. It searches every number of fractions below the",
               "comparison. The ranges and counts use 15 selected parameter settings: five tumor presets × three tumor",
               "α/β values. Only settings in which both model differences are evaluable enter the joint count and ranges.",
               "These are sensitivity checks, not confidence intervals or probabilities (see the Uncertainty page)."),
      layout_columns(
        col_widths = c(4, 4, 4),
        selectInput("agree_cmp", "Comparison",
                    c("The global comparison (Check a regimen)" = "sidebar",
                      "Override: HYPNO test arm, 55 Gy in 20 fractions" = "hypno_test")),
        div(radioButtons("agree_threshold_mode", "Threshold",
                         c("The global tumor threshold (Check a regimen)" = "global", "Override for this section" = "own")),
            conditionalPanel("input.agree_threshold_mode == 'own'",
              num("agree_margin", "Own threshold (Gy; negative = allowed loss)", -3, -20, 30, 0.5))),
        num("agree_days", "Minimum days saved", 1, 1, 140, 1)),
      uiOutput("agree_override"),
      caveat_strip("caveat-agreement"),
      uiOutput("agree_context"),
      uiOutput("agree_note"),
      uiOutput("agree_msg"),
      div(class = "table-scroll", style = "overflow-x: auto;", tableOutput("agree_table")),
      downloadButton("download_agree", "Download the both-model screen (ZIP)")),
        accordion_panel("The regimen under selected parameter settings (sensitivity)", value = "sens",
      helpText("Tumor BED of the regimen being evaluated minus the comparison regimen, under",
               "each tumor preset and three tumor α/β values. These are selected parameter settings,",
               "not a probability distribution: a count of settings is not a chance of benefit.",
               "Presets that set only DI values keep the DD maximum rate entered on Model settings, and every",
               "setting keeps the background growth g and DD anchor of Model settings. A difference is shown only",
               "when both BEDs are positive (and the DD model is available)."),
      uiOutput("sens_context"),
      uiOutput("sens_summary"),
      div(class = "table-scroll", style = "overflow-x: auto;", tableOutput("sens_table")),
      h5("Toxicity BED differences (do not depend on the tumor setting)"),
      tableOutput("sens_tox")))),
    nav_panel("Uncertainty", page_head("Uncertainty", "unc"), how_fitted_link("how_fitted_unc"), unc_ui("unc")),
    nav_panel(FITTED_PAGE,
      page_head(FITTED_PAGE, "fitted",
                "The data, assumptions, sampling and checks behind the fitted tumor and early-toxicity models."),
      div(id = "fitted_page_box", uiOutput("fitted_page"))),
    nav_panel("Organs at risk", page_head("Organs at risk", "oar"), oar_ui("oar")),
    nav_panel("Settings and sources",
      page_head("Settings and sources", "settings",
                "Parameters used by every page, including the main list of regimens, and where each comes from."),
      how_fitted_link("how_fitted_settings"),
      navset_underline(id = "settings_tabs",
        nav_panel("Model settings",
      do.call(accordion, c(V3_SETTINGS_PANELS, list(id = "settings_inputs", open = "Tumor (DI and DD models)")))),
        nav_panel("Model and sources", uiOutput("about")))))

# Menu entries: page value (= the page title) and its link id.
V4_MENU <- c("Check a regimen" = "report", "Custom search (advanced)" = "search", "Uncertainty" = "unc",
             "Organs at risk" = "oar", "How the models were fitted (Bayesian)" = "fitted",
             "Settings and sources" = "settings")
# One-line descriptions under menu entries.
V4_MENU_NOTES <- c(
  report = "one regimen against a comparison, all BED values, side-by-side comparison",
  search = "your own criteria and limits; both-model screen; selected parameter settings",
  unc = "uncertainty from the trial refit",
  oar = "organ dose limits for a plan",
  fitted = "data, priors and checks of the trial fits",
  settings = "model parameters, equations and sources")

v4_menu <- function() {
  tagList(
    actionLink("go_home", "Suggested regimens", class = "v4-menu-link v4-menu-home"),
    lapply(names(V4_MENU), function(title) {
      slug <- V4_MENU[[title]]
      actionLink(paste0("go_", slug), class = "v4-menu-link",
                 tagList(title, tags$small(class = "v4-menu-note", V4_MENU_NOTES[[slug]])))
    }))
}

# The main page: the list of regimens and nothing a reader must already know.
v4_home <- function() {
  div(class = "v4-home",
    div(class = "v4-home-top",
      h2("Hypofractionated alternatives to 70 Gy in 35 fractions"),
      actionButton("open_menu", "☰ Menu", class = "btn-outline-primary btn-sm",
                   title = "Check a regimen, see uncertainty, change settings, read the sources")),
    uiOutput("home_intro"),
    div(class = "v4-early-model",
      tags$span(class = "v4-early-model-label", "Early-toxicity model:"),
      radioButtons("early_model", NULL, EARLY_MODEL_CHOICES, selected = "fowler", inline = TRUE),
      div(class = "v4-early-links",
        actionLink("early_how", "How was the early-toxicity model fitted?"), " · ",
        actionLink("early_trials", "Trials used for the early-toxicity fit")),
      uiOutput("early_model_note")),
    div(class = "v4-limits",
      tags$span(class = "v4-limits-label", "Change the limits (Gy of BED):"),
      numericInput("home_m_tumor", "Tumor: largest loss", V4_MARGINS$tumor, min = V4_MARGIN_RANGE[1],
                   max = V4_MARGIN_RANGE[2], step = 0.5, width = "150px"),
      numericInput("home_m_early", "Early: largest increase", V4_MARGINS$early, min = V4_MARGIN_RANGE[1],
                   max = V4_MARGIN_RANGE[2], step = 0.5, width = "170px"),
      numericInput("home_m_late", "Late: largest increase", V4_MARGINS$late, min = V4_MARGIN_RANGE[1],
                   max = V4_MARGIN_RANGE[2], step = 0.5, width = "170px"),
      actionLink("home_m_reset", sprintf("Reset all to %g", V4_MARGINS$tumor)),
      uiOutput("home_m_msg", class = "v4-limits-msg")),
    div(class = "alert alert-warning v4-caution",
      tags$strong("Model estimates for trial design, not for treating a patient. "),
      TUMOR_EVIDENCE_NOTE, "HPV status, tumor volume, treatment gaps and the doses",
      "to individual organs are not included, and late effects are judged at the prescription dose only."),
    uiOutput("home_settings"),
    uiOutput("home_msg"),
    div(class = "d-flex flex-wrap gap-3 align-items-center justify-content-between",
      p(class = "v4-hint", "Click a row for the numbers at each dose, and to open that regimen on Check a regimen."),
      div(class = "d-flex flex-wrap gap-2 align-items-center",
        checkboxInput("home_details", "Details (which tumor model, notes, fitted trials)", value = FALSE),
        conditionalPanel("input.home_details",
          actionButton("home_trials", "Trials the tumor models were refitted to", class = "btn-outline-primary btn-sm",
                       title = "References, arms, dose, fractionation, time and drugs of the trials in the Bayesian refit"),
          actionButton("home_how_fitted", FITTED_PAGE, class = "btn-outline-primary btn-sm",
                       title = "What was fitted, the priors, the sampling and its checks, and how the samples are used")))),
    DTOutput("home_table", fill = FALSE),
    p(class = "v4-hint v4-scope", MAIN_LIST_SCOPE),
    uiOutput("home_footnotes"),
    uiOutput("home_sensitivity"),
    uiOutput("home_detail"),
    uiOutput("home_plot_ui"),
    div(class = "d-flex flex-wrap gap-2 align-items-center",
      downloadButton("home_download", "Download this list (ZIP)", class = "btn-outline-secondary btn-sm"),
      span(class = "text-muted small", "Every qualifying dose at full precision, the rows above, refit support and the",
           "settings, with instructions to recompute them exactly.")),
    p(class = "text-muted v4-more",
      "Open the menu to check a single regimen, see the uncertainty of the estimates, change the model settings",
      "or read the sources."),
    p(class = "text-muted v4-more",
      "How the tumor model was refitted to randomized trials, and how its DI and DD versions compare: ",
      tags$a(href = REFIT_EXPLAINER_HTML, target = "_blank", rel = "noopener", "read the refit explainer"),
      HTML(paste0(" (or <a href=\"", REFIT_EXPLAINER_DOCX, "\" download>download it as Word</a>)."))),
    tags$script(HTML(paste(
      "Shiny.addCustomMessageHandler('v4-top', function(x) { window.scrollTo(0, 0);",
      "  $('.bslib-page-main, .main, main').scrollTop(0); });",
      "$(document).on('hidden.bs.modal', function() { var b = document.getElementById('home_trials');",
      "  if (b && b.offsetParent !== null) b.focus(); });",
      "Shiny.addCustomMessageHandler('v4-scroll-wait', function(id) { var n = 0;",
      "  var t = setInterval(function() { var el = document.getElementById(id); n++;",
      "    if (el) { clearInterval(t); el.scrollIntoView({block: 'start'}); el.setAttribute('tabindex', '-1'); el.focus({preventScroll: true}); }",
      "    else if (n > 40) clearInterval(t); }, 100); });",
      "Shiny.addCustomMessageHandler('v4-scroll', function(id) {",
      "  setTimeout(function() { var el = document.getElementById(id); if (el) el.scrollIntoView({behavior: 'smooth', block: 'start'}); }, 150);",
      "});",
      "$(document).on('click', '.v4-menu-link', function() {",
      "  if (window.innerWidth < 992) { var lay = $('.bslib-sidebar-layout').first();",
      "    if (!lay.hasClass('sidebar-collapsed')) lay.children('.collapse-toggle').click(); }",
      "});"))))
}

ui <- page_sidebar(
  fillable = FALSE,
  title = paste0("HNSCC hypofractionation calculator (BED), version ", sub("\\.0$", "", APP_VERSION)),
  theme = bs_theme(version = 5, bootswatch = "flatly") |>
    bs_add_rules(paste(
      ".bslib-page-title, .navbar-brand { white-space: normal; overflow-wrap: anywhere; font-size: clamp(1rem, 2.5vw, 1.25rem); }",
      "#about .MathJax_Display, #about mjx-container[display], #about .MathJax_SVG_Display { overflow-x: auto; overflow-y: hidden; max-width: 100%; }",
      "#about table { display: block; overflow-x: auto; max-width: 100%; }",
      "#fitted_page .MathJax_Display, #fitted_page mjx-container[display], #fitted_page .MathJax_SVG_Display { overflow-x: auto; overflow-y: hidden; max-width: 100%; }",
      "#fitted_page table { display: block; overflow-x: auto; max-width: 100%; font-size: 0.9rem; margin-bottom: 0.8rem; }",
      "#fitted_page th, #fitted_page td { padding: 0.25rem 0.6rem; border-bottom: 1px solid #dee2e6; vertical-align: top; }",
      "#fitted_page { max-width: 900px; } #fitted_page h4 { margin-top: 1.4rem; scroll-margin-top: 1rem; }",
      ".fitted-short { background: #f4f6f8; border-radius: 0.4rem; padding: 0.7rem 1rem; }",
      ".fitted-tech { margin: 0.6rem 0 1rem; } .fitted-tech summary { font-weight: 600; cursor: pointer; color: #0f6e5c; }",
      ".bed-banner { margin-bottom: 0.5rem; }",
      "a, .btn-link { color: #0f6e5c; }",
      ".v4-menu-note { display: block; color: #5c6670; font-size: 0.78rem; line-height: 1.2; }",
      ".v4-hint { font-weight: 600; margin: 0.4rem 0; }",
      ".v4-more { margin-top: 1rem; }",
      ".bed-override { border-left: 4px solid #E69F00; padding-left: 0.5rem; }",
      ".v4-menu-link { display: block; padding: 0.3rem 0.5rem; border-radius: 0.3rem; text-decoration: none; }",
      ".v4-menu-link:hover, .v4-menu-link.active { background: rgba(44, 62, 80, 0.08); }",
      ".v4-menu-home { font-weight: 600; }",
      ".v4-menu-group { margin-top: 0.9rem; font-size: 0.8rem; text-transform: uppercase; letter-spacing: 0.04em; color: #6c757d; }",
      ".v4-home { max-width: 1100px; }",
      ".v4-home h2 { font-size: clamp(1.3rem, 3vw, 1.8rem); margin: 0; }",
      ".v4-home-top { display: flex; gap: 1rem; align-items: center; justify-content: space-between; flex-wrap: wrap; margin-bottom: 0.6rem; }",
      ".v4-criteria { background: #f4f6f8; border-radius: 0.4rem; padding: 0.7rem 1rem 0.2rem; margin-bottom: 0.8rem; }",
      ".v4-settings { font-size: 0.9rem; margin-bottom: 0.6rem; }",
      ".v4-caution { margin-top: 1.2rem; font-size: 0.9rem; }",
      ".v4-back { font-size: 0.9rem; }",
      ".v4-page-head h3 { margin-top: 0.4rem; }",
      "#home_table table.dataTable tbody tr { cursor: pointer; }",
      "#home_table table.dataTable { font-size: 1.05rem; }",
      ".v4-plot { margin-top: 1.2rem; }",
      ".v4-trials { font-size: 0.88rem; }",
      ".v4-trials td, .v4-trials th { vertical-align: top; }",
      ".v4-trial-ref { min-width: 15rem; }",
      ".v4-trial-notes p { margin-bottom: 0.3rem; }",
      ".v4-limits { display: flex; flex-wrap: wrap; gap: 0.2rem 1rem; align-items: flex-end; background: #f4f6f8;",
      "  border-radius: 0.4rem; padding: 0.5rem 1rem 0; margin: -0.6rem 0 0.8rem; }",
      ".v4-limits .form-group { margin-bottom: 0.5rem; }",
      ".v4-limits-label { font-weight: 600; margin-bottom: 0.9rem; }",
      ".v4-limits a { margin-bottom: 1rem; }",
      # Early-toxicity model switch (version 4.6): visible on the main page, Fowler selected by default.
      ".v4-early-model { display: flex; flex-wrap: wrap; align-items: center; gap: 0.4rem 1rem;",
      "  border: 2px solid #1f6feb; border-radius: 0.5rem; padding: 0.5rem 0.9rem; margin: 0.6rem 0; }",
      ".v4-early-model-label { font-weight: 700; }",
      ".v4-early-links { font-size: 0.9rem; }",
      ".v4-early-model .form-group { margin-bottom: 0; }",
      ".v4-early-model .radio-inline { padding: 0.3rem 0.8rem; border: 1px solid #1f6feb; border-radius: 1rem;",
      "  margin-right: 0.4rem; cursor: pointer; }",
      ".v4-early-model .radio-inline:has(input:checked) { background: #1f6feb; color: #fff; }",
      ".v4-early-model .v4-research-banner { flex-basis: 100%; margin: 0.4rem 0 0; }")),
  sidebar = sidebar(id = "menu", title = "Menu", width = 290, open = "closed", v4_menu()),
  conditionalPanel("input.section && input.section !== 'home'", div(class = "bed-banner", uiOutput("banner"))),
  do.call(navset_hidden, c(list(id = "section", selected = "home", nav_panel_hidden("home", v4_home())), V45_PAGES))
)

server <- function(input, output, session) {

  checked <- function(id) {
    v <- input[[id]]
    lim <- LIMITS[[id]]
    validate(need(is.numeric(v) && length(v) == 1 && is.finite(v),
                  paste("Enter a number for:", lim[[1]])))
    validate(need(v >= lim[[2]] && v <= lim[[3]],
                  sprintf("%s must be between %g and %g.", lim[[1]], lim[[2]], lim[[3]])),
             need(!lim[[4]] || v == round(v),
                  paste(lim[[1]], "must be a whole number.")))
    v
  }
  # Inputs added in version 2.1 fall back to their defaults when absent.
  checked_or <- function(id, default) if (is.null(input[[id]])) default else checked(id)
  choice_or <- function(id, default) if (is.null(input[[id]])) default else input[[id]]

  # Presets. The Withers rule follows the tumor alpha/beta.
  last_ab <- reactiveVal(10)
  observeEvent(input$preset, {
    if (input$preset == "custom") return()
    pr <- profile_values(input$preset)
    if (!is.null(pr)) {   # a complete profile sets all six tumor fields
      for (k in TUMOR_FIELDS) updateNumericInput(session, k, value = pr[[k]])
      return()
    }
    ab <- input$ab
    pr <- resolve_preset(input$preset, if (is.numeric(ab) && length(ab) == 1 && is.finite(ab)) ab else 10)
    for (k in intersect(names(pr), c("alpha", "ab", "lambda_di", "lambda_dd", "Tk")))
      updateNumericInput(session, k, value = pr[[k]])
  }, ignoreInit = TRUE)

  # Show which preset the current tumor values match, or "custom".
  observeEvent(list(input$alpha, input$lambda_di, input$Tk, input$ab, input$lambda_dd, input$g), {
    ab <- input$ab
    # While a field is being retyped it is empty (NA); keep the preset as it is.
    vals <- c(input$alpha, input$lambda_di, input$Tk, ab, input$lambda_dd, input$g)
    if (length(vals) < 6 || any(!is.finite(vals))) return()
    if (identical(input$preset, "withers") &&
        !isTRUE(all.equal(ab, last_ab()))) {
      last_ab(ab)
      updateNumericInput(session, "lambda_di", value = withers_lambda(input$alpha, ab))
      return()
    }
    if (is.numeric(ab) && is.finite(ab)) last_ab(ab)
    now <- profile_matching(tumor_values(), REFIT_PROFILE$values)
    if (!identical(now, input$preset)) updateSelectInput(session, "preset", selected = now)
  }, ignoreInit = TRUE)
  observeEvent(input$dd_mode, {
    if (identical(input$dd_mode, "fitted")) {
      for (k in names(DD_DIRECT)) updateNumericInput(session, k, value = DD_DIRECT[[k]])
    }
  }, ignoreInit = TRUE)

  # The six tumor values as entered (NA while a field is empty).
  tumor_values <- function() setNames(lapply(TUMOR_FIELDS, function(k) {
    v <- input[[k]]; if (is.numeric(v) && length(v) == 1) v else NA_real_ }), TUMOR_FIELDS)
  # Name of the profile the values in use match (not the menu's last choice), so a label
  # never names a profile whose values are not the ones used (review 4.1).
  active_profile <- reactive(profile_matching(params()[TUMOR_FIELDS], REFIT_PROFILE$values))

  # Parameters are built from the ACTIVE inputs (audit of 2026-12-24, item 4.3). With the trial-count fit
  # selected, the four Fowler fields are not used by any calculation, so they are neither validated (an
  # empty hidden field used to block the main list, the card and Uncertainty) nor recorded as typed (an
  # edit to an unused field used to change a file's ID): Fowler's own values stand in for them.
  # params_core() uses the fixed Monday, five-a-week calendar and is what the main list reads, so another
  # page's calendar entry can neither block the main list nor change its ID. params() adds the candidate
  # calendar entered on Check a regimen, for the pages that use it.
  params_core <- reactive({
    fitted <- identical(input$early_model, "fitted")
    fowler <- function(id, key = id) if (fitted) DEF[[key]] else checked(id)
    p <- list(alpha = checked("alpha"), ab = checked("ab"),
         lambda_di = checked("lambda_di"), lambda_dd = checked("lambda_dd"),
         Tk = checked("Tk"), g = checked_or("g", 0),
         ab_e = fowler("ab_e"), alpha_e = fowler("alpha_e"),
         lambda_e = if (fitted) DEF$lambda_e else log(2) / checked("Tp_e"), Tk_e = fowler("Tk_e"),
         clock_e = "elapsed", ab_l = checked("ab_l"),
         dd_mode = choice_or("dd_mode", "calibrated"),
         alpha_dd = if (identical(input$dd_mode, "fitted")) checked("alpha_dd") else NULL,
         c_over_alpha_dd = if (identical(input$dd_mode, "fitted")) checked("c_over_alpha_dd") else NULL,
         g_dd = if (identical(input$dd_mode, "fitted")) checked("g_dd") else NULL)
    if (!fitted) return(p)
    validate(need(isTRUE(EARLY_FIT$ok), paste0("The trial-count fit is not available: ", EARLY_FIT$reason, ".")))
    fitted_early_params(p, EARLY_FIT, calendar = default_calendar())
  })
  params <- reactive({
    p <- params_core()
    # The entered calendar, never a silent default (review of 2026-12-23, item 2.1): an invalid calendar
    # entry stops here with its own message.
    if (early_is_relative(p)) p$calendar_e <- candidate_calendar(calendar())
    p
  })
  home_params <- params_core

  output$early_model_note <- renderUI({
    if (!identical(input$early_model, "fitted")) return(NULL)
    if (!isTRUE(EARLY_FIT$ok)) return(div(class = "alert alert-danger", "The trial-count fit is not available: ", EARLY_FIT$reason, "."))
    pt <- EARLY_FIT$point
    div(class = "alert alert-info v4-research-banner",
      tags$strong("Research model in use for early toxicity. "),
      sprintf(paste("Fitted to severe (grade 3 or worse, or confluent) acute mucositis counts in 22 randomized trials (51 arms):",
                    "mucosal α/β %.1f Gy and time-loss rate %.2f Gy of BED per day (both estimated; posterior medians),",
                    "from day %g and with a %.1f-hour repair half-time between fractions (both fixed assumptions, not estimated)."),
              pt$ab_e, pt$r_e, pt$Tk_e, pt$h_e),
      " It predicted held-out trials better on average than Fowler's parameters, but its advantage came mostly from",
      " accelerated trials: for shorter hypofractionated courses the evidence is mixed (HYPNO depends on its",
      " chemotherapy, ELAN-RT favored Fowler). The +5 limit is a numerical margin on this model's BED scale. Its",
      " clinical risk meaning is not established. Fowler 2003 remains the default. ", EARLY_SCOPE_NOTE,
      " The trial-count model uses its own exposure scale, which is not Gy₁₀.",
      tags$span(class = "text-muted small", sprintf(" Model %s.", EARLY_FIT$model_id)))
  })

  # Overall time: from the calendar, or typed but not shorter than once-daily
  # Mon-Fri treatment allows.
  calendar <- reactive({
    fpw <- as.integer(choice_or("fx_week", 5))
    sd <- as.integer(choice_or("start_day", 1))
    validate(need(sd <= fpw, "With 5 fractions per week the first treatment day must be Monday to Friday."))
    skip <- tryCatch(parse_skip_days(input$skip_days), error = function(e) validate(need(FALSE, conditionMessage(e))))
    list(fx_per_week = fpw, start_weekday = sd, skip_days = skip)
  })
  time_for <- function(m, auto, id, cal = default_calendar()) {
    shortest <- schedule_time(m, cal$fx_per_week, cal$start_weekday, cal$skip_days)
    if (isTRUE(auto)) return(shortest)
    T <- checked(id)
    validate(need(T >= shortest, sprintf(
      "%d fractions on this calendar (%s) need at least %g days. %g days was entered. Twice-daily treatment is not covered.",
      m, calendar_text(cal), shortest, T)))
    T
  }
  ref <- reactive({
    cmp <- choice_or("comparator", "custom")
    if (cmp != "custom") {
      r <- comparator_presets()[[cmp]]
      return(list(m = r$m, d = r$d, T = r$T, label = r$label, calendar = r$calendar))
    }
    m <- checked("ref_m")
    cal <- list(fx_per_week = as.integer(choice_or("ref_fx_week", 5)), start_weekday = 1, skip_days = integer())
    list(m = m, d = checked("ref_d"), T = time_for(m, input$ref_auto_T, "ref_T", cal), calendar = cal)
  })
  regimen <- reactive({
    m <- checked("m")
    list(m = m, d = checked("d"), T = time_for(m, input$auto_T, "T", calendar()), calendar = calendar())
  })
  fixed_anchor <- reactive({
    m <- checked_or("anchor_m", 35)
    list(m = m, d = checked_or("anchor_d", 2), T = overall_time(m))
  })
  # The DD anchor: the same for every tab, whatever the comparison regimen.
  anchor <- reactive(fixed_anchor())
  calibration <- reactive({
    dd_setup(params(), anchor())
  })

  # Keep the fraction search range below the comparison number of fractions.
  observeEvent(list(input$ref_m, input$comparator), {
    m <- tryCatch(ref()$m, error = function(e) NA)
    if (is.numeric(m) && length(m) == 1 && is.finite(m) && m >= 2 && m == round(m)) {
      rng <- search_range_for_ref(m)
      updateSliderInput(session, "m_range", min = 1, max = rng[2], value = rng)
    }
  }, ignoreInit = TRUE)

  # Research mode needs the actual treatment dates; a typed time the calendar cannot give is not
  # spread over invented gaps (review R3 of version 4.6).
  early_time_note <- function(r, fix) {
    if (!early_is_relative(params())) return(NULL)
    cal <- regimen_calendar(r)
    if (!is.null(fit_treatment_days(r$m, r$T, cal))) return(NULL)
    div(class = "text-danger small", sprintf(paste(
      "Early BED with the trial-count fit is not available for this entry: %d fractions on this calendar (%s) end on day %g,",
      "not day %g, and the fit needs the actual treatment dates. %s"),
      r$m, calendar_text(cal), schedule_time(r$m, cal$fx_per_week, cal$start_weekday, cal$skip_days), r$T, fix))
  }
  output$T_shown <- renderUI({
    r <- regimen()
    tagList(helpText(sprintf("Used: %d fractions, %g days (%s), total dose %.2f Gy.", r$m, r$T, calendar_text(calendar()), r$m * r$d)),
            early_time_note(r, "Enter the missed treatment days as skipped days, or use the calendar's overall time."))
  })
  output$ref_T_shown <- renderUI({
    r <- ref()
    tagList(helpText(sprintf("Used: %d fractions, %g days, total dose %.2f Gy.", r$m, r$T, r$m * r$d)),
            early_time_note(r, "Use the calendar's overall time for the comparison."))
  })
  # Research mode: the fitted values in use, read-only; the Fowler fields are hidden and unused (review R8).
  output$early_fit_values <- renderUI({
    if (!identical(input$early_model, "fitted")) return(NULL)
    if (!isTRUE(EARLY_FIT$ok)) return(div(class = "alert alert-danger", "The trial-count fit is not available: ", EARLY_FIT$reason, "."))
    pt <- EARLY_FIT$point
    div(class = "alert alert-info",
      tags$strong("Trial-count fit in use (research). "), "These values are fixed by the fit and cannot be edited here:",
      tags$ul(
        tags$li(sprintf("Mucosal α/β: %.4f Gy (estimated)", pt$ab_e)),
        tags$li(sprintf("Time-loss rate: %.4f Gy of BED per day after onset (estimated)", pt$r_e)),
        tags$li(sprintf("Onset: day %g (elapsed; a fixed assumption, not estimated)", pt$Tk_e)),
        tags$li(sprintf("Repair half-time between fractions: %g hours (a fixed assumption, not estimated)", pt$h_e))),
      sprintf("Posterior medians of model %s. ", EARLY_FIT$model_id),
      "The Fowler 2003 fields are hidden and not used. Switch back to Fowler 2003 on the main page to edit them.")
  })
  output$lambda_e_shown <- renderUI(
    helpText(sprintf(paste("Mucosal repopulation rate = ln2 / doubling time = %.3f per day.",
                           "Overall time is converted to Fowler's elapsed days (calendar days minus 1)."),
                     params()$lambda_e)))
  output$preset_note <- renderUI({
    keeps_dd <- "It keeps the DD maximum rate entered below."
    sm <- REFIT_PROFILE$summary; rv <- REFIT_PROFILE$values
    txt <- switch(input$preset,
      d18 = paste("Scenario D18 was chosen by the developer on 2026-10-18 and is not fitted to outcome data. Its DI",
                  "values are within published ranges: repopulation at 0.23 per day (doubling time 3.0 days) from",
                  "day 28, a loss of 0.66 Gy₁₀ of tumor BED per day, at the low end of published estimates. Its DD",
                  "maximum rate (0.40 per day) is a constructed value, not a published DD estimate. It sets g = 0."),
      calculator = paste("The tumor values of the published version 1 website: α 0.2/Gy, DI repopulation 0.2 per",
                         "day from day 28 (a loss of 1.0 Gy₁₀ per day) and DD maximum rate 0.5 per day."),
      withers = paste("Withers et al. 1988 supply the rule: repopulation compensated by about 0.6 Gy per day, in",
                      "2-Gy fractions, after about 4 weeks (onset day 28 here). α 0.2/Gy is this calculator's",
                      "choice to complete the preset (the version 1 value). The DI loss per day in BED does not",
                      "depend on it. The DI rate follows the tumor α/β.", keeps_dd),
      hartley = paste("Hartley et al. 2011: α 0.3/Gy, α/β 10 Gy, doubling time 3 days, onset on elapsed day 22",
                      "(day 23 in this calculator's count).", keeps_dd),
      hyhope = paste("HYHOPE protocol: α 0.35/Gy, α/β 10 Gy, doubling time 3 days, onset day 21.", keeps_dd),
      refit = if (REFIT_OK) sprintf(paste("The default. A single point from the Bayesian refit to randomized fractionation",
                            "trials without concurrent chemotherapy: posterior medians of α (%.4f/Gy), the repopulation",
                            "loss (%.2f Gy₁₀ per day after day %.1f), background growth (%.3f per day, %.2f Gy₁₀ per day over",
                            "the whole course) and the calibrated DD maximum rate (%.3f per day). α/β is not informed by",
                            "these data and is set to 10 Gy. It is one point: the Uncertainty page and the refit-support",
                            "column use the full set of parameter samples."),
                      rv$alpha, sm$loss_per_day_after_onset, rv$Tk, rv$g, sm$growth_loss_per_day, rv$lambda_dd) else "",
      custom = "The tumor values below were edited and match no preset.",
      "")
    helpText(txt, paste("The trial-fit point scenario and scenario D18 set all six tumor values. The other presets",
                        "set only the values named (partial): the DD maximum rate for the Withers, Hartley and HYHOPE",
                        "presets, and g for all of them, keep what is entered. The menu shows Custom when a value is edited."))
  })
  output$tumor_note <- renderUI({
    p <- params()
    helpText(sprintf(paste("DI repopulation costs %.2f Gy of tumor BED per day after day %g",
                           "(%.2f Gy per day in 2-Gy-equivalent terms).%s"),
                     p$lambda_di / p$alpha, p$Tk, p$lambda_di / p$alpha / (1 + 2 / p$ab),
                     if (p$g > 0) sprintf(" Background growth costs a further %.3f Gy per day over the whole course.", p$g / p$alpha) else ""))
  })
  output$anchor_note <- renderUI({
    a <- anchor(); cal <- calibration()
    where <- sprintf("%d × %g Gy in %g days", a$m, a$d, a$T)
    intro <- sprintf(paste("The DD model has one constant that is not entered: it is set so that DD and DI give",
                           "the same tumor BED for this anchor course (%s). The two models therefore agree",
                           "for the anchor course and differ only for other schedules."), where)
    txt <- switch(cal$status,
      ok = sprintf("With the current tumor values, DD accelerated repopulation in the anchor course starts on day %.1f (DI: day %g).",
                   cal$onset_ref, params()$Tk),
      no_repopulation = "The DI repopulation rate is 0, so DD has no accelerated repopulation either.",
      infeasible = "With the current tumor values no DD calibration exists at this anchor, so DD results are not shown.",
      fitted = sprintf("The DD model now uses fitted values instead, so the anchor is not used for DD. Its onset in the anchor course would be day %.1f.",
                       cal$onset_ref))
    helpText(intro, txt,
             "The anchor is separate from the comparison regimen: changing the comparison changes the differences shown, not the DD model.",
             "Version 1 used a fixed 35 × 2 Gy, 47-day anchor (with an α/β error, see Model and sources). Version 2.0",
             "calibrated at the comparison regimen. To approximate it, enter the comparison's fractions and dose here.",
             "The anchor's time always comes from the once-daily Mon-Fri calendar, so a comparison with another",
             "overall time (such as HYPNO's 33 fractions in 38 days at 6 per week, 45 days here) cannot be reproduced exactly.")
  })

  dd_message <- reactive({
    cal <- calibration()
    if (cal$status != "infeasible") return(NULL)
    onset <- if (is.finite(cal$onset_ref)) sprintf(" (it would have to start on day %.1f)", cal$onset_ref) else ""
    div(class = "alert alert-warning",
        paste0("DD model unavailable: with these parameters, no repopulation onset after the ",
               "start of treatment makes the DD tumor BED equal the DI tumor BED for the ",
               "anchor regimen", onset, ". Increase the DD maximum repopulation rate or ",
               "change the DI parameters. DD values are hidden and DD criteria are switched off."))
  })
  output$dd_warning <- renderUI(dd_message())
  output$dd_warning2 <- renderUI(dd_message())

  both <- reactive({
    r <- regimen(); rf <- ref(); a <- anchor()
    rbind(compute_all(r$m, r$d, r$T, params(), a, regimen_calendar(r)),     # each regimen's own dates (review R3)
          compute_all(rf$m, rf$d, rf$T, params(), a, regimen_calendar(rf)))
  })

  fmt <- function(x, plus = FALSE) {
    ifelse(is.na(x), "not available", sprintf(if (plus) "%+.2f" else "%.2f", x))
  }
  # Tumor BED difference under the shared validity rule (tumor_endpoint):
  # shown only when both BEDs are positive.
  # y is one reference BED for every x, or one per x; any other length is an error (review R04:
  # a scalar y indexed by row was NA after row 1, so benchmark rows 2-3 read "not available").
  tumor_delta_txt <- function(x, y) {
    if (length(y) == 1) y <- rep(y, length(x))
    if (length(y) != length(x)) stop("tumor_delta_txt: reference must have length 1 or length(x)")
    vapply(seq_along(x), function(i) {
      if (is.na(x[i]) || is.na(y[i])) return("not available")
      e <- tumor_endpoint(x[i], y[i])
      if (isTRUE(e$valid)) sprintf("%+.2f", e$delta) else "not evaluable (BED \u2264 0)"
    }, character(1))
  }

  tumor_threshold_txt <- function(x, y, threshold) {
    endpoint <- tumor_endpoint(x, y)
    status <- if (!isTRUE(endpoint$valid)) "not evaluable" else
      if (endpoint$delta >= threshold - 1e-9) "met" else "not met"
    sprintf("threshold %+g: %s", threshold, status)
  }

  output$results <- renderTable({
    b <- both(); r <- regimen(); rf <- ref()
    pp <- params()
    rows <- c("T", "total_dose", "bed_di", "bed_dd", "bed_early", "eqd2_early", "bed_late", "eqd2_late")
    names(rows) <- c("Overall time (days)", "Total dose (Gy)",
                     sprintf("Tumor BED, DI model (%s)", bed_unit(pp$ab)),
                     sprintf("Tumor BED, DD model (%s)", bed_unit(pp$ab)),
                     sprintf("Early toxicity BED (%s)", bed_unit(pp$ab_e)), "Early toxicity EQD2 (Gy)",
                     sprintf("Late toxicity BED (%s)", bed_unit(pp$ab_l)), "Late toxicity EQD2 (Gy)")
    v1 <- unlist(b[1, rows]); v2 <- unlist(b[2, rows])
    diff <- ifelse(rows %in% c("bed_di", "bed_dd"), tumor_delta_txt(v1, v2), fmt(v1 - v2, plus = TRUE))
    out <- data.frame(Quantity = names(rows), `This regimen` = fmt(v1), Comparison = fmt(v2),
                      Difference = diff, check.names = FALSE)
    out[1, 2:4] <- c(sprintf("%g", v1[1]), sprintf("%g", v2[1]), sprintf("%+g", v1[1] - v2[1]))
    ab_l <- params()$ab_l
    for (ab in setdiff(c(2, 4), ab_l)) {
      x <- bed_late(r$m, r$d, ab); y <- bed_late(rf$m, rf$d, ab)
      out <- rbind(out, data.frame(Quantity = sprintf("Late toxicity BED at α/β %g Gy (sensitivity)", ab),
                                   `This regimen` = fmt(x), Comparison = fmt(y),
                                   Difference = fmt(x - y, TRUE), check.names = FALSE))
    }
    out
  }, striped = TRUE, bordered = TRUE, align = "lrrr")

  output$late_scenarios <- renderTable({
    r <- regimen(); rf <- ref(); p <- params()
    x <- late_scenarios(r, rf, p$ab_l, if (identical(choice_or("late_mode", "reference"), "reference")) checked("tol_late") else NULL)
    data.frame(Assumption = ifelse(x$active, paste(x$scenario, "(used by the limits)"), x$scenario),
               `α/β (Gy)` = sprintf("%g", x$b), `Time term (Gy EQD2 per day after day 21)` = sprintf("%g", x$k),
               `This regimen (Gy EQD2)` = sprintf("%.2f", x$eqd2), `Comparison (Gy EQD2)` = sprintf("%.2f", x$eqd2_ref),
               `Difference (Gy EQD2)` = sprintf("%+.2f", x$delta_eqd2),
               `The late allowance in these units (Gy EQD2)` = ifelse(is.na(x$allowance_eqd2),
                                                                     ifelse(x$k > 0, "none: no limit uses a time term", "not a comparison-based limit"),
                                                                     sprintf("%+.2f", x$allowance_eqd2)),
               check.names = FALSE)
  }, striped = TRUE, bordered = TRUE)

  output$verdicts <- renderUI({
    b <- both()
    word <- function(x, y, signed = FALSE) {
      if (is.na(x) || is.na(y)) "not available" else if (!signed && (x <= 0 || y <= 0)) "not evaluable (a BED is not positive)" else
        if (x > y + VERDICT_TOL) "higher" else if (x < y - VERDICT_TOL) "lower" else
          sprintf("about the same (within %g Gy)", VERDICT_TOL)
    }
    tags$p(class = "text-muted",
      sprintf(paste("Compared with the comparison regimen (model values): tumor BED is %s under DI",
                    "and %s under DD. Early toxicity BED is %s, and late toxicity BED is %s."),
              word(b$bed_di[1], b$bed_di[2]), word(b$bed_dd[1], b$bed_dd[2]),
              # the trial-count fit is a relative score: a negative value is compared like any other
              word(b$bed_early[1], b$bed_early[2], signed = early_is_relative(params())), word(b$bed_late[1], b$bed_late[2])))
  })

  # Unit label for early BED: Gy10 only when the mucosal alpha/beta is 10 Gy.
  early_unit <- reactive(bed_unit(params()$ab_e))

  output$neg_warning <- renderUI({
    b <- both()
    # The trial-count fit's early score is relative and may be negative; only Fowler's BED must be positive.
    v <- unlist(b[, c("bed_di", "bed_dd", if (!early_is_relative(params())) "bed_early")])
    if (any(v < 0, na.rm = TRUE))
      div(class = "alert alert-warning",
          "Some BEDs are negative: with these parameters the repopulation loss exceeds the cell-killing term.",
          "Check the inputs. Comparisons involving a BED that is not positive are not meaningful, and the",
          "search, sensitivity and both-model pages do not use them.")
  })

  fowler_defaults <- reactive({
    p <- params()
    isTRUE(all.equal(c(p$ab_e, p$alpha_e, p$lambda_e, p$Tk_e), c(10, 0.35, log(2) / 2.5, 7)))
  })

  output$acute_zone <- renderUI({
    # Both zones are shown (audit 2026-10-26): the default acute limit is framed for chemoradiation,
    # so the radiotherapy-alone zone alone would understate the concern. The checkbox sets which
    # zone the search's Fowler limit uses.
    z0 <- fowler_zone(FALSE); z1 <- fowler_zone(TRUE)
    b <- both()
    u <- early_unit()
    txt <- sprintf(paste("Acute tolerance zones of Fowler et al. (2003): %g–%g Gy₁₀ for radiotherapy alone (Fowler 2010",
                         "later gave a 59–63 Gy₁₀ gray zone), and %g–%g Gy₁₀ with concurrent chemotherapy (derived from",
                         "Fowler's possible decrement of 3–5 Gy₁₀). The search's Fowler limit uses the %s zone.",
                         "This regimen: %.1f %s. Comparison: %.1f %s."),
                   z0[1], z0[2], z1[1], z1[2], if (isTRUE(input$chemo)) "chemotherapy" else "radiotherapy-alone",
                   b$bed_early[1], u, b$bed_early[2], u)
    if (!fowler_defaults())
      txt <- paste(txt, "The zone applies only with Fowler's acute parameters (the defaults), which have been changed.")
    r <- regimen(); rf <- ref()
    fw <- function(m, d, T) {
      lim <- fenwick_limit(T)
      if (is.na(lim)) return("outside its 50-day range")
      ck <- fenwick_cell_kill(m, d)
      sprintf("%.1f vs %.1f Gy₁₀, %s", ck, lim, if (ck <= lim + 1e-9) "below" else "above")
    }
    txt2 <- sprintf(paste("Fenwick et al. (2008) boundary on cell-kill BED (α/β 10 Gy, no repopulation",
                          "term, chemotherapy not included): this regimen %s; comparison %s."),
                    fw(r$m, r$d, r$T), fw(rf$m, rf$d, rf$T))
    tagList(tags$p(class = "text-muted", txt), tags$p(class = "text-muted", txt2),
            tags$p(class = "text-muted", EARLY_SCOPE_NOTE, "The optional chemotherapy setting changes the Fowler zone only."))
  })

  bench <- reactive({
    bm <- benchmark_regimens(); rf <- ref(); a <- anchor(); p <- params()
    x <- compute_all(bm$m, bm$d, bm$T, p, a, benchmark_calendars(bm))
    r0 <- compute_all(rf$m, rf$d, rf$T, p, a, regimen_calendar(rf))
    list(bm = bm, x = x, r0 = r0)
  })

  output$benchmarks <- renderTable({
    z <- bench(); x <- z$x; r0 <- z$r0; p <- params(); vs <- regimen_text(ref())
    out <- data.frame(Regimen = z$bm$name, Days = sprintf("%g", z$bm$T),
               a = tumor_delta_txt(x$bed_di, r0$bed_di),
               b = tumor_delta_txt(x$bed_dd, r0$bed_dd),
               `Early BED` = fmt(x$bed_early),
               c = fmt(x$bed_early - r0$bed_early, TRUE),
               `Late BED` = fmt(x$bed_late),
               e = fmt(x$bed_late - r0$bed_late, TRUE), check.names = FALSE)
    names(out)[c(3, 4, 6, 8)] <- c(sprintf("Δ BED DI vs %s (%s)", vs, bed_unit(p$ab)), sprintf("Δ BED DD vs %s (%s)", vs, bed_unit(p$ab)),
                                   sprintf("Δ early BED vs %s (%s)", vs, bed_unit(p$ab_e)), sprintf("Δ late BED vs %s (%s)", vs, bed_unit(p$ab_l)))
    out
  }, striped = TRUE, bordered = TRUE)

  output$hypno_note <- renderUI({
    x <- bench()$x
    one <- function(a, b) {
      t <- tumor_delta_txt(a, b)
      if (startsWith(t, "not")) t else sprintf("%+.1f Gy", a - b)
    }
    dd_txt <- one(x$bed_dd[1], x$bed_dd[2])
    di_txt <- one(x$bed_di[1], x$bed_di[2])
    tagList(
      helpText(sprintf(paste("Δ values are relative to the comparison regimen chosen on Check a regimen.",
                             "HYPNO compared its test arm with its own control arm (66 Gy in 33 fractions",
                             "at 6 fractions/week), not with 70 Gy in 35 fractions. With the current",
                             "parameters, test arm minus control arm in tumor BED is %s under DI",
                             "and %s under DD."),
                       di_txt, dd_txt)),
      helpText(paste("HYPNO (792 patients, 75% with weekly cisplatin 35 mg/m², HPV not tested):",
                     "3-year locoregional control 50.7% vs 51.2%; grade 3+ late effects 18.8% vs 20.2%;",
                     "both passed a 10-percentage-point non-inferiority margin. Grade 3+ acute mucositis",
                     "50.9% (190/373) vs 54.7% (208/380). HYPNO tested one schedule; its result does not",
                     "by itself establish any other schedule.")),
      helpText(paste("HYHOPE (phase 1, 24 patients, favorable-risk HPV-positive oropharynx, reduced",
                     "elective volumes, 3 × weekly cisplatin 40 mg/m², designed against 60 Gy in 30",
                     "fractions): grade 3 oral mucositis 5/24, any acute grade 3 7/24, 2-year",
                     "locoregional recurrence 13.8% (95% CI 3.2–32%). Not a comparison for unselected HNSCC.")))
  })

  # Toxicity BEDs do not depend on the DD anchor, so the default anchor is used.
  hypno_caps <- reactive({
    h <- comparator_presets()$hypno_test
    a <- compute_all(h$m, h$d, h$T, params(), default_anchor(), regimen_calendar(h))
    list(early = a$bed_early, late = a$bed_late)
  })

  output$hypno_cap_note <- renderUI({
    sr <- search(); rf <- ref()
    if (isTRUE(sr$blocked) || input$early_mode %in% c("hypno", "fenwick")) return(NULL)
    e <- hypno_caps()$early
    r0 <- compute_all(rf$m, rf$d, rf$T, params(), anchor(), regimen_calendar(rf))$bed_early
    cap <- if (is.null(sr$cap)) r0 + checked("tol_early") else sr$cap
    if (!is.finite(e) || !is.finite(cap)) return(NULL)     # nothing to compare (audit item 4.2: this branched on a missing value)
    u <- early_unit()
    helpText(sprintf(paste("For comparison, HYPNO's 55 Gy in 20 fractions has early BED %.1f %s,",
                           "which is %s the current early limit of %.1f %s."),
                     e, u, if (e > cap + 1e-9) "above" else "within", cap, u))
  })

  # Settings shared by the candidate and agreement tabs: dose grid and toxicity
  # limits. A limit relative to the comparison is relative to each analysis's
  # own comparison (suggest_regimens computes it).
  tox_args <- reactive({
    early_mode <- input$early_mode
    validate(need(!(identical(input$early_model, "fitted") && identical(early_mode, "fowler")),
                  "The Fowler 2003 zone (59-61 Gy₁₀) belongs to Fowler's parameters and is not used with the trial-count fit. Choose another early limit, or switch the early-toxicity model back to Fowler 2003 on the main page."))
    late_mode <- choice_or("late_mode", "reference")
    cap <- switch(early_mode,
      fowler = fowler_zone(isTRUE(input$chemo))[1],
      hypno = hypno_caps()$early,
      NULL)
    late_cap <- if (late_mode == "hypno") hypno_caps()$late else NULL
    fenwick <- identical(early_mode, "fenwick")
    list(d_step = as.numeric(input$d_step), d_max = checked("d_max"),
         tol_early = if (is.null(cap) && !fenwick) checked("tol_early") else 0,
         tol_late = if (is.null(late_cap)) checked("tol_late") else 0,
         early_cap = cap, late_cap = late_cap, fenwick = fenwick)
  })

  # Candidate-tab settings, which only the candidate search uses.
  search_args <- reactive({
    rf <- ref()
    validate(need(input$m_range[1] < rf$m,
                  "The fraction range must include numbers below the comparison regimen."))
    m_hi <- min(input$m_range[2], rf$m - 1)
    cal <- calendar()
    c(list(m_range = input$m_range[1]:m_hi, criterion = input$criterion, rank_by = input$rank_by,
           min_gain = checked("min_gain"), min_days_saved = checked("min_days")),
      tox_args(),
      list(calendar = list(fx_per_week = cal$fx_per_week, start_weekday = cal$start_weekday)),
      if (!is.null(oar_search())) list(oar = attr(oar_search(), "settings")))
  })

  # The early limit's basis for an analysis with comparison rf: one decision for the limits text, both
  # searches and their downloads (audit of 2026-12-24, item 4.2).
  early_basis <- function(rf) early_limit_basis(params(), input$early_mode, rf,
                                                tol = if (identical(input$early_mode, "reference")) checked("tol_early") else 0,
                                                chemo = isTRUE(input$chemo), anchor = anchor())
  no_limit <- function(b) {
    s <- add_range_flags(empty_suggestions(), NULL)
    attr(s, "reason") <- paste0("early_limit_", b$code)
    attr(s, "reason_text") <- sprintf(paste("The early-toxicity limit is not available: %s. No search was run and no file is offered.",
                                            "Tumor and late values on Check a regimen are unaffected.%s"), b$reason,
                                      switch(b$code, missing_dates = " Correct the overall time or the calendar so that the dates give the stated time.",
                                             invalid_baseline = " Check the early-toxicity parameters, or choose another early limit. A calendar change does not correct this.", ""))
    s
  }
  empty_reason_text <- function(s, criterion) if (!is.null(attr(s, "reason_text"))) attr(s, "reason_text") else reason_text(attr(s, "reason"), criterion)
  search <- reactive({
    if (input$early_mode == "fowler" && !fowler_defaults()) {
      s <- empty_suggestions()
      attr(s, "reason") <- "fowler_params_changed"
      return(list(s = s, cap = NULL, blocked = TRUE))
    }
    b <- early_basis(ref())
    if (!b$usable) return(list(s = no_limit(b), cap = NULL, blocked = TRUE))
    args <- search_args()
    args$oar <- NULL
    args$oar_check <- oar_search()
    s <- add_range_flags(do.call(suggest_regimens, c(list(p = params(), ref = ref(), anchor = anchor()), args)), ref())
    list(s = s, cap = args$early_cap, late_cap = args$late_cap, blocked = FALSE)
  })
  suggestions <- reactive(search()$s)

  # One line naming what an analysis compares against and with which limits.
  limits_text <- function(rf) {
    p <- params(); ta <- tox_args()
    r0 <- compute_all(rf$m, rf$d, rf$T, p, anchor(), regimen_calendar(rf))
    u_e <- early_unit(); u_l <- bed_unit(p$ab_l)
    eb <- early_basis(rf)
    early <- if (!eb$usable) sprintf("not available (%s)", eb$reason) else
      if (isTRUE(ta$fenwick)) "Fenwick 2008 boundary (cell-kill BED, depends on overall time)" else
      if (is.null(ta$early_cap)) sprintf("%.2f %s (comparison %.2f + %g)", r0$bed_early + ta$tol_early, u_e, r0$bed_early, ta$tol_early) else
      sprintf("%.2f %s (%s)", ta$early_cap, u_e, if (input$early_mode == "hypno") "HYPNO 55 Gy/20, fixed" else "Fowler zone lower edge, fixed")
    late <- if (is.null(ta$late_cap)) sprintf("%.2f %s (comparison %.2f + %g)", r0$bed_late + ta$tol_late, u_l, r0$bed_late, ta$tol_late) else
      sprintf("%.2f %s (HYPNO 55 Gy/20, fixed)", ta$late_cap, u_l)
    sprintf("Early toxicity limit: %s. Late toxicity limit: %s. Dose grid: multiples of %s Gy up to %g Gy.",
            early, late, input$d_step, ta$d_max)
  }
  context_strip <- function(...) div(class = "alert alert-light", style = "padding: 0.5rem 0.75rem;", ...)
  regimen_txt <- function(r) sprintf("%d × %g Gy in %g days", r$m, r$d, r$T)
  days_txt <- function(n) sprintf("%g %s", n, if (n == 1) "day" else "days")

  output$search_context <- renderUI({
    rf <- ref(); an <- anchor(); p <- params()
    context_strip(sprintf(paste("Comparison: %s (Check a regimen). DD anchor: %s. Tumor α/β %g Gy, mucosa %g Gy,",
                                "late tissue %g Gy. Tumor criterion: change of at least %g Gy, and at least %s saved."),
                          regimen_txt(rf), regimen_txt(an), p$ab, p$ab_e, p$ab_l, checked("min_gain"), days_txt(checked("min_days"))),
                  tags$br(), if (isTRUE(search()$blocked)) "Early toxicity limit: not available (see below)." else limits_text(rf))
  })

  output$sens_context <- renderUI({
    r <- regimen(); rf <- ref(); an <- anchor()
    dd <- if (identical(params()$dd_mode, "fitted")) "DD: entered directly, not calibrated (the anchor is not used)" else
      sprintf("DD calibrated at the anchor %s", regimen_txt(an))
    context_strip(sprintf(paste("Regimen evaluated: %s (the regimen on Check a regimen, not a candidate row). Comparison: %s.",
                                "%s. Summary threshold: a change of at least %g Gy (the global tumor",
                                "threshold)."), regimen_txt(r), regimen_txt(rf), dd, checked("min_gain")))
  })

  output$search_note <- renderUI({
    p <- params(); sr <- search()
    if (isTRUE(sr$blocked)) return(NULL)
    early_txt <- if (identical(input$early_mode, "fenwick")) "cell-kill BED (α/β 10 Gy) at or below the Fenwick et al. 2008 boundary for its overall time" else
      if (is.null(sr$cap)) "early BED at most the comparison's plus the allowed excess" else
      if (input$early_mode == "hypno") sprintf("early BED at most %.1f %s (HYPNO 55 Gy/20 fractions, same acute model)", sr$cap, early_unit()) else
      sprintf("early BED at most %g Gy₁₀ (Fowler zone, lower edge%s)", sr$cap,
              if (isTRUE(input$chemo)) ", with concurrent chemotherapy" else "")
    late_txt <- if (is.null(sr$late_cap)) "late BED at most the comparison's plus the allowed excess" else
      sprintf("late BED at most %.1f %s (HYPNO 55 Gy/20 fractions)", sr$late_cap, bed_unit(p$ab_l))
    helpText(sprintf(paste("Searched: once-daily regimens on the candidate calendar (%s) with a dose per fraction above the",
                           "comparison's (multiples of %s Gy, up to %g Gy), %s, and %s. For each number",
                           "of fractions, the highest-ranked dose per fraction is listed; the ZIP download",
                           "also holds every qualifying regimen. Δ = regimen minus comparison. Rows above",
                           "%g Gy per fraction are above the largest fraction size among the published benchmark regimens (Check a regimen, All BED values).",
                           "The list depends strongly on the tumor repopulation settings (now %.2f Gy/day under DI)."),
                     calendar_text(candidate_calendar(calendar())), input$d_step, checked("d_max"), early_txt, late_txt, PRECEDENT_MAX_D,
                     p$lambda_di / p$alpha))
  })

  pretty_suggestions <- reactive({
    s <- suggestions()
    dd_col <- if (nrow(s) > 0 && all(is.na(s$d_dd))) rep("not available", nrow(s)) else s$d_dd
    vs <- regimen_text(ref()); p <- params()
    out <- data.frame(Fractions = s$m, `Gy per fraction` = s$d, Days = s$T, `Days saved` = ref()$T - s$T,
               `Fractions saved` = s$fractions_saved, `Total Gy` = s$total_dose,
               `Δ BED DI` = s$d_di, `Δ BED DD` = dd_col, `Credited by` = s$credited_by,
               `Δ early BED` = s$d_early, `Δ late BED` = s$d_late,
               `Early EQD2` = s$eqd2_early, `Late EQD2` = s$eqd2_late,
               `Early limit minus regimen` = s$early_slack, `Late limit minus regimen` = s$late_slack,
               flag = ifelse(s$beyond_precedent, "yes", ""),
               range = tumor_range_label(s),
               `Next dose step would exceed` = s$next_step, check.names = FALSE)
    names(out)[names(out) == "flag"] <- PRECEDENT_HEADER
    names(out)[names(out) == "range"] <- RANGE_HEADER
    for (k in c("DI", "DD", "early", "late")) {
      u <- switch(k, DI = , DD = bed_unit(p$ab), early = bed_unit(p$ab_e), late = bed_unit(p$ab_l))
      names(out)[names(out) == sprintf("Δ %s BED", k) | names(out) == sprintf("Δ BED %s", k)] <-
        sprintf("Δ %s vs %s (%s)", if (k %in% c("DI", "DD")) paste("BED", k) else paste(k, "BED"), vs, u)
    }
    out
  })

  output$suggest_msg <- renderUI({
    s <- suggestions()
    if (nrow(s) > 0) return(NULL)
    reason <- attr(s, "reason")
    msg <- function(...) div(class = "alert alert-info", ...)
    if (!is.null(reason)) return(msg(empty_reason_text(s, input$criterion)))
    if (identical(input$criterion, "both"))
      return(msg(paste(
        "No regimen in the searched range meets the selected minimum tumor BED change under both models",
        "and all other limits. An empty result is a valid outcome of this screen. The both-model screen (below) uses",
        "the global comparison and threshold by default, and you can override them there. An allowed BED loss",
        "changes the hypothesis being screened. To explore an allowed loss here, explicitly enter a negative minimum change.",
        "\u201cDI or DD model\u201d requires the threshold under at least one evaluable model. It can include",
        "regimens that fail the threshold under the other model. Changing these settings changes the",
        "hypothesis being screened.")))
    msg("No regimen in the searched range meets all limits with these settings.",
        "This is a result, not an error: with these parameters, shortening the course costs",
        "tumor BED faster than the limits allow.",
        if (input$criterion != "either") "Options: require the change under 'DI or DD model'," else "Options:",
        "allow a tumor BED loss (a negative minimum change), lower the days saved,",
        "or choose another early or late limit.")
  })

  output$suggest_table <- renderDT({
    s <- pretty_suggestions()
    two_dp <- c("Gy per fraction", "Total Gy", grep("^Δ ", names(s), value = TRUE), "Early EQD2", "Late EQD2",
                "Early limit minus regimen", "Late limit minus regimen")
    two_dp <- two_dp[vapply(s[two_dp], is.numeric, logical(1))]
    datatable(s, rownames = FALSE, fillContainer = FALSE,
              options = list(pageLength = 15, dom = "tip", scrollX = TRUE)) |>
      formatRound(two_dp, 2)
  })

  # Interface choices saved with an export. They do not change the result, so
  # an invalid Results-tab regimen is recorded as absent rather than blocking.
  export_context <- function() {
    list(comparator = choice_or("comparator", "custom"), preset = active_profile(),
         early_mode = input$early_mode, late_mode = choice_or("late_mode", "reference"),
         chemo = isTRUE(input$chemo), calendar = calendar(), dd_mode = choice_or("dd_mode", "calibrated"),
         regimen_evaluated = tryCatch(regimen(), error = function(e) NULL))
  }

  scenario <- reactive({
    sr <- search()
    validate(need(!isTRUE(sr$blocked), "Nothing to export with the current settings."))
    build_scenario(p = params(), ref = ref(), anchor = anchor(), search = search_args(),
                   context = export_context(), analysis = "candidate", code = CODE_AT_LOAD)
  })

  output$download <- downloadHandler(
    filename = function() export_filename("candidate", scenario_id(scenario())),
    content = function(file) {
      s <- suggestions()
      write_export_zip(file, scenario(), s, attr(s, "feasible"))
    },
    contentType = "application/zip")

  output$suggest_plot <- renderPlot({
    s <- suggestions()
    validate(need(nrow(s) > 0, ""))
    long <- rbind(data.frame(m = s$m, delta = s$d_di, Model = "DI"),
                  data.frame(m = s$m, delta = s$d_dd, Model = "DD"))
    long <- long[!is.na(long$delta), ]
    ggplot(long, aes(m, delta, colour = Model, shape = Model, linetype = Model)) +
      geom_hline(yintercept = 0, colour = "grey40") +
      geom_line() + geom_point(size = 3) +
      scale_colour_manual(values = c(DI = "#0072B2", DD = "#D55E00")) +   # Okabe-Ito, colorblind-safe
      scale_shape_manual(values = c(DI = 16, DD = 17)) +
      scale_linetype_manual(values = c(DI = "solid", DD = "dashed")) +
      labs(x = "Number of fractions (listed dose per fraction for each)",
           y = sprintf("Tumor BED minus %s (%s)", regimen_text(ref()), bed_unit(params()$ab)),
           title = "Tumor BED difference from the comparison for the listed regimens") +
      theme_minimal(base_size = 15) +
      theme(axis.title = element_text(face = "bold"), legend.position = "top")
  })

  # The screen's comparison, with ITS OWN calendar (audit of 2026-12-24, item 4.1). The calendar used
  # to be dropped here, so the comparison's early exposure was computed on Monday, five fractions a
  # week, whatever its dates were; a six-a-week comparison then had no evaluable trial-count exposure.
  agree_ref <- reactive({
    r <- if (identical(input$agree_cmp, "hypno_test")) comparator_presets()$hypno_test else ref()
    list(m = r$m, d = r$d, T = r$T, calendar = regimen_calendar(r))
  })
  agree_anchor <- reactive(fixed_anchor())

  # Arguments of the agreement search: the shared toxicity settings and the
  # agreement tab's own fraction range and days saved.
  agree_args <- reactive({
    validate(need(!(input$early_mode == "fowler" && !fowler_defaults()),
                  "The Fowler limit needs Fowler's acute parameters. Restore them or choose another early limit."))
    rf <- agree_ref()
    validate(need(rf$m > 1, "The comparison needs at least 2 fractions."))
    # The candidates' calendar is the one the custom search uses (audit item 4.1): it was omitted here,
    # so this screen silently searched Monday, five fractions a week.
    cal <- candidate_calendar(calendar())
    c(list(m_range = 1:(rf$m - 1), min_days_saved = checked("agree_days")), tox_args(),
      list(calendar = list(fx_per_week = cal$fx_per_week, start_weekday = cal$start_weekday)),
      list(oar_check = oar_search()))
  })
  # The both-model screen's threshold: the global one unless explicitly overridden.
  agree_threshold <- reactive(if (identical(input$agree_threshold_mode, "own")) checked("agree_margin") else checked("min_gain"))
  output$agree_override <- renderUI({
    o <- c(if (identical(input$agree_cmp, "hypno_test")) sprintf("comparison %s instead of the global %s",
                                                                regimen_text(agree_ref()), regimen_text(ref())),
           if (identical(input$agree_threshold_mode, "own")) sprintf("threshold %g Gy instead of the global %g Gy",
                                                                    agree_threshold(), checked("min_gain")))
    if (length(o)) div(class = "alert alert-warning bed-override", tags$strong("Override on this page: "),
                       paste(o, collapse = "; "), ".")
  })

  agreement <- reactive({
    b <- early_basis(agree_ref())
    if (!b$usable) return(no_limit(b))
    add_range_flags(do.call(agreement_regimens, c(list(p = params(), ref = agree_ref(), anchor = agree_anchor(),
                                                   margin = agree_threshold()), agree_args())), agree_ref())
  })

  output$agree_note <- renderUI({
    rf <- agree_ref(); p <- params(); an <- agree_anchor()
    helpText(sprintf(paste("Comparison: %d × %g Gy in %g days. DD anchor: %d × %g Gy in %g days (%s).",
                           "Toxicity limits: as chosen in the search above (a limit relative to the comparison",
                           "is relative to this regimen). DI accelerated repopulation starts on day %g, so a course",
                           "ending well before that day gains little from further shortening under DI.%s Under DD,",
                           "onset and rate depend on cell killing, so shortening can save part of the repopulation or",
                           "cost more, depending on the regimen."),
                     rf$m, rf$d, rf$T, an$m, an$d, an$T,
                     "fixed", p$Tk,
                     if (p$g > 0) sprintf(" Background growth g still gives %.3f %s per day saved, before and after that day.",
                                          p$g / p$alpha, bed_unit(p$ab)) else ""))
  })

  output$agree_context <- renderUI({
    rf <- agree_ref()
    context_strip(sprintf(paste("Comparison: %s on its own calendar (%s; %s). Candidates: %s, as in the custom search.",
                                "Allowed change: at least %g Gy under both models, and at least %s saved."),
                          regimen_txt(rf), calendar_text(regimen_calendar(rf)),
                          if (identical(input$agree_cmp, "hypno_test")) "override: HYPNO test arm" else "the global comparison",
                          calendar_text(candidate_calendar(calendar())),
                          agree_threshold(), days_txt(checked("agree_days"))),
                  tags$br(), limits_text(rf))
  })

  output$agree_msg <- renderUI({
    a <- agreement()
    if (nrow(a) > 0) return(NULL)
    reason <- attr(a, "reason")
    div(class = "alert alert-info",
        if (!is.null(reason)) empty_reason_text(a, "both") else
          paste("No regimen meets the allowed change under both models within the toxicity limits.",
                "Try a more negative allowed change, fewer days saved, or another toxicity limit."))
  })

  output$agree_table <- renderTable({
    a <- agreement()
    validate(need(nrow(a) > 0, ""))
    p <- params()
    rng <- function(lo, hi) ifelse(is.na(lo), "not evaluable", sprintf("%+.2f to %+.2f", lo, hi))
    counts <- ifelse(a$n_invalid > 0,
                     sprintf("%d of %d evaluable settings (%d of %d not evaluable)", a$n_pass_both, a$n_valid_both,
                             a$n_invalid, a$n_scenarios),
                     sprintf("%d of %d settings", a$n_pass_both, a$n_valid_both))
    data.frame(Fractions = sprintf("%d", a$m), `Gy per fraction` = sprintf("%.2f", a$d),
               Days = sprintf("%g", a$T), `Total Gy` = sprintf("%.2f", a$total_dose),
               `Δ BED DI vs the screen's comparison` = fmt(a$d_di, TRUE), `Δ BED DD vs the screen's comparison` = fmt(a$d_dd, TRUE),
               `Δ DI over evaluable settings` = rng(a$d_di_min, a$d_di_max),
               `Δ DD over evaluable settings` = rng(a$d_dd_min, a$d_dd_max),
               `Selected parameter settings with both ≥ allowed change` = counts,
               `DD onset (day)` = ifelse(is.finite(a$dd_onset), sprintf("%.1f", a$dd_onset), "none"),
               `Ends before DI onset` = ifelse(a$before_di_onset, "yes", "no"),
               `Early BED` = sprintf("%.2f %s", a$bed_early, bed_unit(p$ab_e)),
               `Late BED` = sprintf("%.2f %s", a$bed_late, bed_unit(p$ab_l)),
               flag = ifelse(a$beyond_precedent, "yes", ""), range = tumor_range_label(a),
               check.names = FALSE) |> (\(x) { names(x)[names(x) == "flag"] <- PRECEDENT_HEADER; names(x)[names(x) == "range"] <- RANGE_HEADER; x })()
  }, striped = TRUE, bordered = TRUE)

  scenario_agree <- reactive({
    b <- early_basis(agree_ref())
    validate(need(b$usable, paste0("Nothing to export: the early-toxicity limit is not available (", b$reason, ").")))
    args <- c(agree_args(), list(criterion = "both", rank_by = "worst", min_gain = agree_threshold()))
    args$oar_check <- NULL
    if (!is.null(oar_search())) args$oar <- attr(oar_search(), "settings")
    build_scenario(p = params(), ref = agree_ref(), anchor = agree_anchor(), search = args,
                   context = c(export_context(), list(agree_cmp = input$agree_cmp)),
                   analysis = "agreement",
                   agreement = list(margin = agree_threshold(), ab_values = SCENARIO_AB_VALUES),
                   code = CODE_AT_LOAD)
  })

  output$download_agree <- downloadHandler(
    filename = function() export_filename("agreement", scenario_id(scenario_agree())),
    content = function(file) {
      a <- agreement()
      write_export_zip(file, scenario_agree(), a, attr(a, "feasible"))
    },
    contentType = "application/zip")

  sens <- reactive(sensitivity_table(regimen(), ref(), anchor(), params()))

  output$sens_summary <- renderUI({
    st <- sens(); mg <- checked("min_gain")
    n <- nrow(st)
    di_n <- sum(st$valid_di & st$d_di >= mg - 1e-9, na.rm = TRUE)
    dd_n <- sum(st$valid_dd & st$d_dd >= mg - 1e-9, na.rm = TRUE)
    bad <- n - sum(st$valid_di & st$valid_dd)
    tags$p(sprintf(paste("Tumor BED change at least %g Gy (the global tumor threshold):",
                         "%d of %d evaluable parameter settings under DI, %d of %d evaluable parameter settings under DD.%s",
                         "These selected parameter settings are not independent confirmations or a probability sample.",
                         "%s Uncertainty intervals are not calculated."),
                   mg, di_n, sum(st$valid_di), dd_n, sum(st$valid_dd),
                   if (bad > 0) sprintf(paste(" %d of %d settings are not evaluable under at least one model",
                                              "(a comparison or regimen BED is not positive, or DD is unavailable)."),
                                        bad, n) else "",
                   if (identical(params()$dd_mode, "fitted"))
                     paste("DD uses its directly entered \u03b1, onset constant and growth in every setting and is not",
                           "calibrated to DI. Between settings it changes only through presets that set the DD maximum rate.") else
                     paste("Within each setting, DI and DD share \u03b1 and DD is calibrated to DI at the anchor. \u03b1 and",
                           "the calibrated constant can differ between settings.")))
  })

  show_delta <- function(d, reason) {
    ifelse(reason == "ok", sprintf("%+.2f", d),
      ifelse(reason == "negative_reference", "not evaluable (comparison BED ≤ 0)",
        ifelse(reason == "negative_candidate", "not evaluable (regimen BED ≤ 0)", "not available (no DD calibration)")))
  }

  output$sens_table <- renderTable({
    st <- sens()
    data.frame(Preset = unname(PRESET_SHORT[st$preset]), `Tumor α/β (Gy)` = sprintf("%g", st$ab),
               `α (1/Gy)` = sprintf("%.3g", st$alpha), `DI loss (Gy/day)` = sprintf("%.2f", st$lambda_di / st$alpha),
               `DI onset (day, inclusive)` = sprintf("%g", st$Tk),
               `DD max rate (1/day)` = sprintf("%.3g%s", st$lambda_dd, ifelse(st$lambda_dd_inherited, " (Model settings)", "")),
               `g (1/day)` = sprintf("%g", st$g),
               `Δ BED DI` = show_delta(st$d_di, st$reason_di), `Δ BED DD` = show_delta(st$d_dd, st$reason_dd),
               check.names = FALSE)
  }, striped = TRUE, bordered = TRUE)

  output$sens_tox <- renderTable({
    r <- regimen(); rf <- ref(); p <- params(); b <- both()
    data.frame(Quantity = c("Early BED (current acute parameters)", "Late BED, α/β 2 Gy",
                            "Late BED, α/β 3 Gy", "Late BED, α/β 4 Gy"),
               `Δ (regimen − comparison)` = fmt(c(b$bed_early[1] - b$bed_early[2],
                 bed_late(r$m, r$d, 2) - bed_late(rf$m, rf$d, 2),
                 bed_late(r$m, r$d, 3) - bed_late(rf$m, rf$d, 3),
                 bed_late(r$m, r$d, 4) - bed_late(rf$m, rf$d, 4)), TRUE), check.names = FALSE)
  }, striped = TRUE, bordered = TRUE)

  # --- version 3: shared settings, modules, banner, report card, comparison ----

  # Everything the modules need, from one place.
  settings <- reactive({
    ta <- tox_args()
    list(p = params(), regimen = regimen(), ref = ref(), threshold = checked("min_gain"),
         early_mode = input$early_mode, late_mode = choice_or("late_mode", "reference"),
         tol_early = ta$tol_early, tol_late = ta$tol_late, calendar = calendar(),
         d_step = as.numeric(input$d_step), d_max = checked("d_max"),
         m_range = input$m_range[1]:max(input$m_range[1], min(input$m_range[2], ref()$m - 1)),
         min_days = checked("min_days"))
  })
  oar <- oar_server("oar", settings)
  # The organ policy of every search (entered as % of prescription, and only
  # when the box on the Organs at risk page is ticked). NULL means not applied.
  # When it is applied, an invalid organ input or an entered organ without a
  # verified constraint blocks the searches with the reason; it never turns
  # into "no check".
  oar_policy <- reactive({
    applied <- isTRUE(input[["oar-use_in_search"]]) && identical(input[["oar-mode"]], "percent")
    if (!applied) return(NULL)
    o <- tryCatch(oar(), error = function(e) e)
    if (inherits(o, "error"))
      validate(need(FALSE, paste("Organ limits are applied (Organs at risk page), but an organ input is invalid:",
                                 conditionMessage(o), "Correct it, or untick the box to search without organ limits.")))
    if (length(o$percents) == 0) return(NULL)
    lib <- load_constraints()
    miss <- names(o$percents)[vapply(names(o$percents), function(k) is.null(pick_constraint(lib, k, o$library)), logical(1))]
    if (length(miss))
      validate(need(FALSE, sprintf(paste("Organ limits are applied, but %s %s no verified constraint in the %s library.",
                                         "Clear %s, or choose another constraint source."),
                                   paste(OAR_ORGANS$label[match(miss, OAR_ORGANS$key)], collapse = ", "),
                                   if (length(miss) > 1) "have" else "has", o$library,
                                   if (length(miss) > 1) "those doses" else "its dose")))
    # The library actually read is kept with its SHA-256, so the searches, the uncertainty page and every
    # export use and record the same rules (review P1.1, 2026-12-16).
    list(library = o$library, percents = o$percents, ab = o$ab, coverage = oar_coverage(lib, o$percents, o$library),
         lib = lib, constraints_sha256 = attr(lib, "sha256"))
  })
  unc_server("unc", settings, oar_policy)
  oar_search <- reactive({
    pol <- oar_policy()
    if (is.null(pol)) return(NULL)
    build_oar_check(pol$lib, pol$percents, pol$library, pol$ab)
  })

  output$banner <- renderUI({
    r <- tryCatch(regimen(), error = function(e) NULL); rf <- tryCatch(ref(), error = function(e) NULL)
    if (is.null(r) || is.null(rf)) return(div(class = "alert alert-danger", "Check the regimen inputs."))
    p <- params(); an <- anchor()
    dd <- if (identical(p$dd_mode, "fitted")) "DD values entered directly (not calibrated)" else sprintf("DD calibrated at %s", regimen_text(an))
    sup <- tumor_data_support()
    rng_txt <- both_range_text(r, rf, sup)
    extrap <- if (length(rng_txt)) tags$div(tags$strong("Extrapolation: "), paste0(paste(rng_txt, collapse = "; "), "."))
    div(class = "alert alert-primary", style = "padding:0.45rem 0.8rem; margin-bottom:0.5rem;",
        tags$strong("Evaluating "), regimen_text(r), tags$strong(" against "), regimen_text(rf),
        sprintf(" · tumor threshold %+g Gy · %s · tumor values: %s", checked("min_gain"), dd,
                PROFILE_NAMES[[active_profile()]]),
        tags$div(class = "v4-banner-early", paste0(early_model_text(p), ". "),
                 actionLink("banner_early", "Change the early-toxicity model on the main page")), extrap)
  })

  # The evaluated regimen's and the comparison's range texts (audit of 2026-12-24, item 6.1: the comparison
  # was not checked, so 20 x 2.4 Gy against a 55-day comparison showed no warning).
  both_range_text <- function(r, rf, sup = tumor_data_support()) {
    cmp <- tumor_range_text(rf$d, rf$T, sup)
    c(tumor_range_text(r$d, r$T, sup), if (length(cmp)) paste("comparison:", cmp))
  }
  limit_values <- reactive({
    ta <- tox_args(); rf <- ref(); p <- params()
    r0 <- compute_all(rf$m, rf$d, rf$T, p, anchor(), regimen_calendar(rf))
    early <- if (isTRUE(ta$fenwick)) NA_real_ else if (is.null(ta$early_cap)) r0$bed_early + ta$tol_early else ta$early_cap
    late <- if (is.null(ta$late_cap)) r0$bed_late + ta$tol_late else ta$late_cap
    list(early = early, late = late, fenwick = isTRUE(ta$fenwick), eval = early_eval())
  })
  # The early limit of the evaluated regimen, from the one shared evaluator (review of 2026-12-23, item 2.2).
  early_eval <- reactive({
    early_limit_eval(params(), input$early_mode, regimen(), ref(), tol = checked("tol_early"),
                     chemo = isTRUE(input$chemo), anchor = anchor())
  })
  output$early_limit_value <- renderUI({
    e <- early_limit_eval(params(), input$early_mode, ref(), ref(), tol = checked("tol_early"), chemo = isTRUE(input$chemo), anchor = anchor())
    helpText(if (identical(input$early_mode, "fenwick")) "Value: depends on each regimen's overall time (Fenwick boundary on cell-kill BED)." else
      if (is.na(e$threshold)) sprintf("Not available: %s.", e$reason) else sprintf("Value now: %.2f %s.", e$threshold, e$unit))
  })
  # The late limit's value is computed by itself (audit item 4.3): an early limit that is not available
  # used to blank this late value too.
  output$late_limit_value <- renderUI({
    rf <- ref(); p <- params()
    late <- if (identical(choice_or("late_mode", "reference"), "hypno")) { h <- comparator_presets()$hypno_test; bed_late(h$m, h$d, p$ab_l) } else
      bed_late(rf$m, rf$d, p$ab_l) + checked("tol_late")
    helpText(sprintf("Value now: %.2f %s.", late, bed_unit(p$ab_l)))
  })

  output$cisplatin_context <- renderUI({
    r <- regimen(); rf <- ref()
    wk <- function(T) ceiling(T / 7)
    helpText(sprintf(paste("Context only: with weekly cisplatin the evaluated course spans %d treatment weeks",
                           "(%d for the comparison). HYPNO gave 4 vs 5 weekly courses. Cumulative cisplatin is not modeled."),
                     wk(r$T), wk(rf$T)))
  })

  output$dd_warning0 <- renderUI(dd_message())

  # Report card: one row per quantity, with value, difference, limit and status.
  output$report <- renderTable({
    b <- both(); r <- regimen(); rf <- ref(); p <- params(); lv <- limit_values()
    vs <- regimen_text(rf)
    unc <- tryCatch({
      di <- load_draws("di"); dd <- load_draws("dd")
      summarize_draws(data.frame(m = r$m, d = r$d, T = r$T),
                      tumor_deltas(data.frame(m = r$m, d = r$d, T = r$T), rf, di, dd))
    }, error = function(e) NULL)
    rng <- function(med, lo, hi) if (is.null(unc)) "not available" else sprintf("%s (%s to %s)", fmt_half(med), fmt_half(lo), fmt_half(hi))
    st <- function(x, lim) if (is.na(x) || is.na(lim)) "not available" else if (x <= lim + 1e-9) sprintf("within (limit %.1f)", lim) else sprintf("exceeds (limit %.1f)", lim)
    dd_same <- !identical(p$dd_mode, "fitted") && isTRUE(all.equal(c(rf$m, rf$d, rf$T), c(anchor()$m, anchor()$d, anchor()$T)))
    early_st <- early_limit_text(lv$eval)
    rows <- data.frame(
      Quantity = c(sprintf("Tumor BED, DI (%s)", bed_unit(p$ab)), sprintf("Tumor BED, DD (%s)", bed_unit(p$ab)),
                   sprintf("Acute mucosal BED (%s)", bed_unit(p$ab_e)), sprintf("Late BED at the prescription dose (%s)", bed_unit(p$ab_l))),
      `This regimen` = fmt(c(b$bed_di[1], b$bed_dd[1], b$bed_early[1], b$bed_late[1])),
      Comparison = c(fmt(b$bed_di[2]), paste0(fmt(b$bed_dd[2]), if (dd_same) " (equal to DI by calibration)" else ""),
                     fmt(b$bed_early[2]), fmt(b$bed_late[2])),
      d = c(tumor_delta_txt(b$bed_di[1], b$bed_di[2]), tumor_delta_txt(b$bed_dd[1], b$bed_dd[2]),
            fmt(b$bed_early[1] - b$bed_early[2], TRUE), fmt(b$bed_late[1] - b$bed_late[2], TRUE)),
      u = c(if (is.null(unc)) "not available" else rng(unc$di_median, unc$di_q10, unc$di_q90),
            if (is.null(unc)) "not available" else paste(rng(unc$dd_median, unc$dd_q10, unc$dd_q90), "(calibrated DD)"),
            "see Uncertainty page", "see Uncertainty page"),
      `Limit and status` = c(tumor_threshold_txt(b$bed_di[1], b$bed_di[2], checked("min_gain")),
                             tumor_threshold_txt(b$bed_dd[1], b$bed_dd[2], checked("min_gain")),
                             early_st, st(b$bed_late[1], lv$late)),
      check.names = FALSE)
    names(rows)[4:5] <- c(sprintf("Δ vs %s", vs), "Verified-trial refit 2026-10-25: Δ median (80% range), Gy at each draw's α/β")
    o <- tryCatch(oar()$table, error = function(e) e)
    if (inherits(o, "error")) {
      rows <- rbind(rows, stats::setNames(data.frame("Organs at risk", "", "", "", "",
                                                     paste("not assessed: an organ input is invalid.", conditionMessage(o))), names(rows)))
    } else if (!is.null(o)) {
      o <- o[o$entered, ]
      if (nrow(o)) {
        mean_m <- o$metric == "Dmean"
        rows <- rbind(rows, data.frame(
          Quantity = ifelse(mean_m, sprintf("%s, mean physical dose (Gy)", o$organ),
                            sprintf("%s, maximum EQD2 (Gy, α/β %g)", o$organ, o$ab)),
          # A DVH-based value is an interval (review P1.4): show both bounds in the compared quantity.
          `This regimen` = ifelse(is.na(o$planned_physical), "",
            ifelse(!is.na(o$planned_lo) & o$planned_lo != o$planned_hi,
                   sprintf("%.2f to %.2f (DVH resolution)", ifelse(mean_m, o$planned_lo, eqd2_physical(o$planned_lo, r$m, o$ab)),
                           ifelse(mean_m, o$planned_hi, eqd2_physical(o$planned_hi, r$m, o$ab))),
                   sprintf("%.1f", ifelse(mean_m, o$planned_physical, o$planned_eqd2)))),
          Comparison = "", d = "", u = "",
          `Limit and status` = paste0(
            ifelse(is.na(o$limit_physical), o$status,
                   sprintf("%s (limit %s%.1f)", o$status, o$operator, ifelse(mean_m, o$limit_physical, o$limit_eqd2))),
            # audit 2026-10-26: the status alone can hide an alpha/beta-dependent result or the
            # cross-fractionation limitation of a physical mean comparison
            ifelse(mean_m, "; physical source limit, the effect of the changed fractionation is not validated",
                   ifelse(nzchar(o$flip), paste0("; over the α/β range: ", o$flip), "")),
            # a scaled DVH is a projection, never the source plan (review of 2026-12-23, item 2.3)
            if (identical(tryCatch(oar()$dvh_use$mode, error = function(e) NULL), "projection")) "; PROJECTION from a scaled DVH, not a measured plan" else ""),
          check.names = FALSE) |>
          stats::setNames(names(rows)))
      }
    }
    rows
  }, striped = TRUE, bordered = TRUE)

  output$report_notes <- renderUI({
    r <- regimen(); sup <- tumor_data_support()
    rng_txt <- both_range_text(r, ref(), sup)
    tagList(
      if (length(rng_txt))
        div(class = "alert alert-warning", paste0(paste(rng_txt, collapse = "; "),
                                                  ": tumor BED differences here are extrapolations beyond the trials the models were fitted to.")),
      if (isTRUE(tryCatch(any(oar()$table$entered), error = function(e) FALSE)))
        helpText(oar_coverage_text(oar()$coverage)),
      helpText("The refit column uses its own fitted parameters. It does not show uncertainty around the preset selected in Model settings."),
      helpText("Organ rows appear when organ doses are entered on the Organs at risk page. The refit column applies the",
               sprintf(paste("refit's parameter draws (not the Model settings values) to the same two regimens: DI posterior draws and",
                             "calibrated-DD draws, fitted to %d arms of %d randomized trials (%s). Its BED differences use each",
                             "draw's α/β, so they are not in Gy₁₀."), sup$n_arms, sup$n_studies, sup$file)))
  })

  # Compare regimens side by side (quantities as rows).
  output$compare_table <- renderTable({
    p <- params(); rf <- ref(); r <- regimen(); a <- anchor()
    # The evaluated regimen keeps its own calendar (review of 2026-12-23, item 2.1): without it a
    # six-day week lost its dates here and the trial-count fit showed no early BED.
    regs <- list(c(list(name = paste("Evaluated:", regimen_text(r))), r[c("m", "d", "T", "calendar")]))
    for (k in 1:3) {
      m <- checked(sprintf("cmp%d_m", k)); d <- checked(sprintf("cmp%d_d", k))
      regs[[length(regs) + 1]] <- list(name = sprintf("%s: %s", LETTERS[k], regimen_text(list(m = m, d = d, T = overall_time(m)))),
                                       m = m, d = d, T = overall_time(m))
    }
    bm <- benchmark_regimens()
    bcal <- benchmark_calendars(bm)
    for (i in seq_len(nrow(bm))) regs[[length(regs) + 1]] <- list(name = bm$name[i], m = bm$m[i], d = bm$d[i], T = bm$T[i],
                                                                  calendar = bcal[[i]])
    r0 <- compute_all(rf$m, rf$d, rf$T, p, a, regimen_calendar(rf))
    cols <- lapply(regs, function(x) {
      v <- compute_all(x$m, x$d, x$T, p, a, regimen_calendar(x))
      c(sprintf("%d × %g Gy", x$m, x$d), sprintf("%g", x$m * x$d), sprintf("%g", x$T),
        tumor_delta_txt(v$bed_di, r0$bed_di), tumor_delta_txt(v$bed_dd, r0$bed_dd),
        if (is.na(v$bed_early)) "not available (needs the treatment dates)" else sprintf("%.1f", v$bed_early), sprintf("%.1f", v$bed_late),
        if (outside_tumor_dose(x$d)) "yes" else "no", if (outside_tumor_time(x$T)) "yes" else "no")
    })
    out <- data.frame(Quantity = c("Schedule", "Total dose (Gy)", "Overall time (days)",
                                   sprintf("Δ tumor BED DI vs %s (%s)", regimen_text(rf), bed_unit(p$ab)),
                                   sprintf("Δ tumor BED DD vs %s (%s)", regimen_text(rf), bed_unit(p$ab)),
                                   sprintf("Acute BED (%s)", bed_unit(p$ab_e)), sprintf("Late BED (%s)", bed_unit(p$ab_l)),
                                   "Dose per fraction outside the tumor data", "Overall time outside the tumor data"),
                      do.call(cbind, cols), check.names = FALSE)
    names(out)[-1] <- vapply(regs, `[[`, "", "name")
    out
  }, striped = TRUE, bordered = TRUE)

  output$about <- renderUI({
    txt <- paste(readLines("about.md", encoding = "UTF-8", warn = FALSE), collapse = "\n")
    txt <- gsub("{{VERSIONS}}", sprintf("Version %s of the Custom BED calculator (equations %s, selection rules %s, scenario set %s, uncertainty %s, organs %s).",
                                        APP_VERSION, EQUATION_VERSION, SELECTION_VERSION, SCENARIO_SET_VERSION, UNCERTAINTY_VERSION, OAR_VERSION),
                txt, fixed = TRUE)
    txt <- gsub("{{REFIT_BRIEF}}", paste(readLines("refit_in_brief.md", encoding = "UTF-8", warn = FALSE)[-1],
                                          collapse = "\n"), txt, fixed = TRUE)
    rev <- deployed_revision_text()
    txt <- gsub("{{REVISION}}", rev, txt, fixed = TRUE)
    withMathJax(HTML(markdown::mark(text = txt, options = "+latex_math")))
  })

  # --- version 4: menu navigation and the main page --------------------------
  go_to <- function(page) {
    nav_select("section", page)
    session$sendCustomMessage("v4-top", TRUE)   # each page opens at its top
  }
  observeEvent(input$go_home, go_to("home"))
  observeEvent(input$banner_early, go_to("home"))
  for (title in names(V4_MENU)) local({
    page <- title; slug <- V4_MENU[[title]]
    observeEvent(input[[paste0("go_", slug)]], go_to(page))
    observeEvent(input[[paste0("back_", slug)]], go_to("home"))
  })
  observeEvent(input$open_settings, {
    go_to("Settings and sources"); nav_select("settings_tabs", "Model settings"); sidebar_toggle("menu", open = TRUE)
  })
  observeEvent(input$open_menu, sidebar_toggle("menu", open = TRUE))

  # The three main-page limits (version 4.4.0); the defaults when the inputs are absent.
  # While a box is empty or out of range (for example in the middle of retyping a number)
  # the page keeps the last valid limits and says so beside the boxes, so the list and the
  # plot never go blank.
  last_margins <- reactiveVal(V4_MARGINS)
  margins_msg <- reactiveVal(NULL)
  observe({
    # A box not yet bound (NULL) keeps the limit in use; an empty box arrives as NA and is reported.
    v <- function(id, k) if (is.null(input[[id]])) isolate(last_margins())[[k]] else input[[id]]
    mg <- tryCatch(v4_check_margins(v("home_m_tumor", "tumor"), v("home_m_early", "early"), v("home_m_late", "late")),
                   error = function(e) e)
    if (inherits(mg, "error")) margins_msg(conditionMessage(mg)) else {
      margins_msg(NULL)
      if (!identical(mg, isolate(last_margins()))) last_margins(mg)
    }
  })
  margins <- reactive(last_margins())
  output$home_m_msg <- renderUI({
    msg <- margins_msg()
    if (is.null(msg)) return(NULL)
    mg <- margins()
    tags$span(class = "text-danger small", msg, sprintf("Still using %g, %g and %g.", mg$tumor, mg$early, mg$late))
  })
  observeEvent(input$home_m_reset, for (k in c("tumor", "early", "late"))
    updateNumericInput(session, paste0("home_m_", k), value = V4_MARGINS[[k]]))
  home <- reactive(v4_regimens(home_params(), anchor(), margins = margins()))
  hypno_early <- reactive({
    hy <- comparator_presets()$hypno_test
    compute_all(hy$m, hy$d, hy$T, home_params(), anchor(), regimen_calendar(hy))$bed_early
  })
  data_support <- tumor_data_support()
  # One evaluated snapshot of the main list: inputs, draws (read once), points with support,
  # summary and scenario. The page, the download file name and every file in the ZIP use it,
  # so an export can never mix support from one draw state with a scenario from another
  # (review 6.2, 2026-11-09). While the draws are unavailable the snapshot is re-evaluated
  # after the retry interval, so a recovery updates the page and the export together.
  home_snapshot <- reactive({
    dr <- v4_draws()
    if (is.null(dr)) invalidateLater((V4_DRAWS_RETRY_SEC + 1) * 1000)
    mg <- home()$margins
    r <- main_compute(home_params(), anchor(), dr, data_support, margins = mg)
    sc <- main_scenario(home_params(), anchor(), dr, data_support, code = CODE_AT_LOAD, margins = mg)
    list(r = r, sc = sc, id = main_id(sc))
  })
  # Qualifying grid points with their refit support, and the summary rows.
  home_points <- reactive(home_snapshot()$r$points)
  home_rows <- reactive(home_snapshot()$r$summary)

  # Lead and criteria in the units of the current alpha/beta values (review F02 of 2026-10-31).
  output$home_intro <- renderUI({
    p <- home_params(); mg <- margins()
    u_t <- bed_unit(p$ab); u_e <- bed_unit(p$ab_e); u_l <- bed_unit(p$ab_l)
    tagList(
      p(class = "lead", sprintf(paste(
        "Schedules of 5 fractions a week with at least 5 fractions fewer than the standard. Their modeled tumor dose is",
        "at most %g %s below the standard 35 × 2 Gy (about %.1f Gy in 2-Gy fractions at tumor α/β %g Gy), and their",
        "modeled early and late side-effect doses are at most %g %s and %g %s above it. These are candidates for a",
        "trial, not equivalent schedules."), mg$tumor, u_t, v4_margin_eqd2(mg$tumor, p$ab), p$ab, mg$early, u_e,
        mg$late, u_l)),
      div(class = "v4-criteria",
        tags$strong("Each regimen listed meets all three conditions, compared with 35 × 2 Gy in 47 days:"),
        tags$ol(
          tags$li(tags$b("Tumor:"), sprintf(paste(" biologically effective dose (BED) at most %g %s below the standard,",
                                                  "under at least one of the two tumor models."), mg$tumor, u_t)),
          tags$li(tags$b("Early side effects"), sprintf(" (acute mucositis): BED at most %g %s above the standard.", mg$early, u_e)),
          tags$li(tags$b("Late side effects:"), sprintf(" BED at most %g %s above the standard, at the prescription dose.", mg$late, u_l)))))
  })

  output$home_settings <- renderUI({
    p <- home_params(); d <- DEF
    keys <- setdiff(intersect(names(d), names(p)), "clock_e")
    same <- isTRUE(all.equal(unlist(p[keys]), unlist(d[keys]), tolerance = 1e-9)) &&
      identical(p$clock_e, d$clock_e) && identical(p$dd_mode, "calibrated") &&
      isTRUE(all.equal(unlist(anchor()), unlist(default_anchor())))
    prof <- active_profile()
    what <- switch(prof,
      refit = "the trial-fit point scenario (medians of the Bayesian refit to randomized trials, one point; refit support uses all samples)",
      d18 = "scenario D18 (chosen by the developer, not fitted to outcome data)",
      PROFILE_NAMES[[prof]])
    div(class = "v4-settings text-muted",
        if (nzchar(STARTUP$why)) div(class = "alert alert-warning", sprintf(paste(
          "The trial-fit point values could not be read (%s), so the calculator started with scenario D18."), STARTUP$why)),
        if (same) tags$span(sprintf("Model settings: defaults. Tumor values: %s.", what)) else
          tags$span(tags$strong("Model settings changed."), sprintf("Tumor values: %s.", what)),
        actionLink("open_settings", "View or change the settings"), " · ", how_fitted_link("how_fitted_home"),
        " · ", actionLink("tumor_trials_link", "Trials the tumor model was fitted to"))
  })

  output$home_msg <- renderUI({
    h <- home(); s <- home_rows(); n <- nrow(s)
    # Same validity rule as the search: unavailable, or standard BED not positive (review F02).
    us <- v4_usable_models(home_params(), anchor(), h$standard)
    dd_note <- if (!us$dd_available)
      div(class = "alert alert-warning", "The DD model is not available with these settings, so only the DI model was used.")
    else if (!us$dd && us$di)
      div(class = "alert alert-warning", "The standard's DD tumor BED is not positive with these settings, so the DD model",
          "cannot be used for comparison and only the DI model was used.")
    else if (!us$di && us$dd)
      div(class = "alert alert-warning", "The standard's DI tumor BED is not positive with these settings, so the DI model",
          "cannot be used for comparison and only the DD model was used.")
    if (n > 0) return(tagList(dd_note, p(paste(v4_count_text(nrow(home_points()), n, s$m),
      "Each row gives the range of doses per fraction, checked in 0.05 Gy steps, that meets all three conditions."))))
    div(class = "alert alert-warning",
        "No schedule of 5 to 30 fractions (5 a week, doses in 0.05 Gy steps) meets all three conditions with the current limits and model settings.",
        v4_empty_reason(h$reason))
  })

  output$home_table <- renderDT({
    s <- home_rows()
    validate(need(nrow(s) > 0, ""))
    p <- home_params()
    tbl <- data.frame(
      `Fractions` = s$m,
      `Dose per fraction (Gy)` = s$dose,
      `Total dose (Gy)` = s$total,
      `Time (days)` = sprintf("%g (%g fewer)", s$T, s$saved),
      x = {
        q <- v4_eqd2_ranges(home_points(), p$ab); q <- q[match(s$m, q$m), ]
        paste(q$di, "/", q$dd)
      },
      y = s$d_early,
      z = s$d_late,
      check.names = FALSE)
    # Tumor change in Gy EQD2 (review 4.2): the selection itself stays in BED.
    names(tbl)[5:7] <- c(sprintf("Tumor dose change, DI / DD (Gy EQD2, α/β %g)", p$ab),
                         sprintf("Early toxicity BED change (%s)", bed_unit(p$ab_e)),
                         sprintf("Late toxicity BED change (%s)", bed_unit(p$ab_l)))
    # Refit support and cautions are always shown; the model column, BED and Notes stay under Details.
    tbl$`Refit support` <- ifelse(nzchar(s$support), s$support, "not available")
    tbl$`Caution` <- v4_caution(s)
    if (isTRUE(input$home_details)) {
      tbl$`Tumor BED change, DI / DD` <- sprintf("%s / %s %s", s$d_di, s$d_dd, bed_unit(p$ab))
      tbl$`Tumor condition holds in` <- s$models
      tbl$`Notes` <- s$notes
    }
    datatable(tbl, rownames = FALSE, selection = "single", extensions = "FixedColumns",
              options = list(dom = "t", paging = FALSE, ordering = FALSE, scrollX = TRUE,
                             fixedColumns = list(leftColumns = 1),
                             columnDefs = list(list(className = "dt-center", targets = 0:7))))
  })

  output$home_plot <- renderPlot({
    d <- v4_plot_data(home_points())
    validate(need(nrow(d) > 0, ""))
    p <- home_params(); mg <- home()$margins
    lim <- v4_plot_limits(mg)
    # Narrow screens: every other fraction number on the axis, a two-row legend and a wrapped
    # caption, so nothing is cut off at phone width.
    w <- session$clientData$output_home_plot_width
    narrow <- !is.null(w) && is.finite(w) && w < 640
    brk <- sort(unique(d$m)); if (narrow && length(brk) > 8) brk <- brk[seq(length(brk), 1, by = -2)]
    dodge <- position_dodge(width = 0.75)
    ggplot(d, aes(x = m, ymin = lo, ymax = hi, colour = endpoint)) +
      geom_hline(yintercept = 0, colour = "grey30") +
      geom_hline(yintercept = lim$y, colour = lim$colour, linetype = "dashed", linewidth = 0.7) +
      geom_linerange(linewidth = 2.2, position = dodge) +
      # End points, so a row with a single dose (lowest = highest) is still drawn.
      geom_point(aes(y = lo), position = dodge, size = 2.2) +
      geom_point(aes(y = hi), position = dodge, size = 2.2) +
      scale_colour_manual(values = V4_PLOT_COLOURS, name = NULL, drop = FALSE) +
      guides(colour = guide_legend(nrow = if (narrow) 2 else 1)) +
      scale_x_reverse(breaks = brk) +
      # The caption is page text below the plot (output$home_plot_caption): the browser draws the
      # subscript units (Gy₁₀, Gy₃) that the plotting font may lack, and wraps it on any screen.
      labs(x = "Number of fractions", y = "BED change vs 35 × 2 Gy (Gy)") +
      theme_minimal(base_size = if (narrow) 12 else 15) +
      theme(axis.title = element_text(face = "bold", colour = "black"),
            axis.text = element_text(face = "bold", colour = "black"),
            panel.grid.minor = element_blank(), legend.position = "top",
            plot.caption = element_blank())
  }, res = 96)
  output$home_plot_ui <- renderUI({
    if (nrow(home_rows()) == 0) return(NULL)
    div(class = "v4-plot",
        h4("BED change from 35 × 2 Gy by number of fractions"),
        plotOutput("home_plot", height = "460px"),
        uiOutput("home_plot_caption"))
  })
  output$home_plot_caption <- renderUI({
    p <- home_params()
    tags$p(class = "text-muted small v4-plot-caption",
           v4_plot_caption(c(bed_unit(p$ab), bed_unit(p$ab_e), bed_unit(p$ab_l)), margins()))
  })

  # Main-list export (review F08 of 2026-10-31): the list itself, not a Candidate scenario.
  output$home_download <- downloadHandler(
    filename = function() export_filename("main", home_snapshot()$id),
    content = function(file) {
      snap <- home_snapshot()
      sc <- snap$sc; sc$context <- list(details = isTRUE(input$home_details))   # context is not hashed
      write_main_zip(file, sc, snap$r)
    },
    contentType = "application/zip")

  output$home_footnotes <- renderUI({
    s <- home_rows()
    if (nrow(s) == 0) return(NULL)
    hy <- hypno_early()
    helpText(
      tags$p(tags$b("Two tumor models."), "The calculator estimates tumor BED with two models of how the tumor",
             "regrows during treatment: one where regrowth starts at a fixed time (dose-independent, DI) and one",
             "where its start and speed depend on the dose given (dose-dependent, DD). A schedule is listed when",
             "the tumor condition holds under at least one usable model.", v4_model_relation(home_params(), anchor()),
             {
               us <- v4_usable_models(home_params(), anchor(), home()$standard)
               if (us$di && us$dd) "Where only one model meets the condition, the other estimates a larger loss (see the DI / DD column)."
               else if (us$di) "The DD model gives no usable estimate with these settings, so every row is based on the DI model alone."
               else if (us$dd) "The DI model gives no usable estimate with these settings, so every row is based on the DD model alone."
             }),
      tags$p(tags$b("Refit support."), sprintf(paste(
        "Share of the parameter samples of a Bayesian refit to %d arms of %d randomized trials in which the dose",
        "meets the tumor condition under either model, from the lowest to the highest dose of the row. It uses the",
        "refit's own parameters, not the Model settings values, and is not a probability of tumor control.",
        "Doses below %d%% are named in Notes (\"support <\", shown with Details). The trials are listed under Details."),
        data_support$n_arms, data_support$n_studies, round(100 * V4_SUPPORT_MIN))),
      if (isTRUE(input$home_details)) tagList(
      tags$p(tags$b("How the dose and BED ranges are calculated."), paste(
        "For each number of fractions, the calculator tries every dose per fraction above 2 Gy in 0.05 Gy steps.",
        "For each dose it computes the tumor BED (under both models), the early BED and the late BED, subtracts",
        "the same quantity for 35 × 2 Gy in 47 days, and keeps the dose if all three conditions hold. The dose",
        "column gives the lowest and highest dose kept. Each BED change column gives the lowest and highest change",
        "over all the doses kept, wherever in the row they occur. The early, late and DI tumor BEDs rise with dose",
        "per fraction, so their extremes belong to the lowest and highest dose. The DD tumor BED need not: when a",
        "higher dose speeds up regrowth more than it adds cell kill, the DD change can fall with dose, so its lowest",
        "and highest values can sit at any dose of the row (the row card lists every dose). The range is not an",
        "uncertainty interval: it shows the spread within the row. The tumor condition usually sets the lowest dose",
        "and a toxicity limit the highest. The bars in the plot below show the same ranges. The BED formulas",
        "are under Settings and sources, Model and sources (menu)."),
        tags$br(), tags$em({
          x <- home_points(); x <- x[x$m == s$m[1], , drop = FALSE]
          v4_range_example(x, home_params(), anchor(), home()$standard, home()$margins)
        })),
      tags$p(tags$b("Notes."), sprintf(paste(
        "\"Outside trial data\": above %.2f Gy per fraction, the largest fraction size in the trials the tumor",
        "model was fitted to, so the tumor estimate is an extrapolation. \"Acute > HYPNO\": acute BED higher than",
        "55 Gy in 20 fractions (%.1f %s). In the randomized HYPNO trial, 395 patients were assigned to that",
        "schedule and grade 3 or worse acute mucositis was observed in 190 of the 373 evaluable for early effects",
        "(50.9%%); weekly cisplatin was permitted and given to about 75%%. HYPNO compared 55 Gy in 20 fractions with",
        "66 Gy in 33 fractions given 6 a week (208 of 380 evaluable, 54.7%%), not with 35 × 2 Gy. The modeled BED is",
        "not an observed toxicity rate."), data_support$d_max, hy, bed_unit(home_params()$ab_e)))))
  })

  # Sensitivity of the main list (review of 2026-12-23, T3 and X1), shown with Details. Neither table
  # changes the list: they show which listed doses depend on the tumor alpha/beta and on the late model.
  # A data frame as a static HTML table. renderTable() inside renderUI() returns a render function, not
  # HTML, and shows nothing.
  static_table <- function(df) tags$table(class = "table table-sm table-striped table-bordered small",
    tags$thead(tags$tr(lapply(names(df), tags$th))),
    tags$tbody(lapply(seq_len(nrow(df)), function(i) tags$tr(lapply(df[i, ], function(v) tags$td(as.character(v)))))))
  output$home_sensitivity <- renderUI({
    if (!isTRUE(input$home_details)) return(NULL)
    x <- home_points()
    if (nrow(x) == 0) return(NULL)
    p <- home_params(); h <- home()
    # A failed sensitivity run is reported as unavailable, never as a table of zero survivors (audit item 6.2).
    sens <- tryCatch(v4_ab_sensitivity(p, anchor(), margins = h$margins), error = function(e) e)
    lt <- v4_late_scenario_counts(x, ab_l = p$ab_l, margins = h$margins)
    span <- function(lo, hi, f) ifelse(is.na(lo), "–", sprintf(f, lo, hi))
    ab_block <- if (inherits(sens, "error"))
      tags$p(tags$b("How the list depends on the tumor α/β."), " This comparison could not be computed with the current settings (",
             conditionMessage(sens), "), so no sensitivity result is shown.") else {
      t <- sens$table
      ab_tab <- data.frame(`Tumor α/β (Gy)` = sprintf("%g%s", t$ab, ifelse(t$ab == sens$base, " (in use)", "")),
                 `Doses listed` = t$n_pairs, Fractions = span(t$m_min, t$m_max, "%d–%d"),
                 `Highest Gy per fraction` = ifelse(is.na(t$d_max), "–", sprintf("%.2f", t$d_max)),
                 `Both models / DI only / DD only` = mapply(v4_models_text, t$n_both, t$n_di_only, t$n_dd_only, t$dd_available),
                 `DD model at this α/β` = mapply(v4_dd_state_text, t$dd_status, t$c_over_alpha),
                 `No longer listed` = ifelse(t$n_lost == 0, "none", sprintf("%d: %s", t$n_lost, t$lost)),
                 `Newly listed` = ifelse(t$n_added == 0, "none", sprintf("%d: %s", t$n_added, t$added)), check.names = FALSE)
      other <- t[t$ab != sens$base, , drop = FALSE]
      tagList(
        tags$p(tags$b("How the list depends on the tumor α/β."), sprintf(paste(
          "Each row repeats the prescription-level screen at the stated tumor α/β. The table shows which dose and fraction pairs",
          "change compared with your setting, and the DD column reports whether the DD model was available there. Only the tumor",
          "α/β changes: even for the Withers rule the numerical DI rate is held fixed, and new settings in Model settings can",
          "also change that rate. %s Across the other values shown, %d to %d doses are no longer listed and %d to %d are newly",
          "listed; %d of the %d doses listed now stay listed at every value. These runs test sensitivity to the model",
          "assumptions at single values (%s Gy); they are not estimates, and they are not a new fit of the trials."),
          if (sens$recalibrated) "A calibrated DD model is calibrated again at the same anchor for each value; where that has no solution, DD is not available and tests nothing." else
            "The DD model's constants were entered directly and stay fixed; changing the tumor α/β still changes its cell-kill term, its onset time and its result.",
          min(other$n_lost), max(other$n_lost), min(other$n_added), max(other$n_added),
          length(sens$survive_all), t$n_pairs[t$ab == sens$base], paste(V4_TUMOR_AB_SCENARIOS[-1], collapse = ", "))),
        div(style = "overflow-x:auto;", static_table(ab_tab)))
    }
    late_tab <- data.frame(Assumption = ifelse(lt$active, paste(lt$scenario, "(in use)"), lt$scenario),
                           `α/β (Gy)` = sprintf("%g", lt$b), `Time term (Gy EQD2 per day after day 21)` = sprintf("%g", lt$k),
                           `Late change over the list (Gy EQD2)` = sprintf("%+.2f to %+.2f", lt$delta_min, lt$delta_max),
                           a = sprintf("%d of %d", lt$n_above_fixed, lt$n), b = sprintf("%d of %d", lt$n_above_allowance, lt$n), check.names = FALSE)
    names(late_tab)[5:6] <- c(sprintf("Doses more than +%g Gy EQD2 above the standard", lt$fixed_eqd2[1]),
                              sprintf("Doses above the list's late allowance (+%g Gy of BED) restated at that α/β", h$margins$late))
    helpText(
      ab_block,
      tags$p(tags$b("How the late comparison depends on the late model."), paste(
        "The list uses one late α/β and no time term (first row). The other rows restate every listed dose under a low",
        "late α/β, under a loss of late tolerance in shorter courses, and under both. The third row always uses α/β 3 Gy",
        "with the time term, so when the late α/β in use is not 3 Gy it differs from the first row in two things. The last",
        "two rows include a time correction on the EQD2 scale. The two count columns answer different",
        "questions and should not be compared with each other: the first uses one fixed difference in EQD2, the second",
        "restates the list's own allowance at each α/β (with a time term this is a hypothetical comparison that no limit",
        "of the calculator uses). These are stress tests of a prescription-level comparison, not estimates of injury.")),
      div(style = "overflow-x:auto;", static_table(late_tab)))
  })

  # The trials of the Bayesian refit, in a dialog opened from Details (version 4.4.0).
  show_tumor_trials <- function() {
    # A failed reference check shows "list unavailable", never a wrong citation (review 2.3).
    dlg <- v4_fit_trials_dialog(REFIT_EXPLAINER_HTML)
    showModal(modalDialog(title = dlg$title, size = "xl", easyClose = TRUE, footer = modalButton("Close"), dlg$body))
  }
  observeEvent(input$home_trials, show_tumor_trials())
  observeEvent(input$tumor_trials_link, show_tumor_trials())
  # Early-toxicity research option: its trials (version 4.6). How it was fitted is a section of
  # the methods page (version 4.6.1).
  show_early_trials <- function() {
    dlg <- early_fit_trials_dialog(EARLY_FIT)
    showModal(modalDialog(title = dlg$title, size = "xl", easyClose = TRUE, footer = modalButton("Close"), dlg$body))
  }
  observeEvent(input$early_trials, show_early_trials())
  observeEvent(input$fitted_early_trials, show_early_trials())
  observeEvent(input$fitted_tumor_trials, show_tumor_trials())

  # The methods page (version 4.6.1): one page, opened from the menu, Details and every
  # "How was ... fitted?" link, each at its own section. fitted_route records the last route.
  fitted_route <- reactiveVal(NULL)
  open_fitted <- function(anchor) {
    fitted_route(anchor)
    go_to(FITTED_PAGE)
    session$sendCustomMessage("v4-scroll-wait", anchor)
  }
  for (id in names(FITTED_LINKS)) local({
    id <- id
    observeEvent(input[[id]], open_fitted(FITTED_LINKS[[id]]), ignoreInit = TRUE)
  })
  output$fitted_page <- renderUI({
    src <- paste0(
      "- ", as.character(actionLink("fitted_tumor_trials", "Trials the tumor models were fitted to")), "\n",
      "- ", as.character(actionLink("fitted_early_trials", "Trials used for the early-toxicity fit")), "\n",
      "- ", as.character(tags$a(href = REFIT_EXPLAINER_HTML, target = "_blank", rel = "noopener",
                                 "The full refit explainer")),
      " (tumor model: every fitted arm, model comparison and the reasons for each choice; ",
      as.character(tags$a(href = REFIT_EXPLAINER_DOCX, download = NA, "Word copy")), ")\n",
      "- ", as.character(downloadLink("download_methods", "Download the methods record (JSON)")),
      ": priors, fixed settings, sampler settings, diagnostics and the identities of the fits and draws\n",
      "- Source code and fitting scripts: ", deployed_revision_text(), "\n")
    txt <- methods_page_text(MODEL_METHODS, sources = src)
    withMathJax(HTML(markdown::mark(text = txt, options = "+latex_math")))
  })
  output$download_methods <- downloadHandler(
    filename = function() "model_methods.json",
    content = function(file) file.copy(file.path(DRAWS_DIR, MODEL_METHODS_FILE), file, overwrite = TRUE))

  home_selected <- reactive({
    i <- input$home_table_rows_selected
    s <- home_rows()
    if (!v4_valid_row(i, nrow(s))) return(NULL)  # review F05: one positive integer within the list
    x <- home_points()
    list(s = s[i, ], x = x[x$m == s$m[i], , drop = FALSE])
  })
  observeEvent(input$home_table_rows_selected, session$sendCustomMessage("v4-scroll", "home_detail"), ignoreNULL = TRUE)
  output$home_detail_table <- renderTable({
    sel <- home_selected(); req(sel)
    x <- sel$x
    hy <- hypno_early()
    sup <- if ("support" %in% names(x)) x$support else rep(NA_real_, nrow(x))
    note <- vapply(seq_len(nrow(x)), function(k) paste(c(
      if (isTRUE(x$outside_dose[k])) "outside trial data",
      if (isTRUE(x$outside_time[k])) sprintf("overall time outside trial data (%g-%g days)", data_support$T_min, data_support$T_max),
      if (x$bed_early[k] > hy + 1e-9) "acute > HYPNO",
      if (is.finite(sup[k]) && sup[k] < V4_SUPPORT_MIN - 1e-12) sprintf("support < %d%%", round(100 * V4_SUPPORT_MIN))),
      collapse = ", "), "")
    data.frame(
      `Dose per fraction (Gy)` = sprintf("%.2f", x$d),
      `Total dose (Gy)` = sprintf("%.1f", x$m * x$d),
      `Tumor BED change, DI` = fmt(x$d_di, TRUE),
      `Tumor BED change, DD` = fmt(x$d_dd, TRUE),
      `Early BED change` = sprintf("%+.2f", x$d_early),
      `Late BED change` = sprintf("%+.2f", x$d_late),
      `Tumor condition holds in` = ifelse(x$qual_di & x$qual_dd, "both models", ifelse(x$qual_di, "DI only", "DD only")),
      `Refit support` = ifelse(is.finite(sup), sprintf("%.0f%%", 100 * sup), "not available"),
      `Notes` = note,
      check.names = FALSE)
  }, align = "c")
  output$home_detail <- renderUI({
    sel <- home_selected()
    if (is.null(sel)) return(NULL)
    s <- sel$s; x <- sel$x
    h <- home(); r0 <- h$standard; p <- home_params()
    u_t <- bed_unit(p$ab); u_e <- bed_unit(p$ab_e); u_l <- bed_unit(p$ab_l)
    doses <- sprintf("%.2f", x$d)
    card(
      card_header(sprintf("%d fractions in %g days: change from 35 × 2 Gy", s$m, s$T)),
      div(style = "overflow-x:auto;", tableOutput("home_detail_table")),
      helpText(sprintf(paste("Standard 35 × 2 Gy in %g days: tumor BED %.1f %s (DI) and %s (DD), early BED %.1f %s,",
                             "late BED %.1f %s. Limits: tumor change at least %s %s under DI or DD, early change at most",
                             "+%g %s, late change at most +%g %s. Tumor changes are shown only where both BEDs are positive."),
                       V4_STANDARD$T, r0$bed_di, u_t, if (is.na(r0$bed_dd)) "not available" else sprintf("%.1f %s", r0$bed_dd, u_t),
                       r0$bed_early, u_e, r0$bed_late, u_l, v4_neg(h$margins$tumor), u_t, h$margins$early, u_e,
                       h$margins$late, u_l)),
      div(class = "d-flex flex-wrap gap-2 align-items-end",
          selectInput("home_open_dose", "Dose per fraction to open", doses, selected = doses[ceiling(length(doses) / 2)], width = "220px"),
          actionButton("home_open_report", "Open on Check a regimen", class = "btn-primary", style = "margin-bottom:1rem;")),
      helpText(v4_transfer_scope(h$margins)))
  })
  observeEvent(input$home_open_report, {
    # Review F05 of 2026-10-31: transfer only a point of the current list. The row and
    # the dose are checked against the current settings; on any mismatch nothing is sent.
    ok <- v4_validate_transfer(input$home_table_rows_selected, input$home_open_dose, home_rows(), home_points())
    if (is.null(ok)) {
      showNotification("That dose is not in the current list (the settings may have changed). Select the row again.",
                       type = "warning", duration = 8)
      return(invisible())
    }
    mg <- home()$margins
    v <- v4_report_inputs(ok$m, ok$d, mg)
    for (k in c("m", "d", "ref_m", "ref_d", "min_gain", "tol_early", "tol_late")) updateNumericInput(session, k, value = v[[k]])
    for (k in c("fx_week", "ref_fx_week", "early_mode", "late_mode")) updateRadioButtons(session, k, selected = v[[k]])
    for (k in c("start_day", "comparator")) updateSelectInput(session, k, selected = v[[k]])
    updateTextInput(session, "skip_days", value = v$skip_days)
    for (k in c("auto_T", "ref_auto_T")) updateCheckboxInput(session, k, value = v[[k]])
    go_to("Check a regimen")
    showNotification(sprintf(paste("Check a regimen: %d × %.2f Gy against 35 × 2 Gy, tumor threshold %s,",
                                   "early limit = standard + %g, late limit = standard + %g. These shared settings (regimen,",
                                   "comparison, calendar, tumor threshold and the two allowances) now also apply to the custom search,",
                                   "the both-model screen and Uncertainty, so an earlier uncertainty search is no longer shown. Ranking,",
                                   "the required share, the draws, organ settings and explicit overrides are not changed, and organ doses",
                                   "typed in Gy must be confirmed again for the new regimen."),
                             ok$m, ok$d, v4_neg(mg$tumor), mg$early, mg$late), duration = 8)
  })

}

shinyApp(ui, server)
