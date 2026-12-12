ui <- fluidPage(

  tags$head(
    tags$link(
      rel  = "stylesheet",
      href = "https://fonts.googleapis.com/css2?family=DM+Sans:wght@300;400;500;600;700&family=DM+Mono:wght@400;500&display=swap"
    ),
    tags$style(HTML("
      *, *::before, *::after { box-sizing: border-box; margin: 0; padding: 0; }

      :root {
        --bg:          #F0F2F8;
        --sidebar-bg:  #FFFFFF;
        --card-bg:     #FFFFFF;
        --accent:      #FF7F50;
        --accent-soft: #EEF0FF;
        --accent2:     #36C9A7;
        --text-primary:#1A1D2E;
        --text-muted:  #8A8FA8;
        --border:      #E4E7F0;
        --shadow:      0 2px 16px rgba(60,70,130,0.08);
        --radius:      16px;
        --radius-sm:   10px;
        --font:        'DM Sans', sans-serif;
        --font-mono:   'DM Mono', monospace;
        --sidebar-w:   280px;
        --transition:  0.2s cubic-bezier(.4,0,.2,1);
      }

      html, body, .container-fluid {
        height: 100%;
        background: var(--bg) !important;
        font-family: var(--font);
        color: var(--text-primary);
      }

      .shiny-notification-panel { font-family: var(--font); }

      #app-shell { display: flex; min-height: 100vh; }

      #sidebar {
        width: var(--sidebar-w);
        min-width: var(--sidebar-w);
        background: var(--sidebar-bg);
        border-right: 1px solid var(--border);
        padding: 28px 20px 24px;
        display: flex; flex-direction: column;
        position: fixed; top: 0; left: 0; bottom: 0;
        overflow-y: auto; z-index: 100;
      }

      .sidebar-logo { display: flex; align-items: center; gap: 10px; margin-bottom: 28px; }
      .sidebar-logo .logo-icon {
        width: 38px; height: 38px;
        background: linear-gradient(135deg, var(--accent), #7B8FF7);
        border-radius: 10px; display: flex; align-items: center; justify-content: center;
        color: #fff; font-size: 18px; font-weight: 700; letter-spacing: -1px; flex-shrink: 0;
      }
      .sidebar-logo .logo-text { font-size: 15px; font-weight: 700; color: var(--text-primary); line-height: 1.2; }
      .sidebar-logo .logo-sub  { font-size: 11px; color: var(--text-muted); }

      .sb-section {
        font-size: 10px; font-weight: 600; letter-spacing: .12em;
        text-transform: uppercase; color: var(--text-muted); margin: 20px 0 10px;
      }
      .sb-divider { border: none; border-top: 1px solid var(--border); margin: 10px 0; }

      #sidebar label { font-size: 12px; font-weight: 500; color: var(--text-muted); margin-bottom: 5px; display: block; }
      .threshold-row .form-group { margin-bottom: 2px !important; }
      #sidebar .form-control {
        border: 1.5px solid var(--border); border-radius: var(--radius-sm);
        font-family: var(--font); font-size: 13px; color: var(--text-primary);
        background: var(--bg); padding: 8px 12px; height: auto;
        transition: border-color var(--transition), box-shadow var(--transition);
      }
      #sidebar .threshold-row input[type='number'] {
        width: 70px !important; padding: 4px 6px !important;
        font-size: 12px !important; height: 28px !important;
      }
      #sidebar .form-control:focus { border-color: var(--accent); box-shadow: 0 0 0 3px rgba(91,110,245,0.12); outline: none; }
      #sidebar .form-group { margin-bottom: 14px; }

      #sidebar .selectize-input {
        border: 1.5px solid var(--border) !important; border-radius: var(--radius-sm) !important;
        font-family: var(--font) !important; font-size: 13px !important;
        background: var(--bg) !important; padding: 8px 12px !important;
        min-height: unset !important; box-shadow: none !important;
      }
      #sidebar .selectize-input.focus { border-color: var(--accent) !important; box-shadow: 0 0 0 3px rgba(91,110,245,0.12) !important; }
      #sidebar .selectize-dropdown {
        border-radius: var(--radius-sm) !important; border: 1.5px solid var(--border) !important;
        font-family: var(--font) !important; font-size: 13px !important;
      }

      /* group_by_bar: floats above the tab row, hidden on plate qc tab */
      #group_by_bar {
        position: absolute;
        top: 0px;
        right: 22px;
        z-index: 10;
        display: flex;
        align-items: center;
        gap: 12px;
      }

      #run_pipeline {
        width: 100%; background: linear-gradient(135deg, var(--accent), #7B8FF7);
        color: #fff; border: none; border-radius: var(--radius-sm);
        font-family: var(--font); font-size: 13px; font-weight: 600;
        padding: 10px 0; cursor: pointer; letter-spacing: .02em; margin-top: 4px;
        transition: opacity var(--transition), transform var(--transition);
      }
      #run_pipeline:hover  { opacity: .88; transform: translateY(-1px); }
      #run_pipeline:active { transform: translateY(0); opacity: 1; }

      #main-content {
        margin-left: var(--sidebar-w); flex: 1;
        padding: 28px 28px 40px;
        display: flex; flex-direction: column; gap: 20px; min-width: 0;
      }

      .top-bar { display: flex; align-items: center; justify-content: space-between; margin-bottom: 4px; }
      .top-bar h1 { font-size: 20px; font-weight: 700; color: var(--text-primary); letter-spacing: -.02em; }
      .top-bar .top-meta { font-size: 12px; color: var(--text-muted); display: flex; align-items: center; gap: 16px; }
      .top-bar .status-dot { display: inline-block; width: 8px; height: 8px; background: var(--accent2); border-radius: 50%; margin-right: 5px; }

      /* coral-card: base card style used for all content panels */
      .coral-card { background: var(--card-bg); border-radius: var(--radius); box-shadow: var(--shadow); border: 1px solid var(--border); }
      .coral-card .card-header { padding: 18px 22px 0; display: flex; align-items: center; justify-content: space-between; gap: 12px; }
      .coral-card .card-title    { font-size: 14px; font-weight: 700; color: var(--text-primary); letter-spacing: -.01em; }
      .coral-card .card-subtitle { font-size: 11px; color: var(--text-muted); margin-top: 2px; }
      .coral-card .card-body     { padding: 16px 22px 20px; }
      .coral-card .card-pill {
        font-size: 10px; font-weight: 600; letter-spacing: .06em; text-transform: uppercase;
        background: var(--accent-soft); color: var(--accent); padding: 4px 10px; border-radius: 100px;
      }

      /* exp-info-bar: horizontally scrollable metadata row inside the experiment info card */
      .exp-info-bar { height: 120px; overflow-y: auto; overflow-x: hidden; }
      .exp-info-bar > div { display: flex; flex-direction: row; width: 100%; min-height: 100%; }
      .exp-info-bar::-webkit-scrollbar,
      .exp-info-bar > div::-webkit-scrollbar { display: none; }
      .exp-info-item {
        flex: 1 1 0;
        min-width: 110px;
        padding: 14px 20px;
        border-right: 1px solid var(--border);
      }
      .exp-info-item:last-child { border-right: none; }
      .exp-info-placeholder { padding: 16px 22px; font-size: 12px; color: var(--text-muted); font-style: italic; }
      .exp-info-label {
        font-size: 10px; font-weight: 600; letter-spacing: .1em;
        text-transform: uppercase; color: var(--text-muted); margin-bottom: 5px;
        white-space: nowrap;
      }
      .exp-info-value {
        font-size: 13px; font-weight: 600; color: var(--text-primary);
        font-family: var(--font-mono); word-break: break-word; overflow-wrap: break-word;
      }

      /* exp-stats: grid of summary stat tiles used in plate/well summary cards */
      .exp-stats { display: grid; grid-template-columns: repeat(auto-fill, minmax(120px, 1fr)); }
      .exp-stat-item { padding: 14px 20px; border-right: 1px solid var(--border); border-bottom: 1px solid var(--border); min-width: 0; }
      .exp-stat-item:last-child { border-right: none; }
      .exp-stat-label { font-size: 10px; font-weight: 600; letter-spacing: .1em; text-transform: uppercase; color: var(--text-muted); margin-bottom: 6px; }
      .exp-stat-value { font-size: 18px; font-weight: 700; color: var(--text-primary); font-family: var(--font-mono); letter-spacing: -.02em; }
      .exp-stat-sub   { font-size: 11px; color: var(--text-muted); margin-top: 2px; }
      .exp-stat-badge { display: inline-block; font-size: 10px; font-weight: 600; padding: 2px 8px; border-radius: 100px; margin-top: 4px; }
      .badge-green { background: #E6FAF5; color: #1BAF82; }
      .badge-blue  { background: var(--accent-soft); color: var(--accent); }

      /* nav-tabs: top-level tab bar styling (plate qc / cell line / compound) */
      .nav-tabs { border-bottom: 2px solid var(--border) !important; padding: 0 22px; }
      .nav-tabs > li > a {
        font-family: var(--font) !important; font-size: 13px !important; font-weight: 500 !important;
        color: var(--text-muted) !important; border: none !important;
        border-bottom: 2px solid transparent !important; border-radius: 0 !important;
        padding: 12px 14px !important; margin-bottom: -2px !important; background: transparent !important;
        transition: color var(--transition), border-color var(--transition);
      }
      .nav-tabs > li.active > a,
      .nav-tabs > li > a:hover { color: var(--accent) !important; border-bottom-color: var(--accent) !important; background: transparent !important; }

      /* inner-tabs: smaller secondary tab bars inside cell line and compound panels */
      .inner-tabs .nav-tabs { border-bottom: 1px solid var(--border) !important; padding: 0; }
      .inner-tabs .nav-tabs > li > a { font-size: 12px !important; padding: 8px 12px !important; }

      .plot-wrapper { padding: 4px 22px 20px; }

      /* info-grid: two-column layout for well and plate summary cards below the qc plot */
      .info-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 20px; align-items: start; }

      /* btn-group: styles the group_by radio buttons to match the card theme */
      .btn-group .btn {
        font-family: var(--font) !important; font-size: 12px !important; font-weight: 500 !important;
        border-radius: 8px !important; border: 1.5px solid var(--border) !important;
        color: var(--text-muted) !important; background: var(--bg) !important;
        padding: 6px 14px !important; transition: all var(--transition);
      }
      .btn-group .btn.active,
      .btn-group .btn:focus { background: var(--accent) !important; border-color: var(--accent) !important; color: #fff !important; box-shadow: none !important; }

      .compound-select-wrap { padding: 14px 22px 0; }

      ::-webkit-scrollbar { width: 6px; height: 6px; }
      ::-webkit-scrollbar-track { background: transparent; }
      ::-webkit-scrollbar-thumb { background: var(--border); border-radius: 10px; }
      ::-webkit-scrollbar-thumb:hover { background: #C5CAE0; }

      @media (max-width: 900px) {
        #sidebar { position: relative; width: 100%; min-width: unset; border-right: none; border-bottom: 1px solid var(--border); }
        #main-content { margin-left: 0; }
        #app-shell { flex-direction: column; }
        .info-grid { grid-template-columns: 1fr; }
      }
    "))
  ),

  # outer shell: flex row containing fixed sidebar and scrollable main content
  div(id = "app-shell",

    # sidebar: fixed left panel with data inputs, plate selector, and qc thresholds
    div(id = "sidebar",
      div(class = "sidebar-logo",
        div(
          div(class = "logo-text", "CORAL"),
          div(class = "logo-sub", "Cell Line QC Dashboard")
        )
      ),

      # data input: lims id and cell line text fields, plus run button
      div(class = "sb-section", "Data Input"),
      textInput("lims_exp",  "LIMS Experiment ID", placeholder = "e.g. 123456"),
      textInput("cell_line", "Cell Line",          placeholder = "e.g. PC3"),
      actionButton("run_pipeline", "\u25b6  Run Pipeline"),

      hr(class = "sb-divider"),

      # plate selector: dropdown populated after pipeline runs
      div(class = "sb-section", "Plate Selection"),
      selectInput("plate_select", "Select Plate", choices = NULL),

      hr(class = "sb-divider"),

      # thresholds: numeric cutoffs for cv, z-prime, and ssmd pass/fail colouring
      div(class = "sb-section", "Thresholds"),
      div(
        style = "display:flex; flex-direction:column; gap:0;",

        div(class = "sb-section", style = "margin-top:4px;", "CV"),
        div(class = "threshold-row", style = "display:flex; justify-content:space-between; align-items:center;",
          tags$span("Red",   style = "font-size:12px; color:var(--text-muted);"),
          numericInput("cv_red",   NULL, value = 15,  min = 0, step = 1,    width = "80px")
        ),
        div(class = "threshold-row", style = "display:flex; justify-content:space-between; align-items:center;",
          tags$span("Beige", style = "font-size:12px; color:var(--text-muted);"),
          numericInput("cv_beige", NULL, value = 10,  min = 0, step = 1,    width = "80px")
        ),

        div(class = "sb-section", style = "margin-top:4px;", "Z\u2032 Factor"),
        div(class = "threshold-row", style = "display:flex; justify-content:space-between; align-items:center;",
          tags$span("Red",   style = "font-size:12px; color:var(--text-muted);"),
          numericInput("zprime_red",   NULL, value = 0.5, min = 0, max = 1, step = 0.05, width = "80px")
        ),
        div(class = "threshold-row", style = "display:flex; justify-content:space-between; align-items:center;",
          tags$span("Beige", style = "font-size:12px; color:var(--text-muted);"),
          numericInput("zprime_beige", NULL, value = 0.7, min = 0, max = 1, step = 0.05, width = "80px")
        ),

        div(class = "sb-section", style = "margin-top:4px;", "SSMD"),
        div(class = "threshold-row", style = "display:flex; justify-content:space-between; align-items:center;",
          tags$span("Red",   style = "font-size:12px; color:var(--text-muted);"),
          numericInput("ssmd_red",   NULL, value = 2, min = 0, step = 0.5, width = "80px")
        ),
        div(class = "threshold-row", style = "display:flex; justify-content:space-between; align-items:center;",
          tags$span("Beige", style = "font-size:12px; color:var(--text-muted);"),
          numericInput("ssmd_beige", NULL, value = 3, min = 0, step = 0.5, width = "80px")
        )
      ),

      hr(class = "sb-divider"),

      # study filter: scopes ALL views (cell line overview, compound, drift) to a
      # single study_name. "All" (default) pools every study for the cell line.
      div(class = "sb-section", "Study"),
      selectInput("study_name_filter", "Filter by study",
                  choices = c("All"), selected = "All"),

      # study filter: scopes ALL views (cell line overview, compound, drift) to a
      # single study_name. "All" (default) pools every study for the cell line.
      div(class = "sb-section", "Experiment"),
      selectInput("experiment_type_filter", "Filter by experiment",
                  choices = c("All"), selected = "All")
    ),

    # main content: scrollable right panel containing all cards and plots
    div(id = "main-content",

      # page header: title and live status / date
      div(class = "top-bar",
        tags$h1("QC Analysis"),
        div(class = "top-meta",
          tags$span(tags$span(class = "status-dot"), "Live"),
          tags$span(format(as.POSIXct(Sys.time(), tz = "America/Los_Angeles"), "%B %d, %Y"))
        )
      ),

      # experiment info card: flat metadata row rendered server-side after pipeline runs
      div(class = "coral-card",
        div(class = "card-header",
          div(
            div(class = "card-title", "Experiment Info"),
            div(class = "card-subtitle", "Metadata for the current run")
          ),
          div(class = "card-pill", "Summary")
        ),
        div(class = "exp-info-bar",
          uiOutput("experiment_summary")
        )
      ),

      # main qc card: tabbed plots for plate qc, cell line overview, and compound overview
      div(class = "coral-card",
        div(class = "card-header", style = "padding-bottom: 0; display:block;",
          div(style = "position:relative;",

            # group_by bar: shown only on cell line and compound tabs, sits inline with tab row
            conditionalPanel(
              condition = "input.qc_tabs !== 'Plate QC Overview'",
              div(id = "group_by_bar",
                span("", style = "font-size:12px; font-weight:500; color:var(--text-muted); white-space:nowrap;"),
                radioGroupButtons(
                  inputId   = "group_by",
                  label     = NULL,
                  choices   = c("Experiment ID" = "experiment_id", "Date" = "start_date", "Passage" = "culture_passage"),
                  selected  = "experiment_id",
                  justified = FALSE,
                  checkIcon = list(yes = icon("check"))
                )
              )
            ),

            tabsetPanel(
              id = "qc_tabs",

              # plate qc tab: heatmap-style plot of per-well qc metrics for the selected plate
              tabPanel("Plate QC Overview",
                div(class = "plot-wrapper",
                  plotlyOutput("qc_plot", height = "520px")
                )
              ),

              # cell line tab: sub-tabs showing control values, z-prime, cv, and ssmd across experiments
              tabPanel("Cell Line Overview",
                div(class = "inner-tabs",
                  tabsetPanel(
                    tabPanel("Raw Control Values",
                      div(class = "plot-wrapper", plotlyOutput("raw_control_plot", height = "460px")),
                      div(style = "padding: 0 22px 18px; font-size: 12px; color: var(--text-muted); line-height: 1.55;",
                        HTML("<strong>Reading this plot:</strong> the raw signal of the <strong>0% and 100% controls</strong>
                          over time, before normalization. Use it to spot absolute signal drift (e.g. a reagent losing
                          potency or a detector changing sensitivity) that normalized metrics like Z&prime; can mask.
                          Look for the two control levels drifting toward each other (a shrinking assay window) or sudden
                          jumps in either level. The highlighted band marks your input experiment.")
                      )
                    ),
                    tabPanel("Assay Quality",
                      div(class = "plot-wrapper", plotlyOutput("zprime_plot", height = "460px", width = "100%")),
                      div(style = "padding: 0 22px 18px; font-size: 12px; color: var(--text-muted); line-height: 1.55;",
                        HTML("<strong>Reading this plot:</strong> the <strong>Z&prime;-factor</strong> summarizes assay quality by
                          the separation between positive and negative controls relative to their noise.
                          <strong>Z&prime; &gt; 0.5</strong> is an excellent assay, <strong>0&ndash;0.5</strong> is marginal,
                          and <strong>&lt; 0</strong> means the controls overlap (unusable). Watch for a downward trend over
                          time, which indicates degrading assay performance. The amber line marks your input experiment."
                        ),
                      )
                    ),
                    tabPanel("CV",
                      div(class = "plot-wrapper", plotlyOutput("cv_plot", height = "460px")),
                      div(style = "padding: 0 22px 18px; font-size: 12px; color: var(--text-muted); line-height: 1.55;",
                        HTML("<strong>Reading this plot:</strong> the average <strong>coefficient of variation (CV)</strong>
                          per experiment over time, a measure of replicate consistency. Lower is better; rising CV signals
                          growing technical noise (pipetting, plating density, or unstable growth). The amber line marks
                          your input experiment.")
                      )
                    ),
                    tabPanel("SSMD",
                      div(class = "plot-wrapper", plotlyOutput("SSMD_plot", height = "460px")),
                      div(style = "padding: 0 22px 18px; font-size: 12px; color: var(--text-muted); line-height: 1.55;",
                        HTML("<strong>Reading this plot:</strong> the <strong>Strictly Standardized Mean Difference
                          (SSMD)</strong> quantifies control separation on a standardized scale &mdash; a more robust
                          companion to Z&prime;. Values are shown as absolute magnitudes; larger means stronger separation
                          between positive and negative controls; common quality bands are <strong>|SSMD| &ge; 2</strong>
                          (good) and higher for excellent assays. Consistent values run-to-run indicate a stable assay.
                          The amber line marks your input experiment.")
                      )
                    ),
                  )
                )
              ),
              # compound tab: dose-response curves and reproducibility (MSR)
              tabPanel("Compound Overview",
                div(class = "inner-tabs",
                  div(class = "compound-select-wrap",
                    style = "display:flex; align-items:center; gap:10px; padding-bottom:0;",
                    materialSwitch(
                      inputId = "remove_outliers",
                      label   = "Remove flagged outliers",
                      value   = FALSE,
                      status  = "primary",
                      right   = TRUE
                    ),
                    tags$span(
                      style = "font-size:11px; color:var(--text-muted);",
                      "Excludes experiments with a Red plate flag or a failed dose\u2013response fit."
                    )
                  ),
                  tabsetPanel(
                    tabPanel("Dose\u2013Response Curves",
                      div(class = "compound-select-wrap",
                        selectInput("selected_drug_drc", "Select perturbation:", choices = NULL, selected = NULL)
                      ),
                      div(class = "plot-wrapper", plotlyOutput("dose_response_plot", height = "430px"))
                    ),
                    tabPanel("Reproducibility (MSR)",
                      div(class = "compound-select-wrap",
                        selectInput("selected_drug_msr", "Reference compound:", choices = NULL, selected = NULL)
                      ),
                      div(class = "plot-wrapper", plotlyOutput("msr_plot", height = "430px")),
                      div(style = "padding: 0 22px 16px; font-size: 12px; color: var(--text-muted); line-height: 1.5;",
                        HTML("<strong>Reading this plot:</strong> Moving Minimum Significant Ratio of the reference
                          compound's IC50 across this cell line's runs. <strong>MSR &lt; 3</strong> indicates acceptable
                          assay reproducibility. Requires the reference compound to have a valid dose&ndash;response on
                          each plate. The amber line marks your input experiment.")
                      )
                    )
                  )
                )
              ),
              # series diagnosis: a constant/step/ramp/variance read per
              # metric, with maturity gating and a confidence checklist
              # instead of hidden statistics. Grouping alerts across metrics
              # into one incident and attributing a cause are later work --
              # this tab reports one series' own evidence only.
              # one consolidated report per assay: status/history, the
              # stacked chart with shared incident bands, then the
              # plain-language narrative for the selected incident.
              tabPanel("Series Diagnosis",
                div(style = "padding: 16px 22px 0;",
                  uiOutput("diagnosis_header"),
                  div(style = "font-size: 12px; color: var(--text-muted); margin-bottom: 4px;",
                    "Click a run inside a shaded incident to show its evidence below."),
                  div(class = "plot-wrapper", plotlyOutput("stacked_chart", height = "700px")),
                  div(style = "margin-top: 16px; padding: 16px; background: #F5F0E6; border-radius: 6px;",
                    uiOutput("evidence_narrative")
                  ),
                  div(style = "padding: 14px 0 0; font-size: 12px; color: var(--text-muted);", "Events:"),
                  div(class = "plot-wrapper", DT::DTOutput("event_table"))
                )
              ),
            ),
          )
        )
      ),
      # well and plate summary cards: only visible on the plate qc tab
      conditionalPanel(
        condition = "input.qc_tabs == 'Plate QC Overview'",
        div(class = "info-grid",
          # well summary: details for the well clicked on the qc plot
          div(class = "coral-card",
            div(class = "card-header",
              div(
                div(class = "card-title", "Well Information"),
                div(class = "card-subtitle", "Details for selected well")
              ),
              div(class = "card-pill", "Well")
            ),
            div(class = "card-body", uiOutput("well_summary"))
          ),
          # plate summary: aggregate statistics for the currently selected plate
          div(class = "coral-card",
            div(class = "card-header",
              div(
                div(class = "card-title", "Plate Information"),
                div(class = "card-subtitle", "Statistics for selected plate")
              ),
              div(class = "card-pill", "Plate")
            ),
            div(class = "card-body", uiOutput("plate_summary"))
          )
        )
      )
    )
  )
)