server <- function(input, output, session) {

  roots <- c(home = "~")
  shinyDirChoose(input, "cell_line_dir", roots = roots)

  onStop(function() {
    cat("Shiny session stopped — cleaning up\n")
  })

  # ~~~~~~~~~~~~~~~~~~~~~~~~ IMMEDIATE INPUTS ~~~~~~~~~~~~~~~~~~~~~~~~ #

  # experiment data for the inputted LIMS ID
  experiment_data_df <- reactive({ req(input$lims_exp)
      fetch_experiment_data(input$lims_exp)
    }) |> bindEvent(input$run_pipeline)

  # raw longitudinal data for the inputted cell line (spans ALL study_names).
  # fetched once per pipeline run; the study_name filter is applied downstream.
  cell_line_info_raw <- reactive({ req(input$cell_line)
      fetch_cell_line_data(input$cell_line)
    }) |> bindEvent(input$run_pipeline)

  # populate the study_name filter choices from the cell line's own history
  observeEvent(cell_line_info_raw(), {
    req(cell_line_info_raw())
    studies <- cell_line_info_raw()$study_name
    studies <- sort(unique(studies[!is.na(studies) & studies != ""]))
    updateSelectInput(session, "study_name_filter",
                      choices = c("All", studies), selected = "All")
  })

  # populate the experiment_type filter choices from the cell line's own history
  observeEvent(cell_line_info_raw(), {
    req(cell_line_info_raw())
    experiments <- cell_line_info_raw()$experiment_type
    experiments <- sort(unique(experiments[!is.na(experiments) & experiments != ""]))
    updateSelectInput(session, "experiment_type_filter",
                      choices = c("All", experiments), selected = "All")
  })

  # EARLIEST-LEVEL SUBSET: every downstream view (cell line overview, compound,
  # drift) reads from this, so selecting a study_name scopes the entire app.
  # "All" preserves the full pooled behavior.
  cell_line_info_df <- reactive({
    req(cell_line_info_raw())
    df <- cell_line_info_raw()
    if (isTruthy(input$study_name_filter) && input$study_name_filter != "All") {
      df <- dplyr::filter(df, study_name == input$study_name_filter)
    }
    if (isTruthy(input$experiment_type_filter) && input$experiment_type_filter != "All") {
      df <- dplyr::filter(df, experiment_type == input$experiment_type_filter)
    }
    df
  })

  # drug list from the (filtered) cell line data
  drug_list <- reactive({ req(cell_line_info_df())
    fetch_drug_list(cell_line_info_df())
  })

  # populate drug choices for DRC and MSR plots
  observeEvent(drug_list(), {
    updateSelectInput(session, "selected_drug_drc", choices = drug_list())
    updateSelectInput(session, "selected_drug_msr", choices = drug_list())
  })

  plate_for_viz <- reactive({req(input$plate_select)})

  thresholds <- reactive({
    tibble::tibble(
      metric_flag = c("cv_red", "cv_beige", "zprime_red", "zprime_beige", "ssmd_red", "ssmd_beige"),
      value       = c(input$cv_red, input$cv_beige, input$zprime_red, input$zprime_beige, input$ssmd_red, input$ssmd_beige)
    )
  })

  highlight_exp_id <- reactive({ input$lims_exp }) |> bindEvent(input$run_pipeline)

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

  # HEAVY prep — re-runs on pipeline run OR when the study_name filter changes,
  # since the filter reshapes the underlying frame everything is built from.
  prepared_qc <- reactive({
    req(experiment_data_df(), cell_line_info_df())
    t <- Sys.time()
    res <- prepare_qc_data(experiment_data_df(), cell_line_info_df())
    message("prepare_qc_data: ", round(difftime(Sys.time(), t, units="secs"),1), "s")
    res
  }) |> bindEvent(input$run_pipeline, input$study_name_filter, input$experiment_type_filter)

  # CHEAP regroup — re-runs on pipeline run, group_by change, or study filter.
  coral_metrics_df <- reactive({
    req(prepared_qc(), input$group_by)
    t <- Sys.time()
    res <- regroup_qc_metrics(prepared_qc(), input$group_by)
    message("regroup_qc_metrics: ", round(difftime(Sys.time(), t, units="secs"),1), "s")
    res
  }) |> bindEvent(input$run_pipeline, input$group_by, input$study_name_filter, input$experiment_type_filter)

  # flag metrics against thresholds - for individial plate view
  coral_flags_df <- reactive({ req(coral_metrics_df())
    flag_qc_metrics(coral_metrics_df()$qc_df, thresholds())
  })

  # flag metrics across entire cell line - for removing flagged plates
  cell_line_flags_df <- reactive({
    req(cell_line_info_df(), coral_metrics_df()$ssmd_df, input$group_by)

    ssmd_lookup <- coral_metrics_df()$ssmd_df %>%
      dplyr::select(dplyr::all_of(input$group_by), ssmd)

    qc_all <- cell_line_info_df() %>%
      dplyr::left_join(ssmd_lookup, by = input$group_by)

    flag_qc_metrics(qc_all, thresholds())
  })

  # ~~~~~~~~~~~~~~~~~~~~~~~~ SERIES DIAGNOSIS ~~~~~~~~~~~~~~~~~~~~~~~~ #
  # build_series()/detect_series()/quantify_series(), scripts/spc_diagnosis.R.
  # Runs off the (filtered) cell-line frame, so the study_name filter scopes
  # it too. Grouping alerts into one incident and attributing a cause (M4)
  # are not implemented yet -- each metric's evidence is its own.

  drc_for_plot <- reactive({
    req(coral_metrics_df()$drc_df, cell_line_flags_df())
    drc <- coral_metrics_df()$drc_df
    if (isTruthy(input$remove_outliers)) {
      drc <- filter_drc_outliers(drc, cell_line_flags_df())
    }
    drc
  })

  DIAGNOSIS_METRICS <- c("z_prime", "cv", "avg_cv", "signal_to_background", "max_value", "min_value")

  # one build_series() per metric, for the portfolio grid and the stacked
  # run chart. Thresholds are read at pipeline-run time, same as the old
  # SPC layer -- changing a threshold slider alone doesn't retrigger this.
  diagnosis_series <- reactive({
    req(cell_line_info_df())
    th <- thresholds()
    stats::setNames(
      lapply(DIAGNOSIS_METRICS, function(m) build_series(cell_line_info_df(), m, th)),
      DIAGNOSIS_METRICS
    )
  }) |> bindEvent(input$run_pipeline, input$study_name_filter, input$experiment_type_filter)

  diagnosis_detections <- reactive({
    req(diagnosis_series())
    lapply(diagnosis_series(), detect_series)
  })

  diagnosis_effects <- reactive({
    req(diagnosis_series(), diagnosis_detections())
    mapply(quantify_series, diagnosis_series(), diagnosis_detections(), SIMPLIFY = FALSE)
  })

  # how many OTHER metrics have a changepoint within +/-2 runs of this one --
  # the cheap stand-in for score_confidence()'s "2+ related metrics move
  # together" check, short of full M4 incident grouping.
  diagnosis_co_movement <- reactive({
    req(diagnosis_detections())
    dets <- diagnosis_detections()
    cps  <- lapply(dets, function(d) if (nrow(d$changepoints) > 0) stats::na.omit(d$changepoints$idx) else integer(0))
    stats::setNames(lapply(names(cps), function(m) {
      this_cp <- cps[[m]]
      if (length(this_cp) == 0) return(NA_integer_)
      other <- unlist(cps[setdiff(names(cps), m)])
      sum(vapply(this_cp, function(cp) any(abs(other - cp) <= 2), logical(1)))
    }), names(cps))
  })

  diagnosis_confidence <- reactive({
    req(diagnosis_effects(), diagnosis_co_movement())
    eff <- diagnosis_effects(); co <- diagnosis_co_movement()
    stats::setNames(lapply(names(eff), function(m) score_confidence(eff[[m]], co[[m]])), names(eff))
  })

  # merges every non-stable region across metrics into incidents (lightweight
  # grouping only -- no cause attribution). Drives the shared incident bands
  # on the chart, the History header card, and the evidence narrative below.
  diagnosis_incidents <- reactive({
    req(diagnosis_detections(), diagnosis_effects())
    group_incidents(diagnosis_detections(), diagnosis_effects())
  })

  # which incident the evidence narrative describes -- defaults to the most
  # severe one whenever the incident list (re)computes, and is overridden by
  # clicking a point on the chart (see the plotly_click observer below).
  selected_incident_id <- reactiveVal(NULL)
  observeEvent(diagnosis_incidents(), {
    default <- most_severe_incident(diagnosis_incidents())
    selected_incident_id(if (is.null(default)) NULL else default$incident_id)
  })

  # clicking any run on the stacked chart picks the incident containing (or,
  # if the click isn't inside one, nearest to) that run -- the chart shows
  # every incident's band at once, so this is how the narrative below picks
  # which one to describe.
  observeEvent(plotly::event_data("plotly_click", source = "diagnosis_chart"), {
    click <- plotly::event_data("plotly_click", source = "diagnosis_chart")
    incidents <- diagnosis_incidents()
    req(click, length(incidents) > 0)

    lv <- shared_run_order(diagnosis_series())
    idx <- match(as.character(click$x), lv)
    req(!is.na(idx))

    containing <- Filter(function(inc) idx >= inc$start_idx && idx <= inc$end_idx, incidents)
    if (length(containing) > 0) {
      selected_incident_id(containing[[1]]$incident_id)
    } else {
      dists <- vapply(incidents, function(inc) min(abs(idx - inc$start_idx), abs(idx - inc$end_idx)), numeric(1))
      selected_incident_id(incidents[[which.min(dists)]]$incident_id)
    }
  })

  # the incident object the evidence narrative currently describes
  selected_incident <- reactive({
    incidents <- diagnosis_incidents()
    if (length(incidents) == 0) return(NULL)
    hit <- Filter(function(inc) identical(inc$incident_id, selected_incident_id()), incidents)
    if (length(hit) > 0) hit[[1]] else most_severe_incident(incidents)
  })

  # incident-level confidence: the weakest per-check result across the
  # incident's member metrics (see incident_confidence()'s own docstring).
  selected_incident_confidence <- reactive({
    inc <- selected_incident()
    req(diagnosis_confidence())
    empty_checklist <- stats::setNames(as.list(rep(NA, length(CONFIDENCE_CHECKS))), names(CONFIDENCE_CHECKS))
    if (is.null(inc)) return(list(points = 0, evaluated = 0, label = "Watch", checklist = empty_checklist))
    incident_confidence(inc, diagnosis_confidence())
  })

  # metadata-derived event log (instrument/SOP/container/passage) for the
  # chart's event icons and the Events table -- not tested against any
  # metric's own changepoints (that's attribution, out of scope here).
  diagnosis_events <- reactive({
    req(cell_line_info_df())
    detect_metadata_events(extract_metric_wells(cell_line_info_df(), "cv"))
  }) |> bindEvent(input$run_pipeline, input$study_name_filter, input$experiment_type_filter)

  # moving MSR for the selected reference compound.
  # drc_df already comes from the study-filtered frame, so MSR is scoped too.
  msr_df <- reactive({
    req(drc_for_plot(), input$selected_drug_msr)
    compute_moving_msr(drc_for_plot(), input$selected_drug_msr)
  })

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

  # experiment metadata summary
  output$experiment_summary <- renderUI({
    if (is.null(coral_metrics_df())) {
      return(div(class = "exp-info-placeholder", "Run the pipeline to load experiment info."))
    }

    columns_to_show <- c("experiment_id", "container", "study_name", "experiment_name",
                        "start_date", "instrument", "sop", "experiment_type", "assay_type")
    labels <- c(
      experiment_id   = "Experiment ID",
      container       = "Container",
      study_name      = "Study",
      experiment_name = "Experiment Name",
      start_date      = "Start Date",
      instrument      = "Instrument",
      sop             = "SOP",
      experiment_type = "Experiment Type",
      assay_type      = "Assay Type"
    )

    div(
      style = "display:flex; flex-direction:row; width:100%;",
      lapply(columns_to_show, function(col) {
        values <- coral_metrics_df()$qc_df[[col]]
        if (col == "container") values <- trimws(gsub("Corning product number \\d+", "", values))
        card_content <- paste(unique(values), collapse = ", ")
        div(class = "exp-info-item",
          div(class = "exp-info-label", labels[[col]]),
          div(class = "exp-info-value", card_content)
        )
      })
    )
  })

  # well-level summary for the clicked well
  output$well_summary <- renderUI({ req(coral_flags_df(), plate_for_viz())
    click_data <- event_data("plotly_click", source = "A")
    req(click_data)
    well_id_clicked <- click_data$customdata

    well_data <- coral_flags_df() %>%
      filter(plate_id == plate_for_viz(), well_id == well_id_clicked) %>%
      select(
        "well_id", "result", "norm_result", "meta", "mean", "sd",
        "replicate_group", "rg_drug", "rg_concentration", "cv", "well_cv_flag"
      )

    if (nrow(well_data) == 0) return("No well-level QC data available.")

    labels <- c(
      well_id          = "Well ID",
      result           = "Result",
      norm_result      = "Norm Result",
      meta             = "Meta",
      mean             = "Mean",
      sd               = "Std Dev",
      replicate_group  = "Replicate Group",
      rg_drug          = "Drug",
      rg_concentration = "Concentration",
      cv               = "CV",
      well_cv_flag     = "CV Flag"
    )

    numeric_cols <- c("result", "norm_result", "mean", "sd", "rg_concentration", "cv")

    fmt <- function(col, val) {
      if (col %in% numeric_cols) {
        num <- suppressWarnings(as.numeric(val))
        if (!is.na(num)) return(round(num, 2))
      }
      val
    }

    tagList(
      div(
        class = "exp-stats",
        lapply(names(well_data), function(nm) {
          div(
            class = "exp-stat-item",
            div(class = "exp-stat-label", labels[[nm]]),
            div(class = "exp-stat-value", style = "font-size:13px;",
              as.character(fmt(nm, well_data[[nm]][1]))
            )
          )
        })
      )
    )
  })

  # plate-level summary for the selected plate
  output$plate_summary <- renderUI({
    req(coral_flags_df(), plate_for_viz())

    plate_data <- coral_flags_df() %>%
      filter(plate_id == plate_for_viz()) %>%
      select(
        "plate_id", "avg_cv", "avg_cv_flag", "z_prime", "zprime_flag",
        "ssmd", "ssmd_flag", "plate_flag", "flag_summary"
      )

    if (nrow(plate_data) == 0) return("No plate-level QC data available.")

    labels <- c(
      plate_id     = "Plate ID",
      avg_cv       = "Avg CV",
      avg_cv_flag  = "CV Flag",
      z_prime      = "Z\u2032 Factor",
      zprime_flag  = "Z\u2032 Flag",
      ssmd         = "SSMD",
      ssmd_flag    = "SSMD Flag",
      plate_flag   = "Plate Flag",
      flag_summary = "Flag Summary"
    )

    numeric_cols <- c("avg_cv", "z_prime", "ssmd")

    fmt <- function(col, val) {
      if (col %in% numeric_cols) {
        num <- suppressWarnings(as.numeric(val))
        if (!is.na(num)) return(round(num, 2))
      }
      val
    }

    tagList(
      div(
        class = "exp-stats",
        lapply(names(plate_data), function(nm) {
          div(
            class = "exp-stat-item",
            div(class = "exp-stat-label", labels[[nm]]),
            div(class = "exp-stat-value", style = "font-size:13px;",
              as.character(fmt(nm, plate_data[[nm]][1]))
            )
          )
        })
      )
    )
  })

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

  # per-plate + cell-line + compound plots
  output$qc_plot <- renderPlotly({ req(coral_flags_df(), plate_for_viz())
    plot_well_plate(coral_flags_df(), plate_for_viz())})

  output$zprime_plot      <- renderPlotly({ plot_zprime(cell_line_info_df(), group_by_col = input$group_by, highlight_exp = highlight_exp_id()) })
  output$cv_plot          <- renderPlotly({ plot_cv(cell_line_info_df(), group_by_col = input$group_by, highlight_exp = highlight_exp_id()) })
  output$SSMD_plot        <- renderPlotly({ plot_SSMD(coral_metrics_df()$ssmd_df, group_by_col = input$group_by, highlight_exp = highlight_exp_id()) })
  output$raw_control_plot <- renderPlotly({ plot_raw_controls(cell_line_info_df(), group_by_col = input$group_by, highlight_exp = highlight_exp_id())})

  output$dose_response_plot <- renderPlotly({ plot_dose_response(drc_for_plot(), group_by_col = input$group_by, selected_drug = input$selected_drug_drc)})

  output$msr_plot <- renderPlotly({ req(msr_df())
    plot_msr(msr_df(), group_by_col = "start_date", highlight_exp = highlight_exp_id())
  })

  # Current status + History header cards.
  output$diagnosis_header <- renderUI({
    req(diagnosis_series(), diagnosis_incidents())
    render_status_history_header(diagnosis_series(), diagnosis_incidents())
  })

  # Stacked dot-only run charts, shared experiment-ID x-axis, every metric,
  # with shared incident bands spanning every panel.
  output$stacked_chart <- renderPlotly({
    req(diagnosis_series(), diagnosis_detections(), diagnosis_incidents())
    render_stacked_chart(diagnosis_series(), diagnosis_detections(), diagnosis_incidents(),
                          metadata_events = diagnosis_events(), highlight_exp = highlight_exp_id())
  })

  # Evidence narrative for the sidebar-selected incident: headline,
  # confidence + reasons, what changed / most consistent with / worth
  # checking, and the collapsed Advanced-details drawer.
  output$evidence_narrative <- renderUI({
    req(diagnosis_incidents())
    render_evidence_narrative(selected_incident(), selected_incident_confidence())
  })

  # auto-detected metadata events (instrument/SOP/container/passage),
  # flagging which coincide with the currently-shown incident's run span.
  output$event_table <- DT::renderDT({
    req(diagnosis_events())
    render_events_section(diagnosis_events(), selected_incident())
  })

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

  # refresh plate dropdown when metrics update
  observeEvent(coral_metrics_df(), { req(coral_metrics_df()$qc_df)

    plates <- unique(coral_metrics_df()$qc_df$plate_id)
    updateSelectInput(session, "plate_select",
      choices = plates, selected = plates[1])
  })

}