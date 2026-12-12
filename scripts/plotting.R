#'
#' Reconstructs smooth curves and predicted points from stored 4PL params
#' for an already-filtered (single drug) drc_df. Cheap because it runs on a
#' handful of rows, not every drug.
#'
add_drc_curves <- function(drug_data) {

  predict_4pl <- function(conc, hill, lower, upper, ec50) {
    lower + (upper - lower) / (1 + exp(hill * (log(conc) - log(ec50))))
  }

  drug_data %>%
    mutate(
      predicted_points = pmap(list(data, hill, min_value, max_value, rel50),
        function(df, h, lo, hi, ec50) {
          if (is.na(ec50) || is.na(h)) {
            return(df %>%
                     select(rg_concentration, norm_result) %>%
                     mutate(predicted_response = NA_real_, residual = NA_real_))
          }
          df %>%
            filter(is.finite(norm_result), is.finite(rg_concentration),
                   rg_concentration > 0, norm_result >= 0) %>%
            select(rg_concentration, norm_result) %>%
            mutate(
              predicted_response = predict_4pl(rg_concentration, h, lo, hi, ec50),
              residual           = norm_result - predicted_response
            )
        }),
      curve_smooth = pmap(list(data, hill, min_value, max_value, rel50),
        function(df, h, lo, hi, ec50) {
          if (is.na(ec50) || is.na(h)) return(NULL)
          conc_min <- max(min(df$rg_concentration[df$rg_concentration > 0], na.rm = TRUE), 1e-10)
          conc_max <- max(df$rg_concentration, na.rm = TRUE)
          conc_seq <- exp(seq(log(conc_min), log(conc_max), length.out = 200))
          tibble(
            rg_concentration   = conc_seq,
            predicted_response = predict_4pl(conc_seq, h, lo, hi, ec50)
          )
        })
    )
}


#'
#' Plots a plate layout with wells colored by QC flags.
#'
#' @param experiment_data_df A dataframe containing well-level data (e.g., well_id, plate_id, meta, QC flags).
#' @param plate Plate ID to filter and display.
#' @return A Plotly object showing the plate layout with wells colored by QC status.
#'
plot_well_plate <- function(experiment_data_df, plate) {

  # if no plate or wrong plate is selected, reprompt the user rather than moving forward with the pipeline
  shiny::validate(
    shiny::need(!is.null(plate) && nzchar(plate), "Please select a plate ID to view the plate layout."),
    shiny::need(plate %in% experiment_data_df$plate_id, paste0("Plate ID '", plate, "' was not found in the data. Please select a valid plate ID."))
  )
  experiment_data_df <- experiment_data_df %>% filter(plate_id == plate)

  experiment_data_df <- experiment_data_df %>%
    mutate(
      # match a well code (letters+digits) as a standalone _-delimited segment,
      # so it works whether the code is at the end (A01) or in the middle (3201_G05_nvar)
      well_code = str_extract(well_id, "(?<=^|_)[A-Z]+[0-9]+(?=$|_)"),
      Row = str_extract(well_code, "^[A-Z]+"),
      Col = as.numeric(str_extract(well_code, "[0-9]+"))
    )

  shiny::validate(
    shiny::need(
      any(!is.na(experiment_data_df$well_code)),
      "Could not parse any well IDs into row/column coordinates. Check the well_id format."
    )
  )

  all_rows <- sort(unique(experiment_data_df$Row))
  all_cols <- sort(unique(experiment_data_df$Col))

  experiment_data_df <- experiment_data_df %>%
    mutate(
      Row = factor(Row, levels = rev(all_rows)),
      Row_num = as.numeric(Row),

      is_control = meta %in% c("0% Control", "100% Control"),
      is_ignored = meta %in% c("Ignore Wells"),

      color = case_when(
        is_ignored ~ "gray",
        TRUE ~ color_map[well_cv_flag]
      )
    )

  p <- plot_ly(source = "A") %>%
    add_trace(
      data = experiment_data_df,
      x = ~Col,
      y = ~Row_num,
      type = "scatter",
      mode = "markers",
      marker = list(size = 1, opacity = 0),
      customdata = ~well_id,
      hovertemplate = "%{customdata}<extra></extra>",
      showlegend = FALSE
    )

  p <- p %>%
    layout(
      shapes = I(lapply(seq_len(nrow(experiment_data_df)), function(i) {
        line_style <- if (experiment_data_df$is_control[i]) {
          list(color = "black", width = 5)   # control wells
        } else {
          list(color = "black", width = 1) # regular wells
        }
        list(
          type = "circle",
          x0 = experiment_data_df$Col[i] - 0.5,
          x1 = experiment_data_df$Col[i] + 0.5,
          y0 = experiment_data_df$Row_num[i] - 0.5,
          y1 = experiment_data_df$Row_num[i] + 0.5,
          fillcolor = experiment_data_df$color[i],
          line = line_style
        )
      })),
      xaxis = list(
        title = "Column",
        tickmode = "linear",
        dtick = 1,
        showgrid = FALSE,
        zeroline = FALSE,
        scaleanchor = "y",
        constrain = "domain"
      ),
      yaxis = list(
        title = "Row",
        tickmode = "array",
        tickvals = seq_along(all_rows),
        ticktext = rev(all_rows),
        showgrid = FALSE,
        zeroline = FALSE,
        constrain = "domain"
      ),
      legend = list(title = list(text = "QC Flag"), orientation = "v"),
      plot_bgcolor = "white",
      hovermode = "closest"
    )

  flag_levels <- unique(experiment_data_df$well_cv_flag)
  flag_colors <- color_map[flag_levels]

  for (i in seq_along(flag_levels)) {
    p <- p %>%
      add_trace(
        x = NULL, y = NULL,
        type = "scatter",
        mode = "markers",
        marker = list(size = 20, color = flag_colors[i], symbol = "square"),
        name = flag_levels[i],
        showlegend = TRUE
      )
  }

  plotly::event_register(p, "plotly_click")
  return(p)
}

#'
#' Plots raw control values across groups.
#'
#' @param cell_line_info_df A dataframe containing control wells and result values.
#' @param group_by_col Column used for grouping (e.g., experiment_id).
#' @param enforce_numeric Whether to treat the grouping variable as numeric for ordering. This is automatically set when the group_by variable is selected.
#' @return A scatter plot of raw control values by group, colored by control type.
#'
plot_raw_controls <- function(cell_line_info_df, group_by_col = "experiment_id", enforce_numeric = FALSE, highlight_exp = NULL) {

  if (group_by_col == "culture_passage") enforce_numeric = TRUE

  controls_df <- cell_line_info_df %>%
    filter(meta %in% c('100% Control', '0% Control')) %>%
    mutate(
      result = as.numeric(result),
      meta   = factor(meta, levels = c("0% Control", "100% Control"))
    )

  ord <- create_ordering(controls_df, group_by_col, enforce_numeric)

  p <- plot_ly(
    data = ord$data,
    x = as.formula(paste0("~", group_by_col)),
    y = ~result,
    type = "scatter",
    mode = "markers",
    color = ~meta,
    colors = c("0% Control" = "blue", "100% Control" = "orange"),
    marker = list(size = 7)
  ) %>%
    layout(
      xaxis = list(title = group_by_col, type = "category",
                   categoryorder = "array", categoryarray = as.character(ord$levels)),
      yaxis = list(title = "Raw Value"),
      hovermode = "closest"
    )

  # amber "your experiment" vline + label, inlined (category axis)
  yr <- range(ord$data$result, na.rm = TRUE)
  if (!is.null(highlight_exp) && all(is.finite(yr))) {
    lv  <- as.character(ord$levels)
    row <- controls_df[as.character(controls_df$experiment_id) == as.character(highlight_exp), , drop = FALSE]
    if (nrow(row) > 0) {
      val <- row[[group_by_col]][1]
      xv  <- if (group_by_col == "start_date") as.character(as.Date(val)) else format(as.numeric(as.character(val)), scientific = FALSE, trim = TRUE)
      idx <- match(xv, lv)
      if (!is.na(idx)) {
        p <- add_trace(p, x = factor(rep(xv, 2), levels = lv), y = yr,
          type = "scatter", mode = "lines", line = list(color = "red", width = 1),
          name = "Your experiment", hoverinfo = "skip", showlegend = FALSE, inherit = FALSE)
        p <- add_annotations(p, x = idx - 1L, xref = "x", y = 0.98, yref = "paper",
          text = "Your experiment", showarrow = FALSE, yanchor = "bottom",
          xanchor = "center", font = list(size = 10, color = "#B8860B"))
      }
    }
  }
  p
}

#'
#' Plots Z'-factor across groups with variability reference lines.
#'
#' @param zprime_df A dataframe containing Z'-factor values per plate or group.
#' @param group_by_col Column used for grouping (e.g., experiment_id).
#' @param enforce_numeric Whether to treat the grouping variable as numeric for ordering. This is automatically set when the group_by variable is selected.
#' @return A Plotly object with average Z'-factor trends, individual points, and SD reference lines.
#'
plot_zprime <- function(zprime_df, group_by_col = "experiment_id", enforce_numeric = FALSE, highlight_exp = NULL) {

  if (group_by_col == "culture_passage") {
    enforce_numeric = TRUE
  }

  # average z_prime per group
  avg_df <- zprime_df %>%
    group_by(.data[[group_by_col]]) %>%
    summarise(
      z_prime = mean(z_prime, na.rm = TRUE),
      .groups = "drop"
    )

  z_mean <- mean(avg_df$z_prime, na.rm = TRUE)
  z_sd   <- sd(avg_df$z_prime, na.rm = TRUE)

  sd_lines <- data.frame(
    y = c(z_mean - 3*z_sd, z_mean - 2*z_sd, z_mean - z_sd,
          z_mean,
          z_mean + z_sd, z_mean + 2*z_sd, z_mean + 3*z_sd),
    name = c("-3 SD", "-2 SD", "-1 SD", "Mean", "+1 SD", "+2 SD", "+3 SD"),
    color = c("#FF6666", "#f2aa1aff", "#4cc077ff", "black", "#4cc077ff", "#f2aa1aff", "#FF6666"),
    dash = c("dash","dash","dash","solid","dash","dash","dash")
  )

  ord_avg <- create_ordering(avg_df, group_by_col, enforce_numeric)
  ord_ind <- create_ordering(zprime_df, group_by_col, enforce_numeric)

  # averaged line
  p <- plot_ly(
    ord_avg$data,
    x = as.formula(paste0("~", group_by_col)),
    y = ~z_prime,
    type = "scatter",
    mode = "lines+markers",
    name = "Z'-factor (avg)",
    line = list(width = 2, color = "blue"),
    marker = list(size = 8, color = "blue")
  )

  # individual plate points
  p <- add_trace(
    p,
    data = ord_ind$data,
    x = as.formula(paste0("~", group_by_col)),
    y = ~z_prime,
    type = "scatter",
    mode = "markers",
    name = "Individual plates",
    marker = list(size = 6, color = "lightblue", opacity = 0.7),
    hovertext = ~plate_id,
    hoverinfo = "text+y",
    inherit = FALSE
  )

  # SD reference lines
  for(i in 1:nrow(sd_lines)) {
    p <- add_lines(
      p,
      x = as.formula(paste0("~", group_by_col)),
      data = ord_avg$data,
      y = rep(sd_lines$y[i], nrow(ord_avg$data)),
      name = sd_lines$name[i],
      line = list(color = sd_lines$color[i], width = 1.5, dash = sd_lines$dash[i]),
      showlegend = TRUE,
      inherit = FALSE
    )
  }

  p <- p %>% layout(
    xaxis = list(
      title = group_by_col,
      type = ord_avg$x_type,
      categoryorder = "array",
      categoryarray = as.character(ord_avg$levels)
    ),
    yaxis = list(title = "Z'-factor"),
    hovermode = "closest"
  )

  # mark "your experiment" vline + label, inlined (category axis)
  yr <- range(c(ord_ind$data$z_prime, sd_lines$y), na.rm = TRUE)
  if (!is.null(highlight_exp) && all(is.finite(yr))) {
    lv  <- as.character(ord_avg$levels)
    row <- zprime_df[as.character(zprime_df$experiment_id) == as.character(highlight_exp), , drop = FALSE]
    if (nrow(row) > 0) {
      val <- row[[group_by_col]][1]
      xv  <- if (group_by_col == "start_date") as.character(as.Date(val)) else format(as.numeric(as.character(val)), scientific = FALSE, trim = TRUE)
      idx <- match(xv, lv)
      if (!is.na(idx)) {
        p <- add_trace(p, x = factor(rep(xv, 2), levels = lv), y = yr,
          type = "scatter", mode = "lines", line = list(color = "red", width = 1),
          name = "Your experiment", hoverinfo = "skip", showlegend = FALSE, inherit = FALSE)
        p <- add_annotations(p, x = idx - 1L, xref = "x", y = 0.98, yref = "paper",
          text = "Your experiment", showarrow = FALSE, yanchor = "bottom",
          xanchor = "center", font = list(size = 10, color = "F0A020"))
      }
    }
  }
  p
}

#'
#' Plots average CV across groups over time.
#'
#' @param cv_df A dataframe containing avg_cv values per plate or group.
#' @param group_by_col Column used for grouping (e.g., experiment_id).
#' @param enforce_numeric Whether to treat the grouping variable as numeric for ordering.
#' @return A Plotly line+marker plot of average CV per group.
#'
plot_cv <- function(cv_df, group_by_col = "experiment_id", enforce_numeric = FALSE, highlight_exp = NULL) {

  if (group_by_col == "culture_passage") enforce_numeric = TRUE

  # average CV per group
  avg_df <- cv_df %>%
    group_by(.data[[group_by_col]]) %>%
    summarise(avg_cv = mean(avg_cv, na.rm = TRUE), .groups = "drop")

  ord <- create_ordering(avg_df, group_by_col, enforce_numeric)

  p <- plot_ly(
    ord$data,
    x = as.formula(paste0("~", group_by_col)),
    y = ~avg_cv,
    type = "scatter",
    mode = "lines+markers",
    name = "Avg CV",
    line = list(width = 2, color = "#7B4FE0"),
    marker = list(size = 7, color = "#7B4FE0")
  ) %>%
    layout(
      xaxis = list(title = group_by_col, type = ord$x_type,
                   categoryorder = "array", categoryarray = as.character(ord$levels)),
      yaxis = list(title = "Average CV (%)"),
      hovermode = "closest"
    )

  # amber "your experiment" vline + label, inlined (category axis)
  yr <- range(ord$data$avg_cv, na.rm = TRUE)
  if (!is.null(highlight_exp) && all(is.finite(yr))) {
    lv  <- as.character(ord$levels)
    row <- cv_df[as.character(cv_df$experiment_id) == as.character(highlight_exp), , drop = FALSE]
    if (nrow(row) > 0) {
      val <- row[[group_by_col]][1]
      xv  <- if (group_by_col == "start_date") as.character(as.Date(val)) else format(as.numeric(as.character(val)), scientific = FALSE, trim = TRUE)
      idx <- match(xv, lv)
      if (!is.na(idx)) {
        p <- add_trace(p, x = factor(rep(xv, 2), levels = lv), y = yr,
          type = "scatter", mode = "lines", line = list(color = "red", width = 1),
          name = "Your experiment", hoverinfo = "skip", showlegend = FALSE, inherit = FALSE)
        p <- add_annotations(p, x = idx - 1L, xref = "x", y = 0.98, yref = "paper",
          text = "Your experiment", showarrow = FALSE, yanchor = "bottom",
          xanchor = "center", font = list(size = 10, color = "#B8860B"))
      }
    }
  }
  p
}


#'
#' Plots SSMD values across groups.
#'
#' @param SSMD_df A dataframe containing SSMD values.
#' @param group_by_col Column used for grouping (e.g., experiment_id).
#' @param enforce_numeric Whether to treat the grouping variable as numeric for ordering. This is automatically set when the group_by variable is selected.
#' @return A bar plot of SSMD per group.
#'
plot_SSMD <- function(SSMD_df, group_by_col = "experiment_id", enforce_numeric = FALSE, highlight_exp = NULL) {
  if (group_by_col == "culture_passage") { # this is nested so we have to add a column for grouping
    enforce_numeric = TRUE
  }
  ord <- create_ordering(SSMD_df, group_by_col, enforce_numeric)

  p <- plot_ly(ord$data) %>%
    add_bars(
      x = as.formula(paste0("~", group_by_col)),
      y = ~ssmd,
      name = "SSMD (Strictly Standardized Mean Difference)"
    ) %>%
    layout(
      xaxis = list(
        title = group_by_col,
        type = ord$x_type,
        categoryorder = "array",
        categoryarray = as.character(ord$levels)
      ),
      yaxis = list(title = "SSMD"),
      hovermode = "closest"
    )

  # amber "your experiment" vline + label, inlined (category axis)
  yr <- range(c(0, ord$data$ssmd), na.rm = TRUE)
  if (!is.null(highlight_exp) && all(is.finite(yr))) {
    lv  <- as.character(ord$levels)
    row <- SSMD_df[as.character(SSMD_df$experiment_id) == as.character(highlight_exp), , drop = FALSE]
    if (nrow(row) > 0) {
      val <- row[[group_by_col]][1]
      xv  <- if (group_by_col == "start_date") as.character(as.Date(val)) else format(as.numeric(as.character(val)), scientific = FALSE, trim = TRUE)
      idx <- match(xv, lv)
      if (!is.na(idx)) {
        p <- add_trace(p, x = factor(rep(xv, 2), levels = lv), y = yr,
          type = "scatter", mode = "lines", line = list(color = "red", width = 1),
          name = "Your experiment", hoverinfo = "skip", showlegend = FALSE, inherit = FALSE)
        p <- add_annotations(p, x = idx - 1L, xref = "x", y = 0.98, yref = "paper",
          text = "Your experiment", showarrow = FALSE, yanchor = "bottom",
          xanchor = "center", font = list(size = 10, color = "#B8860B"))
      }
    }
  }
  p
}

#'
#' Plots dose–response curves for a selected drug across groups.
#'
#' @param drc_df A dataframe containing dose–response data and fitted 4PL parameters.
#' @param group_by_col Column used for grouping (e.g., experiment_id).
#' @param selected_drug Drug name to filter and plot.
#' @return A Plotly object with fitted curves, observed points, and IC50 markers.
#'
plot_dose_response <- function(drc_df, group_by_col =  "experiment_id", selected_drug = "") {

  drug_data <- drc_df %>%
    filter(rg_drug == selected_drug) %>%
    add_drc_curves()  # filter by the selected drug

  # sorted group order for the legend (numeric for experiment_id/passage, chronological for date)
  if (group_by_col == "start_date") {
    groups <- as.character(sort(unique(as.Date(drug_data[[group_by_col]]))))
  } else {
    groups <- format(sort(unique(as.numeric(as.character(drug_data[[group_by_col]])))), scientific = FALSE, trim = TRUE)
  }

  # just making a color palette for the different groups
  n_groups <- length(groups)
  pal <- setNames(
    colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(n_groups),
    groups
  )

  p <- plot_ly()

  group_vals <- if (group_by_col == "start_date") {
    as.character(as.Date(drug_data[[group_by_col]]))
  } else {
    format(as.numeric(as.character(drug_data[[group_by_col]])), scientific = FALSE, trim = TRUE)
  }

  for (grp in groups) {
    rows <- drug_data %>% filter(group_vals == grp)
    colour <- pal[[as.character(grp)]]
    label  <- as.character(grp)

    for (i in seq_len(nrow(rows))) {

      row <- rows[i, ]

      smooth <- row$curve_smooth[[1]]
      if (!is.null(smooth)) {
        p <- p %>%
          add_trace(
            data = smooth,
            x = ~rg_concentration, y = ~predicted_response,
            type = "scatter", mode = "lines",
            name = label,
            legendgroup = label,
            line = list(color = colour, width = 2),
            showlegend = (i == 1)  # only show legend once per group
          )
      }

      pts <- row$predicted_points[[1]]
      if (!is.null(pts)) {
        p <- p %>%
          add_trace(
            data = pts,
            x = ~rg_concentration, y = ~norm_result,
            type = "scatter", mode = "markers",
            name = label,
            legendgroup = label,
            showlegend = FALSE,
            marker = list(color = colour, size = 7, opacity = 0.7)
          )
      }

      if (!is.na(row$rel50)) {
        y_seq <- seq(0, 100, length.out = 50)
        p <- p %>%
          add_trace(
            x = rep(row$rel50, 50),
            y = y_seq,
            type = "scatter", mode = "lines",
            line = list(color = colour, width = 1.5, dash = "dash"),
            legendgroup = label,
            showlegend = FALSE
          )
      }
    }
  }
  p %>%
    layout(
      title = list(
        text = paste0("Dose-Response Curve: ", selected_drug),
        font = list(size = 16)
      ),
      xaxis = list(
        title = "Concentration",
        type  = "log",
        exponentformat = "power"
      ),
      yaxis = list(
        title = "Normalized Response (%)",
        range = c(0, 120)
      ),
      legend = list(
        title = list(text = paste0("<b>", group_by_col, "</b>")),
        orientation = "v",
        traceorder = "normal"
      ),
      hovermode = "closest"
    )
}

#' Core metrics shown by default in the stacked chart (matches the example
#' report layout) + more metrics are the ones im playing around with
CORE_METRICS <- c("z_prime", "avg_cv", "max_value", "min_value")
MORE_METRICS <- c("ssmd", "signal_to_background")

#' True when every mapped spec bound is met -- used for the ONE encoding the
#' dot color carries. Never region-type-based: "red" means out of spec, not
#' "something happened here" (that's what the incident band is for).
meets_spec <- function(raw_value, spec) {
  if (is.null(spec) || (is.na(spec$lo) && is.na(spec$hi))) return(NA)
  ok <- TRUE
  if (!is.na(spec$lo)) ok <- ok & (raw_value >= spec$lo)
  if (!is.na(spec$hi)) ok <- ok & (raw_value <= spec$hi)
  ok
}

#' Status/history header (figure 1's replacement): a pass/fail read over the
#' last few runs, plus the most recent incident's run span and whether it
#' resolved. Answers "where should I look?" without a cross-assay grid
render_status_history_header <- function(series_list, incidents) {
  recent_fail <- FALSE; checked_any <- FALSE; fail_metrics <- character(0)
  for (m in names(series_list)) {
    series <- series_list[[m]]
    if (is.null(series$spec) || (is.na(series$spec$lo) && is.na(series$spec$hi))) next
    runs <- series$runs
    if (nrow(runs) == 0) next
    recent <- utils::tail(runs$raw_value, min(6, nrow(runs)))
    ok <- vapply(recent, meets_spec, logical(1), spec = series$spec)
    checked_any <- TRUE
    if (any(!ok, na.rm = TRUE)) { recent_fail <- TRUE; fail_metrics <- c(fail_metrics, METRIC_LABELS[[m]] %||% m) }
  }

  status_text <- if (!checked_any) "No spec mapped"
                 else if (recent_fail) sprintf("Out of spec: %s", paste(fail_metrics, collapse = ", "))
                 else "In spec"
  status_detail <- if (!checked_any) "No generic spec bounds are mapped for this assay's metrics yet."
                    else if (recent_fail) "One or more recent runs are outside the generic spec."
                    else sprintf("Last %d runs all pass spec.", min(6, vapply(series_list, function(s) nrow(s$runs), integer(1))[1]))

  latest <- if (length(incidents) > 0) incidents[[length(incidents)]] else NULL
  history_title <- if (length(incidents) == 0) "No incidents" else sprintf("%d incident%s", length(incidents), if (length(incidents) == 1) "" else "s")
  history_detail <- if (is.null(latest)) "No notable changes detected yet."
                     else sprintf("Runs %s to %s, %s", latest$start_run, latest$end_run, latest$status)

  shiny::tagList(
    shiny::tags$div(style = "display:flex; gap:16px; margin-bottom:12px;",
      shiny::tags$div(style = sprintf("flex:1; padding:12px 16px; border-radius:6px; background:%s;",
                                        if (recent_fail) "#FDEDED" else "#EFF6EF"),
        shiny::tags$div(style = "font-size:12px; color:var(--text-muted);", "Current status"),
        shiny::tags$div(style = "font-size:16px; font-weight:700;", status_text),
        shiny::tags$div(style = "font-size:12px; color:var(--text-muted);", status_detail)
      ),
      shiny::tags$div(style = "flex:1; padding:12px 16px; border-radius:6px; background:#F5F0E6;",
        shiny::tags$div(style = "font-size:12px; color:var(--text-muted);", "History"),
        shiny::tags$div(style = "font-size:16px; font-weight:700; color:#8a5a2a;", history_title),
        shiny::tags$div(style = "font-size:12px; color:var(--text-muted);", history_detail)
      )
    ),
    shiny::tags$div(style = "display:flex; gap:16px; font-size:12px; color:var(--text-muted); margin-bottom:10px;",
      shiny::tags$span(shiny::tags$span(style = "color:#5B8FC7;", "●"), " Within spec"),
      shiny::tags$span(shiny::tags$span(style = "color:#CD4242;", "●"), " Outside spec"),
      shiny::tags$span(shiny::tags$span(style = "color:#CD4242;", "- -"), " Spec limit"),
      shiny::tags$span(shiny::tags$span(style = "background:#F0D8D0; padding:1 6px;", " "), " Incident")
    )
  )
}

#' Stacked run charts (figure 2): one dot per run (well-level detail isn't
#' shown anywhere in this redesign), shared experiment-ID x-axis across
#' every supported metric. Dot color is spec-based only (blue/grey = within
#' spec or no spec mapped, red = outside spec -- never region-type-based);
#' out-of-spec points get their native value labeled directly. Spec line +
#' a lightly tinted fail zone render only at "established" maturity. Every
#' incident's run span becomes ONE shaded band spanning every panel plus an
#' "Incident N" label -- plotly's subplot() rescales a yref="paper" shape to
#' its OWN panel's y-domain when the shape is attached before combining, so
#' these bands are injected directly into the already-built figure's layout
#' instead (confirmed by a scratch repro: a shape set on `plotly_build()`'s
#' own output persists with its true 0-1 paper range across every panel) --
#' that's the only way they span the whole chart rather than just one panel.
#' The chart is given `source = "diagnosis_chart"` so a click on any point
#' can be read back via `event_data("plotly_click", source = "diagnosis_chart")`
#' and used to pick which incident the evidence narrative describes.
#'
#' @param series_list,detection_list Named lists (by metric), same keys.
#' @param incidents group_incidents() output.
#' @param metadata_events detect_metadata_events() output (run-level, not
#'   per-metric -- the same event log applies to every panel).
render_stacked_chart <- function(series_list, detection_list, incidents, metadata_events = NULL,
                                  highlight_exp = NULL) {
  metrics <- intersect(c(CORE_METRICS, MORE_METRICS), names(series_list))
  shiny::validate(shiny::need(length(metrics) > 0, "No data for this assay yet."))

  # shared_run_order() -- the UNION of every metric's own runs, ordered by
  # date -- is also what the click handler in server.R uses to map a
  # clicked point back to an incident, so the two must stay in sync.
  lv <- shared_run_order(series_list[metrics])
  shiny::validate(shiny::need(length(lv) > 0, "No runs for this assay yet."))

  panels <- lapply(metrics, function(m) {
    series <- series_list[[m]]; detection <- detection_list[[m]]
    runs <- series$runs
    label <- METRIC_LABELS[[m]] %||% m
    if (nrow(runs) == 0) return(plot_ly(source = "diagnosis_chart") %>% layout(yaxis = list(title = label)))

    runs$exp_lab <- factor(as.character(runs$experiment_id), levels = lv)
    runs$ok <- vapply(runs$raw_value, meets_spec, logical(1), spec = series$spec)
    dot_color <- ifelse(is.na(runs$ok), "#8FA8C2", ifelse(runs$ok, "#5B8FC7", "#CD4242"))

    p <- plot_ly(source = "diagnosis_chart") %>%
      add_trace(data = runs, x = ~exp_lab, y = ~raw_value, type = "scatter", mode = "markers",
                name = "Run", marker = list(size = 9, color = dot_color), hoverinfo = "y+x")

    shapes <- list(); annos <- list()

    if (detection$maturity$tier == "established" && !is.null(series$spec)) {
      yr <- range(runs$raw_value, na.rm = TRUE)
      add_spec_line <- function(bound_val, is_floor) {
        shapes[[length(shapes) + 1]] <<- list(type = "line", x0 = 0, x1 = 1, xref = "paper",
          y0 = bound_val, y1 = bound_val, yref = "y", line = list(color = "firebrick", width = 1, dash = "dash"))
        fail_y0 <- if (is_floor) yr[1] else bound_val
        fail_y1 <- if (is_floor) bound_val else yr[2]
        # shapes[[length(shapes) + 1]] <<- list(type = "rect", x0 = 0, x1 = 1, xref = "paper",
        #   y0 = fail_y0, y1 = fail_y1, yref = "y", fillcolor = "rgba(205,66,66,0.06)", line = list(width = 0))
        annos[[length(annos) + 1]] <<- list(x = 1, xref = "paper", y = bound_val, yref = "y",
          text = sprintf("threshold %.3g", bound_val), showarrow = FALSE, xanchor = "right", yanchor = "bottom",
          font = list(size = 10, color = "firebrick"))
      }
      if (!is.na(series$spec$lo)) add_spec_line(series$spec$lo, is_floor = TRUE)
      if (!is.na(series$spec$hi)) add_spec_line(series$spec$hi, is_floor = FALSE)
    }

    # out-of-spec points get their native value labeled directly next to the dot
    # bad <- which(!is.na(runs$ok) & !runs$ok)
    # for (i in bad) {
    #   annos[[length(annos) + 1]] <- list(x = runs$exp_lab[i], xref = "x", y = runs$raw_value[i], yref = "y",
    #     text = sprintf("%.3g", runs$raw_value[i]), showarrow = FALSE, xanchor = "left", yanchor = "middle",
    #     font = list(size = 10, color = "#CD4242"), xshift = 10)
    # }

    if (!is.null(highlight_exp)) {
      xi <- match(as.character(highlight_exp), lv)
      if (!is.na(xi)) {
        yr <- range(runs$raw_value, na.rm = TRUE)
        if (all(is.finite(yr))) {
          p <- add_trace(p, x = factor(rep(lv[xi], 2), levels = lv), y = yr,
            type = "scatter", mode = "lines", line = list(color = "#B8860B", width = 1),
            name = "Your experiment", hoverinfo = "skip", showlegend = FALSE, inherit = FALSE)
        }
      }
    }

    p %>% layout(
      xaxis = list(title = "Experiment ID", type = "category", categoryorder = "array", categoryarray = lv),
      yaxis = list(title = label), shapes = shapes, annotations = annos,
      hovermode = "closest", showlegend = FALSE, margin = list(t = 30, b = 20)
    )
  })

  built <- plotly::plotly_build(
    plotly::subplot(panels, nrows = length(panels), shareX = TRUE, titleY = TRUE, margin = 0.03)
  )

  # shared incident bands, spanning every panel -- must be injected AFTER
  # the build, directly on the merged layout (see the function doc above).
  # An incident's start_idx/end_idx are positions in whichever metric(s)
  # produced it, which can disagree with the shared x-axis position when
  # metrics have different run counts -- match on the run ID instead of
  # reusing the raw index.
  incident_shapes <- list(); incident_annos <- list()
  for (inc in incidents) {
    xi0 <- match(inc$start_run, lv); xi1 <- match(inc$end_run, lv)
    if (is.na(xi0) || is.na(xi1)) next
    incident_shapes[[length(incident_shapes) + 1]] <- list(
      type = "rect", xref = "x", yref = "paper",
      x0 = xi0 - 1 - 0.4, x1 = xi1 - 1 + 0.4, y0 = 0, y1 = 1,
      fillcolor = "rgba(205,66,66,0.08)", line = list(width = 0)
    )
    incident_annos[[length(incident_annos) + 1]] <- list(
      x = (xi0 - 1 + xi1 - 1) / 2, xref = "x", y = 1.02, yref = "paper",
      text = sprintf("Incident %d", inc$incident_id), showarrow = FALSE,
      font = list(size = 11, color = "#A33"), yanchor = "bottom"
    )
  }
  if (!is.null(metadata_events) && nrow(metadata_events) > 0) {
    for (i in seq_len(nrow(metadata_events))) {
      ev <- metadata_events[i, ]
      xi <- match(as.character(ev$at_exp), lv)
      if (is.na(xi)) next
      incident_shapes[[length(incident_shapes) + 1]] <- list(type = "line", x0 = xi - 1, x1 = xi - 1, xref = "x",
        y0 = 0, y1 = 1, yref = "paper", line = list(color = "gray", width = 1, dash = "dash"))
    }
  }
  built$x$layout$shapes <- c(built$x$layout$shapes, incident_shapes)
  built$x$layout$annotations <- c(built$x$layout$annotations, incident_annos)
  built
}

#' Evidence narrative (figure 3): the headline, confidence + its reasons,
#' "What changed" / "Most consistent with" / "Worth checking", and a
#' collapsed Advanced-details drawer -- one incident at a time (which may
#' span several metrics). Returns a shiny::tagList for uiOutput/renderUI.
render_evidence_narrative <- function(incident, confidence) {
  if (is.null(incident)) {
    return(shiny::tags$div(style = "font-size:13px; color:var(--text-muted);",
      "No incidents detected for this assay yet."))
  }

  checklist_row <- function(label, value) {
    icon <- if (is.na(value)) "—" else if (isTRUE(value)) "✓" else "✗"
    color <- if (is.na(value)) "#999" else if (isTRUE(value)) "#34854C" else "#CD4242"
    shiny::tags$li(style = paste0("color:", color, ";"), paste(icon, label))
  }

  sig <- match_signature(incident)
  why <- sprintf("Why %s: %d of %d checks evaluated passed.", confidence$label, confidence$points, confidence$evaluated)

  shiny::tagList(
    shiny::tags$div(class = "evidence-headline", style = "font-size:16px; font-weight:700; margin-bottom:8px;",
      incident_headline(incident)),
    shiny::tags$span(style = "display:inline-block; padding:2px 10px; border-radius:10px; background:#E8E2CE; font-weight:600; font-size:12px; margin-bottom:10px;",
      sprintf("Confidence: %s", confidence$label)),
    shiny::tags$div(style = "margin-top:10px; font-size:13px; line-height:1.6;",
      shiny::tags$p(shiny::tags$strong("What changed. "), incident_headline(incident)),
      shiny::tags$p(shiny::tags$strong("Most consistent with. "), sig$consistent_with),
      shiny::tags$p(shiny::tags$strong("Worth checking. "), sig$worth_checking)
    ),
    shiny::tags$div(style = "font-size:12px; color:var(--text-muted); margin-bottom:10px;", why),
    shiny::tags$details(
      shiny::tags$summary(style = "cursor:pointer; font-size:12px; color:var(--text-muted);", "Advanced details"),
      shiny::tags$ul(style = "list-style:none; padding-left:0; font-size:12px; line-height:1.6; margin-top:8px;",
        checklist_row(CONFIDENCE_CHECKS[["bootstrap_stable"]], confidence$checklist$bootstrap_stable),
        checklist_row(CONFIDENCE_CHECKS[["detectors_agree"]], confidence$checklist$detectors_agree),
        checklist_row(CONFIDENCE_CHECKS[["practical_floor"]], confidence$checklist$practical_floor),
        checklist_row(CONFIDENCE_CHECKS[["min_segment"]], confidence$checklist$min_segment),
        checklist_row(CONFIDENCE_CHECKS[["co_movement"]], confidence$checklist$co_movement)
      )
    )
  )
}

#' Advanced-details drawer: region boundaries, the BIC each candidate model
#' scored, and which (if any) are confirmed-reverted excursions -- kept out
#' of the main evidence narrative per the "one statistical idea per
#' picture" principle, but not hidden.
render_advanced_details <- function(detection) {
  regions <- detection$regions
  bic <- detection$bic
  display_cols <- c("start_idx", "end_idx", "start_run", "end_run", "n_runs", "type",
                     "level", "raw_level", "slope_native", "spread", "confirmed_reverted")
  display_cols <- intersect(display_cols, names(regions))
  DT::datatable(
    regions[, display_cols, drop = FALSE],
    rownames = FALSE,
    colnames = c("Start idx", "End idx", "Start run", "End run", "N runs", "Type",
                 "Level (transformed)", "Level (native)", "Slope (native/run)", "Spread",
                 "Confirmed reverted")[seq_along(display_cols)],
    options = list(
      pageLength = 10, dom = "tp",
      initComplete = DT::JS(sprintf(
        "function() { $(this.api().table().container()).prepend('<div style=\"font-size:11px;color:#666;padding-bottom:6px;\">BIC -- constant: %.1f, step: %.1f, ramp: %.1f</div>'); }",
        bic$constant %||% NA_real_, bic$step %||% NA_real_, bic$ramp %||% NA_real_
      ))
    )
  ) %>%
    DT::formatRound(columns = intersect(c("level", "raw_level", "slope_native", "spread"), display_cols), digits = 3)
}

#' Events section: the metadata-derived timeline, flagging which events
#' coincide with the displayed incident's run span (a confounding hint --
#' if an event lands inside the incident window, it's a plausible cause
#' that timing alone can't rule out, though nothing here tests it).
render_events_section <- function(events, incident = NULL) {
  if (nrow(events) == 0) {
    return(DT::datatable(events, rownames = FALSE,
      colnames = c("Event", "At run", "Before", "After"), options = list(dom = "t")))
  }
  events$coincides_with_incident <- if (is.null(incident)) FALSE else {
    sr <- suppressWarnings(as.numeric(incident$start_run))
    er <- suppressWarnings(as.numeric(incident$end_run))
    vapply(events$at_exp, function(r) {
      idx <- suppressWarnings(as.numeric(r))
      !is.na(idx) && !is.na(sr) && !is.na(er) && idx >= sr && idx <= er
    }, logical(1))
  }
  DT::datatable(
    events, rownames = FALSE,
    colnames = c("Event", "At run", "Before", "After", "Coincides with shown incident"),
    options = list(pageLength = 10, dom = "tp", order = list(list(1, "asc")))
  )
}

#' Moving MSR over experiments, with the MSR=3 acceptability line.
plot_msr <- function(msr_df, group_by_col = "start_date", highlight_exp = NULL) {

  shiny::validate(shiny::need(nrow(msr_df) > 0,
    "No MSR data \u2014 the reference compound may not have a valid IC50 in these experiments."))

  ord <- create_ordering(msr_df, group_by_col)
  d   <- ord$data

  p <- plot_ly(d, x = as.formula(paste0("~", group_by_col))) %>%
    add_trace(y = ~msr, type = "scatter", mode = "lines+markers", name = "Moving MSR",
              line = list(color = "#7B4FE0"), marker = list(size = 6, color = "#7B4FE0"),
              hovertext = make_hover(d), hoverinfo = "text", customdata = ~experiment_id) %>%
    add_lines(y = 3, name = "Acceptable (MSR = 3)", line = list(color = "red", dash = "dash")) %>%
    layout(
      xaxis = list(title = group_by_col, type = ord$x_type,
                   categoryorder = "array", categoryarray = as.character(ord$levels)),
      yaxis = list(title = "Moving MSR"),
      hovermode = "closest"
    )

  # amber "your experiment" vline + label, inlined (category axis)
  yr <- range(c(d$msr, 3), na.rm = TRUE)
  if (!is.null(highlight_exp) && all(is.finite(yr))) {
    lv  <- as.character(ord$levels)
    row <- msr_df[as.character(msr_df$experiment_id) == as.character(highlight_exp), , drop = FALSE]
    if (nrow(row) > 0) {
      val <- row[[group_by_col]][1]
      xv  <- if (group_by_col == "start_date") as.character(as.Date(val)) else format(as.numeric(as.character(val)), scientific = FALSE, trim = TRUE)
      idx <- match(xv, lv)
      if (!is.na(idx)) {
        p <- add_trace(p, x = factor(rep(xv, 2), levels = lv), y = yr,
          type = "scatter", mode = "lines", line = list(color = "red", width = 1),
          name = "Your experiment", hoverinfo = "skip", showlegend = FALSE, inherit = FALSE)
        p <- add_annotations(p, x = idx - 1L, xref = "x", y = 0.98, yref = "paper",
          text = "Your experiment", showarrow = FALSE, yanchor = "bottom",
          xanchor = "center", font = list(size = 10, color = "#B8860B"))
      }
    }
  }
  p
}