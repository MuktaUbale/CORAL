#'
#' HEAVY, group_by-INDEPENDENT prep. Run this ONCE per pipeline run.
#' Does numeric coercion, computes culture_passage for every row, and builds
#' the DRC table (the expensive nest + 4PL reconstruction + smooth curves).
#'
#' @return list(experiment_data_df, cell_line_info_df, drc_df) — all with
#'   culture_passage already materialized so re-grouping is cheap.
#'
prepare_qc_data <- function(experiment_data_df, cell_line_info_df) {

  experiment_data_df <- experiment_data_df %>%
    dplyr::mutate(
      result           = suppressWarnings(as.numeric(result)),
      rg_concentration = suppressWarnings(as.numeric(rg_concentration)),
      culture_passage  = suppressWarnings(as.numeric(culture_passage))  # flat column now
    )

  cell_line_info_df <- cell_line_info_df %>%
    dplyr::mutate(
      result           = suppressWarnings(as.numeric(result)),
      rg_concentration = suppressWarnings(as.numeric(rg_concentration)),
      culture_passage  = suppressWarnings(as.numeric(culture_passage))
    )

  if (any(is.na(experiment_data_df$result))) {
    warning("Some result values could not be coerced to numeric.")
  }

  list(
    experiment_data_df = experiment_data_df,
    cell_line_info_df  = cell_line_info_df
  )
}

#'
#' CHEAP, group_by-DEPENDENT step. Run this every time group_by changes.
#' Uses the already-prepared frames (culture_passage already present).
#'
#' @param prepared Output of prepare_qc_data().
#' @param group_by Grouping key selected in the UI.
#' @return list(qc_df, drc_df, ssmd_df)
#'
regroup_qc_metrics <- function(prepared, group_by) {

  grouped_df <- create_grouped_df(prepared$cell_line_info_df, group_by)
  ssmd_df    <- calculate_ssmd(grouped_df)
  drc_df  <- calculate_drc(grouped_df)

  qc_df <- prepared$experiment_data_df %>%
    dplyr::left_join(
      dplyr::select(ssmd_df, dplyr::all_of(group_by), ssmd),
      by = group_by
    )

  list(
    qc_df   = qc_df,
    drc_df  = drc_df,   # reused, not recomputed
    ssmd_df = ssmd_df
  )
}


#'
#' Removes flagged outliers from a DRC frame before plotting / MSR.
#'
#' Drops (1) rows whose 4PL fit failed (`fit_failed`, i.e. no valid rel50), and
#' (2) when `flags_df` is supplied, any experiment whose plate received a Red
#' `plate_flag`. Grouping is matched on `experiment_id` when available.
#'
#' @param drc_df   Output of `calculate_drc` (one row per group×drug).
#' @param flags_df Optional output of `flag_qc_metrics` (plate-level flags).
#' @return The DRC frame with flagged/degenerate rows removed.
#'
filter_drc_outliers <- function(drc_df, flags_df = NULL) {
  if (is.null(drc_df) || nrow(drc_df) == 0) return(drc_df)

  out <- drc_df

  # 1) drop degenerate fits (no valid IC50)
  if ("fit_failed" %in% names(out)) {
    out <- dplyr::filter(out, !fit_failed)
  }

  # 2) drop experiments whose plate failed QC (Red)
  if (!is.null(flags_df) && "experiment_id" %in% names(out) &&
      all(c("experiment_id", "plate_flag") %in% names(flags_df))) {
    red_exps <- flags_df %>%
      dplyr::filter(plate_flag == "Red") %>%
      dplyr::pull(experiment_id) %>%
      unique()
    out <- dplyr::filter(out, !(experiment_id %in% red_exps))
  }

  out
}


#'
#' Given a grouped dataframe, calculates the Strictly Standardized Mean Difference (SSMD)
#' between positive (0% Control) and negative (100% Control) control wells.
#'
#' @param grouped_df A dataframe that has been grouped. Required columns: `meta` (control labels) and `result` (numeric readout).
#' @return A summary dataframe per group with counts, means, standard deviations, and SSMD (NA if SDs are zero).
#' 
calculate_ssmd <- function(grouped_df) {
  grouped_df %>%
    dplyr::summarise(
      # carry identity/time cols so the plot + amber vline can locate each group
      experiment_id   = dplyr::first(experiment_id),
      start_date      = dplyr::first(start_date),
      culture_passage = dplyr::first(culture_passage),

      n_pos = sum(meta == "0% Control", na.rm = TRUE),
      n_neg = sum(meta == "100% Control", na.rm = TRUE),

      mean_pos = mean(result[meta == "0% Control"], na.rm = TRUE),
      sd_pos   = sd(result[meta == "0% Control"], na.rm = TRUE),

      mean_neg = mean(result[meta == "100% Control"], na.rm = TRUE),
      sd_neg   = sd(result[meta == "100% Control"], na.rm = TRUE),

      # report SSMD as an absolute magnitude of control separation
      ssmd = dplyr::if_else(
        sd_pos > 0 & sd_neg > 0,
        abs((mean_pos - mean_neg) / sqrt(sd_pos^2 + sd_neg^2)),
        NA_real_
      ),
      .groups = "drop"
    )
}

#'
#' Computes dose–response curve (DRC) groupings using stored 4PL parameters.
#'
#' NOTE: This intentionally does NOT build smooth curves, predicted points, or
#' goodness-of-fit here. Those are expensive (200-pt curve per group×drug) and
#' only needed for the ONE drug being plotted, so they are computed lazily in
#' `add_drc_curves()` / `plot_dose_response()` for the selected drug only.
#'
#' @param grouped_df A grouped dataframe with normalized responses (`norm_result`),
#'   concentrations (`rg_concentration`), and precomputed 4PL params.
#' @return One row per (group, drug) with fit params, nested `data`, and `fit_failed`.
#'
calculate_drc <- function(grouped_df) {
  existing_groups <- group_vars(grouped_df)

  grouped_df %>%
    mutate(
      norm_result      = unname(norm_result),
      rg_concentration = as.numeric(rg_concentration)
    ) %>%
    group_by(across(all_of(existing_groups)), rg_drug,
             experiment_id, start_date, culture_passage,
             # pull IC50 cols out of nested data by including in grouping
             rel50, rel50_lower_ci, rel50_upper_ci,
             abs50, abs50_lower_ci, abs50_upper_ci, rel50_extrapolate,
             hill, min_value, max_value, rse, aic, bic) %>%
    nest() %>%
    mutate(fit_failed = is.na(rel50)) %>%
    ungroup()
}

#'
#' Flags QC metrics for an experiment based on threshold cutoffs.
#'
#' @param experiment_data_df A dataframe containing QC metrics (e.g., CV, avg_cv, z_prime, ssmd).
#' @param thresholds A dataframe of metric-specific thresholds with columns `metric_flag` and `value`.
#' @return The input dataframe with additional flag columns (well_cv_flag, avg_cv_flag,
#' zprime_flag, ssmd_flag), a combined `flag_summary`, and an overall `plate_flag`.
#'
#' @details Flags are assigned as Green, Beige, or Red based on thresholds; defaults are used
#' if thresholds are not provided.
#'
flag_qc_metrics <- function(experiment_data_df, thresholds) {

  th <- thresholds %>% dplyr::select(metric_flag, value) %>% tibble::deframe()

  cv_red   <- th[["cv_red"]]   %||% 15
  cv_beige <- th[["cv_beige"]] %||% 10

  zprime_red   <- th[["zprime_red"]]   %||% 0.5
  zprime_beige <- th[["zprime_beige"]] %||% 0.7

  ssmd_red   <- th[["ssmd_red"]]   %||% 2
  ssmd_beige <- th[["ssmd_beige"]] %||% 3

  experiment_data_df %>%
    dplyr::mutate(
      well_cv_flag = dplyr::case_when(
        cv > cv_red                  ~ "Red",
        cv > cv_beige & cv <= cv_red ~ "Beige",
        TRUE                         ~ "Green"
      ),

      avg_cv_flag = dplyr::case_when(
        avg_cv > cv_red                      ~ "Red",
        avg_cv > cv_beige & avg_cv <= cv_red ~ "Beige",
        TRUE                                 ~ "Green"
      ),

      zprime_flag = dplyr::case_when(
        z_prime < zprime_red                            ~ "Red",
        z_prime >= zprime_red & z_prime < zprime_beige  ~ "Beige",
        TRUE                                            ~ "Green"
      ),

      ssmd_flag = dplyr::case_when(
        abs(ssmd) < ssmd_red                            ~ "Red",
        abs(ssmd) >= ssmd_red & abs(ssmd) < ssmd_beige  ~ "Beige",
        TRUE                                            ~ "Green"
      )
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      flag_summary = {
        flags <- c(
          if (avg_cv_flag != "Green") "cv",
          if (zprime_flag != "Green") "zprime",
          if (ssmd_flag   != "Green") "ssmd"
        )
        if (length(flags) == 0) "OK" else paste(flags, collapse = "; ")
      },

      plate_flag = dplyr::case_when(
        flag_summary == "OK"                                 ~ "Green",
        "Red"   %in% c(avg_cv_flag, zprime_flag, ssmd_flag) ~ "Red",
        "Beige" %in% c(avg_cv_flag, zprime_flag, ssmd_flag) ~ "Beige",
        TRUE                                                 ~ "Green"
      )
    ) %>%
    dplyr::ungroup()
}

# ============================================================== #
# NOTE: series-level change detection (constant/step/ramp/variance, with
# maturity gating and a confidence checklist) lives in
# scripts/spc_diagnosis.R, not here. compute_moving_msr below is untouched --
# it's IC50 reproducibility, not a QC-drift metric, and isn't part of that
# pipeline.
# ============================================================== #
#' Moving MSR from a reference compound's IC50 across a cell line's experiments.
#' MSR = 10^(2*sqrt(2)*SD(log10 IC50)) over a trailing window. <3 = acceptable.
compute_moving_msr <- function(drc_df, reference_drug, window = 6) {
  drc_df %>%
    dplyr::filter(rg_drug == reference_drug, !is.na(rel50), rel50 > 0) %>%
    dplyr::mutate(time_key = as.Date(start_date)) %>%   # for make_hover + ordering
    dplyr::arrange(time_key) %>%
    dplyr::mutate(
      log_ic50 = log10(rel50),
      roll_sd  = zoo::rollapplyr(log_ic50, window, sd, fill = NA, partial = TRUE),
      msr      = 10^(2 * sqrt(2) * roll_sd)
    )
}