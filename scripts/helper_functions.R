#'
#' Return culture value(s) given a tibble.
#' 
get_culture_passage <- function(culture_df) {
  # if NULL or empty, return a data frame with NA
  if (is.null(culture_df) || !is_tibble(culture_df) || nrow(culture_df) == 0) {
    return(tibble(culture_passage = NA_character_))
  }

  # otherwise, unnest as usual
  culture_df <- culture_df %>%
    tidyr::unnest(cols = everything(), keep_empty = TRUE)

  if (!"culture_passage" %in% colnames(culture_df)) {
    return(NA_character_)
  }
  
  as.numeric(culture_df$culture_passage[[1]])
}

#'
#' Controls ordering of a df depending on the grouping column.
#' i.e. if grouping by passage number, we want it to be in numerical order,
#' but we don't want that for experiment ID
#'
create_ordering <- function(df, group_by_col, enforce_numeric = FALSE) {

  if (group_by_col == "start_date") {
    # chronological — start_date is already a Date, so sort() is chronological
    df[[group_by_col]] <- as.Date(df[[group_by_col]])
    sorted_levels <- sort(unique(df[[group_by_col]]))
    df[[group_by_col]] <- factor(df[[group_by_col]], levels = as.character(sorted_levels))
    df <- df %>% arrange(.data[[group_by_col]])
    x_type <- "category"

  } else if (enforce_numeric || group_by_col %in% c("experiment_id", "culture_passage")) {

    num_vals      <- as.numeric(as.character(df[[group_by_col]]))
    sorted_levels <- format(sort(unique(num_vals)), scientific = FALSE, trim = TRUE)
    df[[group_by_col]] <- factor(format(num_vals, scientific = FALSE, trim = TRUE), levels = sorted_levels)
    df <- df %>% arrange(.data[[group_by_col]])
    x_type <- "category"

    cat(">> create_ordering NUMERIC branch\n")
    cat(">> n sorted_levels:", length(sorted_levels), "\n")
    cat(">> sorted_levels:", paste(head(sorted_levels, 10), collapse=" | "), "\n")
    cat(">> n data levels:", nlevels(df[[group_by_col]]), "\n")

  } else {
    sorted_levels <- sort(unique(df[[group_by_col]]))
    df[[group_by_col]] <- factor(df[[group_by_col]], levels = sorted_levels)
    df <- df %>% arrange(.data[[group_by_col]])
    x_type <- "category"
  }

  list(data = df, x_type = x_type, levels = sorted_levels)
}

#'
#' Return drug value(s) given a tibble.
#' 
get_drug_info <- function(drug_df) {
  drug_df %>%
    tidyr::unnest(cols = everything(), keep_empty = TRUE)
}

#'
#' Given a VALID group by key, returns a dataframe grouped by the variable wanted.
#' 
create_grouped_df <- function(df, group_by) {
  stopifnot(group_by %in% VALID_GROUPINGS)

  out <- df %>%
    dplyr::mutate(raw_value = result)
  dplyr::group_by(out, !!rlang::sym(group_by))
}

#' Returns dataframe with predicted curve points and ec50 values
#'
#' @param experiment Experiment R6 object
#' @return Summary dataframe with all important well-level data
#' 
fit_dose_response <- function(drc_df) {
  
  if(nrow(drc_df) < 4) {
    # too few points to fit a curve
    return(dplyr::tibble(
      concentration = drc_df$rg_concentration, fit = NA_real_, EC50 = NA_real_))
  }
  
  # try-catch in case fit fails
  fit_result <- tryCatch({
    
    # 4-parameter logistic: y ~ f(x) = d + (a - d) / (1 + (x/c)^b)
    mod <- drm(raw_value ~ rg_concentration, data = drc_df, 
      fct = LL.4(names = c("slope", "lower", "upper", "EC50")))
    
    # predict fitted curve points at measured concentrations
    fitted_values <- predict(mod, newdata = drc_df)
    ec50_val <- coef(mod)["EC50"]
    
    dplyr::tibble(rg_concentration = drc_df$rg_concentration, fit = fitted_values, EC50 = ec50_val)
    
  }, error = function(e) { # if fit fails, return NA
    
    dplyr::tibble(rg_concentration = drc_df$rg_concentration, fit = NA_real_, EC50 = NA_real_)
  })
  
  return(fit_result)
}

#'
#' Adds curve_smooth / predicted_points / goodness-of-fit to an ALREADY-FILTERED
#' drc_df (i.e. one drug). Cheap because it runs on a handful of rows, not all drugs.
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
#' Creates hover level with experiment id, passage, date info
#'
make_hover <- function(df) {
  dt <- if ("time_key" %in% names(df)) df$time_key else df$start_date
  paste0(
    "Experiment: ", df$experiment_id,
    "<br>Passage: ", df$culture_passage,
    "<br>Date: ",    format(as.Date(dt), "%Y-%m-%d")
  )
}
