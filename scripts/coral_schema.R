CORAL_EXPORT_COLUMNS <- c(
  "EXPERIMENT_ID", "PLATE_ID", "WELL_ID", "RESULT", "NORM_RESULT",
  "AVG_CV", "Z_PRIME", "CULTURE_NAME", "CULTURE_PASSAGE", "DRUG_NAME",
  "META", "REPLICATE_GROUP", "MEAN", "SD", "CV", "RG_DRUG",
  "RG_CONCENTRATION", "AIC", "BIC", "ABS50", "ABS50_LOWER_CI",
  "ABS50_UPPER_CI", "REL50", "REL50_LOWER_CI", "REL50_UPPER_CI", "HILL",
  "MIN_VALUE", "MAX_VALUE", "RSE", "REL50_EXTRAPOLATE", "CONTAINER",
  "EXPERIMENT_NAME", "STUDY_NAME", "EXPERIMENT_TYPE", "START_DATE",
  "INSTRUMENT", "SOP", "ASSAY_TYPE"
)

COLS <- paste(CORAL_EXPORT_COLUMNS, collapse = ", ")

coral_export_columns <- function(lowercase = FALSE) {
  if (isTRUE(lowercase)) {
    return(tolower(CORAL_EXPORT_COLUMNS))
  }
  CORAL_EXPORT_COLUMNS
}

coral_postprocess_rows <- function(df) {
  names(df) <- tolower(names(df))
  if (nrow(df) == 0) return(df)

  if ("start_date" %in% names(df)) {
    df <- dplyr::mutate(
      df,
      start_date = as.Date(as.POSIXct(start_date, tz = "America/Los_Angeles"))
    )
  }

  df
}
