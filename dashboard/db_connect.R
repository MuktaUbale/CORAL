# Connection logic adapted from an internal Oracle connection helper.

get_coral_data_source <- function() {
  tolower(trimws(Sys.getenv("CORAL_DATA_SOURCE", "oracle")))
}

get_db_connection <- function() {
  # should pull these from OCI vault at some point
  wallet_path <- Sys.getenv("TNS_ADMIN")
  db_user     <- Sys.getenv("ORACLE_USER")
  db_password <- Sys.getenv("ORACLE_PWD")
  db_alias    <- Sys.getenv("ORACLE_DB_ALIAS")

  if (!file.exists(file.path(wallet_path, "tnsnames.ora"))) {
    stop("No tnsnames.ora found in TNS_ADMIN=", wallet_path,
         " — wallet was not unzipped correctly.")
  }

  if (db_user == "" || db_password == "" || db_alias == "") {
    stop("Missing one or more required DB environment variables.")
  }

  if (!requireNamespace("DBI", quietly = TRUE)) {
    stop("DBI is required for Oracle-backed CORAL data access.")
  }

  if (!requireNamespace("ROracle", quietly = TRUE)) {
    stop("ROracle is required for Oracle-backed CORAL data access.")
  }

  Sys.setenv(TNS_ADMIN = wallet_path)

  drv <- DBI::dbDriver("Oracle")
  DBI::dbConnect(
    drv,
    dbname   = db_alias,
    username = db_user,
    password = db_password
  )
}

load_file_data <- function() {
  data_path <- Sys.getenv("CORAL_DATA_PATH")

  if (data_path == "") {
    stop("CORAL_DATA_PATH must be set when CORAL_DATA_SOURCE=file.")
  }

  if (!file.exists(data_path)) {
    stop("CORAL_DATA_PATH does not exist: ", data_path)
  }

  ext <- tolower(tools::file_ext(data_path))

  if (ext == "rds") {
    df <- readRDS(data_path)
  } else if (ext == "csv") {
    if (!requireNamespace("readr", quietly = TRUE)) {
      stop("readr is required to load CSV data sources.")
    }
    df <- readr::read_csv(data_path, show_col_types = FALSE)
  } else {
    stop("Unsupported CORAL_DATA_PATH extension: ", ext, ". Use .rds or .csv.")
  }

  df <- coral_postprocess_rows(as.data.frame(df, stringsAsFactors = FALSE))
  required_cols <- coral_export_columns(lowercase = TRUE)
  missing_cols <- setdiff(required_cols, names(df))

  if (length(missing_cols) > 0) {
    stop("Local CORAL data is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  tibble::as_tibble(df)
}

fetch_source_data <- function() {
  source_name <- get_coral_data_source()

  if (source_name == "oracle") {
    return(NULL)
  }

  if (source_name == "file") {
    return(load_file_data())
  }

  stop("Unsupported CORAL_DATA_SOURCE: ", source_name, ". Use 'oracle' or 'file'.")
}

fetch_experiment_data <- function(experiment_id) {
  source_data <- fetch_source_data()

  if (!is.null(source_data)) {
    result <- dplyr::filter(source_data, as.character(!!experiment_id) == as.character(.data$experiment_id))
    shiny::validate(shiny::need(nrow(result) > 0, paste("No experiment found for ID:", experiment_id)))
    return(result)
  }

  con <- get_db_connection()
  on.exit(DBI::dbDisconnect(con))

  result <- DBI::dbGetQuery(
    con,
    paste0("SELECT ", COLS, " FROM ADMIN.V_DATUM_DF WHERE EXPERIMENT_ID = :1"),
    data = data.frame(experiment_id = experiment_id, stringsAsFactors = FALSE)
  )

  result <- coral_postprocess_rows(result)
  shiny::validate(shiny::need(nrow(result) > 0, paste("No experiment found for ID:", experiment_id)))
  tibble::as_tibble(result)
}

fetch_cell_line_data <- function(cell_line_id) {
  source_data <- fetch_source_data()

  if (!is.null(source_data)) {
    result <- dplyr::filter(source_data, as.character(cell_line_id) == as.character(.data$culture_name))

    shiny::validate(shiny::need(nrow(result) > 0, paste("No data found for cell line:", cell_line_id)))
    return(result)
  }

  con <- get_db_connection()
  on.exit(DBI::dbDisconnect(con))

  t0 <- Sys.time()
  result <- DBI::dbGetQuery(
    con,
    paste0("SELECT ", COLS, " FROM ADMIN.V_DATUM_DF WHERE CULTURE_NAME = :1"),
    data = data.frame(cell_line_id = cell_line_id, stringsAsFactors = FALSE)
  )
  message("DB query+fetch: ", round(difftime(Sys.time(), t0, units = "secs"), 1),
          "s, rows=", nrow(result), " cols=", ncol(result))

  t1 <- Sys.time()
  result <- coral_postprocess_rows(result)
  message("postprocess_rows: ", round(difftime(Sys.time(), t1, units = "secs"), 1), "s")

  shiny::validate(shiny::need(nrow(result) > 0, paste("No data found for cell line:", cell_line_id)))
  tibble::as_tibble(result)
}

fetch_drug_list <- function(cell_line_info_df) {
  unique(dplyr::pull(cell_line_info_df, drug_name))
}

postprocess_rows <- coral_postprocess_rows

## TODO: ADD A MANUAL REFRESH BUTTON -- we don't want the user to hit the DB every time
