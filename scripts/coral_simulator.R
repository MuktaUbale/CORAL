`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) y else x
}

`%>%` <- dplyr::`%>%`

is_scalar_string <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x)
}

normalize_path_string <- function(path) {
  if (is.null(path) || is.na(path) || !nzchar(path)) return(path)
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

as_date_safe <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1970-01-01"))
  as.Date(as.character(x))
}

format_date_safe <- function(x) {
  format(as_date_safe(x), "%Y-%m-%d")
}

parse_scalar <- function(value) {
  if (identical(value, "true")) return(TRUE)
  if (identical(value, "false")) return(FALSE)
  if (grepl(",", value, fixed = TRUE)) {
    return(strsplit(value, ",", fixed = TRUE)[[1]])
  }

  num <- suppressWarnings(as.numeric(value))
  if (!is.na(num)) return(num)
  value
}

parse_cli_args <- function(args) {
  if (length(args) == 0) {
    return(list(command = "help", options = list()))
  }

  command <- if (!startsWith(args[[1]], "--")) args[[1]] else "generate"
  rest <- if (identical(command, args[[1]])) args[-1] else args
  options <- list()

  i <- 1
  while (i <= length(rest)) {
    token <- rest[[i]]
    if (!startsWith(token, "--")) {
      stop("Unexpected positional argument: ", token)
    }

    key <- sub("^--", "", token)
    if (key %in% c("help", "dry-run", "benchmark")) {
      options[[key]] <- TRUE
      i <- i + 1
      next
    }

    if (i == length(rest)) {
      stop("Missing value for option --", key)
    }

    options[[key]] <- parse_scalar(rest[[i + 1]])
    i <- i + 2
  }

  list(command = command, options = options)
}

print_cli_help <- function() {
  cat(paste(
    "Synthetic CORAL simulator",
    "",
    "Usage:",
    "  Rscript scripts/simulate_coral.R --help",
    "  Rscript scripts/simulate_coral.R list-presets",
    "  Rscript scripts/simulate_coral.R init-example-config --output path.yml",
    "  Rscript scripts/simulate_coral.R validate --config path.yml [--cell-lines PC3,LNCaP] [--seed 1]",
    "  Rscript scripts/simulate_coral.R generate --config path.yml --output-dir out [--seed 1] [--formats csv,rds] [--dry-run]",
    "  Rscript scripts/simulate_coral.R benchmark --output-dir out",
    "",
    "CLI overrides take precedence over config values, which take precedence over preset defaults.",
    sep = "\n"
  ))
  invisible(NULL)
}

coral_reference_registry <- function() {
  tibble::tribble(
    ~cell_line, ~compound_id,      ~qualitative_response, ~rel50_log10_mean, ~rel50_log10_sd, ~hill_mean, ~min_mean, ~max_mean,
    "PC3",   "staurosporine", "sensitive",  0.3, 0.10, 1.2,  3, 100,   # GDSC abs IC50 ~15-20x higher than other lines; verify max conc/fit before adopting
    "PC3",   "paclitaxel",    "partial",   -0.6, 0.12, 1.0, 25, 100,
    "PC3",   "enzalutamide",  "weak",       1.5, 0.20, 1.0, 88, 100,   # AR-null: extrapolated IC50
    "LNCaP", "staurosporine", "sensitive", -0.9, 0.10, 1.2,  3, 100,
    "LNCaP", "paclitaxel",    "partial",   -2.1, 0.12, 1.0, 30, 100,
    "LNCaP", "enzalutamide",  "partial",    0.9, 0.18, 1.0, 50, 100,
    "22Rv1", "staurosporine", "sensitive", -1.1, 0.10, 1.2,  3, 100,
    "22Rv1", "paclitaxel",    "partial",   -1.5, 0.12, 1.0, 30, 100,
    "22Rv1", "enzalutamide",  "weak",       1.5, 0.20, 1.0, 80, 100,
    "VCaP",  "staurosporine", "sensitive", -1.0, 0.10, 1.2,  5, 100,
    "VCaP",  "paclitaxel",    "partial",   -1.4, 0.12, 1.0, 35, 100,   # floor lowered from 50% (a 50% floor can't produce a GDSC abs IC50); 35% is a placeholder
    "VCaP",  "enzalutamide",  "partial",    0.8, 0.18, 1.0, 50, 100
  ) |>
    dplyr::mutate(modality = "ctg_viability", compound_name = compound_id,
                  hill_sd = 0.2, min_sd = 4, max_sd = 4,
                  concentration_units = "uM", exposure_hours = 72,
                  evidence_level = "assumed; replace with LIMS medians",
                  provenance_url = NA_character_, caveats = "Synthetic; calibrated to internal reference fits.")
}

uc_schedule_offsets <- function(n, seed) {
  set.seed(seed)
  c(0, cumsum(sample(c(4, 7, 7, 10, 14, 21), n - 1, replace = TRUE)))
}

uc_shared_blocks <- function() {
  list(
    layout = list(
      rows = 8, cols = 12, vehicle_controls = 12, kill_controls = 12, technical_replicates = 3,
      concentrations = c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10), randomize = FALSE, fill_unused_with_ignore = TRUE
    ),
    measurement = list(
      background = 5000, live_signal = 320000, kill_signal = 14000, additive_noise_sd = 2500,
      experiment_gain_cv = 0.03, plate_gain_cv = 0.04, seeding_cv = 0.03,
      delivered_conc_cv = 0.04, signal_per_cell_cv = 0.03
    ),
    output = list(formats = c("csv", "rds"), include_lowercase_adapter = TRUE, prefix = "coral_uc")
  )
}

new_use_case_config <- function(name, seed, lines, n, plates = 1, start = "2025-07-01", passage0 = 10, events) {
  c(
    list(
      study_name = name,
      simulation = list(
        modality = "ctg_viability", cell_lines = lines, experiments_per_cell_line = n,
        plates_per_experiment = plates, start_date = start, starting_passage = passage0,
        passage_increment = 1, thaw_every_experiments = NA, seed = seed,
        irregular_offsets_days = uc_schedule_offsets(n, seed)
      )
    ),
    uc_shared_blocks(),
    list(events = events)
  )
}

null_variant_of <- function(cfg, seed) {
  cfg$events <- list()
  cfg$simulation$seed <- seed
  cfg
}

confounded_gap_config <- function(gap, seed) {
  new_use_case_config(
    paste0("CORAL Confounded Attribution Gap ", gap), seed, "VCaP", n = 12, plates = 2, passage0 = 6,
    events = list(
      list(
        event_id = "reader-swap", type = "reader_degradation", shape = "step", severity = 1, start_experiment = 6,
        selectors = list(cell_line = "VCaP"), parameters = list(gain_shift = -0.25, background_shift = 8000),
        metadata = list(instrument = "Synthetic Reader C")
      ),
      list(
        event_id = "culture-loss", type = "culture_viability_loss", shape = "step", severity = 1, start_experiment = 6 + gap,
        selectors = list(cell_line = "VCaP", control_class = c("vehicle", "treatment")),
        parameters = list(viable_fraction_loss = 0.3, seeding_cv_extra = 0.15)
      )
    )
  )
}

simulator_presets <- function() {
  invisible_gradual_drift <- list(
    study_name = "Synthetic CORAL Drift",
    simulation = list(
      modality = "ctg_viability",
      cell_lines = c("PC3"),
      experiments_per_cell_line = 6,
      plates_per_experiment = 1,
      months = 4,
      start_date = "2026-01-01",
      starting_passage = 8,
      passage_increment = 1,
      thaw_every_experiments = NA,
      seed = 101
    ),
    layout = list(
      rows = 8,
      cols = 12,
      vehicle_controls = 12,
      kill_controls = 12,
      technical_replicates = 3,
      concentrations = c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10),
      randomize = FALSE,
      fill_unused_with_ignore = TRUE
    ),
    measurement = list(
      background = 5000,
      live_signal = 320000,
      kill_signal = 14000,
      additive_noise_sd = 2500,
      experiment_gain_cv = 0.03,
      plate_gain_cv = 0.04,
      seeding_cv = 0.06,
      delivered_conc_cv = 0.04
    ),
    output = list(
      formats = c("csv", "rds"),
      include_lowercase_adapter = TRUE,
      prefix = "synthetic_coral"
    ),
    events = list(
      list(
        event_id = "dispensing-ramp",
        type = "dispensing_problem",
        shape = "ramp",
        severity = 0.8,
        start_experiment = 2,
        end_experiment = 5,
        selectors = list(cell_line = "PC3"),
        parameters = list(extra_noise_cv = 0.22, delivered_conc_cv = 0.18),
        metadata = list(liquid_handler = "LH-A"),
        evaluation = list(target = "avg_cv", alert_window_experiments = 1)
      ),
      list(
        event_id = "dispensing-recovery",
        type = "dispensing_problem",
        shape = "recovery",
        severity = 0.8,
        start_experiment = 5,
        end_experiment = 6,
        selectors = list(cell_line = "PC3"),
        parameters = list(extra_noise_cv = 0.22, delivered_conc_cv = 0.18),
        metadata = list(liquid_handler = "LH-B")
      )
    )
  )

  invisible_gradual_drift_null <- invisible_gradual_drift
  invisible_gradual_drift_null$study_name <- "Synthetic CORAL Drift Null"
  invisible_gradual_drift_null$events <- list()
  invisible_gradual_drift_null$simulation$seed <- 102

  differential_diagnosis <- list(
    study_name = "Synthetic CORAL Differential Diagnosis",
    simulation = list(
      modality = "ctg_viability",
      cell_lines = c("PC3", "LNCaP", "22Rv1"),
      experiments_per_cell_line = 4,
      plates_per_experiment = 1,
      months = 3,
      start_date = "2026-02-01",
      starting_passage = 10,
      passage_increment = 1,
      seed = 201
    ),
    layout = invisible_gradual_drift$layout,
    measurement = invisible_gradual_drift$measurement,
    output = invisible_gradual_drift$output,
    events = list(
      list(
        event_id = "culture-loss",
        type = "culture_viability_loss",
        shape = "step",
        severity = 0.7,
        start_experiment = 3,
        selectors = list(cell_line = "LNCaP", control_class = c("vehicle", "treatment")),
        parameters = list(viable_fraction_loss = 0.35),
        metadata = list(operator = "operator-b", culture_batch_note = "shift")
      ),
      list(
        event_id = "reader-degradation",
        type = "reader_degradation",
        shape = "step",
        severity = 0.6,
        start_experiment = 2,
        selectors = list(cell_line = "22Rv1"),
        parameters = list(background_shift = 15000, additive_noise_sd = 7000, saturation_level = 260000),
        metadata = list(instrument = "Synthetic Reader B")
      ),
      list(
        event_id = "dispensing-issue",
        type = "dispensing_problem",
        shape = "step",
        severity = 0.7,
        start_experiment = 2,
        selectors = list(cell_line = "PC3", rows = c("A", "B", "C", "D")),
        parameters = list(extra_noise_cv = 0.28, delivered_conc_cv = 0.2)
      )
    )
  )

  differential_diagnosis_null <- differential_diagnosis
  differential_diagnosis_null$study_name <- "Synthetic CORAL Differential Diagnosis Null"
  differential_diagnosis_null$events <- list()
  differential_diagnosis_null$simulation$seed <- 202

  confounded_attribution <- list(
    study_name = "Synthetic CORAL Confounded Attribution",
    simulation = list(
      modality = "ctg_viability",
      cell_lines = c("VCaP"),
      experiments_per_cell_line = 5,
      plates_per_experiment = 2,
      months = 5,
      start_date = "2026-03-01",
      starting_passage = 6,
      passage_increment = 1,
      seed = 301
    ),
    layout = invisible_gradual_drift$layout,
    measurement = invisible_gradual_drift$measurement,
    output = invisible_gradual_drift$output,
    events = list(
      list(
        event_id = "reader-transition",
        type = "metadata_transition",
        shape = "step",
        severity = 1,
        start_experiment = 3,
        selectors = list(cell_line = "VCaP"),
        parameters = list(),
        metadata = list(instrument = "Synthetic Reader C")
      ),
      list(
        event_id = "culture-transition",
        type = "culture_viability_loss",
        shape = "step",
        severity = 0.55,
        start_experiment = 4,
        selectors = list(cell_line = "VCaP", control_class = c("vehicle", "treatment")),
        parameters = list(viable_fraction_loss = 0.25),
        metadata = list(operator = "operator-c", reagent_lot = "lot-2"),
        evaluation = list(target = "attribution", ambiguity_categories = c("reader-only", "culture-only", "both", "unknown"))
      )
    )
  )

  confounded_attribution_null <- confounded_attribution
  confounded_attribution_null$study_name <- "Synthetic CORAL Confounded Attribution Null"
  confounded_attribution_null$events <- list()
  confounded_attribution_null$simulation$seed <- 302

  compound_degradation <- invisible_gradual_drift
  compound_degradation$study_name <- "Synthetic CORAL Compound Degradation"
  compound_degradation$simulation$cell_lines <- c("PC3")
  compound_degradation$simulation$seed <- 401
  compound_degradation$events <- list(
    list(
      event_id = "compound-deg",
      type = "compound_degradation",
      shape = "ramp",
      severity = 0.75,
      start_experiment = 2,
      end_experiment = 6,
      selectors = list(cell_line = "PC3", compound = "staurosporine"),
      parameters = list(active_fraction_loss = 0.7),
      metadata = list(compound_lot = "stock-b")
    )
  )

  singular_plate_failure <- invisible_gradual_drift
  singular_plate_failure$study_name <- "Synthetic CORAL Singular Plate Failure"
  singular_plate_failure$simulation$seed <- 501
  singular_plate_failure$events <- list(
    list(
      event_id = "plate-failure",
      type = "singular_plate_failure",
      shape = "transient",
      severity = 1,
      start_experiment = 3,
      end_experiment = 3,
      selectors = list(plate_index = 1),
      parameters = list(extra_noise_sd = 15000, signal_scale = 0.5),
      metadata = list(operator = "operator-d")
    )
  )

  ### THESE USE CASE PRESETS WERE USED IN THE CORAL PAPER!
  uc1 <- new_use_case_config(
    "CORAL UC1 Stable Campaign", 1101, c("PC3", "LNCaP"), n = 24, plates = 2,
    events = list(
      list(
        event_id = "benign-reader-swap", type = "reader_degradation", shape = "step", severity = 1,
        start_experiment = 13, selectors = list(cell_line = c("PC3", "LNCaP")),
        parameters = list(gain_shift = 0.15), metadata = list(instrument = "Synthetic Reader B")
      ),
      list(
        event_id = "single-plate-failure", type = "singular_plate_failure", shape = "transient", severity = 1,
        start_experiment = 19, end_experiment = 19, selectors = list(cell_line = "PC3", plate_index = 2),
        parameters = list(signal_scale = 0.6, extra_noise_sd = 50000), metadata = list(operator = "operator-d")
      )
    )
  )
  uc1_null <- null_variant_of(uc1, 1102)

  uc2_drift_selectors <- list(cell_line = "PC3", control_class = "treatment")
  uc2_drift_parameters <- list(extra_noise_cv = 0.25, delivered_conc_cv = 0.5)
  uc2 <- new_use_case_config(
    "CORAL UC2 Chronic Precision Drift", 1201, "PC3", n = 24,
    events = list(
      list(
        event_id = "manual-dispensing-drift", type = "dispensing_problem", shape = "ramp", severity = 1,
        start_experiment = 8, end_experiment = 14, selectors = uc2_drift_selectors, parameters = uc2_drift_parameters
      ),
      list(
        event_id = "dispensing-recovery", type = "dispensing_problem", shape = "recovery", severity = 1,
        start_experiment = 15, end_experiment = 18, selectors = uc2_drift_selectors, parameters = uc2_drift_parameters
      ),
      list(
        event_id = "automation-sop-v2", type = "metadata_transition", shape = "step", severity = 1,
        start_experiment = 15, selectors = list(cell_line = "PC3"),
        metadata = list(sop = "Synthetic Drug Discovery SOP v2 (automated dispensing)", liquid_handler = "Tecan")
      )
    )
  )
  uc2_null <- null_variant_of(uc2, 1202)

  uc3 <- new_use_case_config(
    "CORAL UC3 Passage Drift", 1301, c("LNCaP", "PC3"), n = 16, passage0 = 14,
    events = list(
      list(
        event_id = "lncap-passage-driven-viability-decline", type = "culture_viability_loss", shape = "ramp", severity = 1,
        start_experiment = 1, end_experiment = 16, start_passage = 14, end_passage = 29,
        selectors = list(cell_line = "LNCaP", control_class = c("vehicle", "treatment")),
        parameters = list(viable_fraction_loss = 0.45, seeding_cv_extra = 0.25)
      )
    )
  )
  uc3_null <- null_variant_of(uc3, 1302)

  confounded_gaps <- c(0, 3, 6, 9)
  confounded_sweep <- stats::setNames(
    lapply(seq_along(confounded_gaps), function(i) confounded_gap_config(confounded_gaps[i], 1500 + i)),
    paste0("confounded-gap-", confounded_gaps)
  )

  c(
    list(
      "invisible-gradual-drift" = invisible_gradual_drift,
      "invisible-gradual-drift-null" = invisible_gradual_drift_null,
      "differential-diagnosis" = differential_diagnosis,
      "differential-diagnosis-null" = differential_diagnosis_null,
      "confounded-attribution" = confounded_attribution,
      "confounded-attribution-null" = confounded_attribution_null,
      "compound-degradation" = compound_degradation,
      "singular-plate-failure" = singular_plate_failure,
      "uc1-stable-campaign" = uc1,
      "uc1-stable-campaign-null" = uc1_null,
      "uc2-chronic-precision-drift" = uc2,
      "uc2-chronic-precision-drift-null" = uc2_null,
      "uc3-passage-drift" = uc3,
      "uc3-passage-drift-null" = uc3_null
    ),
    confounded_sweep
  )
}

default_simulator_config <- function() {
  simulator_presets()[["invisible-gradual-drift-null"]]
}

read_simulator_config <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("yml", "yaml")) {
    yaml::read_yaml(path)
  } else if (ext == "json") {
    jsonlite::fromJSON(path, simplifyVector = FALSE)
  } else {
    stop("Unsupported config format: ", ext, ". Use YAML or JSON.")
  }
}

modify_list_recursive <- function(base, updates) {
  if (is.null(updates)) return(base)
  for (nm in names(updates)) {
    if (is.list(base[[nm]]) && is.list(updates[[nm]]) && !is.data.frame(updates[[nm]])) {
      base[[nm]] <- modify_list_recursive(base[[nm]], updates[[nm]])
    } else {
      base[[nm]] <- updates[[nm]]
    }
  }
  base
}

normalize_string_vector <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x) && !is.atomic(x)) x <- unlist(x, recursive = TRUE, use.names = FALSE)
  trimws(as.character(x))
}

collapse_event_values <- function(x) {
  values <- normalize_string_vector(x)
  values <- values[!is.na(values) & nzchar(values) & values != "NA"]
  paste(values, collapse = ";")
}

coerce_event_list <- function(events) {
  if (is.null(events)) return(list())
  if (is.data.frame(events)) {
    return(split(events, seq_len(nrow(events))))
  }
  if (!is.list(events)) stop("events must be a list.")
  if (length(events) == 0) return(list())
  if (!is.null(names(events)) && all(nzchar(names(events)))) {
    events <- unname(events)
  }
  events
}

normalize_config <- function(cfg) {
  cfg$study_name <- cfg$study_name %||% "Synthetic CORAL Study"
  cfg$simulation <- modify_list_recursive(list(
    modality = "ctg_viability",
    cell_lines = c("PC3"),
    experiments_per_cell_line = 4,
    plates_per_experiment = 1,
    months = 3,
    start_date = "2026-01-01",
    starting_passage = 5,
    passage_increment = 1,
    thaw_every_experiments = NA,
    seed = 1,
    irregular_offsets_days = NULL,
    interval_days = NULL,
    experiment_id_start = 900000,
    plate_id_start = 1000
  ), cfg$simulation %||% list())
  cfg$simulation$cell_lines <- normalize_string_vector(cfg$simulation$cell_lines)

  cfg$layout <- modify_list_recursive(list(
    rows = 8,
    cols = 12,
    vehicle_controls = 12,
    kill_controls = 12,
    technical_replicates = 3,
    concentrations = c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10),
    randomize = FALSE,
    fill_unused_with_ignore = TRUE
  ), cfg$layout %||% list())
  cfg$layout$concentrations <- as.numeric(unlist(cfg$layout$concentrations))

  cfg$measurement <- modify_list_recursive(list(
    background = 5000,
    live_signal = 320000,
    kill_signal = 14000,
    additive_noise_sd = 2500,
    experiment_gain_cv = 0.03,
    plate_gain_cv = 0.04,
    seeding_cv = 0.06,
    delivered_conc_cv = 0.04,
    signal_per_cell_cv = 0.03,
    saturation_level = NA_real_
  ), cfg$measurement %||% list())

  cfg$output <- modify_list_recursive(list(
    formats = c("csv", "rds"),
    include_lowercase_adapter = TRUE,
    prefix = "synthetic_coral"
  ), cfg$output %||% list())
  cfg$output$formats <- normalize_string_vector(cfg$output$formats)

  cfg$events <- coerce_event_list(cfg$events)
  cfg$evaluation <- cfg$evaluation %||% list(
    comparator = list(type = "fixed_threshold", thresholds = list(cv_beige = 10, cv_red = 15, zprime_beige = 0.7, zprime_red = 0.5, ssmd_beige = 3, ssmd_red = 2))
  )
  cfg
}

apply_cli_overrides <- function(cfg, options) {
  if (!length(options)) return(cfg)

  if (!is.null(options$preset)) {
    presets <- simulator_presets()
    if (is.null(presets[[options$preset]])) stop("Unknown preset: ", options$preset)
    cfg <- modify_list_recursive(presets[[options$preset]], cfg)
  }

  if (!is.null(options[["cell-lines"]])) cfg$simulation$cell_lines <- normalize_string_vector(options[["cell-lines"]])
  if (!is.null(options[["experiments-per-cell-line"]])) cfg$simulation$experiments_per_cell_line <- as.integer(options[["experiments-per-cell-line"]])
  if (!is.null(options[["plates-per-experiment"]])) cfg$simulation$plates_per_experiment <- as.integer(options[["plates-per-experiment"]])
  if (!is.null(options[["months"]])) cfg$simulation$months <- as.numeric(options[["months"]])
  if (!is.null(options[["start-date"]])) cfg$simulation$start_date <- as.character(options[["start-date"]])
  if (!is.null(options[["starting-passage"]])) cfg$simulation$starting_passage <- as.integer(options[["starting-passage"]])
  if (!is.null(options[["passage-increment"]])) cfg$simulation$passage_increment <- as.integer(options[["passage-increment"]])
  if (!is.null(options[["seed"]])) cfg$simulation$seed <- as.integer(options[["seed"]])
  if (!is.null(options[["output-dir"]])) cfg$output_dir <- normalize_path_string(as.character(options[["output-dir"]]))
  if (!is.null(options[["formats"]])) cfg$output$formats <- normalize_string_vector(options[["formats"]])
  if (!is.null(options[["irregular-offsets-days"]])) cfg$simulation$irregular_offsets_days <- as.numeric(unlist(options[["irregular-offsets-days"]]))
  if (!is.null(options[["interval-days"]])) cfg$simulation$interval_days <- as.numeric(options[["interval-days"]])
  cfg
}

resolve_config <- function(config_path = NULL, cli_options = list()) {
  cfg <- default_simulator_config()

  preset_name <- cli_options$preset %||% NULL
  if (is_scalar_string(preset_name)) {
    preset <- simulator_presets()[[preset_name]]
    if (is.null(preset)) stop("Unknown preset: ", preset_name)
    cfg <- preset
  }

  if (!is.null(config_path)) {
    config_from_file <- read_simulator_config(config_path)
    if (is_scalar_string(config_from_file$preset)) {
      preset <- simulator_presets()[[config_from_file$preset]]
      if (is.null(preset)) stop("Unknown preset in config: ", config_from_file$preset)
      cfg <- modify_list_recursive(preset, config_from_file)
    } else {
      cfg <- modify_list_recursive(cfg, config_from_file)
    }
  }

  cfg <- normalize_config(cfg)
  cfg <- apply_cli_overrides(cfg, cli_options)
  normalize_config(cfg)
}

selected_registry <- function(cell_line, modality) {
  registry <- coral_reference_registry()
  selected <- registry[registry$cell_line == cell_line & registry$modality == modality, , drop = FALSE]
  if (nrow(selected) == 0) {
    selected <- registry[registry$cell_line == "generic" & registry$modality == modality, , drop = FALSE]
    selected$cell_line <- cell_line
  }
  tibble::as_tibble(selected)
}

validate_simulator_config <- function(cfg) {
  if (!identical(cfg$simulation$modality, "ctg_viability")) {
    stop("Only ctg_viability is currently supported.")
  }

  if (length(cfg$simulation$cell_lines) < 1) stop("At least one cell line is required.")
  if (cfg$simulation$experiments_per_cell_line < 1) stop("experiments_per_cell_line must be >= 1.")
  if (cfg$simulation$plates_per_experiment < 1) stop("plates_per_experiment must be >= 1.")
  if (cfg$simulation$passage_increment < 0) stop("passage_increment must be >= 0.")
  if (cfg$layout$technical_replicates < 1) stop("technical_replicates must be >= 1.")
  if (length(cfg$layout$concentrations) < 4) stop("At least 4 concentrations are required for fitting.")
  if (any(!is.finite(cfg$layout$concentrations)) || any(cfg$layout$concentrations <= 0)) {
    stop("All concentrations must be positive finite numbers.")
  }
  if (isTRUE(anyDuplicated(cfg$layout$concentrations))) stop("Concentrations must be unique.")

  registry_counts <- vapply(cfg$simulation$cell_lines, function(cell_line) {
    nrow(selected_registry(cell_line, cfg$simulation$modality))
  }, integer(1))
  compounds_per_plate <- min(registry_counts)
  treatment_wells <- compounds_per_plate * length(cfg$layout$concentrations) * cfg$layout$technical_replicates
  total_wells <- cfg$layout$rows * cfg$layout$cols
  required_wells <- cfg$layout$vehicle_controls + cfg$layout$kill_controls + treatment_wells

  if (required_wells > total_wells) {
    stop(
      "Layout capacity exceeded: need ", required_wells, " wells but plate holds ", total_wells,
      ". Adjust control counts, concentrations, technical replicates, or compounds."
    )
  }

  offsets <- cfg$simulation$irregular_offsets_days
  if (!is.null(offsets)) {
    offsets <- as.numeric(unlist(offsets))
    if (length(offsets) != cfg$simulation$experiments_per_cell_line) {
      stop("irregular_offsets_days length must equal experiments_per_cell_line.")
    }
    if (is.unsorted(offsets, strictly = FALSE)) stop("irregular_offsets_days must be non-decreasing.")
  }

  if (!is.null(cfg$simulation$interval_days) && cfg$simulation$interval_days <= 0) {
    stop("interval_days must be positive.")
  }

  if (!is.null(cfg$simulation$interval_days) && is.null(offsets) && cfg$simulation$experiments_per_cell_line > 1) {
    max_offset <- (cfg$simulation$experiments_per_cell_line - 1) * cfg$simulation$interval_days
    if (!is.null(cfg$simulation$months) && is.finite(cfg$simulation$months) && max_offset > cfg$simulation$months * 31) {
      stop("interval_days and experiments_per_cell_line imply a schedule longer than the configured months.")
    }
  }

  allowed_selector_fields <- c(
    "cell_line", "culture_batch_id", "compound", "experiment_id", "plate_id",
    "plate_index", "well_id", "control_class", "rows", "cols", "instrument"
  )
  allowed_event_types <- c(
    "culture_viability_loss", "dispensing_problem", "reader_degradation",
    "compound_degradation", "singular_plate_failure", "metadata_transition"
  )
  allowed_shapes <- c("step", "ramp", "transient", "recovery")

  for (event in cfg$events) {
    if (!(event$type %in% allowed_event_types)) stop("Unsupported event type: ", event$type)
    if (!(event$shape %in% allowed_shapes)) stop("Unsupported event shape: ", event$shape)
    if (!is.null(event$selectors)) {
      bad_fields <- setdiff(names(event$selectors), allowed_selector_fields)
      if (length(bad_fields) > 0) stop("Unsupported selector field(s): ", paste(bad_fields, collapse = ", "))
    }
  }

  invisible(cfg)
}

experiment_offsets <- function(cfg) {
  n <- cfg$simulation$experiments_per_cell_line
  offsets <- cfg$simulation$irregular_offsets_days
  if (!is.null(offsets)) return(as.integer(round(as.numeric(unlist(offsets)))))
  if (!is.null(cfg$simulation$interval_days)) return(as.integer(round(seq(0, by = cfg$simulation$interval_days, length.out = n))))
  if (n == 1) return(0L)
  as.integer(round(seq(0, cfg$simulation$months * 30, length.out = n)))
}

create_plate_wells <- function(rows, cols) {
  row_ids <- LETTERS[seq_len(rows)]
  col_ids <- sprintf("%02d", seq_len(cols))
  coords <- expand.grid(row = row_ids, col = col_ids, stringsAsFactors = FALSE)
  coords$well_code <- paste0(coords$row, coords$col)
  tibble::as_tibble(coords)
}

plate_assignment_order <- function(rows, cols) {
  row_ids <- LETTERS[seq_len(rows)]
  col_ids <- seq_len(cols)
  distributed_cols <- c(rbind(col_ids, rev(col_ids)))
  distributed_cols <- distributed_cols[!duplicated(distributed_cols)]
  coords <- expand.grid(col = distributed_cols, row = row_ids, stringsAsFactors = FALSE)
  coords$well_code <- paste0(coords$row, sprintf("%02d", coords$col))
  coords
}

build_plate_layout <- function(cfg, compounds, seed) {
  all_wells <- create_plate_wells(cfg$layout$rows, cfg$layout$cols)
  order_tbl <- plate_assignment_order(cfg$layout$rows, cfg$layout$cols)
  if (isTRUE(cfg$layout$randomize)) {
    set.seed(seed)
    order_tbl <- order_tbl[sample.int(nrow(order_tbl)), , drop = FALSE]
  }
  order_tbl <- tibble::as_tibble(order_tbl)

  dose_values <- sort(cfg$layout$concentrations)
  treatment_design <- expand.grid(
    compound = compounds,
    rg_concentration = dose_values,
    replicate_index = seq_len(cfg$layout$technical_replicates),
    stringsAsFactors = FALSE
  )
  treatment_design <- tibble::as_tibble(treatment_design)

  vehicle_n <- cfg$layout$vehicle_controls
  kill_n <- cfg$layout$kill_controls
  treatment_n <- nrow(treatment_design)
  used_n <- vehicle_n + kill_n + treatment_n

  assigned <- order_tbl[seq_len(used_n), , drop = FALSE]
  vehicle <- assigned[seq_len(vehicle_n), , drop = FALSE]
  kill <- assigned[vehicle_n + seq_len(kill_n), , drop = FALSE]
  treatment <- assigned[vehicle_n + kill_n + seq_len(treatment_n), , drop = FALSE]

  vehicle <- dplyr::mutate(vehicle,
    control_class = "vehicle",
    meta = "100% Control",
    rg_drug = "DMSO",
    drug_name = "DMSO",
    rg_concentration = 0,
    treatment_index = NA_integer_,
    replicate_index = seq_len(nrow(vehicle))
  )

  kill <- dplyr::mutate(kill,
    control_class = "kill",
    meta = "0% Control",
    rg_drug = "KILL_CONTROL",
    drug_name = "KILL_CONTROL",
    rg_concentration = 0,
    treatment_index = NA_integer_,
    replicate_index = seq_len(nrow(kill))
  )

  treatment <- dplyr::bind_cols(treatment, treatment_design) %>%
    dplyr::mutate(
      control_class = "treatment",
      meta = NA_character_,
      rg_drug = compound,
      drug_name = compound,
      treatment_index = dplyr::row_number()
    )

  layout <- dplyr::bind_rows(vehicle, kill, treatment)

  if (used_n < nrow(all_wells) && isTRUE(cfg$layout$fill_unused_with_ignore)) {
    leftovers <- order_tbl[(used_n + 1):nrow(order_tbl), , drop = FALSE]
    ignore <- dplyr::mutate(leftovers,
      control_class = "ignore",
      meta = "Ignore Wells",
      rg_drug = NA_character_,
      drug_name = NA_character_,
      rg_concentration = NA_real_,
      treatment_index = NA_integer_,
      replicate_index = NA_integer_
    )
    layout <- dplyr::bind_rows(layout, ignore)
  }

  dplyr::arrange(layout, row, as.numeric(col))
}

make_positive_noise <- function(n, cv) {
  if (length(cv) > 1) {
    return(vapply(cv, function(one_cv) make_positive_noise(1, one_cv), numeric(1)))
  }
  if (is.null(cv) || is.na(cv) || cv <= 0) return(rep(1, n))
  sigma2 <- log1p(cv^2)
  exp(stats::rnorm(n, mean = -0.5 * sigma2, sd = sqrt(sigma2)))
}

predict_4pl <- function(conc, hill, lower, upper, ec50) {
  lower + (upper - lower) / (1 + (conc / ec50)^hill)
}

fit_4pl_model <- function(df) {
  dose_df <- df[df$rg_concentration > 0 & is.finite(df$norm_result), c("rg_concentration", "norm_result")]
  dose_df <- dose_df[is.finite(dose_df$rg_concentration) & is.finite(dose_df$norm_result), , drop = FALSE]
  diag_row <- tibble::tibble(
    fit_failed = TRUE,
    fit_reason = NA_character_,
    ci_reason = NA_character_,
    n_points = nrow(dose_df),
    n_doses = length(unique(dose_df$rg_concentration)),
    df_residual = NA_integer_
  )

  if (nrow(dose_df) < 4 || length(unique(dose_df$rg_concentration)) < 4) {
    diag_row$fit_reason <- "insufficient_points"
    return(dplyr::bind_cols(diag_row, tibble::tibble(
      aic = NA_real_, bic = NA_real_, abs50 = NA_real_, abs50_lower_ci = NA_real_, abs50_upper_ci = NA_real_,
      rel50 = NA_real_, rel50_lower_ci = NA_real_, rel50_upper_ci = NA_real_, hill = NA_real_, min_value = NA_real_,
      max_value = NA_real_, rse = NA_real_, rel50_extrapolate = NA
    )))
  }

  y <- dose_df$norm_result
  if ((max(y) - min(y)) < 5) {
    diag_row$fit_reason <- "flat_curve"
    return(dplyr::bind_cols(diag_row, tibble::tibble(
      aic = NA_real_, bic = NA_real_, abs50 = NA_real_, abs50_lower_ci = NA_real_, abs50_upper_ci = NA_real_,
      rel50 = NA_real_, rel50_lower_ci = NA_real_, rel50_upper_ci = NA_real_, hill = NA_real_, min_value = NA_real_,
      max_value = NA_real_, rse = NA_real_, rel50_extrapolate = NA
    )))
  }

  x <- dose_df$rg_concentration
  x_log <- log(x)
  obj <- function(par) {
    lower <- par[1]
    upper <- par[2]
    log_ec50 <- par[3]
    log_hill <- par[4]
    if (upper <= lower) return(1e12)
    pred <- predict_4pl(x, hill = exp(log_hill), lower = lower, upper = upper, ec50 = exp(log_ec50))
    sum((y - pred)^2)
  }

  starts <- list(
    c(min(y), max(y), median(x_log), log(1)),
    c(max(min(y), 0), min(max(y), 110), mean(range(x_log)), log(1.5)),
    c(quantile(y, 0.1), quantile(y, 0.9), x_log[which.min(abs(y - median(range(y))))], log(0.8))
  )

  fits <- lapply(starts, function(start) {
    tryCatch(
      stats::optim(
        par = as.numeric(start), fn = obj, method = "L-BFGS-B",
        lower = c(-20, 10, min(x_log) - 5, log(0.05)),
        upper = c(90, 140, max(x_log) + 5, log(8))
      ),
      error = function(e) NULL
    )
  })
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) {
    diag_row$fit_reason <- "optimization_failed"
    return(dplyr::bind_cols(diag_row, tibble::tibble(
      aic = NA_real_, bic = NA_real_, abs50 = NA_real_, abs50_lower_ci = NA_real_, abs50_upper_ci = NA_real_,
      rel50 = NA_real_, rel50_lower_ci = NA_real_, rel50_upper_ci = NA_real_, hill = NA_real_, min_value = NA_real_,
      max_value = NA_real_, rse = NA_real_, rel50_extrapolate = NA
    )))
  }

  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  if (!is.finite(best$value) || best$convergence != 0) {
    diag_row$fit_reason <- "optimization_failed"
    return(dplyr::bind_cols(diag_row, tibble::tibble(
      aic = NA_real_, bic = NA_real_, abs50 = NA_real_, abs50_lower_ci = NA_real_, abs50_upper_ci = NA_real_,
      rel50 = NA_real_, rel50_lower_ci = NA_real_, rel50_upper_ci = NA_real_, hill = NA_real_, min_value = NA_real_,
      max_value = NA_real_, rse = NA_real_, rel50_extrapolate = NA
    )))
  }

  lower <- best$par[1]
  upper <- best$par[2]
  rel50 <- exp(best$par[3])
  hill <- exp(best$par[4])
  pred <- predict_4pl(x, hill = hill, lower = lower, upper = upper, ec50 = rel50)
  rss <- sum((y - pred)^2)
  df_residual <- nrow(dose_df) - 4L
  rse <- if (df_residual > 0) sqrt(rss / df_residual) else NA_real_
  k <- 4
  aic <- if (nrow(dose_df) > 0 && rss > 0) nrow(dose_df) * log(rss / nrow(dose_df)) + 2 * k else NA_real_
  bic <- if (nrow(dose_df) > 0 && rss > 0) nrow(dose_df) * log(rss / nrow(dose_df)) + log(nrow(dose_df)) * k else NA_real_

  abs50 <- NA_real_
  if (is.finite(lower) && is.finite(upper) && lower <= 50 && upper >= 50 && lower < upper) {
    ratio <- (upper - lower) / (50 - lower) - 1
    if (is.finite(ratio) && ratio > 0) abs50 <- rel50 * ratio^(1 / hill)
  }

  rel50_lower_ci <- rel50_upper_ci <- abs50_lower_ci <- abs50_upper_ci <- NA_real_
  ci_reason <- "not_estimable"
  hess_ok <- FALSE
  cov_mat <- NULL
  hess <- tryCatch(stats::optimHess(best$par, obj), error = function(e) NULL)
  if (!is.null(hess) && all(is.finite(hess))) {
    cov_mat <- tryCatch(solve(hess), error = function(e) NULL)
    if (!is.null(cov_mat) && all(is.finite(cov_mat))) {
      hess_ok <- TRUE
    }
  }

  if (hess_ok) {
    se_log_ec50 <- if (is.finite(cov_mat[3, 3]) && cov_mat[3, 3] >= 0) sqrt(cov_mat[3, 3]) else NA_real_
    if (is.finite(se_log_ec50)) {
      rel50_lower_ci <- exp(best$par[3] - 1.96 * se_log_ec50)
      rel50_upper_ci <- exp(best$par[3] + 1.96 * se_log_ec50)
      ci_reason <- NA_character_
    }

    if (is.finite(abs50)) {
      abs50_fun <- function(par) {
        lo <- par[1]
        up <- par[2]
        ec <- exp(par[3])
        h <- exp(par[4])
        if (!(lo <= 50 && up >= 50 && lo < up)) return(NA_real_)
        ratio <- (up - lo) / (50 - lo) - 1
        if (!is.finite(ratio) || ratio <= 0) return(NA_real_)
        ec * ratio^(1 / h)
      }
      eps <- 1e-5
      grad <- numeric(4)
      for (j in seq_len(4)) {
        p_hi <- best$par; p_lo <- best$par
        p_hi[j] <- p_hi[j] + eps
        p_lo[j] <- p_lo[j] - eps
        grad[j] <- (abs50_fun(p_hi) - abs50_fun(p_lo)) / (2 * eps)
      }
      var_abs50 <- as.numeric(t(grad) %*% cov_mat %*% grad)
      if (is.finite(var_abs50) && var_abs50 >= 0) {
        se_abs50 <- sqrt(var_abs50)
        abs50_lower_ci <- abs50 - 1.96 * se_abs50
        abs50_upper_ci <- abs50 + 1.96 * se_abs50
      }
    }
  }

  fit_reason <- if ((upper - lower) < 5) "low_dynamic_range" else NA_character_
  fit_failed <- !is.na(fit_reason) && fit_reason == "low_dynamic_range"
  if (fit_failed) {
    rel50 <- rel50_lower_ci <- rel50_upper_ci <- abs50 <- abs50_lower_ci <- abs50_upper_ci <- hill <- lower <- upper <- aic <- bic <- rse <- NA_real_
  }

  tibble::tibble(
    fit_failed = fit_failed,
    fit_reason = fit_reason,
    ci_reason = ci_reason,
    n_points = nrow(dose_df),
    n_doses = length(unique(dose_df$rg_concentration)),
    df_residual = df_residual,
    aic = aic,
    bic = bic,
    abs50 = abs50,
    abs50_lower_ci = abs50_lower_ci,
    abs50_upper_ci = abs50_upper_ci,
    rel50 = rel50,
    rel50_lower_ci = rel50_lower_ci,
    rel50_upper_ci = rel50_upper_ci,
    hill = hill,
    min_value = lower,
    max_value = upper,
    rse = rse,
    rel50_extrapolate = if (is.finite(rel50)) rel50 < min(x) || rel50 > max(x) else NA
  )
}

shape_weight <- function(event, experiment_index, date_value, passage_value) {
  starts <- c(
    if (!is.null(event$start_experiment)) experiment_index - event$start_experiment else NA_real_,
    if (!is.null(event$start_date)) as.numeric(as_date_safe(date_value) - as_date_safe(event$start_date)) else NA_real_,
    if (!is.null(event$start_passage)) passage_value - event$start_passage else NA_real_
  )
  ends <- c(
    if (!is.null(event$end_experiment)) experiment_index - event$end_experiment else NA_real_,
    if (!is.null(event$end_date)) as.numeric(as_date_safe(date_value) - as_date_safe(event$end_date)) else NA_real_,
    if (!is.null(event$end_passage)) passage_value - event$end_passage else NA_real_
  )

  finite_starts <- starts[is.finite(starts)]
  finite_ends <- ends[is.finite(ends)]
  start_delta <- if (length(finite_starts)) max(finite_starts) else 0
  end_delta <- if (length(finite_ends)) min(finite_ends) else 0

  if (start_delta < 0) return(0)
  if (!is.null(event$end_experiment) || !is.null(event$end_date) || !is.null(event$end_passage)) {
    if (event$shape %in% c("step", "ramp") && end_delta > 0) return(0)
  }

  if (event$shape == "step") return(1)
  if (event$shape == "transient") return(if (end_delta <= 0) 1 else 0)

  if (event$shape == "ramp") {
    if (!is.null(event$end_experiment) && event$end_experiment > event$start_experiment) {
      return(min(1, max(0, (experiment_index - event$start_experiment) / (event$end_experiment - event$start_experiment))))
    }
    return(1)
  }

  if (event$shape == "recovery") {
    if (!is.null(event$end_experiment) && event$end_experiment > event$start_experiment) {
      return(1 - min(1, max(0, (experiment_index - event$start_experiment) / (event$end_experiment - event$start_experiment))))
    }
    return(1)
  }

  1
}

selectors_match <- function(event, row) {
  selectors <- event$selectors %||% list()
  if (!length(selectors)) return(TRUE)

  if (!is.null(selectors$cell_line) && !(row$culture_name %in% normalize_string_vector(selectors$cell_line))) return(FALSE)
  if (!is.null(selectors$culture_batch_id) && !(row$culture_batch_id %in% normalize_string_vector(selectors$culture_batch_id))) return(FALSE)
  if (!is.null(selectors$compound) && !(row$rg_drug %in% normalize_string_vector(selectors$compound))) return(FALSE)
  if (!is.null(selectors$experiment_id) && !(as.character(row$experiment_id) %in% as.character(selectors$experiment_id))) return(FALSE)
  if (!is.null(selectors$plate_id) && !(as.character(row$plate_id) %in% as.character(selectors$plate_id))) return(FALSE)
  if (!is.null(selectors$plate_index) && !(row$plate_index %in% as.integer(unlist(selectors$plate_index)))) return(FALSE)
  if (!is.null(selectors$well_id) && !(row$well_id %in% normalize_string_vector(selectors$well_id))) return(FALSE)
  if (!is.null(selectors$control_class) && !(row$control_class %in% normalize_string_vector(selectors$control_class))) return(FALSE)
  if (!is.null(selectors$rows) && !(row$row %in% normalize_string_vector(selectors$rows))) return(FALSE)
  if (!is.null(selectors$cols) && !(as.character(row$col) %in% sprintf("%02d", as.integer(unlist(selectors$cols))))) return(FALSE)
  if (!is.null(selectors$instrument) && !(row$instrument %in% normalize_string_vector(selectors$instrument))) return(FALSE)
  TRUE
}

apply_event_effects <- function(row, event) {
  weight <- shape_weight(event, row$experiment_index, row$start_date, row$culture_passage)
  if (weight <= 0 || !selectors_match(event, row)) return(row)

  severity <- (event$severity %||% 1) * weight
  params <- event$parameters %||% list()
  row$event_ids <- unique(c(row$event_ids, event$event_id %||% event$type))
  row$event_types <- unique(c(row$event_types, event$type))
  row$event_severity <- max(row$event_severity, severity)

  if (event$type == "culture_viability_loss") {
    row$viable_fraction_multiplier <- row$viable_fraction_multiplier * max(0, 1 - severity * (params$viable_fraction_loss %||% 0.3))
    row$seeding_cv_extra <- row$seeding_cv_extra + severity * (params$seeding_cv_extra %||% 0)
  } else if (event$type == "dispensing_problem") {
    row$extra_noise_cv <- row$extra_noise_cv + severity * (params$extra_noise_cv %||% 0.15)
    row$delivered_conc_cv <- row$delivered_conc_cv + severity * (params$delivered_conc_cv %||% 0.1)
    row$dose_bias <- row$dose_bias + severity * (params$dose_bias %||% 0)
  } else if (event$type == "reader_degradation") {
    row$background_shift <- row$background_shift + severity * (params$background_shift %||% 0)
    row$extra_noise_sd <- row$extra_noise_sd + severity * (params$additive_noise_sd %||% 0)
    row$signal_scale <- row$signal_scale * (1 + severity * (params$gain_shift %||% 0))
    row$saturation_level <- min(c(row$saturation_level, params$saturation_level %||% Inf), na.rm = TRUE)
  } else if (event$type == "compound_degradation") {
    row$active_conc_multiplier <- row$active_conc_multiplier * max(0.01, 1 - severity * (params$active_fraction_loss %||% 0.5))
  } else if (event$type == "singular_plate_failure") {
    row$signal_scale <- row$signal_scale * max(0, params$signal_scale %||% 0.7)
    row$extra_noise_sd <- row$extra_noise_sd + severity * (params$extra_noise_sd %||% 10000)
  }

  metadata <- event$metadata %||% list()
  for (nm in names(metadata)) {
    row[[nm]] <- metadata[[nm]]
  }

  row
}

simulate_campaign <- function(cfg) {
  set.seed(cfg$simulation$seed)
  registry_tbl <- dplyr::bind_rows(lapply(cfg$simulation$cell_lines, function(cell_line) selected_registry(cell_line, cfg$simulation$modality)))
  offsets <- experiment_offsets(cfg)
  start_date <- as_date_safe(cfg$simulation$start_date)

  base_records <- list()
  experiment_records <- list()
  record_index <- 1L
  experiment_counter <- as.integer(cfg$simulation$experiment_id_start)
  plate_counter <- as.integer(cfg$simulation$plate_id_start)

  for (cell_line in cfg$simulation$cell_lines) {
    cell_line_name <- cell_line
    cell_registry <- selected_registry(cell_line_name, cfg$simulation$modality)
    compounds <- cell_registry$compound_id
    campaign_potency_shift <- stats::rnorm(1, mean = 0, sd = 0.08)
    batch_counter <- 1L

    for (experiment_index in seq_len(cfg$simulation$experiments_per_cell_line)) {
      if (!is.na(cfg$simulation$thaw_every_experiments) && cfg$simulation$thaw_every_experiments > 0 && experiment_index > 1 && ((experiment_index - 1) %% cfg$simulation$thaw_every_experiments == 0)) {
        batch_counter <- batch_counter + 1L
      }
      within_batch_index <- if (is.na(cfg$simulation$thaw_every_experiments) || cfg$simulation$thaw_every_experiments <= 0) {
        experiment_index - 1L
      } else {
        (experiment_index - 1L) %% cfg$simulation$thaw_every_experiments
      }
      culture_passage <- cfg$simulation$starting_passage + within_batch_index * cfg$simulation$passage_increment
      culture_batch_id <- paste0(cell_line_name, "_batch_", sprintf("%02d", batch_counter))
      experiment_id <- as.character(experiment_counter)
      experiment_counter <- experiment_counter + 1L
      experiment_date <- start_date + offsets[[experiment_index]]
      experiment_gain <- make_positive_noise(1, cfg$measurement$experiment_gain_cv)
      experiment_signal <- make_positive_noise(1, cfg$measurement$signal_per_cell_cv)

      experiment_records[[length(experiment_records) + 1L]] <- tibble::tibble(
        experiment_id = experiment_id,
        experiment_index = experiment_index,
        culture_name = cell_line_name,
        culture_passage = culture_passage,
        culture_batch_id = culture_batch_id,
        start_date = experiment_date,
        experiment_gain = experiment_gain,
        experiment_signal = experiment_signal
      )

      compound_truth <- cell_registry %>%
        dplyr::mutate(
          rel50_true = 10^(stats::rnorm(dplyr::n(), mean = .data$rel50_log10_mean + campaign_potency_shift, sd = .data$rel50_log10_sd)),
          hill_true = pmax(0.1, stats::rnorm(dplyr::n(), mean = .data$hill_mean, sd = .data$hill_sd)),
          min_true = pmax(-10, stats::rnorm(dplyr::n(), mean = .data$min_mean, sd = .data$min_sd)),
          max_true = pmax(60, stats::rnorm(dplyr::n(), mean = .data$max_mean, sd = .data$max_sd))
        )

      for (plate_index in seq_len(cfg$simulation$plates_per_experiment)) {
        plate_id <- as.character(plate_counter)
        plate_counter <- plate_counter + 1L
        layout <- build_plate_layout(cfg, compounds, seed = cfg$simulation$seed + as.integer(plate_counter))
        plate_gain <- make_positive_noise(1, cfg$measurement$plate_gain_cv)

        plate_tbl <- layout %>%
          dplyr::left_join(compound_truth, by = c("rg_drug" = "compound_id")) %>%
          dplyr::mutate(
            experiment_id = experiment_id,
            experiment_index = experiment_index,
            plate_id = plate_id,
            plate_index = plate_index,
            culture_name = cell_line_name,
            culture_passage = culture_passage,
            culture_batch_id = culture_batch_id,
            start_date = experiment_date,
            experiment_name = paste0(format(experiment_date, "%Y%m%d"), "_CTG_SYN_", plate_id, "_", cell_line_name, "_", experiment_id),
            study_name = cfg$study_name,
            experiment_type = "Synthetic CTG",
            instrument = "Synthetic Reader A",
            sop = "Synthetic Drug Discovery SOP",
            assay_type = "Dose Response Curve",
            container = sprintf("Synthetic %d-well plate", cfg$layout$rows * cfg$layout$cols),
            viable_fraction_multiplier = 1,
            extra_noise_cv = 0,
            seeding_cv_extra = 0,
            delivered_conc_cv = cfg$measurement$delivered_conc_cv,
            dose_bias = 0,
            background_shift = 0,
            extra_noise_sd = 0,
            signal_scale = 1,
            saturation_level = Inf,
            active_conc_multiplier = 1,
            event_ids = vector("list", dplyr::n()),
            event_types = vector("list", dplyr::n()),
            event_severity = 0,
            operator = NA_character_,
            reagent_lot = paste0("reagent-", culture_batch_id),
            liquid_handler = "LH-A",
            compound_lot = ifelse(control_class == "treatment", paste0("lot-", rg_drug), NA_character_)
          )

        if (nrow(plate_tbl) > 0) {
          for (row_i in seq_len(nrow(plate_tbl))) {
            row <- as.list(plate_tbl[row_i, , drop = FALSE])
            row$event_ids <- character(0)
            row$event_types <- character(0)
            for (event in cfg$events) {
              row <- apply_event_effects(row, event)
            }
            for (nm in names(row)) {
              if (!nm %in% names(plate_tbl)) {
                plate_tbl[[nm]] <- rep(NA, nrow(plate_tbl))
              }
              value <- row[[nm]]
              if (length(value) == 0) value <- NA
              plate_tbl[[nm]][row_i] <- value
            }
          }
        }

        plate_tbl <- plate_tbl %>%
          dplyr::mutate(
            well_id = paste0(plate_id, "_", well_code),
            effective_concentration = dplyr::case_when(
              control_class == "treatment" ~ rg_concentration * active_conc_multiplier * make_positive_noise(dplyr::n(), delivered_conc_cv) * (1 + dose_bias),
              TRUE ~ 0
            ),
            true_norm_result = dplyr::case_when(
              control_class == "vehicle" ~ 100,
              control_class == "kill" ~ 0,
              control_class == "ignore" ~ NA_real_,
              TRUE ~ predict_4pl(effective_concentration, hill_true, min_true, max_true, rel50_true)
            ),
            true_norm_result = dplyr::if_else(control_class == "treatment", pmax(-20, pmin(140, true_norm_result)), true_norm_result),
            seeding_factor = make_positive_noise(dplyr::n(), cfg$measurement$seeding_cv + seeding_cv_extra) * viable_fraction_multiplier,
            well_noise = make_positive_noise(dplyr::n(), extra_noise_cv),
            expected_result = cfg$measurement$background + background_shift +
              plate_gain * experiment_gain * experiment_signal * seeding_factor *
              (cfg$measurement$kill_signal + (cfg$measurement$live_signal - cfg$measurement$kill_signal) * pmax(0, pmin(100, dplyr::coalesce(true_norm_result, 0))) / 100),
            result = signal_scale * (expected_result * well_noise + stats::rnorm(dplyr::n(), mean = 0, sd = cfg$measurement$additive_noise_sd + extra_noise_sd)),
            result = pmax(0, result),
            result = ifelse(is.finite(saturation_level), pmin(result, saturation_level), result)
          )

        base_records[[record_index]] <- plate_tbl
        record_index <- record_index + 1L
      }
    }
  }

  list(
    wells = dplyr::bind_rows(base_records),
    experiment_truth = dplyr::bind_rows(experiment_records),
    registry = registry_tbl
  )
}

compute_plate_metrics <- function(df) {
  vehicle <- df$result[df$meta == "100% Control"]
  kill <- df$result[df$meta == "0% Control"]
  mean_vehicle <- mean(vehicle, na.rm = TRUE)
  mean_kill <- mean(kill, na.rm = TRUE)
  sd_vehicle <- stats::sd(vehicle, na.rm = TRUE)
  sd_kill <- stats::sd(kill, na.rm = TRUE)
  denom <- mean_vehicle - mean_kill
  z_prime <- if (length(vehicle) >= 2 && length(kill) >= 2 && is.finite(denom) && abs(denom) > 0) {
    1 - (3 * (sd_vehicle + sd_kill) / abs(denom))
  } else {
    NA_real_
  }

  ssmd <- if (length(vehicle) >= 2 && length(kill) >= 2 && is.finite(sd_vehicle) && is.finite(sd_kill) && sd_vehicle > 0 && sd_kill > 0) {
    (mean(kill, na.rm = TRUE) - mean(vehicle, na.rm = TRUE)) / sqrt(sd_kill^2 + sd_vehicle^2)
  } else {
    NA_real_
  }

  tibble::tibble(
    z_prime = z_prime,
    ssmd = ssmd,
    n_vehicle_controls = sum(df$meta == "100% Control", na.rm = TRUE),
    n_kill_controls = sum(df$meta == "0% Control", na.rm = TRUE),
    control_window_degenerate = !is.finite(denom) || abs(denom) <= 0
  )
}

apply_metric_flags <- function(qc_df, thresholds) {
  cv_red <- thresholds$cv_red %||% 15
  cv_beige <- thresholds$cv_beige %||% 10
  zprime_red <- thresholds$zprime_red %||% 0.5
  zprime_beige <- thresholds$zprime_beige %||% 0.7
  ssmd_red <- thresholds$ssmd_red %||% 2
  ssmd_beige <- thresholds$ssmd_beige %||% 3

  qc_df %>%
    dplyr::mutate(
      avg_cv_flag = dplyr::case_when(
        avg_cv > cv_red ~ "Red",
        avg_cv > cv_beige ~ "Beige",
        TRUE ~ "Green"
      ),
      zprime_flag = dplyr::case_when(
        z_prime < zprime_red ~ "Red",
        z_prime < zprime_beige ~ "Beige",
        TRUE ~ "Green"
      ),
      ssmd_flag = dplyr::case_when(
        abs(ssmd) < ssmd_red ~ "Red",
        abs(ssmd) < ssmd_beige ~ "Beige",
        TRUE ~ "Green"
      ),
      plate_flag = dplyr::case_when(
        avg_cv_flag == "Red" | zprime_flag == "Red" | ssmd_flag == "Red" ~ "Red",
        avg_cv_flag == "Beige" | zprime_flag == "Beige" | ssmd_flag == "Beige" ~ "Beige",
        TRUE ~ "Green"
      )
    )
}

summarize_simulated_wells <- function(sim, cfg) {
  wells <- sim$wells %>%
    dplyr::mutate(
      replicate_group = dplyr::case_when(
        control_class == "vehicle" ~ paste(plate_id, "vehicle", sep = "_"),
        control_class == "kill" ~ paste(plate_id, "kill", sep = "_"),
        control_class == "ignore" ~ paste(plate_id, "ignore", sep = "_"),
        TRUE ~ paste(plate_id, rg_drug, formatC(rg_concentration, format = "fg", digits = 8), sep = "_")
      )
    )

  norm_tbl <- wells %>%
    dplyr::group_by(experiment_id, plate_id) %>%
    dplyr::group_modify(function(df, key) {
      vehicle_mean <- mean(df$result[df$meta == "100% Control"], na.rm = TRUE)
      kill_mean <- mean(df$result[df$meta == "0% Control"], na.rm = TRUE)
      denom <- vehicle_mean - kill_mean
      df$norm_result <- if (is.finite(denom) && abs(denom) > 0) {
        100 * (df$result - kill_mean) / denom
      } else {
        NA_real_
      }
      df
    }) %>%
    dplyr::ungroup()

  rep_stats <- norm_tbl %>%
    dplyr::group_by(experiment_id, plate_id, replicate_group) %>%
    dplyr::summarise(
      mean = mean(result, na.rm = TRUE),
      sd = stats::sd(result, na.rm = TRUE),
      cv = dplyr::if_else(dplyr::n() >= 2 & abs(mean) > 0, 100 * sd / abs(mean), NA_real_),
      .groups = "drop"
    )

  plate_stats <- norm_tbl %>%
    dplyr::group_by(experiment_id, experiment_index, plate_id, plate_index, culture_name, culture_passage, start_date, instrument, sop) %>%
    dplyr::group_modify(function(df, key) {
      metrics <- compute_plate_metrics(df)
      treatment_avg_cv <- rep_stats %>%
        dplyr::filter(experiment_id == key$experiment_id, plate_id == key$plate_id, !grepl("_(vehicle|kill|ignore)$", replicate_group)) %>%
        dplyr::summarise(avg_cv = mean(cv, na.rm = TRUE))
      dplyr::bind_cols(metrics, treatment_avg_cv)
    }) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(experiment_id, experiment_index, plate_id, plate_index, .keep_all = TRUE)

  plate_stats <- apply_metric_flags(plate_stats, cfg$evaluation$comparator$thresholds)

  fit_tbl <- norm_tbl %>%
    dplyr::filter(control_class == "treatment") %>%
    dplyr::group_by(experiment_id, experiment_index, culture_name, culture_passage, start_date, rg_drug, drug_name) %>%
    dplyr::group_modify(function(df, key) fit_4pl_model(df)) %>%
    dplyr::ungroup()

  export_df <- norm_tbl %>%
    dplyr::left_join(rep_stats, by = c("experiment_id", "plate_id", "replicate_group")) %>%
    dplyr::left_join(plate_stats %>% dplyr::select(experiment_id, plate_id, avg_cv, z_prime), by = c("experiment_id", "plate_id")) %>%
    dplyr::left_join(fit_tbl %>% dplyr::select(experiment_id, rg_drug, aic, bic, abs50, abs50_lower_ci, abs50_upper_ci, rel50, rel50_lower_ci, rel50_upper_ci, hill, min_value, max_value, rse, rel50_extrapolate), by = c("experiment_id", "rg_drug")) %>%
    dplyr::mutate(
      culture_name = as.character(culture_name),
      culture_passage = as.numeric(culture_passage)
    ) %>%
    dplyr::select(
      experiment_id, plate_id, well_id, result, norm_result, avg_cv, z_prime,
      culture_name, culture_passage, drug_name,
      meta, replicate_group, mean, sd, cv, rg_drug, rg_concentration,
      aic, bic, abs50, abs50_lower_ci, abs50_upper_ci, rel50, rel50_lower_ci,
      rel50_upper_ci, hill, min_value, max_value, rse, rel50_extrapolate,
      container, experiment_name, study_name, experiment_type, start_date,
      instrument, sop, assay_type
    )

  truth_wells <- norm_tbl %>%
    dplyr::transmute(
      experiment_id, plate_id, well_id, culture_name, culture_passage, culture_batch_id,
      experiment_index, plate_index, start_date, meta, control_class, rg_drug, nominal_concentration = rg_concentration,
      effective_concentration, true_norm_result, event_ids = vapply(event_ids, collapse_event_values, character(1)),
      event_types = vapply(event_types, collapse_event_values, character(1)), event_severity,
      operator, reagent_lot, liquid_handler, compound_lot
    )

  observable_metadata <- norm_tbl %>%
    dplyr::transmute(
      experiment_id, experiment_index, plate_id, plate_index, well_id, culture_name, culture_passage, start_date,
      instrument, sop, assay_type, operator, reagent_lot, liquid_handler,
      compound_lot, culture_batch_id
    )

  fit_diagnostics <- fit_tbl %>%
    dplyr::left_join(sim$registry %>% dplyr::select(cell_line, compound_id, qualitative_response, evidence_level, provenance_url, caveats, concentration_units), by = c("culture_name" = "cell_line", "rg_drug" = "compound_id"))

  truth_events <- dplyr::bind_rows(lapply(cfg$events, function(event) {
    tibble::tibble(
      event_id = event$event_id %||% event$type,
      type = event$type,
      shape = event$shape,
      severity = event$severity %||% 1,
      start_experiment = event$start_experiment %||% NA_integer_,
      end_experiment = event$end_experiment %||% NA_integer_,
      start_date = event$start_date %||% NA_character_,
      end_date = event$end_date %||% NA_character_,
      start_passage = event$start_passage %||% NA_real_,
      end_passage = event$end_passage %||% NA_real_,
      selectors_json = as.character(jsonlite::toJSON(event$selectors %||% list(), auto_unbox = TRUE, null = "null")),
      parameters_json = as.character(jsonlite::toJSON(event$parameters %||% list(), auto_unbox = TRUE, null = "null")),
      metadata_json = as.character(jsonlite::toJSON(event$metadata %||% list(), auto_unbox = TRUE, null = "null")),
      evaluation_json = as.character(jsonlite::toJSON(event$evaluation %||% list(), auto_unbox = TRUE, null = "null"))
    )
  }))

  qc_diagnostics <- plate_stats

  list(
    exact_export = export_df,
    lowercase_export = coral_postprocess_rows(export_df),
    truth_wells = truth_wells,
    truth_events = truth_events,
    observable_metadata = observable_metadata,
    fit_diagnostics = fit_diagnostics,
    qc_diagnostics = qc_diagnostics,
    registry = sim$registry
  )
}

uppercase_contract_export <- function(df) {
  out <- df
  names(out) <- toupper(names(out))
  out <- out[, coral_export_columns(lowercase = FALSE), drop = FALSE]
  tibble::as_tibble(out)
}

simulator_manifest <- function(cfg, outputs) {
  list(
    simulator = list(
      version = "0.1.0",
      git_commit = tryCatch({
        sha <- suppressWarnings(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
        if (length(sha) == 1 && nzchar(sha)) sha else NA_character_
      }, error = function(e) NA_character_),
      rng_kind = RNGkind(),
      seed = cfg$simulation$seed,
      generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE)
    ),
    config = cfg,
    output_summary = list(
      rows = nrow(outputs$exact_export),
      experiments = length(unique(outputs$exact_export$experiment_id)),
      plates = length(unique(outputs$exact_export$plate_id)),
      cell_lines = sort(unique(outputs$exact_export$culture_name))
    ),
    parameter_sources = list(
      reference_registry = "Synthetic built-in registry with explicit assumed evidence level.",
      scientific_conventions = "Observed-plate normalization; Z-prime thresholds 0.7/0.5, CV thresholds 10/15, abs(SSMD) thresholds 3/2."
    ),
    session_info = utils::capture.output(utils::sessionInfo())
  )
}

write_simulator_outputs <- function(outputs, cfg, output_dir) {
  fs::dir_create(output_dir)
  prefix <- cfg$output$prefix
  exact_export <- uppercase_contract_export(outputs$exact_export)
  lowercase_export <- coral_postprocess_rows(exact_export)

  if ("csv" %in% tolower(cfg$output$formats)) {
    readr::write_csv(exact_export, file.path(output_dir, paste0(prefix, "_exact.csv")))
    readr::write_csv(outputs$truth_wells, file.path(output_dir, paste0(prefix, "_truth_wells.csv")))
    readr::write_csv(outputs$truth_events, file.path(output_dir, paste0(prefix, "_truth_events.csv")))
    readr::write_csv(outputs$observable_metadata, file.path(output_dir, paste0(prefix, "_observable_metadata.csv")))
    readr::write_csv(outputs$fit_diagnostics, file.path(output_dir, paste0(prefix, "_fit_diagnostics.csv")))
    readr::write_csv(outputs$qc_diagnostics, file.path(output_dir, paste0(prefix, "_qc_diagnostics.csv")))
    readr::write_csv(outputs$registry, file.path(output_dir, paste0(prefix, "_reference_registry.csv")))
  }

  if ("rds" %in% tolower(cfg$output$formats)) {
    saveRDS(exact_export, file.path(output_dir, paste0(prefix, "_exact.rds")))
    saveRDS(outputs$truth_wells, file.path(output_dir, paste0(prefix, "_truth_wells.rds")))
    saveRDS(outputs$truth_events, file.path(output_dir, paste0(prefix, "_truth_events.rds")))
    saveRDS(outputs$observable_metadata, file.path(output_dir, paste0(prefix, "_observable_metadata.rds")))
    saveRDS(outputs$fit_diagnostics, file.path(output_dir, paste0(prefix, "_fit_diagnostics.rds")))
    saveRDS(outputs$qc_diagnostics, file.path(output_dir, paste0(prefix, "_qc_diagnostics.rds")))
  }

  if (isTRUE(cfg$output$include_lowercase_adapter)) {
    saveRDS(lowercase_export, file.path(output_dir, paste0(prefix, "_lowercase_adapter.rds")))
  }

  jsonlite::write_json(simulator_manifest(cfg, outputs), file.path(output_dir, paste0(prefix, "_manifest.json")), auto_unbox = TRUE, pretty = TRUE, null = "null")

  invisible(list(output_dir = output_dir, prefix = prefix))
}

benchmark_outputs <- function(output_dir, prefix = "synthetic_coral") {
  qc_path <- file.path(output_dir, paste0(prefix, "_qc_diagnostics.csv"))
  truth_path <- file.path(output_dir, paste0(prefix, "_truth_wells.csv"))
  events_path <- file.path(output_dir, paste0(prefix, "_truth_events.csv"))

  qc <- readr::read_csv(qc_path, show_col_types = FALSE)
  truth <- readr::read_csv(truth_path, show_col_types = FALSE)
  events <- readr::read_csv(events_path, show_col_types = FALSE)

  plate_truth <- truth %>%
    dplyr::group_by(experiment_id, experiment_index, plate_id, start_date) %>%
    dplyr::summarise(has_event = any(event_ids != "", na.rm = TRUE), .groups = "drop")

  plate_eval <- qc %>%
    dplyr::left_join(plate_truth, by = c("experiment_id", "experiment_index", "plate_id", "start_date")) %>%
    dplyr::mutate(flagged = plate_flag != "Green", has_event = dplyr::coalesce(has_event, FALSE))

  null_plate_eval <- plate_eval[!plate_eval$has_event, , drop = FALSE]
  event_plate_eval <- plate_eval[plate_eval$has_event, , drop = FALSE]
  false_alert_rate <- if (nrow(null_plate_eval) == 0) NA_real_ else mean(null_plate_eval$flagged)
  sensitivity <- if (nrow(event_plate_eval) == 0) NA_real_ else mean(event_plate_eval$flagged)

  event_delay <- events %>%
    dplyr::mutate(start_experiment = as.integer(start_experiment)) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      first_flagged_experiment = {
        plate_eval %>%
          dplyr::filter(flagged) %>%
          dplyr::pull(experiment_index) %>%
          suppressWarnings(as.integer(.)) %>%
          { .[. >= start_experiment][1] %||% NA_integer_ }
      },
      detection_delay_experiments = ifelse(is.na(first_flagged_experiment), NA_integer_, first_flagged_experiment - start_experiment)
    ) %>%
    dplyr::ungroup()

  summary <- list(
    false_alert_rate = false_alert_rate,
    sensitivity = sensitivity,
    flagged_plates = sum(plate_eval$flagged, na.rm = TRUE),
    total_plates = nrow(plate_eval),
    median_detection_delay_experiments = stats::median(event_delay$detection_delay_experiments, na.rm = TRUE)
  )

  jsonlite::write_json(summary, file.path(output_dir, paste0(prefix, "_benchmark_summary.json")), auto_unbox = TRUE, pretty = TRUE, null = "null")
  readr::write_csv(event_delay, file.path(output_dir, paste0(prefix, "_benchmark_events.csv")))
  summary
}

generate_simulation <- function(cfg, output_dir = NULL, dry_run = FALSE) {
  validate_simulator_config(cfg)
  sim <- simulate_campaign(cfg)
  outputs <- summarize_simulated_wells(sim, cfg)
  result <- list(config = cfg, outputs = outputs)
  if (!isTRUE(dry_run) && !is.null(output_dir)) {
    result$written <- write_simulator_outputs(outputs, cfg, output_dir)
  }
  result
}

list_preset_table <- function() {
  presets <- simulator_presets()
  tibble::tibble(
    preset = names(presets),
    study_name = vapply(presets, function(x) x$study_name %||% NA_character_, character(1)),
    cell_lines = vapply(presets, function(x) paste(x$simulation$cell_lines, collapse = ","), character(1)),
    events = vapply(presets, function(x) paste(vapply(x$events %||% list(), function(ev) ev$type, character(1)), collapse = ","), character(1))
  )
}

write_example_config <- function(path) {
  example_cfg <- simulator_presets()[["invisible-gradual-drift"]]
  yaml::write_yaml(example_cfg, path)
  invisible(path)
}
