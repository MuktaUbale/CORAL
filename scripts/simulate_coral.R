#!/usr/bin/env Rscript
# Resolve sibling scripts relative to this file, so the CLI runs from any clone
# and any working directory.
coral_script_dir <- local({
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  dir <- if (length(file_arg) > 0) {
    dirname(sub("^--file=", "", file_arg[[1]]))
  } else {
    file.path(Sys.getenv("CORAL_ROOT", "."), "scripts")
  }
  normalizePath(dir, mustWork = TRUE)
})
coral_root <- dirname(coral_script_dir)

# Use the project's pinned renv library when it has been restored.
# `Rscript --vanilla` skips .Rprofile, so renv would otherwise stay inactive.
if (!nzchar(Sys.getenv("RENV_PROJECT")) &&
    dir.exists(file.path(coral_root, "renv", "library"))) {
  Sys.setenv(RENV_PROJECT = coral_root)
  source(file.path(coral_root, "renv", "activate.R"))
}

# Fail early, with an actionable message, if a required package is missing.
local({
  required <- c("dplyr", "fs", "jsonlite", "readr", "tibble", "yaml")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message(
      "The CORAL simulator needs these R packages, which are not installed: ",
      paste(missing, collapse = ", "), "\n",
      "Install them with:\n  install.packages(c(",
      paste0('"', missing, '"', collapse = ", "), "))\n",
      "or restore the pinned environment with renv::restore() from the repository root."
    )
    quit(save = "no", status = 1)
  }
})

source(file.path(coral_script_dir, "coral_schema.R"))
source(file.path(coral_script_dir, "coral_simulator.R"))

args <- commandArgs(trailingOnly = TRUE)
parsed <- parse_cli_args(args)
command <- parsed$command
options <- parsed$options

if (isTRUE(options$help) || identical(command, "help")) {
  print_cli_help()
  quit(save = "no", status = 0)
}

config_path <- options$config %||% NULL
cfg <- NULL

if (command %in% c("validate", "generate")) {
  cfg <- resolve_config(config_path, options)
}

if (command == "list-presets") {
  print(list_preset_table())
  quit(save = "no", status = 0)
}

if (command == "init-example-config") {
  output <- options$output %||% file.path(getwd(), "coral_simulator_example.yml")
  write_example_config(output)
  cat(normalizePath(output, winslash = "/", mustWork = FALSE), "\n")
  quit(save = "no", status = 0)
}

if (command == "validate") {
  validate_simulator_config(cfg)
  cat("Config valid\n")
  if (isTRUE(options$`dry-run`)) {
    sim <- generate_simulation(cfg, dry_run = TRUE)
    cat("Dry run rows:", nrow(sim$outputs$exact_export), "\n")
  }
  quit(save = "no", status = 0)
}

if (command == "generate") {
  out_dir <- options$`output-dir` %||% cfg$output_dir %||% file.path(getwd(), "synthetic_coral_output")
  result <- generate_simulation(cfg, output_dir = out_dir, dry_run = isTRUE(options$`dry-run`))
  cat("Generated rows:", nrow(result$outputs$exact_export), "\n")
  cat("Output dir:", normalizePath(out_dir, winslash = "/", mustWork = FALSE), "\n")
  quit(save = "no", status = 0)
}

if (command == "benchmark") {
  out_dir <- options$`output-dir` %||% file.path(getwd(), "synthetic_coral_output")
  prefix <- options$prefix %||% "synthetic_coral"
  summary <- benchmark_outputs(out_dir, prefix = prefix)
  print(summary)
  quit(save = "no", status = 0)
}

stop("Unknown command: ", command)
