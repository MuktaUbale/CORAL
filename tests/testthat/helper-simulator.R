library(testthat)
library(dplyr)
library(readr)
library(withr)
library(tidyr)
library(purrr)
library(changepoint)
library(qcc)
library(zoo)

source(test_path('..', '..', 'scripts', 'coral_schema.R'))
source(test_path('..', '..', 'scripts', 'coral_simulator.R'))
source(test_path('..', '..', 'scripts', 'helper_functions.R'))
source(test_path('..', '..', 'scripts', 'qc_pipeline.R'))
source(test_path('..', '..', 'scripts', 'spc_diagnosis.R'))
source(test_path('..', '..', 'dashboard', 'db_connect.R'))

assign('VALID_GROUPINGS', c('experiment_id', 'start_date', 'culture_passage'), envir = .GlobalEnv)

small_config <- function() {
  cfg <- resolve_config(test_path('..', '..', 'examples', 'simulator', 'example_config.yml'), list())
  cfg$simulation$experiments_per_cell_line <- 3L
  cfg$simulation$plates_per_experiment <- 1L
  cfg$output$prefix <- 'test_sim'
  cfg
}
