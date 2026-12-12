test_that('simulator emits exact schema, parsable wells, and loader-compatible lowercase adapter', {
  cfg <- small_config()
  out_dir <- file.path(tempdir(), 'coral-schema')
  unlink(out_dir, recursive = TRUE)

  result <- generate_simulation(cfg, output_dir = out_dir)
  exact <- read_csv(file.path(out_dir, 'test_sim_exact.csv'), show_col_types = FALSE)
  lower <- readRDS(file.path(out_dir, 'test_sim_lowercase_adapter.rds'))

  expect_identical(names(exact), coral_export_columns(FALSE))
  expect_identical(names(lower), coral_export_columns(TRUE))
  expect_equal(nrow(exact), cfg$simulation$experiments_per_cell_line * cfg$simulation$plates_per_experiment * cfg$layout$rows * cfg$layout$cols)
  expect_equal(anyDuplicated(lower[, c('plate_id', 'well_id')]), 0)
  expect_true(all(grepl('(^|_)[A-H][0-9]{2}($|_)', exact$WELL_ID)))
  expect_true(inherits(lower$start_date, 'Date'))

  withr::local_envvar(c(CORAL_DATA_SOURCE = 'file', CORAL_DATA_PATH = file.path(out_dir, 'test_sim_lowercase_adapter.rds')))
  experiment_rows <- fetch_experiment_data(lower$experiment_id[[1]])
  cell_rows <- fetch_cell_line_data('PC3')

  expect_gt(nrow(experiment_rows), 0)
  expect_gt(nrow(cell_rows), 0)
  expect_true(all(names(experiment_rows) == coral_export_columns(TRUE)))
  expect_setequal(fetch_drug_list(cell_rows), unique(na.omit(cell_rows$drug_name)))

  prepared <- prepare_qc_data(experiment_rows, cell_rows)
  regrouped <- regroup_qc_metrics(prepared, 'experiment_id')
  expect_equal(nrow(regrouped$qc_df), nrow(experiment_rows))
  expect_true(all(c('qc_df', 'drc_df', 'ssmd_df') %in% names(regrouped)))

  qc <- result$outputs$qc_diagnostics
  recomputed <- lower %>%
    filter(plate_id == qc$plate_id[[1]])
  plate_vehicle <- recomputed$result[which(recomputed$meta == '100% Control')]
  plate_kill <- recomputed$result[which(recomputed$meta == '0% Control')]
  z_prime <- 1 - (3 * (sd(plate_vehicle) + sd(plate_kill)) / abs(mean(plate_vehicle) - mean(plate_kill)))
  expect_equal(qc$z_prime[[1]], z_prime, tolerance = 1e-8)
})
