test_that('config overrides, invalid layouts, invalid selectors, and batch resets are handled', {
  cfg <- resolve_config(test_path('..', '..', 'examples', 'simulator', 'example_config.yml'), list(seed = 7L, `experiments-per-cell-line` = 2L))
  expect_equal(cfg$simulation$seed, 7L)
  expect_equal(cfg$simulation$experiments_per_cell_line, 2L)

  bad_layout <- small_config()
  bad_layout$layout$technical_replicates <- 10L
  expect_error(validate_simulator_config(bad_layout), 'Layout capacity exceeded')

  bad_event <- small_config()
  bad_event$events <- list(list(type = 'dispensing_problem', shape = 'step', selectors = list(not_a_selector = 'x')))
  expect_error(validate_simulator_config(bad_event), 'Unsupported selector field')

  thaw_cfg <- small_config()
  thaw_cfg$simulation$experiments_per_cell_line <- 4L
  thaw_cfg$simulation$thaw_every_experiments <- 2L
  thaw_cfg$simulation$seed <- 5L
  thaw_result <- generate_simulation(thaw_cfg, dry_run = TRUE)
  truth <- thaw_result$outputs$truth_wells %>% distinct(experiment_index, culture_batch_id, culture_passage)
  expect_equal(length(unique(truth$culture_batch_id)), 2)
  expect_equal(truth$culture_passage[truth$experiment_index == 1][1], thaw_cfg$simulation$starting_passage)
  expect_equal(truth$culture_passage[truth$experiment_index == 3][1], thaw_cfg$simulation$starting_passage)

  fallback <- selected_registry('UNKNOWN_LINE', 'ctg_viability')
  expect_true(all(fallback$cell_line == 'UNKNOWN_LINE'))
  expect_true(all(fallback$evidence_level == 'assumed'))
})

test_that('reader pure gain scaling preserves QC metrics and targeted events spare unaffected controls', {
  base_cfg <- small_config()
  base_cfg$simulation$seed <- 11L
  base_cfg$events <- list()

  gain_cfg <- small_config()
  gain_cfg$simulation$seed <- 11L
  gain_cfg$events <- list(list(
    event_id = 'gain-only',
    type = 'reader_degradation',
    shape = 'step',
    severity = 1,
    start_experiment = 1,
    selectors = list(cell_line = 'PC3'),
    parameters = list(gain_shift = 0.75),
    metadata = list(instrument = 'Synthetic Reader Gain')
  ))

  base_out <- generate_simulation(base_cfg, dry_run = TRUE)
  gain_out <- generate_simulation(gain_cfg, dry_run = TRUE)

  expect_equal(base_out$outputs$qc_diagnostics$avg_cv, gain_out$outputs$qc_diagnostics$avg_cv, tolerance = 1e-10)
  expect_equal(base_out$outputs$qc_diagnostics$z_prime, gain_out$outputs$qc_diagnostics$z_prime, tolerance = 1e-10)
  expect_equal(base_out$outputs$qc_diagnostics$ssmd, gain_out$outputs$qc_diagnostics$ssmd, tolerance = 1e-10)

  targeted_cfg <- small_config()
  targeted_cfg$simulation$seed <- 12L
  targeted_cfg$events <- list(list(
    event_id = 'vehicle-only',
    type = 'culture_viability_loss',
    shape = 'step',
    severity = 1,
    start_experiment = 1,
    selectors = list(cell_line = 'PC3', control_class = 'vehicle'),
    parameters = list(viable_fraction_loss = 0.4)
  ))
  targeted <- generate_simulation(targeted_cfg, dry_run = TRUE)$outputs$truth_wells
  baseline <- generate_simulation(base_cfg, dry_run = TRUE)$outputs$truth_wells

  compare_truth <- baseline %>%
    select(well_id, meta, base_true = true_norm_result) %>%
    left_join(targeted %>% select(well_id, event_ids, target_true = true_norm_result), by = 'well_id')

  kill_idx <- which(compare_truth$meta == '0% Control')
  vehicle_idx <- which(compare_truth$meta == '100% Control')
  expect_true(all(compare_truth$event_ids[kill_idx] == ''))
  expect_true(any(compare_truth$event_ids[vehicle_idx] != ''))
  expect_equal(compare_truth$base_true[kill_idx], compare_truth$target_true[kill_idx])
})
