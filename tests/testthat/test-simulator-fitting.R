test_that('4PL fitting recovers identifiable curves and is honest about flat or partial curves', {
  conc <- rep(c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30), each = 3)
  truth <- predict_4pl(conc, hill = 1.4, lower = 8, upper = 100, ec50 = 0.8)
  df <- tibble(rg_concentration = conc, norm_result = truth + rnorm(length(truth), sd = 1.5))
  fit <- fit_4pl_model(df)
  expect_false(fit$fit_failed)
  expect_equal(fit$rel50, 0.8, tolerance = 0.4)
  expect_gt(fit$hill, 0)

  flat_df <- tibble(rg_concentration = conc, norm_result = rep(95, length(conc)))
  flat_fit <- fit_4pl_model(flat_df)
  expect_true(flat_fit$fit_failed)
  expect_true(is.na(flat_fit$rel50))

  partial_truth <- predict_4pl(conc, hill = 1.2, lower = 60, upper = 92, ec50 = 1.2)
  partial_df <- tibble(rg_concentration = conc, norm_result = partial_truth)
  partial_fit <- fit_4pl_model(partial_df)
  expect_false(partial_fit$fit_failed)
  expect_true(is.na(partial_fit$abs50))
  expect_true(is.finite(partial_fit$rel50))
})

test_that('compound degradation lowers delivered concentration and shifts apparent potency', {
  cfg <- small_config()
  cfg$simulation$seed <- 21L
  cfg$simulation$experiments_per_cell_line <- 4L
  cfg$events <- list(list(
    event_id = 'compound-deg',
    type = 'compound_degradation',
    shape = 'step',
    severity = 1,
    start_experiment = 3,
    selectors = list(cell_line = 'PC3', compound = 'SYN-STRONG'),
    parameters = list(active_fraction_loss = 0.6)
  ))

  out <- generate_simulation(cfg, dry_run = TRUE)$outputs
  truth <- out$truth_wells %>% filter(rg_drug == 'SYN-STRONG', control_class == 'treatment')
  fits <- out$fit_diagnostics %>% filter(rg_drug == 'SYN-STRONG') %>% arrange(experiment_index)

  early_ratio <- with(truth %>% filter(experiment_index == 1), mean(effective_concentration / nominal_concentration))
  late_ratio <- with(truth %>% filter(experiment_index == 4), mean(effective_concentration / nominal_concentration))
  expect_gt(early_ratio, late_ratio)
  expect_gt(fits$rel50[4], fits$rel50[1])
})
