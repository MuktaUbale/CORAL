## Tests for scripts/spc_diagnosis.R -- build_series/assess_maturity/
## detect_series/quantify_series/score_confidence, plus the metadata-event
## helper. Helper-simulator.R sources coral_schema.R, coral_simulator.R,
## helper_functions.R, qc_pipeline.R, spc_diagnosis.R, and db_connect.R.

make_cell_line <- function(n_exp, level_from = NULL, level_to = NULL, level_size = 0,
                            spread_from = NULL, spread_mult = 1,
                            ramp_from = NULL, ramp_slope = 0,
                            instr_change_at = NULL, passage_reset_at = NULL,
                            base_cv = 8, noise_sd = 1.0, seed = 1) {
  set.seed(seed)
  rows <- list()
  passage <- 10
  for (e in seq_len(n_exp)) {
    if (!is.null(passage_reset_at) && e == passage_reset_at) passage <- 9 else passage <- passage + 1
    instr <- if (!is.null(instr_change_at) && e >= instr_change_at) "Reader B" else "Reader A"

    center <- base_cv
    if (!is.null(level_from) && e >= level_from && (is.null(level_to) || e <= level_to)) center <- center + level_size
    if (!is.null(ramp_from) && e >= ramp_from) center <- center + ramp_slope * (e - ramp_from)

    this_noise_sd <- noise_sd
    if (!is.null(spread_from) && e >= spread_from) this_noise_sd <- noise_sd * spread_mult

    n_rep <- 6
    cvs <- pmax(center + rnorm(n_rep, 0, this_noise_sd), 0.5)
    for (r in seq_len(n_rep)) {
      rows[[length(rows) + 1]] <- tibble::tibble(
        experiment_id = e, plate_id = e * 10, replicate_group = r,
        start_date = as.Date("2024-01-01") + e * 7,
        culture_passage = passage, instrument = instr, sop = "v1",
        container = "plate96", experiment_type = "screen", assay_type = "CTG",
        cv = cvs[r], avg_cv = mean(cvs), z_prime = 0.75 + rnorm(1, 0, 0.03),
        max_value = 1000, min_value = 100,
        result = NA_real_, meta = NA_character_
      )
    }
  }
  dplyr::bind_rows(rows)
}

test_that("metric_transform maps known metrics and errors on unknown ones", {
  expect_identical(metric_transform("cv")$forward(exp(1)), 1)
  expect_identical(metric_transform("z_prime")$forward(0.6), 0.6)
  expect_identical(metric_transform("max_value")$forward(5), 5)
  expect_error(metric_transform("not_a_real_metric"))
})

test_that("build_series aggregates to one row per run, in transformed units", {
  df <- make_cell_line(24, seed = 1)
  series <- build_series(df, "cv")
  expect_equal(nrow(series$runs), 24)
  expect_true(all(c("value", "raw_value", "run_index", "n_reps") %in% names(series$runs)))
  expect_equal(series$runs$raw_value[1], exp(series$runs$value[1]), tolerance = 1e-9)
})

test_that("assess_maturity tiers by run count", {
  expect_equal(assess_maturity(build_series(make_cell_line(6, seed = 1), "cv"))$tier, "descriptive")
  expect_equal(assess_maturity(build_series(make_cell_line(15, seed = 1), "cv"))$tier, "provisional")
  expect_equal(assess_maturity(build_series(make_cell_line(25, seed = 1), "cv"))$tier, "established")
})

test_that("a young series (below the provisional floor) gets one descriptive region and no changepoints", {
  df <- make_cell_line(8, level_from = 5, level_size = 3, seed = 1)
  det <- detect_series(build_series(df, "cv"))
  expect_equal(nrow(det$regions), 1)
  expect_equal(det$regions$type, "stable")
  expect_equal(nrow(det$changepoints), 0)
})

test_that("a pure level shift is caught as a step, with a confirmed effect and high confidence", {
  df <- make_cell_line(24, level_from = 12, level_size = 3, seed = 1)
  series <- build_series(df, "cv")
  det <- detect_series(series)
  expect_true("step" %in% det$regions$type)
  expect_equal(nrow(det$changepoints), 1)
  expect_true(abs(det$changepoints$idx[1] - 11) <= 2)  # run 12 is index 11 after the shift (1-indexed before it)

  eff <- quantify_series(series, det)
  expect_equal(nrow(eff), 1)
  expect_gt(eff$g[1], 0)          # cv went up
  expect_gt(eff$delta_native[1], 0)

  conf <- score_confidence(eff)
  expect_gte(conf$points, 3)
})

test_that("a pure spread-only change (same mean, large noise increase) is caught by the variance check", {
  df <- make_cell_line(24, spread_from = 10, spread_mult = 4, noise_sd = 1, seed = 1)
  det <- detect_series(build_series(df, "cv"))
  expect_false(is.null(det$variance_change))
  expect_gt(det$variance_change$ratio, 1)
})

test_that("a flat, unchanging series yields zero changepoints and one stable region", {
  df <- make_cell_line(24, seed = 1)
  det <- detect_series(build_series(df, "cv"))
  expect_equal(nrow(det$changepoints), 0)
  expect_equal(nrow(det$regions), 1)
  expect_equal(det$regions$type, "stable")
  expect_null(det$variance_change)
})

test_that("a single-run blip that reverts is typed 'outlier', not forced into the min segment length", {
  df <- make_cell_line(24, level_from = 12, level_to = 12, level_size = 5, noise_sd = 0.6, seed = 2)
  det <- detect_series(build_series(df, "cv"))
  expect_true("outlier" %in% det$regions$type)
  outlier <- dplyr::filter(det$regions, type == "outlier")
  expect_equal(outlier$n_runs, 1)
  expect_equal(outlier$start_run, "12")
})

test_that("a 2-3 run blip that reverts is typed 'excursion'", {
  df <- make_cell_line(24, level_from = 12, level_to = 13, level_size = 5, noise_sd = 0.6, seed = 1)
  det <- detect_series(build_series(df, "cv"))
  expect_true("excursion" %in% det$regions$type)
  exc <- dplyr::filter(det$regions, type == "excursion")
  expect_equal(exc$n_runs, 2)
})

test_that("a perfectly constant series is trivially stable, not an error", {
  df <- make_cell_line(24, noise_sd = 0, seed = 1)
  det <- detect_series(build_series(df, "cv"))
  expect_equal(nrow(det$regions), 1)
  expect_equal(det$regions$type, "stable")
  expect_equal(det$status, "ok")
})

test_that("a run with an exact-0 CV/avg_cv doesn't produce -Inf after the log transform and crash detection", {
  # a raw value of exactly 0 passes extract_metric_wells()'s is.finite()
  # filter (0 is finite) but becomes -Inf after the ln transform, which
  # previously slipped into sd()/median() and produced `if (NA)`.
  df <- make_cell_line(24, seed = 1)
  df$cv[df$experiment_id == 10] <- 0
  df$avg_cv[df$experiment_id == 10] <- 0

  series_cv <- build_series(df, "cv")
  expect_true(all(is.finite(series_cv$runs$value)))
  expect_error(detect_series(series_cv), NA)  # NA here means "expect no error"

  series_avgcv <- build_series(df, "avg_cv")
  expect_true(all(is.finite(series_avgcv$runs$value)))
  expect_equal(nrow(series_avgcv$runs), 23)  # the degenerate run is dropped, not kept as -Inf
  expect_error(detect_series(series_avgcv), NA)
})

test_that("a young series is flagged insufficient_data, not guessed at", {
  df <- make_cell_line(6, seed = 1)
  det <- detect_series(build_series(df, "cv"))
  expect_equal(det$status, "insufficient_data")
})

test_that("a weak, BIC-inconclusive level nudge is reported as no reliable change, not a false step", {
  # a tiny nudge (well under the BIC_GAP_MIN=6 strong-evidence bar) should
  # fall back to "stable" rather than being reported as a confirmed step
  df <- make_cell_line(24, level_from = 12, level_size = 0.15, noise_sd = 1.2, seed = 7)
  det <- detect_series(build_series(df, "cv"))
  expect_false("step" %in% det$regions$type)
})

test_that("a ramp reads as either a drift region or a monotonic sequence of step regions", {
  # BIC can legitimately explain a smooth ramp as either one drift region or
  # several small steps (the model comparison is between a 2-parameter line
  # and an unrestricted piecewise-constant fit) -- both are an acceptable
  # "this looks more like a slope than a single jump" read.
  df <- make_cell_line(24, ramp_from = 8, ramp_slope = 0.3, noise_sd = 0.3, seed = 4)
  det <- detect_series(build_series(df, "cv"))
  is_drift <- "drift" %in% det$regions$type
  is_monotonic_steps <- nrow(det$regions) > 1 && all(diff(det$regions$level) > 0)
  expect_true(is_drift || is_monotonic_steps)
})

test_that("quantify_series reports P(meets spec) before/after when a generic spec is mapped", {
  df <- make_cell_line(24, level_from = 12, level_size = 3, seed = 1)
  thresholds <- tibble::tibble(metric_flag = c("cv_red", "cv_beige"), value = c(9, 7))
  series <- build_series(df, "cv", thresholds = thresholds)
  det <- detect_series(series)
  eff <- quantify_series(series, det)
  expect_false(is.na(eff$p_spec_before[1]))
  expect_false(is.na(eff$p_spec_after[1]))
  expect_lt(eff$p_spec_after[1], eff$p_spec_before[1])  # cv went up, so fewer runs meet the <= 9 spec after
})

test_that("detect_metadata_events finds instrument change and passage reset but not a stable series", {
  df <- make_cell_line(20, instr_change_at = 10, passage_reset_at = 15, seed = 5)
  mw <- extract_metric_wells(df, "cv")
  events <- detect_metadata_events(mw)

  expect_true("instrument_change" %in% events$event_type)
  expect_true("passage_reset" %in% events$event_type)
  expect_equal(events$at_exp[events$event_type == "instrument_change"], 10)
  expect_equal(events$at_exp[events$event_type == "passage_reset"], 15)

  df_stable <- make_cell_line(20, seed = 5)
  expect_equal(nrow(detect_metadata_events(extract_metric_wells(df_stable, "cv"))), 0)
})

test_that("build_series on an empty/degenerate frame returns empty results instead of erroring", {
  empty_df <- make_cell_line(1, seed = 1)[0, ]
  series <- build_series(empty_df, "cv")
  expect_equal(nrow(series$runs), 0)

  det <- detect_series(series)
  eff <- quantify_series(series, det)
  expect_equal(nrow(eff), 0)
  expect_equal(score_confidence(eff)$points, 0)
})

test_that("a single-replicate-per-run metric gets a reliability_note; a well-replicated one doesn't", {
  df <- make_cell_line(24, seed = 1)

  series_cv <- build_series(df, "cv")        # ~6 wells/run
  expect_true(is.na(series_cv$reliability_note))

  series_zp <- build_series(df, "z_prime")   # 1 value/run (1 plate)
  expect_false(is.na(series_zp$reliability_note))
  expect_match(series_zp$reliability_note, "replication")
})

test_that("Stage 0/1 integration: a generated invisible-gradual-drift-null bundle runs end-to-end", {
  skip_if_not(exists("simulator_presets"), "simulator not loaded")
  cfg <- resolve_config(NULL, list(preset = "invisible-gradual-drift-null"))
  out <- generate_simulation(cfg, dry_run = TRUE)$outputs
  cl <- out$lowercase_export$culture_name[1]
  cl_rows <- dplyr::filter(out$lowercase_export, culture_name == cl)

  series <- build_series(cl_rows, "avg_cv")
  det <- detect_series(series)
  eff <- quantify_series(series, det)
  # NOTE: false-alarm calibration against the full simulator suite is a known
  # open item, explicitly deferred (see the SPC rewrite plan's Validation
  # section). This test asserts the pipeline runs end-to-end without
  # erroring, not a specific false-alarm rate.
  expect_true(is.data.frame(det$regions))
  expect_true(is.data.frame(eff))
})

test_that("score_confidence's reported points never exceed its evaluated denominator", {
  df <- make_cell_line(24, level_from = 12, level_size = 3, seed = 1)
  series <- build_series(df, "cv")
  det <- detect_series(series)
  eff <- quantify_series(series, det)
  conf <- score_confidence(eff, co_movement_count = 2)
  expect_lte(conf$points, conf$evaluated)
  expect_lte(conf$evaluated, length(CONFIDENCE_CHECKS))
  # every checklist item is TRUE, FALSE, or NA -- never anything else -- and
  # an NA item is never silently counted toward `points`
  expect_true(all(vapply(conf$checklist, function(v) is.na(v) || is.logical(v), logical(1))))
})

test_that("score_confidence caps the label when fewer than 2 runs are affected (a lone outlier)", {
  df <- make_cell_line(24, level_from = 12, level_to = 12, level_size = 5, noise_sd = 0.6, seed = 2)
  series <- build_series(df, "cv")
  det <- detect_series(series)
  eff <- quantify_series(series, det)
  outlier_row <- dplyr::filter(eff, type == "outlier")
  skip_if(nrow(outlier_row) == 0, "outlier wasn't detected under this seed")
  conf <- score_confidence(outlier_row)
  expect_false(identical(conf$label, "High"))
})

test_that("group_incidents merges a multi-metric change into one incident with a consistent run span", {
  df <- make_cell_line(24, level_from = 12, level_size = 3, seed = 1)
  metrics <- c("cv", "z_prime")
  series_list <- stats::setNames(lapply(metrics, function(m) build_series(df, m)), metrics)
  det_list    <- stats::setNames(lapply(series_list, detect_series), metrics)
  eff_list    <- stats::setNames(mapply(quantify_series, series_list, det_list, SIMPLIFY = FALSE), metrics)

  incidents <- group_incidents(det_list, eff_list)
  expect_gt(length(incidents), 0)
  inc <- incidents[[1]]
  expect_true(all(c("incident_id", "start_run", "end_run", "status", "members") %in% names(inc)))

  # the incident's cited run span must actually contain every member
  # region's own run span -- "a run's incident membership agrees between
  # the regions table ... and the incident's cited run span"
  for (mm in inc$members) {
    expect_gte(as.integer(mm$start_run), inc$start_idx)
    expect_lte(as.integer(mm$end_run), inc$end_idx + 1)
  }
})

test_that("an improvement (CV falling, Z' rising) is detected but never raised as an incident", {
  # CV falling is a real, detectable step -- it should still show up in
  # detect_series()'s own regions (Advanced details stays honest about it)
  # -- but it's good news, not something worth an incident/alert.
  df_cv <- make_cell_line(24, level_from = 12, level_size = -3, noise_sd = 1, seed = 1)
  series_cv <- build_series(df_cv, "cv")
  det_cv <- detect_series(series_cv)
  expect_true("step" %in% det_cv$regions$type)
  eff_cv <- quantify_series(series_cv, det_cv)
  expect_lt(eff_cv$delta_native[1], 0)  # cv really did fall

  incidents_cv <- group_incidents(list(cv = det_cv), list(cv = eff_cv))
  expect_equal(length(incidents_cv), 0)
})

test_that("crosses_into_failure keeps a worse-direction trend out of incidents until it actually fails spec", {
  thresholds <- tibble::tibble(metric_flag = c("cv_red", "cv_beige"), value = c(15, 10))

  # Avg CV ramping from ~2.6% to ~3.6% is a real, worse-direction trend, but
  # it never gets anywhere near a 10%/15% spec -- should be visible in
  # detect_series()'s own regions, but never raised as an incident.
  df <- make_cell_line(24, ramp_from = 8, ramp_slope = 0.04, base_cv = 2.6, noise_sd = 0.15, seed = 3)
  series <- build_series(df, "avg_cv", thresholds = thresholds)
  det <- detect_series(series)
  eff <- quantify_series(series, det)
  skip_if(nrow(eff) == 0, "no reliable change detected under this seed")
  expect_true(is_worsening("avg_cv", eff$delta_native[1]))       # confirm it's rising (the bad direction)
  expect_false(crosses_into_failure(eff[1, ]))                   # but never fails the spec
  expect_equal(eff$p_spec_after[1], 1)                           # every affected run still meets spec

  incidents <- group_incidents(list(avg_cv = det), list(avg_cv = eff))
  expect_equal(length(incidents), 0)
})

test_that("crosses_into_failure keeps the region once it actually fails spec", {
  thresholds <- tibble::tibble(metric_flag = c("cv_red", "cv_beige"), value = c(15, 10))
  df <- make_cell_line(24, level_from = 12, level_size = 15, base_cv = 2.6, noise_sd = 0.4, seed = 1)
  series <- build_series(df, "avg_cv", thresholds = thresholds)
  det <- detect_series(series)
  eff <- quantify_series(series, det)
  expect_gt(nrow(eff), 0)
  expect_true(is_worsening("avg_cv", eff$delta_native[1]))
  expect_true(crosses_into_failure(eff[1, ]))
  expect_lt(eff$p_spec_after[1], 1)

  incidents <- group_incidents(list(avg_cv = det), list(avg_cv = eff))
  expect_gt(length(incidents), 0)
})

test_that("is_worsening treats an unmapped metric or missing effect as 'can't tell', not 'fine'", {
  expect_true(is.na(is_worsening("not_a_real_metric", 5)))
  expect_true(is.na(is_worsening("cv", NA_real_)))
  expect_true(is_worsening("cv", 5))
  expect_false(is_worsening("cv", -5))
  expect_true(is_worsening("z_prime", -0.2))
  expect_false(is_worsening("z_prime", 0.2))
})

test_that("incident_headline cites the same before/after values quantify_series computed", {
  df <- make_cell_line(24, level_from = 12, level_size = 3, seed = 1)
  series <- build_series(df, "cv")
  det <- detect_series(series)
  eff <- quantify_series(series, det)
  incidents <- group_incidents(list(cv = det), list(cv = eff))
  expect_gt(length(incidents), 0)

  headline <- incident_headline(incidents[[1]])
  row <- eff[1, ]
  after_level <- det$regions$raw_level[det$regions$type == "step"][1]
  before_level <- after_level - row$delta_native
  expect_true(grepl(sprintf("%.3g", before_level), headline, fixed = TRUE))
  expect_true(grepl(sprintf("%.3g", after_level), headline, fixed = TRUE))
  expect_true(grepl(row$start_run, headline, fixed = TRUE))
})

test_that("an anomaly on the very first run never claims a 'before' value that doesn't exist", {
  # the first run in a series has no preceding data -- a headline like
  # "fell from A to B, then recovered" falsely implies A was a known prior
  # baseline. confirmed_reverted is NA for an edge run, and the headline
  # must use the honest "edge of history" phrasing instead.
  df <- make_cell_line(24, seed = 1)
  df$z_prime[df$experiment_id == 1] <- 0.05  # first run only, way off from the ~0.75 baseline

  series <- build_series(df, "z_prime")
  det <- detect_series(series)
  first_region <- det$regions[det$regions$start_idx == 1, ]
  expect_true(first_region$type %in% c("outlier", "excursion"))

  eff <- quantify_series(series, det)
  incidents <- group_incidents(list(z_prime = det), list(z_prime = eff))
  expect_gt(length(incidents), 0)
  mm <- incidents[[1]]$members[[1]]
  expect_true(is.na(mm$confirmed_reverted))

  headline <- incident_headline(incidents[[1]])
  expect_false(grepl("then recovered", headline, fixed = TRUE))
  expect_true(grepl("edge of this assay's run history", headline, fixed = TRUE))
  expect_true(grepl("0.05", headline, fixed = TRUE))
})

test_that("match_signature always returns a plain-language fallback instead of claiming unimplemented attribution", {
  fake_incident <- list(status = "resolved", members = list())
  sig <- match_signature(fake_incident)
  expect_true(all(c("consistent_with", "worth_checking") %in% names(sig)))
  expect_false(grepl("not implemented|not yet|TODO", sig$consistent_with, ignore.case = TRUE))
})

test_that("no sustained region's first/last run is closer to a neighbor's level than its own (trim invariant)", {
  df <- make_cell_line(24, level_from = 12, level_size = 3, seed = 1)
  series <- build_series(df, "cv")
  det <- detect_series(series)
  regions <- det$regions
  runs <- series$runs

  for (i in seq_len(nrow(regions))) {
    if (!(regions$type[i] %in% c("step", "drift")) || regions$n_runs[i] <= 1) next
    idxs <- regions$start_idx[i]:regions$end_idx[i]

    if (i > 1) {
      first_val <- runs$value[idxs[1]]
      own_rest_level <- stats::median(runs$value[idxs[-1]])
      expect_lte(abs(first_val - own_rest_level), abs(first_val - regions$level[i - 1]))
    }
    if (i < nrow(regions)) {
      last_val <- runs$value[idxs[length(idxs)]]
      own_rest_level <- stats::median(runs$value[idxs[-length(idxs)]])
      expect_lte(abs(last_val - own_rest_level), abs(last_val - regions$level[i + 1]))
    }
  }
})
