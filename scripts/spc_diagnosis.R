#' ============================================================== #
#' Series diagnosis pipeline: ingest -> metric prep -> detect -> quantify.
#'
#' Four stages, each a typed object so the UI never recomputes statistics:
#'   build_series()     per-run series for one metric, in transformed units,
#'                       with the generic spec bounds attached.
#'   assess_maturity()  n-runs-based tier (descriptive/provisional/established)
#'                       that gates whether limits/alerts are shown at all.
#'   detect_series()     compares a constant, a step (PELT), and a ramp
#'                       (Theil-Sen) model by BIC, keeps only changepoints
#'                       that clear a minimum segment length, a practical-
#'                       effect floor, a block-bootstrap stability check, and
#'                       agreement with an independent EWMA detector. A
#'                       separate pass flags a variance change on
#'                       log|residual|. No p-values are reported -- only
#'                       plain-language segment descriptions and the
#'                       confidence checklist (score_confidence()).
#'   quantify_series()   per changepoint: native-unit delta, Hedges g with a
#'                       CI, a variance ratio with a CI, and P(meets spec)
#'                       before/after.
#'
#' Grouping, attribution, and the mixed-model/fishbone work (M4/M5 of the
#' full design) are out of scope here -- this module only reports a single
#' series' own evidence. detect_metadata_events() below still surfaces
#' metadata-derived events for the run-chart's event icons, but nothing in
#' this file tests them against a metric's own changepoints.
#' ============================================================== #

# ---- tuning constants (not UI-exposed; starting points, not validated) ----
MIN_SEGMENT_LEN          <- 4      # minimum runs on either side of an accepted changepoint
PRACTICAL_FLOOR_SD       <- 1.0    # minimum |effect| (robust SD / Hedges g) to keep a changepoint
EXCURSION_FLOOR_SD       <- 4.0    # stricter floor for excursion scanning: it tests every window with
                                    # no multiple-comparison correction (unlike BIC-selected step/ramp
                                    # candidates), so it needs a higher per-window bar to avoid false
                                    # positives from scanning dozens of overlapping short windows
BOOT_N                   <- 200    # block-bootstrap resamples for stability + changepoint CI
BOOT_BLOCK_LEN           <- 3      # block length for the moving block bootstrap
BOOT_TOL                 <- 2      # +/- runs within which a bootstrap draw "agrees" with the original
BOOT_STABILITY_THRESHOLD <- 0.8    # fraction of bootstrap draws needed to call a changepoint stable
VARIANCE_RATIO_FLOOR     <- 1.5    # minimum |log ratio| (either direction) to call a variance change
MATURITY_PROVISIONAL_N   <- 10     # n_runs below this: descriptive only, no limits/alerts
MATURITY_ESTABLISHED_N   <- 20     # n_runs at/above this: established
EWMA_LAMBDA               <- 0.2
EWMA_NSIGMAS              <- 3
SIGMA_FLOOR_DEFAULT       <- 1e-6

# ---------------------------------------------------------------- #
# M1: metric prep -- transform, extraction, run-level aggregation
# ---------------------------------------------------------------- #

#' Per-metric transform, per the mapping:
#'   positive/ratio/spread (cv, avg_cv, signal_to_background) -> ln
#'   bounded, can be <=0, or already a raw intensity (z_prime, ssmd,
#'   max_value, min_value)                                    -> none
#' Anything unmapped errors loudly rather than silently guessing.
metric_transform <- function(metric) {
  ln_pair   <- list(forward = function(x) log(x),  inverse = function(x) exp(x))
  none_pair <- list(forward = function(x) x,        inverse = function(x) x)

  switch(metric,
    "cv"                   = ln_pair,
    "avg_cv"                = ln_pair,
    "signal_to_background" = ln_pair,
    "z_prime"               = none_pair,
    "ssmd"                  = none_pair,
    "max_value"             = none_pair,
    "min_value"             = none_pair,
    stop("metric_transform: no transform mapped for metric '", metric,
         "' -- add one to the lookup rather than guessing.")
  )
}

#' Pulls genuine within-run replication for `metric` from the raw per-well
#' frame, one row per (run, unit) where "unit" matches CORAL's actual
#' broadcast granularity for that metric: a replicate group for `cv`, a
#' plate for `avg_cv`/`z_prime`/`max_value`/`min_value`, a computed ratio
#' for `signal_to_background`.
#'
#' @param cell_line_info_df Per-well frame (output of fetch_cell_line_data()).
#' @param metric One of "cv", "avg_cv", "z_prime", "signal_to_background",
#'   "max_value", "min_value".
extract_metric_wells <- function(cell_line_info_df, metric) {
  base <- cell_line_info_df

  per_unit <- switch(metric,
    "cv" = base %>%
      dplyr::filter(!is.na(cv)) %>%
      dplyr::distinct(experiment_id, plate_id, replicate_group, .keep_all = TRUE) %>%
      dplyr::transmute(experiment_id, start_date, culture_passage, instrument, sop,
                        container, experiment_type, assay_type, value = cv),

    "avg_cv" = base %>%
      dplyr::filter(!is.na(avg_cv)) %>%
      dplyr::distinct(experiment_id, plate_id, .keep_all = TRUE) %>%
      dplyr::transmute(experiment_id, start_date, culture_passage, instrument, sop,
                        container, experiment_type, assay_type, value = avg_cv),

    "z_prime" = base %>%
      dplyr::filter(!is.na(z_prime)) %>%
      dplyr::distinct(experiment_id, plate_id, .keep_all = TRUE) %>%
      dplyr::transmute(experiment_id, start_date, culture_passage, instrument, sop,
                        container, experiment_type, assay_type, value = z_prime),

    "max_value" = base %>%
      dplyr::filter(!is.na(max_value)) %>%
      dplyr::distinct(experiment_id, plate_id, .keep_all = TRUE) %>%
      dplyr::transmute(experiment_id, start_date, culture_passage, instrument, sop,
                        container, experiment_type, assay_type, value = max_value),

    "min_value" = base %>%
      dplyr::filter(!is.na(min_value)) %>%
      dplyr::distinct(experiment_id, plate_id, .keep_all = TRUE) %>%
      dplyr::transmute(experiment_id, start_date, culture_passage, instrument, sop,
                        container, experiment_type, assay_type, value = min_value),

    "signal_to_background" = base %>%
      dplyr::group_by(experiment_id, plate_id) %>%
      dplyr::summarise(
        start_date      = dplyr::first(start_date),
        culture_passage = dplyr::first(culture_passage),
        instrument      = dplyr::first(instrument),
        sop             = dplyr::first(sop),
        container       = dplyr::first(container),
        experiment_type = dplyr::first(experiment_type),
        assay_type      = dplyr::first(assay_type),
        mean_pos = mean(result[meta == "0% Control"],   na.rm = TRUE),
        mean_neg = mean(result[meta == "100% Control"], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::transmute(experiment_id, start_date, culture_passage, instrument, sop,
                        container, experiment_type, assay_type,
                        value = mean_pos / mean_neg),

    stop("extract_metric_wells: no extraction rule for metric '", metric, "'.")
  )

  per_unit %>%
    dplyr::filter(is.finite(value)) %>%
    dplyr::arrange(start_date, experiment_id)
}

#' Robust z-score of `x` against a reference sample, MAD-based with a sigma
#' floor so a degenerate (near-zero-spread) reference can't divide by ~0.
robust_z <- function(x, ref, sigma_floor = SIGMA_FLOOR_DEFAULT) {
  m <- stats::median(ref, na.rm = TRUE)
  s <- max(1.4826 * stats::mad(ref, na.rm = TRUE, constant = 1), sigma_floor)
  (x - m) / s
}

#' Pooled robust sigma (MAD-based) of two samples, with a floor. Used as the
#' denominator for every effect size in this file -- always local to the two
#' segments being compared, never a frozen baseline.
pooled_robust_sigma <- function(x, y, sigma_floor = SIGMA_FLOOR_DEFAULT) {
  pooled <- c(x, y)
  pooled <- pooled[is.finite(pooled)]
  if (length(pooled) < 2) return(sigma_floor)
  max(1.4826 * stats::mad(pooled, na.rm = TRUE, constant = 1), sigma_floor)
}

#' A whole-series robust-sigma floor, computed once and used wherever a
#' LOCAL sigma (a handful of context runs) could otherwise come out too
#' small by chance -- a short window can coincidentally look almost flat
#' even when the series as a whole is noisy, which would make every nearby
#' point look like an "excursion" against its own tiny local spread. A
#' fraction of the series' own spread stops that from inflating effect
#' sizes (and excursion counts) on nothing.
series_sigma_floor <- function(values, frac = 0.3) {
  s <- max(1.4826 * stats::mad(values, na.rm = TRUE, constant = 1), SIGMA_FLOOR_DEFAULT)
  max(frac * s, SIGMA_FLOOR_DEFAULT)
}

#' Rolling leave-one-out median over a centered +/-half_window of positions
#' (partial window at the edges). Feeds the residual series used for the
#' variance-change check.
rolling_local_median <- function(x, half_window = 5) {
  n <- length(x)
  vapply(seq_len(n), function(i) {
    lo <- max(1, i - half_window); hi <- min(n, i + half_window)
    nb <- x[setdiff(lo:hi, i)]
    if (length(nb) == 0) x[i] else stats::median(nb)
  }, numeric(1))
}

#' Theil-Sen slope: the median of all pairwise slopes (y_j-y_i)/(x_j-x_i),
#' i<j. A robust alternative to OLS that a single outlying run can't swing,
#' with no extra package dependency.
theil_sen_slope <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 2) return(NA_real_)
  pairs <- utils::combn(n, 2)
  dx <- x[pairs[2, ]] - x[pairs[1, ]]
  dy <- y[pairs[2, ]] - y[pairs[1, ]]
  keep <- dx != 0
  if (!any(keep)) return(NA_real_)
  stats::median(dy[keep] / dx[keep])
}

#' Builds the one-row-per-run series (median of pooled wells, in transformed
#' units) plus run-level metadata, from a metric's well-level frame.
aggregate_to_runs <- function(metric_wells, metric) {
  tr <- metric_transform(metric)
  mw <- metric_wells
  mw$t_value <- tr$forward(mw$value)
  # extract_metric_wells() only filters the RAW value for finiteness; the ln
  # transform (cv/avg_cv/signal_to_background) turns an exact 0 into -Inf,
  # which median()/sd() downstream don't treat as missing -- it can silently
  # become a run's whole value (or corrupt an NA-producing sd() comparison
  # into `if (NA)`). Drop those wells here instead of carrying -Inf/NaN
  # forward.
  mw <- mw[is.finite(mw$t_value), ]

  runs <- mw %>%
    dplyr::group_by(experiment_id, start_date) %>%
    dplyr::summarise(
      value           = stats::median(t_value, na.rm = TRUE),
      n_reps          = dplyr::n(),
      instrument      = dplyr::first(instrument),
      sop             = dplyr::first(sop),
      container       = dplyr::first(container),
      experiment_type = dplyr::first(experiment_type),
      assay_type      = dplyr::first(assay_type),
      culture_passage = dplyr::first(culture_passage),
      .groups = "drop"
    ) %>%
    dplyr::arrange(start_date, experiment_id) %>%
    dplyr::mutate(run_index = dplyr::row_number(), raw_value = tr$inverse(value))

  list(transform = tr, wells = mw, runs = runs)
}

#' Flags metrics with little within-run replication (e.g. z_prime, avg_cv at
#' one plate/run: exactly one value per run). There's no statistical fix for
#' "not enough replication" short of a proper variance-components model;
#' until then this is surfaced as an explicit caveat rather than silently
#' reported with false confidence.
metric_reliability_note <- function(mw, threshold = 2) {
  wells_per_run <- mw %>% dplyr::count(experiment_id) %>% dplyr::pull(n)
  if (length(wells_per_run) == 0) return(NA_character_)
  med <- stats::median(wells_per_run)
  if (med > threshold) return(NA_character_)
  sprintf(
    paste("Low within-run replication (median %s well%s/run).",
          "Effect sizes for this metric rest on very little within-run data --",
          "treat detections as provisional, not confirmed."),
    med, if (med == 1) "" else "s"
  )
}

#' Generic spec bounds for a metric, pulled from the dashboard's existing
#' thresholds() shape (metric_flag/value rows, e.g. "cv_red"/"zprime_red" --
#' see flag_qc_metrics()). Only cv/avg_cv (upper bound) and z_prime (lower
#' bound) have a mapped generic threshold today; everything else gets
#' lo = hi = NA, which callers treat as "no spec line, P(meets spec) = NA".
metric_spec_bounds <- function(metric, thresholds) {
  if (is.null(thresholds) || nrow(thresholds) == 0) return(list(lo = NA_real_, hi = NA_real_))
  th <- tibble::deframe(dplyr::select(thresholds, metric_flag, value))

  switch(metric,
    "cv" = , "avg_cv" = list(lo = NA_real_, hi = th[["cv_red"]] %||% NA_real_),
    "z_prime"          = list(lo = th[["zprime_red"]] %||% NA_real_, hi = NA_real_),
    list(lo = NA_real_, hi = NA_real_)
  )
}

#' M1 entry point: one metric's run-level series for one cell line, with its
#' transform, well-level detail (for box/point plotting), and spec bounds.
build_series <- function(cell_line_info_df, metric, thresholds = NULL) {
  mw_raw <- extract_metric_wells(cell_line_info_df, metric)

  if (nrow(mw_raw) == 0) {
    return(list(metric = metric, transform = metric_transform(metric),
                wells = tibble::tibble(), runs = tibble::tibble(),
                spec = list(lo = NA_real_, hi = NA_real_), reliability_note = NA_character_))
  }

  built <- aggregate_to_runs(mw_raw, metric)
  list(metric = metric, transform = built$transform, wells = built$wells, runs = built$runs,
       spec = metric_spec_bounds(metric, thresholds),
       reliability_note = metric_reliability_note(built$wells))
}

# ---------------------------------------------------------------- #
# Shared run order -- the chart's x-axis categories and the click handler
# that maps a clicked point back to an incident must agree on the same
# ordering, since metrics can have different run counts (e.g.
# signal_to_background needs control wells a given run might lack).
# ---------------------------------------------------------------- #

#' The union of every metric's own runs, ordered by date -- never assume one
#' metric's run list applies to all of them.
shared_run_order <- function(series_list) {
  all_runs <- dplyr::bind_rows(lapply(series_list, function(s) {
    if (is.null(s$runs) || nrow(s$runs) == 0) return(NULL)
    s$runs[, c("experiment_id", "start_date")]
  }))
  if (is.null(all_runs) || nrow(all_runs) == 0) return(character(0))
  all_runs <- dplyr::arrange(dplyr::distinct(all_runs, experiment_id, .keep_all = TRUE), start_date, experiment_id)
  as.character(all_runs$experiment_id)
}

# ---------------------------------------------------------------- #
# Maturity gating
# ---------------------------------------------------------------- #

#' n-runs-based tier: too few runs to show limits/alerts at all
#' ("descriptive"), enough for a first read but not yet a track record
#' ("provisional"), or a real baseline ("established").
assess_maturity <- function(series) {
  n <- nrow(series$runs)
  tier <- if (n < MATURITY_PROVISIONAL_N) "descriptive"
          else if (n < MATURITY_ESTABLISHED_N) "provisional"
          else "established"
  list(tier = tier, n_runs = n)
}

# ---------------------------------------------------------------- #
# M2: detect -- constant vs. step vs. ramp by BIC, plus variance change
# ---------------------------------------------------------------- #

empty_changepoint_tbl <- function() {
  tibble::tibble(idx = integer(), run_id = character(), ci_lo = integer(), ci_hi = integer(),
                 stability = double(), detectors_agree = logical())
}

empty_region_tbl <- function() {
  tibble::tibble(start_idx = integer(), end_idx = integer(), start_run = character(),
                 end_run = character(), n_runs = integer(), type = character(),
                 level = double(), raw_level = double(), slope_native = double(), spread = double())
}

default_detect_cfg <- function() {
  list(min_seg = MIN_SEGMENT_LEN, practical_floor = PRACTICAL_FLOOR_SD,
       n_boot = BOOT_N, boot_tol = BOOT_TOL)
}

fit_constant <- function(x) {
  mu <- mean(x)
  list(fitted = rep(mu, length(x)), rss = sum((x - mu)^2), k = 2)
}

#' PELT changepoint search, reported as one fit over the whole series:
#' per-segment means, total RSS, and k = one parameter per segment mean plus
#' one shared variance -- the same convention fit_constant()/fit_ramp() use,
#' so their BIC values are comparable. Uses cpt.meanvar() rather than
#' cpt.mean() for the search itself: cpt.mean() estimates one variance from
#' the whole series up front, which a genuine level shift inflates, making
#' the search under-sensitive to exactly the kind of change it's looking
#' for; cpt.meanvar() estimates variance per segment, avoiding that
#' contamination. The segment means/RSS used for BIC here are still
#' recomputed directly from the data, not taken from cpt.meanvar()'s own
#' (per-segment-variance) likelihood.
fit_step <- function(x, min_seg) {
  n <- length(x)
  if (n < min_seg * 2) return(NULL)
  fit <- tryCatch(
    changepoint::cpt.meanvar(x, method = "PELT", penalty = "BIC", minseglen = min_seg),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  cps <- changepoint::cpts(fit)
  if (length(cps) == 0) return(NULL)

  bounds <- sort(unique(c(0L, cps, n)))
  means  <- numeric(length(bounds) - 1)
  fitted <- numeric(n)
  for (i in seq_along(means)) {
    idx <- (bounds[i] + 1):bounds[i + 1]
    means[i] <- mean(x[idx])
    fitted[idx] <- means[i]
  }
  list(fitted = fitted, rss = sum((x - fitted)^2), k = length(means) + 1,
       cps = cps, bounds = bounds, means = means)
}

fit_ramp <- function(x, idx) {
  slope <- theil_sen_slope(idx, x)
  if (!is.finite(slope)) return(NULL)
  intercept <- stats::median(x - slope * idx)
  fitted <- intercept + slope * idx
  list(fitted = fitted, rss = sum((x - fitted)^2), k = 3, slope = slope, intercept = intercept)
}

bic_value <- function(rss, n, k) {
  if (rss <= 0) rss <- 1e-9
  n * log(rss / n) + k * log(n)
}

#' Resamples a residual series in contiguous blocks (with replacement) to
#' the same length, preserving local (within-block) autocorrelation -- the
#' standard moving-block bootstrap.
block_bootstrap_series <- function(resid, block_len = BOOT_BLOCK_LEN) {
  n <- length(resid)
  if (n == 0) return(resid)
  n_blocks <- ceiling(n / block_len)
  starts   <- sample.int(max(1, n - block_len + 1), n_blocks, replace = TRUE)
  out <- unlist(lapply(starts, function(s) resid[s:min(n, s + block_len - 1)]))
  out[seq_len(n)]
}

#' Residual block-bootstrap around a fitted mean/variance structure: keep
#' the fitted levels, resample the residuals, refit with `refit_fun`, and
#' check whether a changepoint near `cp` reappears. Returns both the
#' stability fraction and a CI on the changepoint location (10th/90th
#' percentile of the nearest redetected changepoint across resamples) --
#' used for both the confidence rubric and quantify_series()'s CI.
bootstrap_changepoint <- function(values, fitted, cp, cfg, refit_fun) {
  resid <- values - fitted
  draws <- vapply(seq_len(cfg$n_boot), function(b) {
    resampled <- fitted + block_bootstrap_series(resid)
    cps_b <- refit_fun(resampled)
    if (length(cps_b) == 0) return(NA_real_)
    cps_b[which.min(abs(cps_b - cp))]
  }, numeric(1))
  draws <- draws[is.finite(draws)]
  stability <- if (length(draws) == 0) 0 else mean(abs(draws - cp) <= cfg$boot_tol)
  if (length(draws) >= 5) {
    ci <- stats::quantile(draws, c(0.1, 0.9), na.rm = TRUE, names = FALSE)
  } else {
    ci <- c(cp, cp)
  }
  list(stability = stability, ci_lo = floor(ci[1]), ci_hi = ceiling(ci[2]))
}

refit_mean <- function(min_seg) {
  function(s) tryCatch(
    changepoint::cpts(changepoint::cpt.meanvar(s, method = "PELT", penalty = "BIC", minseglen = min_seg)),
    error = function(e) integer(0)
  )
}
#' Fraction of block-bootstrap resamples (around the fitted ramp line) whose
#' re-estimated Theil-Sen slope keeps the same sign -- the ramp analogue of
#' bootstrap_changepoint()'s stability fraction (a ramp has no single
#' location to re-detect, so sign agreement is what "stable" means here).
ramp_sign_stability <- function(x, idx, slope, cfg) {
  fitted <- stats::median(x - slope * idx) + slope * idx
  resid  <- x - fitted
  hits <- vapply(seq_len(cfg$n_boot), function(b) {
    resampled <- fitted + block_bootstrap_series(resid)
    slope_b <- theil_sen_slope(idx, resampled)
    is.finite(slope_b) && sign(slope_b) == sign(slope)
  }, logical(1))
  mean(hits)
}

#' Independent cross-check: does an EWMA control chart (qcc::ewma) flag an
#' out-of-control run near `cp`? A real, sustained change should trip both
#' PELT and a classic EWMA; agreement between the two is one line of the
#' confidence rubric.
ewma_agrees <- function(x, cp, cfg) {
  if (length(x) < 5) return(FALSE)
  fit <- tryCatch(qcc::ewma(x, lambda = EWMA_LAMBDA, nsigmas = EWMA_NSIGMAS, plot = FALSE),
                   error = function(e) NULL)
  if (is.null(fit) || length(fit$violations) == 0) return(FALSE)
  if (is.na(cp)) return(TRUE)  # ramp case: any out-of-control run counts as agreement
  any(abs(fit$violations - cp) <= cfg$boot_tol)
}

#' True if one side of a boundary meets the generic spec and the other
#' doesn't -- a changepoint can clear the practical floor via this alone,
#' even if its robust-SD effect size is small.
spec_crossing <- function(before_native, after_native, spec) {
  if (is.null(spec) || (is.na(spec$lo) && is.na(spec$hi))) return(FALSE)
  meets <- function(v) {
    ok <- TRUE
    if (!is.na(spec$lo)) ok <- ok && v >= spec$lo
    if (!is.na(spec$hi)) ok <- ok && v <= spec$hi
    ok
  }
  meets(before_native) != meets(after_native)
}

#' Describes one region (between accepted boundaries, or the whole series)
#' directly from its own data -- median/spread in transformed units,
#' back-transformed level, and (for a drift region) its slope in native
#' units per run.
describe_region <- function(runs, idxs, tr, type, slope_native = NA_real_) {
  rows <- runs[idxs, ]
  med  <- stats::median(rows$value, na.rm = TRUE)
  tibble::tibble(
    start_idx = idxs[1], end_idx = idxs[length(idxs)],
    start_run = as.character(rows$experiment_id[1]), end_run = as.character(rows$experiment_id[nrow(rows)]),
    n_runs = nrow(rows), type = type,
    level = med, raw_level = tr$inverse(med), slope_native = slope_native,
    spread = max(1.4826 * stats::mad(rows$value, na.rm = TRUE, constant = 1), SIGMA_FLOOR_DEFAULT)
  )
}

#' Splits a sorted vector of original run positions into contiguous runs --
#' used after excursions are carved out of the series, since the remaining
#' "background" segment a sustained model is fit to can straddle a gap.
split_contiguous <- function(positions) {
  if (length(positions) == 0) return(list())
  breaks <- which(diff(positions) > 1)
  starts <- c(1, breaks + 1)
  ends   <- c(breaks, length(positions))
  lapply(seq_along(starts), function(i) positions[starts[i]:ends[i]])
}

#' Longest-first scan for short (1-3 run) excursions: a window whose median
#' deviates from its immediate context by at least the practical floor (or
#' crosses spec), where the context levels on both sides of the window are
#' themselves close together (i.e. it reverts). Found independently of, and
#' before, the sustained constant/step/ramp model comparison, so a real
#' excursion is never penalized by (or confused for) the minimum segment
#' length that only applies to sustained changes. A deviation at the very
#' first/last run has no "before"/"after" on its open side, so it can't be
#' confirmed to revert -- flagged separately as an edge anomaly with
#' `confirmed_reverted = NA` rather than guessed either way.
detect_excursions <- function(x, tr, series, cfg) {
  n <- length(x)
  claimed <- rep(FALSE, n)
  found <- list()
  # the whole series' own robust sigma, used as the denominator for every
  # candidate window rather than a per-window local estimate: a local
  # estimate from just a handful of context runs is itself noisy, and can
  # make an ordinary point look like a multi-sigma "excursion" purely by
  # chance when scanned blindly across dozens of overlapping windows
  # (no multiple-comparison correction here, unlike the BIC-gated sustained
  # model search) -- see EXCURSION_FLOOR_SD's own comment for the other half
  # of that guard.
  sigma <- series_sigma_floor(x, frac = 1)

  for (len in 3:1) {
    i <- 1L
    while (i + len - 1 <= n) {
      window <- i:(i + len - 1L)
      if (any(claimed[window]) || i == 1 || i + len - 1 == n) { i <- i + 1; next }
      before_idx <- which(!claimed[seq_len(i - 1)])
      after_idx  <- (i + len):n; after_idx <- after_idx[!claimed[after_idx]]
      if (length(before_idx) < 2 || length(after_idx) < 2) { i <- i + 1; next }

      ctx_before <- x[utils::tail(before_idx, 4)]
      ctx_after  <- x[utils::head(after_idx, 4)]
      level_before <- stats::median(ctx_before); level_after <- stats::median(ctx_after)
      reverts  <- abs(level_before - level_after) / sigma < PRACTICAL_FLOOR_SD
      ref_level <- (level_before + level_after) / 2
      level_window <- stats::median(x[window])
      # for len==2, median() is just the mean of the two points, so it has
      # no resistance to "one real spike + one ordinary neighbor" -- require
      # EVERY point in the window to individually deviate, not just their
      # aggregate, so a lone spike can't drag an adjacent normal run into a
      # falsely wider excursion
      deviates <- (abs(level_window - ref_level) / sigma >= EXCURSION_FLOOR_SD &&
                     all(abs(x[window] - ref_level) / sigma >= EXCURSION_FLOOR_SD / 2)) ||
        spec_crossing(tr$inverse(ref_level), tr$inverse(level_window), series$spec)

      if (reverts && deviates) {
        found[[length(found) + 1]] <- list(start = i, end = i + len - 1L, confirmed_reverted = TRUE)
        claimed[window] <- TRUE
        i <- i + len
      } else {
        i <- i + 1
      }
    }
  }

  # edge anomalies: no data on the open side, so reversion can't be confirmed
  if (n >= 3 && !claimed[1]) {
    ctx <- x[2:min(4, n)]
    if (abs(x[1] - stats::median(ctx)) / sigma >= EXCURSION_FLOOR_SD) {
      found[[length(found) + 1]] <- list(start = 1, end = 1, confirmed_reverted = NA)
      claimed[1] <- TRUE
    }
  }
  if (n >= 3 && !claimed[n]) {
    ctx <- x[max(1, n - 3):(n - 1)]
    if (abs(x[n] - stats::median(ctx)) / sigma >= EXCURSION_FLOOR_SD) {
      found[[length(found) + 1]] <- list(start = n, end = n, confirmed_reverted = NA)
      claimed[n] <- TRUE
    }
  }

  found[order(vapply(found, function(f) f$start, numeric(1)))]
}

#' After a sustained (step/drift) region is accepted, its first and/or last
#' run can still actually belong to the neighboring region (PELT's
#' changepoint doesn't always land exactly where the data does). Moves such
#' an edge run into whichever side it's closer to (in robust-SD units) and
#' recomputes both regions' derived fields -- "no segment contains runs
#' that revert to the prior level."
trim_region_edges <- function(regions, runs, tr) {
  if (nrow(regions) < 2) return(regions)

  for (i in seq_len(nrow(regions))) {
    if (!(regions$type[i] %in% c("step", "drift"))) next

    if (i > 1 && regions$n_runs[i] > 1) {
      edge_val   <- runs$value[regions$start_idx[i]]
      own_level  <- stats::median(runs$value[(regions$start_idx[i] + 1):regions$end_idx[i]])
      prev_level <- regions$level[i - 1]
      if (abs(edge_val - prev_level) < abs(edge_val - own_level)) {
        regions$start_idx[i] <- regions$start_idx[i] + 1L
        regions$end_idx[i - 1] <- regions$end_idx[i - 1] + 1L
      }
    }
    if (i < nrow(regions) && regions$n_runs[i] > 1) {
      edge_val   <- runs$value[regions$end_idx[i]]
      own_level  <- stats::median(runs$value[regions$start_idx[i]:(regions$end_idx[i] - 1)])
      next_level <- regions$level[i + 1]
      if (abs(edge_val - next_level) < abs(edge_val - own_level)) {
        regions$end_idx[i] <- regions$end_idx[i] - 1L
        regions$start_idx[i + 1] <- regions$start_idx[i + 1] - 1L
      }
    }
  }

  for (i in seq_len(nrow(regions))) {
    idxs <- regions$start_idx[i]:regions$end_idx[i]
    regions$n_runs[i]    <- length(idxs)
    regions$level[i]     <- stats::median(runs$value[idxs], na.rm = TRUE)
    regions$raw_level[i] <- tr$inverse(regions$level[i])
    regions$start_run[i] <- as.character(runs$experiment_id[idxs[1]])
    regions$end_run[i]   <- as.character(runs$experiment_id[idxs[length(idxs)]])
    regions$spread[i]    <- max(1.4826 * stats::mad(runs$value[idxs], na.rm = TRUE, constant = 1), SIGMA_FLOOR_DEFAULT)
  }
  regions
}

#' Independent variance-change check on log|residual| (residual = value
#' minus its rolling local median). A variance change in the original
#' series shows up as a MEAN shift in log|residual| (a wider spread makes
#' |residual| typically bigger), so the search itself is a mean-changepoint
#' search (cpt.meanvar(), same as fit_step()) run on log|residual| rather
#' than a direct variance-changepoint search on it. Same minimum-segment-
#' length and bootstrap-stability gates as the level/slope search. Not
#' mutually exclusive with a level or drift region -- reported separately.
detect_variance_change <- function(x, cfg) {
  n <- length(x)
  if (n < cfg$min_seg * 2) return(NULL)

  resid <- x - rolling_local_median(x)
  log_abs_resid <- log(abs(resid) + 1e-6)

  fit <- tryCatch(
    changepoint::cpt.meanvar(log_abs_resid, method = "PELT", penalty = "BIC", minseglen = cfg$min_seg),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  cps <- changepoint::cpts(fit)
  if (length(cps) == 0) return(NULL)

  cp <- cps[1]
  left <- x[seq_len(cp)]; right <- x[(cp + 1):n]
  if (length(left) < cfg$min_seg || length(right) < cfg$min_seg) return(NULL)

  vr <- variance_ratio_ci(left, right)
  if (is.na(vr$ratio) || (vr$ratio < VARIANCE_RATIO_FLOOR && vr$ratio > 1 / VARIANCE_RATIO_FLOOR)) return(NULL)

  var_fitted <- numeric(n)
  var_fitted[seq_len(cp)] <- mean(log_abs_resid[seq_len(cp)])
  var_fitted[(cp + 1):n]  <- mean(log_abs_resid[(cp + 1):n])
  bc <- bootstrap_changepoint(log_abs_resid, var_fitted, cp, cfg, refit_mean(cfg$min_seg))
  if (bc$stability < BOOT_STABILITY_THRESHOLD) return(NULL)

  list(idx = cp, run_id = NA_character_, ratio = vr$ratio, ratio_lo = vr$lo, ratio_hi = vr$hi,
       stability = bc$stability)
}

BIC_GAP_MIN <- 6  # Kass-Raftery "strong evidence" gap required to prefer step/ramp over constant

#' Maps a position in the excursion-stripped ("clean") series back to the
#' original run_index, shifting by one so the result is the *new* segment's
#' first run rather than the old segment's last run -- the consistent
#' indexing convention used everywhere downstream (changepoints$idx,
#' headlines, region boundaries all mean "first affected run").
map_clean_boundary <- function(clean_pos, orig_idx, n_clean) {
  orig_idx[pmin(n_clean, pmax(1, clean_pos) + 1)]
}

#' M2 entry point. First pulls out any short (1-3 run) reverting excursions
#' (detect_excursions()) so they can never be penalized by -- or confused
#' with -- the minimum segment length, which only applies to sustained
#' change. The remaining ("clean") series is then compared as a constant, a
#' step (PELT on the mean), and a ramp (Theil-Sen) model by BIC, requiring a
#' gap of >= BIC_GAP_MIN before preferring step/ramp over constant ("no
#' reliable change" otherwise). Accepted step boundaries still need the
#' minimum segment length, a practical floor, bootstrap stability, and EWMA
#' agreement; accepted sustained regions get their edges trimmed
#' (trim_region_edges()) so a region never contains a run that actually
#' reverted to the neighboring level. A maturity tier below "provisional"
#' (n_runs < 10) skips detection entirely and reports one descriptive
#' "stable" region with `status = "insufficient_data"`.
detect_series <- function(series, cfg = default_detect_cfg()) {
  maturity <- assess_maturity(series)
  runs <- series$runs
  n <- nrow(runs)

  if (maturity$tier == "descriptive" || n < cfg$min_seg * 2) {
    region <- if (n > 0) describe_region(runs, seq_len(n), series$transform, "stable") else empty_region_tbl()
    return(list(maturity = maturity, regions = region, changepoints = empty_changepoint_tbl(),
                bic = list(constant = NA_real_, step = NA_real_, ramp = NA_real_),
                variance_change = NULL, status = "insufficient_data"))
  }

  x <- runs$value
  idx <- runs$run_index
  tr  <- series$transform

  if (isTRUE(stats::sd(x, na.rm = TRUE) < SIGMA_FLOOR_DEFAULT)) {
    region <- describe_region(runs, seq_len(n), tr, "stable")
    return(list(maturity = maturity, regions = region, changepoints = empty_changepoint_tbl(),
                bic = list(constant = NA_real_, step = NA_real_, ramp = NA_real_),
                variance_change = NULL, status = "ok"))
  }

  excursions <- detect_excursions(x, tr, series, cfg)
  claimed <- unlist(lapply(excursions, function(e) e$start:e$end))
  orig_idx <- setdiff(seq_len(n), claimed)
  x_clean <- x[orig_idx]; idx_clean <- idx[orig_idx]; n_clean <- length(x_clean)

  cf <- fit_constant(x_clean)
  sf <- if (n_clean >= cfg$min_seg * 2) fit_step(x_clean, cfg$min_seg) else NULL
  rf <- if (n_clean >= 2) fit_ramp(x_clean, idx_clean) else NULL

  bics <- list(constant = bic_value(cf$rss, n_clean, cf$k),
               step     = if (!is.null(sf)) bic_value(sf$rss, n_clean, sf$k) else Inf,
               ramp     = if (!is.null(rf)) bic_value(rf$rss, n_clean, rf$k) else Inf)
  best_nonconstant <- min(bics$step, bics$ramp)
  gap <- bics$constant - best_nonconstant
  best <- if (!is.finite(best_nonconstant) || gap < BIC_GAP_MIN) "constant" else names(bics)[which.min(unlist(bics))]

  sustained_changepoints <- empty_changepoint_tbl()
  sustained_regions <- NULL

  if (best == "step") {
    accepted <- list()
    for (cp in sf$cps) {
      seg_i <- which(sf$bounds == cp)
      left_len  <- cp - sf$bounds[seg_i - 1]
      right_len <- sf$bounds[seg_i + 1] - cp
      if (left_len < cfg$min_seg || right_len < cfg$min_seg) next

      level_a <- sf$means[seg_i - 1]; level_b <- sf$means[seg_i]
      sigma <- pooled_robust_sigma(x_clean[(sf$bounds[seg_i - 1] + 1):cp], x_clean[(cp + 1):sf$bounds[seg_i + 1]])
      effect <- (level_b - level_a) / sigma
      crosses_spec <- spec_crossing(tr$inverse(level_a), tr$inverse(level_b), series$spec)
      if (abs(effect) < cfg$practical_floor && !crosses_spec) next

      bc <- bootstrap_changepoint(x_clean, sf$fitted, cp, cfg, refit_mean(cfg$min_seg))
      agree <- ewma_agrees(x_clean, cp, cfg)
      accepted[[length(accepted) + 1]] <- list(cp = cp, stability = bc$stability,
                                                 ci_lo = bc$ci_lo, ci_hi = bc$ci_hi, agree = agree)
    }

    if (length(accepted) == 0) {
      best <- "constant"
    } else {
      cps_accepted <- vapply(accepted, function(a) a$cp, numeric(1))
      bounds2 <- sort(unique(c(0L, cps_accepted, n_clean)))
      sustained_regions <- dplyr::bind_rows(lapply(seq_len(length(bounds2) - 1), function(i) {
        chunks <- split_contiguous(orig_idx[(bounds2[i] + 1):bounds2[i + 1]])
        region_type <- if (i == 1) "stable" else "step"
        dplyr::bind_rows(lapply(chunks, function(ch) describe_region(runs, ch, tr, region_type)))
      }))

      sustained_changepoints <- tibble::tibble(
        idx             = map_clean_boundary(cps_accepted, orig_idx, n_clean),
        run_id          = as.character(runs$experiment_id[map_clean_boundary(cps_accepted, orig_idx, n_clean)]),
        ci_lo           = map_clean_boundary(vapply(accepted, function(a) a$ci_lo, numeric(1)), orig_idx, n_clean),
        ci_hi           = map_clean_boundary(vapply(accepted, function(a) a$ci_hi, numeric(1)), orig_idx, n_clean),
        stability       = vapply(accepted, function(a) a$stability, numeric(1)),
        detectors_agree = vapply(accepted, function(a) a$agree, logical(1))
      )
    }
  }

  if (best == "ramp") {
    stability <- ramp_sign_stability(x_clean, idx_clean, rf$slope, cfg)
    agree <- ewma_agrees(x_clean, NA_integer_, cfg)
    slope_native <- tr$inverse(rf$intercept + rf$slope) - tr$inverse(rf$intercept)  # native units per run, near series start
    chunks <- split_contiguous(orig_idx)
    sustained_regions <- dplyr::bind_rows(lapply(chunks, function(ch) describe_region(runs, ch, tr, "drift", slope_native = slope_native)))
    sustained_changepoints <- tibble::tibble(idx = NA_integer_, run_id = NA_character_,
                                              ci_lo = NA_integer_, ci_hi = NA_integer_,
                                              stability = stability, detectors_agree = agree)
  }

  if (best == "constant") {
    chunks <- split_contiguous(orig_idx)
    sustained_regions <- dplyr::bind_rows(lapply(chunks, function(ch) describe_region(runs, ch, tr, "stable")))
  }

  excursion_regions <- dplyr::bind_rows(lapply(excursions, function(e) {
    r <- describe_region(runs, e$start:e$end, tr, if (e$end > e$start) "excursion" else "outlier")
    r$confirmed_reverted <- e$confirmed_reverted
    r
  }))

  # confirmed_reverted only means something for outlier/excursion rows; NA
  # (via bind_rows' auto-fill) for everything else just means "not applicable"
  regions <- dplyr::bind_rows(sustained_regions, excursion_regions) %>% dplyr::arrange(start_idx)
  regions <- trim_region_edges(regions, runs, tr)

  variance_change <- detect_variance_change(x, cfg)
  if (!is.null(variance_change)) variance_change$run_id <- as.character(runs$experiment_id[variance_change$idx])

  list(maturity = maturity, regions = regions, changepoints = sustained_changepoints,
       bic = bics, variance_change = variance_change, status = "ok")
}

# ---------------------------------------------------------------- #
# M3: quantify -- native delta, Hedges g, variance ratio, P(meets spec)
# ---------------------------------------------------------------- #

empty_effect_tbl <- function() {
  tibble::tibble(region_idx = integer(), boundary_run = character(), type = character(),
                 start_run = character(), end_run = character(), n_runs = integer(),
                 delta_native = double(), context_level = double(),
                 g = double(), g_lo = double(), g_hi = double(),
                 var_ratio = double(), var_ratio_lo = double(), var_ratio_hi = double(),
                 p_spec_before = double(), p_spec_after = double(),
                 stability = double(), detectors_agree = logical())
}

#' Hedges g (small-sample-corrected Cohen's d) with an approximate 95% CI.
hedges_g <- function(a, b) {
  na <- length(a); nb <- length(b)
  if (na < 2 || nb < 2) return(list(g = NA_real_, lo = NA_real_, hi = NA_real_))
  sdp <- sqrt(((na - 1) * stats::var(a) + (nb - 1) * stats::var(b)) / (na + nb - 2))
  if (!is.finite(sdp) || sdp <= 0) return(list(g = NA_real_, lo = NA_real_, hi = NA_real_))
  d <- (mean(b) - mean(a)) / sdp
  j <- 1 - 3 / (4 * (na + nb - 2) - 1)
  g <- d * j
  se <- j * sqrt((na + nb) / (na * nb) + g^2 / (2 * (na + nb - 2)))
  list(g = g, lo = g - 1.96 * se, hi = g + 1.96 * se)
}

#' Variance ratio (b over a) with a CI from the F distribution.
variance_ratio_ci <- function(a, b) {
  na <- length(a); nb <- length(b)
  if (na < 2 || nb < 2) return(list(ratio = NA_real_, lo = NA_real_, hi = NA_real_))
  va <- stats::var(a); vb <- stats::var(b)
  if (!is.finite(va) || !is.finite(vb) || va <= 0) return(list(ratio = NA_real_, lo = NA_real_, hi = NA_real_))
  ratio <- vb / va
  list(ratio = ratio,
       lo = ratio / stats::qf(0.975, nb - 1, na - 1),
       hi = ratio * stats::qf(0.975, na - 1, nb - 1))
}

#' Empirical fraction of native-unit values meeting the generic spec, with a
#' Wilson score CI. NA when no spec bound is mapped for this metric.
p_meets_spec <- function(raw_values, spec) {
  if (is.null(spec) || (is.na(spec$lo) && is.na(spec$hi))) {
    return(list(p = NA_real_, lo = NA_real_, hi = NA_real_))
  }
  ok <- rep(TRUE, length(raw_values))
  if (!is.na(spec$lo)) ok <- ok & (raw_values >= spec$lo)
  if (!is.na(spec$hi)) ok <- ok & (raw_values <= spec$hi)
  n <- length(ok)
  if (n == 0) return(list(p = NA_real_, lo = NA_real_, hi = NA_real_))

  phat <- mean(ok)
  z <- 1.96
  denom  <- 1 + z^2 / n
  center <- (phat + z^2 / (2 * n)) / denom
  half   <- (z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2))) / denom
  list(p = phat, lo = max(0, center - half), hi = min(1, center + half))
}

#' M3 entry point: one row per non-"stable" region (outlier/excursion/step/
#' drift), with native delta, Hedges g, variance ratio, and P(meets spec)
#' before/after. `region_idx` lines up with the row's position in
#' `detection$regions`, which group_incidents()/the headline generator use
#' to pull the matching changepoint's stability/agreement.
#'
#' An outlier/excursion's "before" is its flanking context (up to 4 runs on
#' each side); a step's "before" is the preceding region; a drift's delta is
#' the fitted slope times its run span, not a before/after split (a ramp has
#' no single boundary). When `series$reliability_note` is set (too little
#' within-run replication to trust an effect size), `g`/`var_ratio` are
#' suppressed to NA -- delta_native and P(meets spec) still render.
quantify_series <- function(series, detection) {
  runs <- series$runs
  spec <- series$spec
  regions <- detection$regions
  reliability_ok <- is.na(series$reliability_note)

  if (is.null(regions) || nrow(regions) == 0) return(empty_effect_tbl())
  notable <- which(regions$type != "stable")
  if (length(notable) == 0) return(empty_effect_tbl())

  rows <- lapply(notable, function(i) {
    r <- regions[i, ]
    window_idx <- r$start_idx:r$end_idx
    after <- runs$raw_value[window_idx]

    if (r$type %in% c("outlier", "excursion")) {
      # `after` stays the window's OWN value regardless of edge position --
      # it always matches `r$raw_level`, which is what incident_headline()
      # keys off. `before` is whatever surrounding context is available
      # (both sides for a normal mid-series excursion -- "the typical level
      # it deviated from and reverted to" -- or just one side at the edge of
      # the series, where confirmed_reverted is NA and the headline uses a
      # distinct, honest template instead of claiming a before-value).
      before_region <- if (i > 1) regions[i - 1, ] else NULL
      after_region  <- if (i < nrow(regions)) regions[i + 1, ] else NULL
      ctx_idx <- c(
        if (!is.null(before_region)) utils::tail(before_region$start_idx:before_region$end_idx, 4),
        if (!is.null(after_region))  utils::head(after_region$start_idx:after_region$end_idx, 4)
      )
      if (length(ctx_idx) == 0) return(NULL)  # edge anomaly with no confirmed context on either side
      before <- runs$raw_value[ctx_idx]
    } else if (r$type == "drift") {
      # no preceding region required (a drift can be the series' first
      # region) -- compare the first third of its own span to the last
      # third, so g/var_ratio still describe something meaningful
      third <- max(1, floor(length(after) / 3))
      before <- after[seq_len(third)]
      after  <- after[(length(after) - third + 1):length(after)]
    } else if (i > 1) {
      before_region <- regions[i - 1, ]
      before <- runs$raw_value[utils::tail(before_region$start_idx:before_region$end_idx, 6)]
    } else {
      return(NULL)  # the first region is always "stable" (a baseline, not a change)
    }

    g_fit  <- if (reliability_ok) hedges_g(before, after) else list(g = NA_real_, lo = NA_real_, hi = NA_real_)
    vr_fit <- if (reliability_ok) variance_ratio_ci(before, after) else list(ratio = NA_real_, lo = NA_real_, hi = NA_real_)
    pb_fit <- p_meets_spec(before, spec); pa_fit <- p_meets_spec(after, spec)

    cp_row <- dplyr::filter(detection$changepoints, idx == r$start_idx)
    stability <- if (nrow(cp_row) > 0) cp_row$stability[1] else NA_real_
    agree     <- if (nrow(cp_row) > 0) cp_row$detectors_agree[1] else NA

    tibble::tibble(
      region_idx = i, boundary_run = r$start_run, type = r$type,
      start_run = r$start_run, end_run = r$end_run, n_runs = r$n_runs,
      delta_native = if (r$type == "drift") r$slope_native * (r$n_runs - 1) else stats::median(after) - stats::median(before),
      context_level = stats::median(before),  # the surrounding-level comparison point, for the headline
      g = g_fit$g, g_lo = g_fit$lo, g_hi = g_fit$hi,
      var_ratio = vr_fit$ratio, var_ratio_lo = vr_fit$lo, var_ratio_hi = vr_fit$hi,
      p_spec_before = pb_fit$p, p_spec_after = pa_fit$p,
      stability = stability, detectors_agree = agree
    )
  })

  out <- dplyr::bind_rows(rows)
  if (nrow(out) == 0) empty_effect_tbl() else out
}

# ---------------------------------------------------------------- #
# Confidence rubric
# ---------------------------------------------------------------- #

#' Single source of truth for the checklist's labels/order, shared by the
#' Evidence card, the "Why {label}:" reasoning line, and incident_confidence()
#' below, so wording never drifts between views.
CONFIDENCE_CHECKS <- c(
  bootstrap_stable = "Bootstrap-stable (resamples agree on the changepoint)",
  detectors_agree  = "Independent detector (EWMA) agrees",
  practical_floor  = "Effect exceeds the practical floor",
  min_segment      = "Sustained long enough to call it a real step/drift",
  co_movement      = "2+ related metrics move together"
)

#' The spec's 5-point rubric, using three states per check -- TRUE (passed),
#' FALSE (failed), or NA (not evaluated; never counted as a pass).
#' `min_segment` only applies to step/drift (NA for outlier/excursion, which
#' are exempt from a minimum length by design). `co_movement` needs every
#' other metric's detection for this assay; pass `co_movement_count` (how
#' many other metrics have a changepoint within +/-2 runs of this one) when
#' the caller has it, or leave NA to omit that line. The label is capped at
#' "Medium" when fewer than 3 checks were evaluated, at low replication, or
#' when fewer than 2 runs are affected (a lone outlier) -- there just isn't
#' enough evidence yet to call it "High" even if every evaluated check passed.
score_confidence <- function(effect, co_movement_count = NA_integer_) {
  empty_checklist <- stats::setNames(as.list(rep(NA, length(CONFIDENCE_CHECKS))), names(CONFIDENCE_CHECKS))
  if (is.null(effect) || nrow(effect) == 0) {
    return(list(points = 0, evaluated = 0, label = "Watch", checklist = empty_checklist))
  }

  row <- effect[1, ]
  little_data <- isTRUE(row$n_runs < 2)

  checklist <- list(
    bootstrap_stable = if (is.na(row$stability)) NA else row$stability >= BOOT_STABILITY_THRESHOLD,
    detectors_agree  = if (is.na(row$detectors_agree)) NA else isTRUE(row$detectors_agree),
    practical_floor  = if (is.na(row$g)) NA else abs(row$g) >= PRACTICAL_FLOOR_SD,
    min_segment      = if (row$type %in% c("outlier", "excursion")) NA else TRUE,
    co_movement      = if (is.na(co_movement_count)) NA else co_movement_count >= 1
  )

  evaluated <- sum(!vapply(checklist, is.na, logical(1)))
  points    <- sum(vapply(checklist, isTRUE, logical(1)))
  frac <- if (evaluated == 0) 0 else points / evaluated

  label <- if (evaluated > 0 && points == evaluated) "High"
           else if (evaluated > 0 && frac >= 0.6) "Medium"
           else "Watch"
  if (label == "High" && (evaluated < 3 || little_data)) label <- "Medium"

  list(points = points, evaluated = evaluated, label = label, checklist = checklist)
}

# ---------------------------------------------------------------- #
# Metadata-driven events (display only -- not tested against a metric here)
# ---------------------------------------------------------------- #

empty_event_tbl <- function() {
  tibble::tibble(event_type = character(), at_exp = character(),
                 before_value = character(), after_value = character())
}

#' Auto-derives candidate "events" from metadata already on every row -- no
#' manual event log. One row per run-to-run transition in instrument, SOP,
#' container, experiment_type, assay_type, or a passage discontinuity
#' (passage decreasing vs. the previous run).
detect_metadata_events <- function(metric_wells) {
  timeline <- metric_wells %>%
    dplyr::distinct(experiment_id, start_date, instrument, sop, container,
                     experiment_type, assay_type, culture_passage) %>%
    dplyr::arrange(start_date, experiment_id)

  if (nrow(timeline) < 2) return(empty_event_tbl())

  field_event <- function(col, label) {
    prev    <- dplyr::lag(timeline[[col]])
    changed <- !is.na(timeline[[col]]) & !is.na(prev) & timeline[[col]] != prev
    if (!any(changed)) return(NULL)
    tibble::tibble(
      event_type   = label,
      at_exp       = timeline$experiment_id[changed],
      before_value = as.character(prev[changed]),
      after_value  = as.character(timeline[[col]][changed])
    )
  }

  passage_event <- {
    prev    <- dplyr::lag(timeline$culture_passage)
    changed <- !is.na(timeline$culture_passage) & !is.na(prev) & timeline$culture_passage < prev
    if (!any(changed)) NULL else tibble::tibble(
      event_type   = "passage_reset",
      at_exp       = timeline$experiment_id[changed],
      before_value = as.character(prev[changed]),
      after_value  = as.character(timeline$culture_passage[changed])
    )
  }

  dplyr::bind_rows(
    field_event("instrument", "instrument_change"),
    field_event("sop", "sop_change"),
    field_event("container", "container_change"),
    field_event("experiment_type", "experiment_type_change"),
    field_event("assay_type", "assay_type_change"),
    passage_event
  )
}

# ---------------------------------------------------------------- #
# Incident grouping, signature matching, and narrative (lightweight -- no
# formal attribution: no confounding analysis, no mixed-model association,
# no discriminating-experiment generator beyond the canned suggestion per
# matched rule below).
# ---------------------------------------------------------------- #

METRIC_LABELS <- c(cv = "CV", avg_cv = "Avg CV", z_prime = "Z′",
                    signal_to_background = "Signal/Background",
                    max_value = "Max signal", min_value = "Min signal")

#' Which direction is WORSE for each metric -- an improvement (CV down, Z'
#' up, max signal up, min signal down, signal/background up) is real
#' information (it stays in detect_series()'s regions and Advanced details)
#' but shouldn't raise an incident on its own.
METRIC_WORSE_DIRECTION <- c(cv = "up", avg_cv = "up", z_prime = "down",
                             signal_to_background = "down",
                             max_value = "down", min_value = "up")

#' True when a region's effect moved in the worse direction for its metric.
#' NA (not TRUE or FALSE) when the metric has no mapped direction or the
#' effect's sign can't be determined -- callers should treat NA as "can't
#' rule it out" rather than silently dropping it.
is_worsening <- function(metric, delta_native) {
  dir <- unname(METRIC_WORSE_DIRECTION[metric])  # [ , not [[ -- returns NA (not an error) for an unmapped metric
  if (is.na(dir) || is.na(delta_native)) return(NA)
  if (dir == "up") delta_native > 0 else delta_native < 0
}

#' True when a region's "after" state actually puts at least one affected
#' run outside the generic spec -- a real, worse-direction trend that never
#' crosses the metric's threshold (e.g. Avg CV drifting from ~2.6% to ~3.6%
#' against a 10%/15% spec) is worth showing in Advanced details, but isn't
#' worth an incident. NA (not applicable, not "fine") when the metric has no
#' mapped spec bound at all -- callers fall back to is_worsening() alone in
#' that case, since there's no threshold to check against.
crosses_into_failure <- function(eff_row) {
  if (is.null(eff_row) || is.na(eff_row$p_spec_after)) return(NA)
  eff_row$p_spec_after < 1
}

empty_incident_list <- function() list()

#' Merges every non-"stable" region across all of an assay's metrics into
#' incidents: regions (from different metrics, or the same metric) whose run
#' ranges overlap or sit within `tolerance` runs of each other become one
#' incident, in run order. Two gates decide whether a region becomes an
#' incident member at all:
#'   - is_worsening(): the change must move in the WORSE direction for its
#'     metric -- an improvement already cleared the same practical-floor/
#'     BIC-gap bar as a regression would, but it isn't something to alert on.
#'   - crosses_into_failure(): when the metric has a mapped generic spec, the
#'     change must actually put at least one affected run outside it -- a
#'     real, worse-direction trend that never crosses the threshold (e.g.
#'     Avg CV drifting from ~2.6% to ~3.6% against a 10%/15% spec) stays
#'     visible in Advanced details but doesn't raise an incident.
#' Either check returns NA (not FALSE) when it doesn't apply -- no mapped
#' direction, no mapped spec, or no effect row -- and a region is kept
#' whenever a gate is NA rather than silently dropped. This is grouping
#' only -- no cause attribution -- but it's what lets "Incident 1" mean the
#' same runs on the chart, the history card, and the evidence narrative.
#'
#' @param detections_by_metric,effects_by_metric Named lists (by metric) of
#'   detect_series()/quantify_series() output, same keys in both.
group_incidents <- function(detections_by_metric, effects_by_metric, tolerance = 2) {
  members <- list()
  for (m in names(detections_by_metric)) {
    regions <- detections_by_metric[[m]]$regions
    effect  <- effects_by_metric[[m]]
    if (is.null(regions) || nrow(regions) == 0) next
    notable <- which(regions$type != "stable")
    for (i in notable) {
      r <- regions[i, ]
      eff_row <- NULL
      if (!is.null(effect) && nrow(effect) > 0) {
        hit <- dplyr::filter(effect, region_idx == i)
        if (nrow(hit) > 0) eff_row <- hit[1, ]
      }
      worsening <- if (is.null(eff_row)) NA else is_worsening(m, eff_row$delta_native)
      if (isFALSE(worsening)) next  # an improvement, not an incident
      threatens <- if (is.null(eff_row)) NA else crosses_into_failure(eff_row)
      if (isFALSE(threatens)) next  # worse direction, but never actually fails spec
      members[[length(members) + 1]] <- list(
        metric = m, type = r$type, start_idx = r$start_idx, end_idx = r$end_idx,
        start_run = r$start_run, end_run = r$end_run, raw_level = r$raw_level,
        slope_native = r$slope_native, effect = eff_row,
        # NA when the region type isn't outlier/excursion, or when no
        # excursion exists anywhere in `regions` (the column itself is
        # absent then, so this guards against indexing a missing column)
        confirmed_reverted = if ("confirmed_reverted" %in% names(r)) r$confirmed_reverted else NA
      )
    }
  }
  if (length(members) == 0) return(empty_incident_list())

  members <- members[order(vapply(members, function(mm) mm$start_idx, numeric(1)))]
  groups <- list(); current <- list(members[[1]]); cur_end <- members[[1]]$end_idx
  for (k in seq_along(members)[-1]) {
    mm <- members[[k]]
    if (mm$start_idx <= cur_end + tolerance) {
      current[[length(current) + 1]] <- mm
      cur_end <- max(cur_end, mm$end_idx)
    } else {
      groups[[length(groups) + 1]] <- current
      current <- list(mm); cur_end <- mm$end_idx
    }
  }
  groups[[length(groups) + 1]] <- current

  lapply(seq_along(groups), function(gi) {
    g <- groups[[gi]]
    ongoing <- any(vapply(g, function(mm) mm$type %in% c("step", "drift"), logical(1)))
    list(
      incident_id = gi,
      start_idx = min(vapply(g, function(mm) mm$start_idx, numeric(1))),
      end_idx   = max(vapply(g, function(mm) mm$end_idx, numeric(1))),
      start_run = g[[1]]$start_run, end_run = g[[length(g)]]$end_run,
      metrics = unique(vapply(g, function(mm) mm$metric, character(1))),
      members = g,
      status = if (ongoing) "ongoing" else "resolved"
    )
  })
}

#' Picks which incident the Evidence narrative defaults to: the one with the
#' largest |P(meets spec) gap| (before - after) among its members where a
#' spec is mapped, or -- if none of them touch a mapped spec -- the most
#' recent one.
most_severe_incident <- function(incidents) {
  if (length(incidents) == 0) return(NULL)
  severity <- vapply(incidents, function(inc) {
    gaps <- vapply(inc$members, function(mm) {
      e <- mm$effect
      if (is.null(e) || is.na(e$p_spec_before) || is.na(e$p_spec_after)) return(NA_real_)
      abs(e$p_spec_before - e$p_spec_after)
    }, numeric(1))
    if (all(is.na(gaps))) -1 else max(gaps, na.rm = TRUE)
  }, numeric(1))
  if (all(severity < 0)) return(incidents[[length(incidents)]])
  incidents[[which.max(severity)]]
}

#' A short, literal rule list over an incident's member (metric, direction)
#' pairs -- not a fishbone knowledge base or confounding analysis. Each rule
#' names one plausible mechanism and one concrete thing worth checking;
#' order matters (first match wins). Falls back to a plain "nothing matched"
#' line rather than claiming attribution that isn't there.
match_signature <- function(incident) {
  effect_for <- function(metric) {
    mm <- Filter(function(x) identical(x$metric, metric), incident$members)
    if (length(mm) == 0) return(NULL)
    mm[[1]]$effect
  }
  moved_up   <- function(metric) { e <- effect_for(metric); !is.null(e) && !is.na(e$delta_native) && e$delta_native > 0 }
  moved_down <- function(metric) { e <- effect_for(metric); !is.null(e) && !is.na(e$delta_native) && e$delta_native < 0 }
  stayed_flat <- function(metric) is.null(effect_for(metric))

  noise_up    <- moved_up("cv") || moved_up("avg_cv")
  zprime_down <- moved_down("z_prime")
  max_down    <- moved_down("max_value")
  min_flat    <- stayed_flat("min_value")
  reverted    <- identical(incident$status, "resolved")

  if (noise_up && zprime_down && max_down && min_flat && reverted) {
    return(list(
      consistent_with = "a handling or dispensing problem on those runs, not cell or reagent drift -- noise rose, background (min signal) stayed flat, and it recovered.",
      worth_checking  = "What differed on those runs: operator, dispenser, plate lot, or edge layout?"
    ))
  }
  if (max_down && min_flat && !reverted) {
    return(list(
      consistent_with = "reagent or cell health -- signal dropped while background held steady, and it hasn't recovered.",
      worth_checking  = "Check reagent lot/age and cell viability at thaw for the runs after this point."
    ))
  }
  if (noise_up && !max_down && !moved_down("min_value")) {
    return(list(
      consistent_with = "liquid handling or plate effects -- noise rose without a matching signal change.",
      worth_checking  = "Check dispenser calibration and plate lot for the affected runs."
    ))
  }
  list(consistent_with = "no specific pattern matched.", worth_checking = "Review the affected runs directly.")
}

#' One plain-language clause per member metric, joined into the incident's
#' headline. Template chosen by region type, per the design's examples:
#' excursion/outlier "fell from A to B on runs R, then recovered"; step
#' "shifted from A to B starting run N"; drift "declining ~X/run since run N".
#' Always states direction, native-unit size, the affected run span, and
#' persisted-vs-reverted -- never a bare statistic.
incident_headline <- function(incident) {
  clause <- function(mm) {
    label <- METRIC_LABELS[[mm$metric]] %||% mm$metric
    eff <- mm$effect
    after_level <- mm$raw_level
    before_level <- if (!is.null(eff) && !is.na(eff$delta_native)) after_level - eff$delta_native else NA_real_
    run_span <- if (identical(mm$start_run, mm$end_run)) sprintf("run %s", mm$start_run) else sprintf("runs %s-%s", mm$start_run, mm$end_run)

    if (mm$type %in% c("outlier", "excursion")) {
      context_level <- if (!is.null(eff)) eff$context_level else NA_real_
      if (is.na(context_level)) return(sprintf("%s was disrupted on %s (not enough data to confirm it recovered)", label, run_span))
      if (isTRUE(mm$confirmed_reverted)) {
        verb <- if (context_level >= after_level) "fell" else "rose"
        sprintf("%s %s from %.3g to %.3g on %s, then recovered", label, verb, context_level, after_level, run_span)
      } else {
        # confirmed_reverted is NA: this is an edge run (the very first or
        # last in the series) -- there's only one-sided data, so it was
        # never actually confirmed to "revert" from (or recover to)
        # anything. Say so plainly rather than implying a known baseline.
        sprintf("%s was %.3g on %s, at the edge of this assay's run history: too early to tell if it reverted from, or recovered to, a prior level",
                label, after_level, run_span)
      }
    } else if (mm$type == "step") {
      if (is.na(before_level)) return(sprintf("%s shifted starting %s", label, run_span))
      sprintf("%s shifted from %.3g to %.3g starting %s", label, before_level, after_level, run_span)
    } else if (mm$type == "drift") {
      sprintf("%s is %s about %.3g/run since %s", label,
              if (isTRUE(mm$slope_native >= 0)) "rising" else "falling", abs(mm$slope_native), run_span)
    } else {
      sprintf("%s's run-to-run spread changed starting %s", label, run_span)
    }
  }
  paste(vapply(incident$members, clause, character(1)), collapse = "; ")
}

#' Incident-level confidence: the *weakest* per-check result across the
#' incident's member metrics (a check passes for the incident only if it
#' passes for every member that evaluated it) -- simple and conservative,
#' not a formal joint test.
incident_confidence <- function(incident, confidence_by_metric) {
  member_metrics <- unique(vapply(incident$members, function(mm) mm$metric, character(1)))
  confs <- confidence_by_metric[member_metrics]
  confs <- confs[!vapply(confs, is.null, logical(1))]
  empty_checklist <- stats::setNames(as.list(rep(NA, length(CONFIDENCE_CHECKS))), names(CONFIDENCE_CHECKS))
  if (length(confs) == 0) return(list(points = 0, evaluated = 0, label = "Watch", checklist = empty_checklist))

  checklist <- stats::setNames(lapply(names(CONFIDENCE_CHECKS), function(ck) {
    vals <- vapply(confs, function(cf) cf$checklist[[ck]], logical(1))
    if (all(is.na(vals))) return(NA)
    if (any(!is.na(vals) & !vals)) return(FALSE)
    TRUE
  }), names(CONFIDENCE_CHECKS))

  evaluated <- sum(!vapply(checklist, is.na, logical(1)))
  points    <- sum(vapply(checklist, isTRUE, logical(1)))
  label <- if (evaluated > 0 && points == evaluated) "High"
           else if (evaluated > 0 && points / evaluated >= 0.6) "Medium"
           else "Watch"
  if (label == "High" && evaluated < 3) label <- "Medium"

  list(points = points, evaluated = evaluated, label = label, checklist = checklist)
}
