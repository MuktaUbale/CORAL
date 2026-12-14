# CORAL: Cell Line Outlier Reporting and Analysis

CORAL is an R Shiny dashboard for reviewing plate-based cell line assay data.
Given a LIMS experiment ID and a cell line name, it computes standard QC metrics
(CV, Z′ factor, SSMD), fits 4-parameter logistic (4PL) dose–response curves, and
flags plates/wells against configurable thresholds so outliers can be spotted at
a glance.


CORAL is very simple to use. You must provide an input cell line and input experiment ID to get the full statistical view. Importantly, the experiment ID does not necessarily have to have the same cell culture as the provided input cell line. The rest of the views ('Cell Line Overview', 'Compound Overview', 'Series Diagnosis') will still render using the dataset filtered by the given cell line. Only 'Plate QC Overview' view is specific to the given experiment ID.


As of v1.0.0, CORAL queries an Oracle drug-discovery database
directly on each start (via `ROracle`) instead of reading a static `.rds` file,
and ships as a **Docker** image for deployment to a permanent server.

As of v2.0.0, CORAL integrates a new, more descriptive SPC layer for detection-attribution. Additionally, we introduce a data simulator engine that allows a user to generate time-series assay data to run through and test CORAL's statistical methods. Thus, CORAL is capable of running through the hosted server but also locally given a file as a data source.

## Quick start (Docker)

CORAL is designed to run in a container. The image bundles all R and system
dependencies, the Oracle Instant Client, and an `renv`-restored environment.

1. Build the image:

   ```sh
   docker build -t coral .
   ```

2. Provide the Oracle wallet and credentials at runtime. The wallet is **not**
   baked into the image — mount your config files (read-only) at `CONFIG_DIR`
   (default `/mnt/config`) and pass the DB credentials as environment variables:

   ```sh
   docker run -p 3838:3838 \
     -v /path/to/wallet-config:/mnt/config:ro \
     -e ORACLE_USER=... \
     -e ORACLE_PWD=... \
     -e ORACLE_DB_ALIAS=... \
     coral
   ```

   On startup, `entrypoint.sh` assembles a writable wallet in `WALLET_DIR`
   (default `/home/shiny/coral/wallet`): it copies `tnsnames.ora`/`sqlnet.ora`,
   decodes `cwallet.sso` from a base64 file (`cwallet.sso.b64` or
   `cwallet.sso.base64`), rewrites `sqlnet.ora` to point at the wallet dir, and
   fixes permissions before launching the app.

3. Open the dashboard at `http://localhost:3838`.

### Running locally (without Docker)

To run with the simulated datasets rather than an Oracle image, set `CORAL_DATA_SOURCE` to file by exporting the environment variable and then set `CORAL_DATA_PATH` to the desired data RDS file. For example:

```sh
export CORAL_DATA_SOURCE=file
export CORAL_DATA_PATH="$PWD/data/UC1/coral_uc_lowercase_adapter.rds"
```

From the repository root, with the required packages installed (`renv::restore()`)
and the wallet / environment variables configured:

```sh
Rscript scripts/dashboard.R
```

To run from elsewhere, set `CORAL_ROOT` to the repository path. This launches the
Shiny app in `dashboard/`, which first sources `dashboard/global.R` (libraries,
helper scripts, and `dashboard/db_connect.R`).

## Synthetic data simulator

CORAL now includes a standalone synthetic data generator for reproducible,
credential-free CTG-like longitudinal screening datasets that follow the same
well-level contract as the Oracle export.

### Requirements

The simulator needs no database, wallet, or credentials. It needs R (4.1 or later)
and six CRAN packages:

```r
install.packages(c("dplyr", "fs", "jsonlite", "readr", "tibble", "yaml"))
```

To use the exact pinned versions instead, run `renv::restore(exclude = "ROracle")`
from the repository root (`ROracle` only builds against the Oracle Instant Client,
and the simulator does not use it). Once restored, the CLI activates the renv
library automatically, even under `Rscript --vanilla`. If a package is missing, the
CLI stops and prints the command to install it.

The CLI locates its own files, so it runs from any working directory; the examples
below assume the repository root.

### CLI

```sh
Rscript --vanilla scripts/simulate_coral.R --help
Rscript --vanilla scripts/simulate_coral.R list-presets
Rscript --vanilla scripts/simulate_coral.R init-example-config --output-dir coral_example.yml
Rscript --vanilla scripts/simulate_coral.R validate --config examples/simulator/example_config.yml --dry-run
Rscript --vanilla scripts/simulate_coral.R generate --config examples/simulator/example_config.yml --output-dir coral_sim
Rscript --vanilla scripts/simulate_coral.R benchmark --output-dir coral_sim --prefix example_synthetic_coral
```

### Running the simulator in Docker

With Docker, no local R installation is needed; the image already holds the pinned
environment. Setting `CORAL_DATA_SOURCE=file` tells the container to skip the
Oracle wallet setup:

```sh
docker build -t coral .
docker run --name coral-sim -e CORAL_DATA_SOURCE=file \
  coral Rscript --vanilla scripts/simulate_coral.R generate \
    --config examples/simulator/example_config.yml --output-dir /tmp/coral_sim
docker cp coral-sim:/tmp/coral_sim ./coral_sim
docker rm coral-sim
```

`docker cp` copies the results out owned by your own user, which avoids
file-permission problems with bind mounts.

Supported commands:

- `list-presets` — prints the built-in manuscript/null presets.
- `init-example-config` — writes a small working YAML config.
- `validate` — validates config structure; add `--dry-run` to simulate without writing files.
- `generate` — writes synthetic exports, sidecars, and a manifest.
- `benchmark` — summarizes fixed-threshold alert behavior from generated sidecars.

CLI overrides take precedence over config values, which take precedence over the
built-in preset defaults.

### Config and presets

The simulator accepts YAML or JSON. See
`examples/simulator/example_config.yml`.

Built-in presets include:

- `invisible-gradual-drift`
- `differential-diagnosis`
- `confounded-attribution`
- `compound-degradation`
- `singular-plate-failure`
- `uc1-stable-campaign`, `uc2-chronic-precision-drift`, `uc3-passage-drift` (use cases used in CORAL publication)


Current simulation support is intentionally scoped to CTG-like viability assays.
Reference-compound profiles are synthetic and explicitly labeled as
`evidence_level = "assumed"` unless you replace them with better-supported
assumptions in config.

### Export contract and conventions

The exact export is written in the Oracle-compatible uppercase column order
defined in `scripts/coral_schema.R`:

- `EXPERIMENT_ID, PLATE_ID, WELL_ID, RESULT, NORM_RESULT, AVG_CV, Z_PRIME, CULTURE_NAME, CULTURE_PASSAGE, DRUG_NAME, META, REPLICATE_GROUP, MEAN, SD, CV, RG_DRUG, RG_CONCENTRATION, AIC, BIC, ABS50, ABS50_LOWER_CI, ABS50_UPPER_CI, REL50, REL50_LOWER_CI, REL50_UPPER_CI, HILL, MIN_VALUE, MAX_VALUE, RSE, REL50_EXTRAPOLATE, CONTAINER, EXPERIMENT_NAME, STUDY_NAME, EXPERIMENT_TYPE, START_DATE, INSTRUMENT, SOP, ASSAY_TYPE`

Conventions used by the simulator:

- one row per physical well per plate
- `WELL_ID` contains a parseable underscore-delimited well segment such as
  `1000_A01`
- `META == "100% Control"` means vehicle/high-viability control
- `META == "0% Control"` means kill/low-viability control
- unused wells are labeled `Ignore Wells` when a layout does not exactly fill a plate
- truth, event labels, and richer provenance are kept in sidecars rather than in
  the exact-contract file

Fits are estimated from observed normalized treatment wells pooled at the
experiment-by-compound level and repeated across associated rows. Controls and
non-treatment pseudo-drugs are excluded from 4PL fitting. `REL50` is the fitted
4PL midpoint; `ABS50` is only reported when an absolute 50% response is defined.

### Output files

`generate` writes a compact bundle under `--output-dir`:

- `*_exact.csv` / `*_exact.rds` — exact-contract uppercase export
- `*_lowercase_adapter.rds` — lowercase adapter consistent with CORAL
- `*_truth_wells.*` / `*_truth_events.*` — latent well truth and event truth
- `*_observable_metadata.*` — metadata sidecar (operator, reagent lot, batch, etc.)
- `*_fit_diagnostics.*` — fit failures, CIs, response profile metadata
- `*_qc_diagnostics.*` — plate QC metrics and fixed-threshold flags
- `*_reference_registry.csv` — the resolved synthetic reference registry
- `*_manifest.json` — resolved config, RNG seed, session info, and assumptions

### Using simulator output in CORAL without Oracle

Set the dashboard data source to `file` and point it at the lowercase adapter:

```sh
export CORAL_DATA_SOURCE=file
export CORAL_DATA_PATH="$PWD/coral_sim/example_synthetic_coral_lowercase_adapter.rds"
Rscript scripts/dashboard.R
```

When `CORAL_DATA_SOURCE` is unset, CORAL keeps its existing Oracle behavior.

## Data source

CORAL reads its data live from the Oracle view `ADMIN.V_DATUM_DF`. Connection details are supplied through environment
variables (see `dashboard/db_connect.R`):

- `TNS_ADMIN` — path to the assembled Oracle wallet (default
  `/home/shiny/coral/wallet`)
- `ORACLE_USER` — database username
- `ORACLE_PWD` — database password
- `ORACLE_DB_ALIAS` — TNS alias to connect to

The connection requires a valid wallet (`tnsnames.ora`, `sqlnet.ora`, and
`cwallet.sso`) at `TNS_ADMIN`; the app fails fast if the wallet or any required
credential is missing.

> **Credentials.** CORAL never stores database credentials in this repository, and
> you should never add any. Supply your own values at runtime: as `-e` flags to
> `docker run` (see Quick start), or, for local runs, in a `.Renviron` file at the
> repository root. Copy `.Renviron.example` to `.Renviron` and replace the
> placeholders. `.Renviron` is git-ignored, so it will not be committed. Wherever a
> password appears in code or examples, it is a placeholder such as
> `<ORACLE_PASSWORD>`, never a real value.

For credential-free development or demos, set:

- `CORAL_DATA_SOURCE=file`
- `CORAL_DATA_PATH=/absolute/path/to/lowercase_adapter.rds` (or an uppercase exact CSV/RDS)

Data is fetched on demand:

- `fetch_experiment_data(experiment_id)` — rows for a single LIMS experiment.
- `fetch_cell_line_data(cell_line_id)` — rows for a single cell line.
- `fetch_drug_list(cell_line_info_df)` — unique drug names for the compound
  selector.

Only the columns CORAL needs are selected (see `COLS` in `db_connect.R`), and
`postprocess_rows` lowercases column names and coerces `start_date` to a `Date`.

> **Note:** every query hits the database. A manual refresh button is planned so
> the user isn't re-querying on every interaction.

### Expected columns (from `ADMIN.V_DATUM_DF`)

- **Experiment / grouping keys**
  - `experiment_id` — LIMS experiment identifier
  - `start_date` — experiment start date (converted to `Date`)
  - `culture_name`, `culture_passage` — cell line identity and passage
- **Plate / well readouts**
  - `container` — plate/container identifier (populates the plate dropdown)
  - `result` — numeric well readout
  - `meta` — well label; control wells must use `"0% Control"` and `"100% Control"`
  - `norm_result` — normalized response used for DRC fitting
  - `rg_concentration`, `rg_drug` — perturbation concentration and drug key
  - `drug_name` — populates the compound selector
- **Pre-computed QC / fit columns**
  - `cv`, `avg_cv`, `z_prime`, `ssmd` — QC metrics flagged against thresholds
  - `hill`, `min_value`, `max_value`, `rel50`, `abs50`, `rel50_lower_ci`,
    `rel50_upper_ci`, `abs50_lower_ci`, `abs50_upper_ci`,
    `rel50_extrapolate`, `rse`, `aic`, `bic` — 4PL parameters and fit diagnostics
- **Metadata displayed in the Experiment Info card**
  - `study_name`, `experiment_name`, `instrument`, `sop`, `experiment_type`, `assay_type`

Supported grouping keys for cell-line-level views (`VALID_GROUPINGS` in
`global.R`) are `experiment_id`, `start_date`, and `culture_passage`.

## Data flow

1. **Startup (`dashboard/global.R`)** — loads libraries, sources the three
   `scripts/` files and `dashboard/db_connect.R`, and sets `TNS_ADMIN`.
2. **User input (`dashboard/ui.R` → `server.R`)** — the user enters a LIMS
   experiment ID and cell line, adjusts CV / Z′ / SSMD thresholds, and clicks
   **Run Pipeline**.
3. **Data fetch (`dashboard/db_connect.R`)** — the selected experiment / cell
   line is queried live from `ADMIN.V_DATUM_DF`; the drug list is derived from
   `drug_name`.
4. **QC computation (`scripts/qc_pipeline.R`)** — the heavy `prepare_qc_data`
   step computes metrics (runs only when the pipeline is triggered), and the
   cheap `regroup_qc_metrics` step re-groups when the grouping key changes:
   - `calculate_ssmd` summarises `0% Control` vs `100% Control` wells into
     SSMD per group.
   - `calculate_drc` rebuilds 4PL curves from the stored parameters,
     predicts points, computes residuals, and returns goodness-of-fit
     metrics (R², RMSE, residual df).
5. **Flagging (`flag_qc_metrics`)** — each row is tagged `Green` / `Beige` /
   `Red` for well CV, average CV, Z′, and SSMD based on the sidebar thresholds,
   plus a combined `plate_flag`.
6. **Rendering (`scripts/plotting.R` + `dashboard/server.R`)** — results
   drive three tabs: a per-plate QC heatmap, cell-line-level plots (raw
   controls, Z′, SSMD), and compound-level plots (dose–response curves
   and RSE fit quality). Clicking a well on the QC plot updates the
   Well / Plate summary cards.
7. **Series diagnosis (`scripts/spc_diagnosis.R`)** — plain-language change
   detection, run-by-run, instead of raw p-values. results render as one consolidated
   report page per assay under the "Series Diagnosis" tab: a Current
   status/History header, stacked dot-only run charts (color is spec-based
   only — never region-type-based) with shared incident bands spanning every
   panel, and an Evidence narrative (headline, confidence + reasons, what
   changed/most consistent with/worth checking) for the sidebar-selected
   incident, with region/BIC detail in a collapsed "Advanced details"
   drawer. 
  - series diagnosis pipeline: `build_series`,
  `assess_maturity`, `detect_series` (excursion/outlier/stable/step/drift/
  variance by BIC-gated model comparison, bootstrap stability, EWMA
  agreement), `quantify_series`, `score_confidence`, `group_incidents`,
  `match_signature`, `incident_headline`/`incident_confidence`, and
  `detect_metadata_events`, plus `render_status_history_header` /
  `render_stacked_chart` / `render_evidence_narrative` /
  `render_advanced_details` / `render_events_section` (`scripts/plotting.R`)
  for the "Series Diagnosis" tab's consolidated report page.

## Tests

From the repository root, with the dependencies installed:

```sh
Rscript tests/testthat.R
```

> **TODO — known failing tests.** Two assertions in
> `tests/testthat/test-simulator-fitting.R` (lines 43–44, "compound degradation lowers
> delivered concentration and shifts apparent potency") currently fail; the other
> 133 pass. The test applies a degradation event to compound `SYN-STRONG`, which
> the simulator no longer defines, so the filtered data are empty and the
> comparisons see `NaN`/`NA`. Fix: point the test at a compound the simulator does
> define, then remove this note.

## Data availability

The three use-case datasets from the CORAL publication are in `data/UC1`,
`data/UC2` and `data/UC3`. They are **entirely synthetic**: the CORAL simulator
generated them from the `uc1-stable-campaign`, `uc2-chronic-precision-drift` and
`uc3-passage-drift` presets. They contain no experimental measurements and no
information about people. Each folder's `coral_uc_manifest.json` records the
resolved configuration, random seed and R session used to generate it.

The datasets are also archived on Zenodo:
[https://doi.org/10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX)
<!-- TODO: replace the placeholder Zenodo DOI above (both occurrences) with the real link once the deposit is published. -->

## Maintenance

CORAL is released to accompany the CORAL publication. The version archived on
Zenodo (link above) is the reference version for the manuscript; this repository
may change after it. Bug reports and questions are welcome as GitHub issues and are
handled on a best-effort basis.

## License

CORAL is released under the [MIT License](LICENSE.md).
Copyright (c) 2026 Ellison Institute, LLC.

Third-party components keep their own licenses. These include the R packages
CORAL depends on and the Oracle Instant Client that the Dockerfile downloads.
