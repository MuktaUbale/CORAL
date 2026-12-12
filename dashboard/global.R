# runs once when app starts - loading libraries, reading data, helper functions, source scripts
# shiny::runApp() runs this file with the working directory set to dashboard/,
# so the repository root is one level up. Override with CORAL_ROOT if needed.
CORAL_ROOT <- normalizePath(Sys.getenv("CORAL_ROOT", ".."), mustWork = TRUE)

# Activate renv only if it is not already active (e.g. via the root .Rprofile).
if (!nzchar(Sys.getenv("RENV_PROJECT"))) {
  Sys.setenv(RENV_PROJECT = CORAL_ROOT)
  source(file.path(CORAL_ROOT, "renv", "activate.R"))
}
library(shiny)
library(ggplot2)
library(dplyr)
library(drc)
library(purrr)
library(stringr)
library(plotly)
library(DT)
library(tibble)
library(yaml)
library(fs)
library(readxl)
library(readr)
library(tidyr)
library(R6)
library(shinyFiles)
library(tidyverse)
library(shinyWidgets)
library(jsonlite)
library(qcc)
library(changepoint)
library(zoo)

source(file.path(CORAL_ROOT, "scripts", "coral_schema.R"))
source(file.path(CORAL_ROOT, "scripts", "plotting.R"))
source(file.path(CORAL_ROOT, "scripts", "helper_functions.R"))
source(file.path(CORAL_ROOT, "scripts", "qc_pipeline.R"))
source(file.path(CORAL_ROOT, "scripts", "spc_diagnosis.R"))
source(file.path(CORAL_ROOT, "dashboard", "db_connect.R"))

Sys.setenv(TNS_ADMIN = Sys.getenv("TNS_ADMIN", "/home/shiny/coral/wallet"))
color_map <- c("Green" = "#34854C", "Beige" = "#F5CA63", "Red" = "#CD4242")
VALID_GROUPINGS <- c("experiment_id", "start_date", "culture_passage")