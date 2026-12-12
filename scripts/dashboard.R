# Launcher for running the app from a clone. Run from the repository root:
#   Rscript scripts/dashboard.R
# or set CORAL_ROOT to the repository path. The Dockerfile runs the app directly.
coral_root <- normalizePath(Sys.getenv("CORAL_ROOT", "."), mustWork = TRUE)
shiny::runApp(file.path(coral_root, "dashboard"))
