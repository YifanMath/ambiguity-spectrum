# Shared checks for entry scripts. Sourcing this file performs no analysis.
workflow_root <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  markers <- c("R/workflow.R", "R/models_g_normal.R", "scripts/01_download_data.R",
               "scripts/reproduce_all.R", "README.md")
  if (!all(file.exists(file.path(path, markers))))
    stop("Not an ambiguity-spectrum project root: ", path)
  path
}
