# Ensure the yaml package is installed: install.packages("yaml")
library(yaml)

load_config <- function() {
  potential_paths <- c(
    "config/global_settings.yaml",
    "../config/global_settings.yaml",
    "../../config/global_settings.yaml"
  )
  
  config_path <- NULL
  for (p in potential_paths) {
    if (file.exists(p)) {
      config_path <- p
      break
    }
  }
  
  if (is.null(config_path)) {
    stop("Could not find config/global_settings.yaml. Make sure your working directory is set correctly.")
  }
  
  config <- yaml::read_yaml(config_path)
  
  # Get absolute project root path
  project_root <- normalizePath(dirname(dirname(config_path)))
  
  # Convert relative paths in DIRECTORIES to absolute paths
  if ("DIRECTORIES" %in% names(config)) {
    for (key in names(config$DIRECTORIES)) {
      val <- config$DIRECTORIES[[key]]
      if (is.character(val)) {
        config$DIRECTORIES[[key]] <- file.path(project_root, val)
      }
    }
  }
  
  return(config)
}
