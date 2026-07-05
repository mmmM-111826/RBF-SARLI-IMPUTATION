# Run this script from the repository root.
.get_repo_root <- function() {
  if (file.exists("config.R")) return(normalizePath(getwd(), winslash = "/", mustWork = FALSE))
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_file <- sub("^--file=", "", file_arg[1])
    return(normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = FALSE))
  }
  stop("Please run this script from the repository root, or setwd() to the repository root before source().", call. = FALSE)
}
repo_root <- .get_repo_root()
source(file.path(repo_root, "config.R"))
source(file.path(code_dir, "utils_io_logging.R"))
source(file.path(code_dir, "source_original_functions.R"))
source(file.path(code_dir, "utils_metrics.R"))
source(file.path(code_dir, "utils_proximity.R"))
source(file.path(code_dir, "stage1_prepare_ion.R"))
source(file.path(code_dir, "stage2_generate_missing.R"))
source(file.path(code_dir, "stage3_run_rf_baseline.R"))
source(file.path(code_dir, "stage4_rowcol_proximity.R"))
source(file.path(code_dir, "stage5_evaluate.R"))
source(file.path(code_dir, "export_outputs.R"))
for (dir_path in c(project_root, data_dir, cache_dir, cache_stage1_dir, cache_missing_dir, cache_rf_dir, cache_rowcol_dir, cache_logs_dir, results_dir, figures_dir, results_rf_dir, results_rbf_sarli_dir, results_lasso_dir, results_rf_knn_xgb_dir)) ensure_dir(dir_path)

install_if_missing <- function(pkgs) {
  installed <- rownames(installed.packages())
  missing <- pkgs[!pkgs %in% installed]
  if (length(missing) > 0L) install.packages(missing, repos = "https://cloud.r-project.org")
}
install_if_missing(required_packages)
invisible(lapply(required_packages, require, character.only = TRUE))
source_original_functions()
run_stage1_prepare_ion()
run_stage2_generate_missing()
run_stage3_rf_baseline()
run_stage4_rowcol_proximity()
run_stage5_evaluate()
run_export_outputs()
log_message("RF-RowCol pipeline finished successfully.")
