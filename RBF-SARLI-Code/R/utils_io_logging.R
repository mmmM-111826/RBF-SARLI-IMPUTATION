ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

log_message <- function(..., append = TRUE) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  log_file <- file.path(cache_logs_dir, "pipeline.log")
  cat(msg, "\n", file = log_file, append = append)
}

write_error_log <- function(prefix, r, dataset_name, err) {
  file <- file.path(cache_logs_dir, sprintf("%s_error_r%03d.txt", prefix, r))
  lines <- c(
    sprintf("timestamp: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("r: %03d", r),
    sprintf("dataset_name: %s", dataset_name),
    sprintf("error: %s", conditionMessage(err))
  )
  writeLines(lines, con = file)
  invisible(file)
}

save_rds_safely <- function(object, file) {
  saveRDS(object, file = file)
  invisible(file)
}

load_stage1_workspace <- function() {
  env <- new.env(parent = emptyenv())
  load(stage1_file, envir = env)
  env
}

load_missing_workspace <- function() {
  env <- new.env(parent = emptyenv())
  load(missing_file, envir = env)
  env
}

load_rf_workspace <- function() {
  env <- new.env(parent = emptyenv())
  load(rf_aggregate_file, envir = env)
  env
}

load_rowcol_workspace <- function() {
  env <- new.env(parent = emptyenv())
  load(rowcol_aggregate_file, envir = env)
  env
}

required_file_exists <- function(path, label) {
  if (!file.exists(path)) {
    stop(sprintf("%s not found: %s", label, path), call. = FALSE)
  }
  invisible(TRUE)
}
