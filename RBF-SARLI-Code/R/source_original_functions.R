source_original_functions <- function() {
  required_file_exists(original_functions_file, "Original functions file")
  sys.source(original_functions_file, envir = .GlobalEnv)

  needed <- c("addMiss", "SumTable", "cal.nrmse", "getp", "orifc")
  missing_needed <- needed[!vapply(needed, exists, logical(1), inherits = TRUE)]
  if (length(missing_needed) > 0L) {
    stop(sprintf("Missing required original functions after source(): %s", paste(missing_needed, collapse = ", ")), call. = FALSE)
  }

  log_message("Sourced original functions from ", original_functions_file, ".")
  invisible(TRUE)
}
