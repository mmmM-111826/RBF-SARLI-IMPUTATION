run_stage1_prepare_ion <- function() {
  ensure_dir(cache_stage1_dir)
  if (file.exists(stage1_file) && !isTRUE(force_rerun_stage1)) {
    log_message("Stage 1 cache found, reusing ", stage1_file)
    return(invisible(stage1_file))
  }

  required_file_exists(excel_file, "Input Excel file")
  required_file_exists(original_generation_file, "Original generation script")

  ion_raw <- openxlsx::read.xlsx(excel_file)
  rownames(ion_raw) <- ion_raw$ID
  protein_ids <- rownames(ion_raw)
  ion <- ion_raw[, c(-1, -2), drop = FALSE]
  ion <- ion[, seq_len(32), drop = FALSE]
  colnames(ion) <- sample_names_expected
  ion[ion <= 10] <- NA
  ion <- ion[rowSums(is.na(ion)) == 0, , drop = FALSE]
  species_vec <- compute_species_vec(rownames(ion))
  protein_ids <- rownames(ion)

  if (anyNA(ion)) {
    stop("Stage 1 produced ion with NA values.", call. = FALSE)
  }
  if (ncol(ion) != 32L) {
    stop("Stage 1 ion does not have 32 sample columns.", call. = FALSE)
  }

  sessionInfo_stage1 <- utils::capture.output(sessionInfo())
  save(ion, species_vec, protein_ids, sessionInfo_stage1, file = stage1_file)
  log_message("Stage 1 completed. ion dimension = ", nrow(ion), " x ", ncol(ion), ".")
  invisible(stage1_file)
}
