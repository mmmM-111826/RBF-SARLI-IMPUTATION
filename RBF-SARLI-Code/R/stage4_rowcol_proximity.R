run_rowcol_for_one_dataset <- function(r, X_miss, X_true, X_rf_main, mv_value, mnar_value, dataset_name) {
  out_file <- file.path(cache_rowcol_dir, sprintf("rowcol_result_r%03d.rds", r))
  if (file.exists(out_file) && !isTRUE(force_rerun_new)) {
    return(readRDS(out_file))
  }

  started <- Sys.time()
  result <- tryCatch({
    M_test <- is.na(X_miss)
    calib <- build_calibration_masks(
      X_miss = X_miss,
      mv_value = mv_value,
      mnar_value = mnar_value,
      seed = seed_calibration_base + r
    )

    X_cal_miss <- X_miss
    X_cal_miss_mat <- as.matrix(X_cal_miss)
    X_cal_miss_mat[calib$M_cal] <- NA
    X_cal_miss <- as.data.frame(X_cal_miss_mat, stringsAsFactors = FALSE)
    rownames(X_cal_miss) <- rownames(X_miss)
    colnames(X_cal_miss) <- colnames(X_miss)
    rf_cal_obj <- missForest::missForest(X_cal_miss)
    X_rf_cal <- as.data.frame(rf_cal_obj$ximp, stringsAsFactors = FALSE)
    rownames(X_rf_cal) <- rownames(X_miss)
    colnames(X_rf_cal) <- colnames(X_miss)

    row_neighbors_cal <- compute_row_leaf_neighbors(X_rf_cal, ntree = row_ntree, top_k = K_row)
    sample_prox_cal <- compute_sample_proximity(X_rf_cal, sample_group = sample_group, ntree = sample_ntree)
    penalty_mat <- build_group_penalty_matrix(stats::setNames(sample_group, colnames(X_rf_cal)))

    valid_rc <- array(NA_real_, dim = c(length(calib$M_valid), length(alpha_grid), length(K_col_grid)))
    valid_meta <- expand.grid(alpha = alpha_grid, K_col = K_col_grid, stringsAsFactors = FALSE)
    valid_meta$abundance_rmse <- NA_real_
    valid_meta$ratio_proxy <- NA_real_
    valid_meta$passed_guard <- FALSE

    valid_idx_mat <- arrayInd(calib$M_valid, .dim = dim(X_cal_miss))
    rf_valid_pred <- as.matrix(X_rf_cal)[calib$M_valid]
    rf_valid_true <- as.matrix(X_true)[calib$M_valid]
    rf_valid_rmse <- rmse_vec(rf_valid_pred, rf_valid_true)

    combo_counter <- 0L
    for (k_idx in seq_along(K_col_grid)) {
      k_col <- K_col_grid[k_idx]
      col_neighbors_cal <- prepare_top_col_neighbors(sample_prox_cal, penalty_mat, k_col = k_col)
      row_vals <- numeric(length(calib$M_valid))
      row_has_neighbor <- logical(length(calib$M_valid))
      row_fallback_flags <- logical(length(calib$M_valid))
      col_vals <- numeric(length(calib$M_valid))
      col_rf_fallback_flags <- logical(length(calib$M_valid))
      col_row_fallback_flags <- logical(length(calib$M_valid))

      for (m in seq_len(nrow(valid_idx_mat))) {
        i <- valid_idx_mat[m, 1]
        j <- valid_idx_mat[m, 2]
        row_imp <- row_impute_value(i, j, row_neighbors_cal, X_cal_miss, X_rf_cal)
        row_vals[m] <- row_imp$value
        row_has_neighbor[m] <- row_imp$has_neighbor
        row_fallback_flags[m] <- row_imp$used_fallback

        col_imp <- col_impute_value(i, j, col_neighbors_cal, X_cal_miss, row_imp$value, row_imp$has_neighbor, X_rf_cal)
        col_vals[m] <- col_imp$value
        col_rf_fallback_flags[m] <- col_imp$used_rf_fallback
        col_row_fallback_flags[m] <- col_imp$used_col_fallback
      }

      for (a_idx in seq_along(alpha_grid)) {
        combo_counter <- combo_counter + 1L
        alpha <- alpha_grid[a_idx]
        pred_valid <- alpha * row_vals + (1 - alpha) * col_vals
        valid_meta$abundance_rmse[combo_counter] <- rmse_vec(pred_valid, rf_valid_true)
        affected_rows <- unique(valid_idx_mat[, 1])
        true_ref_matrix <- as.data.frame(X_rf_cal, stringsAsFactors = FALSE)
        true_ref_matrix[calib$M_valid] <- as.matrix(X_true)[calib$M_valid]
        pred_ref_matrix <- as.data.frame(X_rf_cal, stringsAsFactors = FALSE)
        pred_ref_matrix[calib$M_valid] <- pred_valid
        valid_meta$ratio_proxy[combo_counter] <- compute_ratio_proxy(true_ref_matrix, pred_ref_matrix, affected_rows = affected_rows)
      }
    }

    valid_meta$passed_guard <- valid_meta$abundance_rmse <= rf_guard_multiplier * rf_valid_rmse
    candidate_idx <- which(valid_meta$passed_guard)
    if (length(candidate_idx) > 0L) {
      ord <- order(valid_meta$ratio_proxy[candidate_idx], -valid_meta$alpha[candidate_idx], valid_meta$K_col[candidate_idx])
      best_idx <- candidate_idx[ord[1]]
    } else {
      ord <- order(valid_meta$abundance_rmse, -valid_meta$alpha, valid_meta$K_col)
      best_idx <- ord[1]
    }

    alpha_selected <- valid_meta$alpha[best_idx]
    K_col_selected <- valid_meta$K_col[best_idx]

    row_neighbors_main <- compute_row_leaf_neighbors(X_rf_main, ntree = row_ntree, top_k = K_row)
    sample_prox_main <- compute_sample_proximity(X_rf_main, sample_group = sample_group, ntree = sample_ntree)
    col_neighbors_main <- prepare_top_col_neighbors(sample_prox_main, penalty_mat, k_col = K_col_selected)

    test_idx_mat <- arrayInd(which(M_test), .dim = dim(X_miss))
    final_values <- numeric(nrow(test_idx_mat))
    row_fallback_count <- 0L
    col_fallback_count <- 0L
    both_fallback_to_RF_count <- 0L

    for (m in seq_len(nrow(test_idx_mat))) {
      i <- test_idx_mat[m, 1]
      j <- test_idx_mat[m, 2]
      row_imp <- row_impute_value(i, j, row_neighbors_main, X_miss, X_rf_main)
      if (row_imp$used_fallback) {
        row_fallback_count <- row_fallback_count + 1L
      }
      col_imp <- col_impute_value(i, j, col_neighbors_main, X_miss, row_imp$value, row_imp$has_neighbor, X_rf_main)
      if (col_imp$used_col_fallback) {
        col_fallback_count <- col_fallback_count + 1L
      }
      if (col_imp$used_rf_fallback) {
        both_fallback_to_RF_count <- both_fallback_to_RF_count + 1L
      }
      final_values[m] <- alpha_selected * row_imp$value + (1 - alpha_selected) * col_imp$value
    }

    X_final <- X_rf_main
    X_final_mat <- as.matrix(X_final)
    X_final_mat[M_test] <- final_values
    X_final <- as.data.frame(X_final_mat, stringsAsFactors = FALSE)
    rownames(X_final) <- rownames(X_rf_main)
    colnames(X_final) <- colnames(X_rf_main)
    if (anyNA(X_final)) {
      stop("X_final still contains NA after row/column proximity imputation.", call. = FALSE)
    }

    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    list(
      r = r,
      dataset_name = dataset_name,
      X_final = X_final,
      alpha_selected = alpha_selected,
      K_col_selected = K_col_selected,
      K_row = K_row,
      valid_abundance_rmse = valid_meta$abundance_rmse[best_idx],
      valid_ratio_proxy = valid_meta$ratio_proxy[best_idx],
      rf_valid_rmse = rf_valid_rmse,
      passed_guard = valid_meta$passed_guard[best_idx],
      selection_table = valid_meta,
      calibration_info = calib,
      row_fallback_count = row_fallback_count,
      col_fallback_count = col_fallback_count,
      both_fallback_to_RF_count = both_fallback_to_RF_count,
      time_new = elapsed,
      success = TRUE,
      error = NULL
    )
  }, error = function(err) {
    write_error_log("rowcol", r, dataset_name, err)
    list(
      r = r,
      dataset_name = dataset_name,
      X_final = NULL,
      alpha_selected = NA_real_,
      K_col_selected = NA_integer_,
      K_row = K_row,
      valid_abundance_rmse = NA_real_,
      valid_ratio_proxy = NA_real_,
      rf_valid_rmse = NA_real_,
      passed_guard = FALSE,
      selection_table = NULL,
      calibration_info = NULL,
      row_fallback_count = NA_integer_,
      col_fallback_count = NA_integer_,
      both_fallback_to_RF_count = NA_integer_,
      time_new = NA_real_,
      success = FALSE,
      error = conditionMessage(err)
    )
  })

  save_rds_safely(result, out_file)
  result
}

run_stage4_rowcol_proximity <- function() {
  ensure_dir(cache_rowcol_dir)
  ensure_dir(cache_logs_dir)

  missing_env <- load_missing_workspace()
  stage1_env <- load_stage1_workspace()
  rf_env <- load_rf_workspace()

  ion <- stage1_env$ion
  ion_miss <- missing_env$ion_miss
  dataset_info <- missing_env$dataset_info
  ion_rf <- rf_env$ion_rf
  rf_status_table <- rf_env$rf_status_table

  if (!all(rf_status_table$success)) {
    stop("Stage 4 requires all RF baseline datasets to succeed.", call. = FALSE)
  }

  existing_files <- list.files(cache_rowcol_dir, pattern = "^rowcol_result_r[0-9]{3}\\.rds$", full.names = TRUE)
  if (length(existing_files) > 0L && !isTRUE(force_rerun_new)) {
    rowcol_results <- vector("list", length(ion_miss))
    for (file in existing_files) {
      obj <- readRDS(file)
      if (!is.null(obj$r) && obj$r >= 1L && obj$r <= length(ion_miss)) {
        rowcol_results[[obj$r]] <- obj
      }
    }
    missing_idx <- which(vapply(rowcol_results, is.null, logical(1)))
  } else {
    rowcol_results <- vector("list", length(ion_miss))
    missing_idx <- seq_along(ion_miss)
  }

  if (length(missing_idx) > 0L) {
    log_message("Stage 4 will compute ", length(missing_idx), " dataset(s) and reuse ", length(ion_miss) - length(missing_idx), " cached rowcol result(s).")

    if (workers <= 1L || length(missing_idx) == 1L) {
      computed_results <- lapply(missing_idx, function(r) {
        run_rowcol_for_one_dataset(r, ion_miss[[r]], ion, ion_rf[[r]], dataset_info$mv[r], dataset_info$mnar[r], dataset_info$dataset_name[r])
      })
    } else {
      cl <- parallel::makeCluster(workers)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterSetRNGStream(cl, iseed = seed_rowcol_base)
      parallel::clusterEvalQ(cl, {library(missForest); library(randomForest)})
      parallel::clusterExport(cl, varlist = c(
        "ion_miss", "ion", "ion_rf", "dataset_info", "cache_rowcol_dir", "cache_logs_dir", "force_rerun_new",
        "run_rowcol_for_one_dataset", "build_calibration_masks", "compute_row_leaf_neighbors", "compute_sample_proximity",
        "prepare_top_col_neighbors", "row_impute_value", "col_impute_value", "build_group_penalty_matrix",
        "extract_terminal_nodes", "build_topk_neighbors_from_nodes",
        "save_rds_safely", "write_error_log", "seed_calibration_base", "alpha_grid", "K_col_grid", "K_row",
        "sample_group", "rf_guard_multiplier", "row_ntree", "sample_ntree", "rmse_vec", "compute_ratio_proxy",
        "cal_rate", "valid_fraction"
      ), envir = environment())
      computed_results <- parallel::parLapply(cl, missing_idx, function(r) {
        run_rowcol_for_one_dataset(r, ion_miss[[r]], ion, ion_rf[[r]], dataset_info$mv[r], dataset_info$mnar[r], dataset_info$dataset_name[r])
      })
    }

    for (res in computed_results) {
      rowcol_results[[res$r]] <- res
    }

    if (isTRUE(force_rerun_new)) {
      files_after_compute <- list.files(cache_rowcol_dir, pattern = "^rowcol_result_r[0-9]{3}\\.rds$", full.names = TRUE)
      rowcol_results <- vector("list", length(ion_miss))
      for (file in files_after_compute) {
        obj <- readRDS(file)
        if (!is.null(obj$r) && obj$r >= 1L && obj$r <= length(ion_miss)) {
          rowcol_results[[obj$r]] <- obj
        }
      }
    }
  } else {
    log_message("Stage 4 cache found for all 90 datasets; reusing saved rowcol result files.")
  }

  if (any(vapply(rowcol_results, is.null, logical(1)))) {
    stop("Stage 4 aggregation found missing rowcol result objects after compute/reload.", call. = FALSE)
  }

  ion_rowcol <- vector("list", length(rowcol_results))
  time_new <- rep(NA_real_, length(rowcol_results))
  rowcol_status_table <- dataset_info[, c("r", "dataset_name", "mv", "mnar", "rep")]
  rowcol_status_table$success <- FALSE
  rowcol_status_table$error <- NA_character_
  alpha_selected <- rep(NA_real_, length(rowcol_results))
  K_col_selected <- rep(NA_integer_, length(rowcol_results))
  fallback_summary <- data.frame(
    r = dataset_info$r,
    dataset_name = dataset_info$dataset_name,
    row_fallback_count = NA_integer_,
    col_fallback_count = NA_integer_,
    both_fallback_to_RF_count = NA_integer_
  )

  for (i in seq_along(rowcol_results)) {
    rowcol_status_table$success[i] <- isTRUE(rowcol_results[[i]]$success)
    rowcol_status_table$error[i] <- if (isTRUE(rowcol_results[[i]]$success)) NA_character_ else rowcol_results[[i]]$error
    ion_rowcol[[i]] <- rowcol_results[[i]]$X_final
    time_new[i] <- rowcol_results[[i]]$time_new
    alpha_selected[i] <- rowcol_results[[i]]$alpha_selected
    K_col_selected[i] <- rowcol_results[[i]]$K_col_selected
    fallback_summary$row_fallback_count[i] <- rowcol_results[[i]]$row_fallback_count
    fallback_summary$col_fallback_count[i] <- rowcol_results[[i]]$col_fallback_count
    fallback_summary$both_fallback_to_RF_count[i] <- rowcol_results[[i]]$both_fallback_to_RF_count
  }
  names(ion_rowcol) <- names(ion_miss)

  save(ion_rowcol, time_new, rowcol_status_table, alpha_selected, K_col_selected, fallback_summary, rowcol_results, file = rowcol_aggregate_file)
  log_message("Stage 4 completed. ROWCOL successes = ", sum(rowcol_status_table$success), "/", nrow(rowcol_status_table), ".")
  invisible(rowcol_aggregate_file)
}
