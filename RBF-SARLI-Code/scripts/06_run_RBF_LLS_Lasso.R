options(stringsAsFactors = FALSE)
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

function_file <- original_functions_file
v1_result_dir <- results_rf_dir
v2_result_dir <- results_rbf_sarli_dir
full_kernel_dir <- file.path(v2_result_dir, "restored_kernel_objects", "full_kernel_cache")
output_root_dir <- results_lasso_dir
pseudo_generation_version <- "v2_fixed_MNAR_ratio"
experiment_version <- "RBF_LLS_Lasso"
shared_validation_cache_dir <- file.path(output_root_dir, "shared_validation_cache")
run_manifest_file <- file.path(output_root_dir, "latest_run_dir.txt")
latest_run_dir <- if (file.exists(run_manifest_file)) trimws(readLines(run_manifest_file, warn = FALSE, n = 1)) else ""
resolve_run_dir <- function() {
  env_run_dir <- trimws(Sys.getenv("RBF_LLS_LASSO_RUN_DIR", unset = ""))
  if (nzchar(env_run_dir)) return(env_run_dir)
  file.path(output_root_dir, paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
}
run_dir <- resolve_run_dir()
log_dir <- file.path(run_dir, "00_logs")
param_dir <- file.path(run_dir, "01_params")
validation_cache_dir <- shared_validation_cache_dir
imputed_dir <- file.path(run_dir, "02_imputed")
metrics_dir <- file.path(run_dir, "03_metrics")
summary_dir <- file.path(run_dir, "04_summary")

original_rf_rdata <- rf_aggregate_file
main_log_file <- file.path(log_dir, "RBF_LLS_Lasso_main.log")

required_packages <- c("missForest", "glmnet")

check_and_load_packages <- function(pkgs) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop("Missing required packages: ", paste(missing_pkgs, collapse = ", "))
  }
  for (pkg in pkgs) {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

ensure_parent_dir <- function(path) {
  ensure_dir(dirname(path))
}

timestamp_string <- function() format(Sys.time(), "%Y%m%d_%H%M%S")

backup_existing <- function(path) {
  if (file.exists(path)) {
    backup_path <- paste0(path, ".bak_", timestamp_string())
    ok <- file.copy(path, backup_path, overwrite = FALSE)
    if (!ok) warning(sprintf("Failed to create backup for %s", path))
  }
}

write_csv_safe <- function(df, path) {
  if ("repeat_id" %in% names(df)) names(df)[names(df) == "repeat_id"] <- "repeat"
  ensure_parent_dir(path)
  backup_existing(path)
  utils::write.csv(df, path, row.names = FALSE, na = "")
  invisible(path)
}

write_run_manifest <- function() {
  ensure_dir(output_root_dir)
  writeLines(run_dir, run_manifest_file, useBytes = TRUE)
}

main_log_message <- function(...) {
  ensure_parent_dir(main_log_file)
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = " "))
  cat(msg, "\n")
  cat(msg, "\n", file = main_log_file, append = TRUE)
}

case_log_file <- function(matrix_id) file.path(log_dir, sprintf("case_%03d.log", as.integer(matrix_id)))

case_log_message <- function(matrix_id, ...) {
  path <- case_log_file(matrix_id)
  ensure_parent_dir(path)
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | case ", sprintf("%03d", as.integer(matrix_id)), " | ", paste(..., collapse = " "))
  cat(msg, "\n")
  cat(msg, "\n", file = path, append = TRUE)
}

build_meta_table <- function(mv, mnar, idx) {
  data.frame(matrix_id = seq_along(mv), MV = mv, MNAR = mnar, repeat_id = idx, stringsAsFactors = FALSE)
}

parse_target_ids <- function(x, max_id = 90) {
  x <- trimws(x)
  if (!nzchar(x)) return(seq_len(max_id))
  parts <- unlist(strsplit(x, ",", fixed = TRUE))
  ids <- integer(0)
  for (p in parts) {
    p <- trimws(p)
    if (grepl("^[0-9]+:[0-9]+$", p)) {
      lr <- as.integer(strsplit(p, ":", fixed = TRUE)[[1]])
      ids <- c(ids, seq(lr[1], lr[2]))
    } else {
      ids <- c(ids, suppressWarnings(as.integer(p)))
    }
  }
  ids <- ids[is.finite(ids) & !is.na(ids) & ids >= 1 & ids <= max_id]
  sort(unique(ids))
}

load_main_inputs_strict <- function() {
  if (!file.exists(original_rf_rdata)) {
    stop("缺少已有初始结果 original_RF_reproduced_results.RData，禁止重新运行 RF/missForest。")
  }
  e <- new.env(parent = baseenv())
  nm <- load(original_rf_rdata, envir = e)
  required <- c("ion", "ion_miss", "ion_rf", "mv", "mnar", "idx")
  miss <- setdiff(required, nm)
  if (length(miss) > 0) {
    stop("original_RF_reproduced_results.RData 缺少对象: ", paste(miss, collapse = ", "))
  }
  e
}

load_full_kernel_cache_strict <- function(matrix_id) {
  path <- file.path(full_kernel_dir, sprintf("matrix_%03d_full_kernel_cache.RData", as.integer(matrix_id)))
  if (!file.exists(path)) {
    stop("缺少已有 sim_mat/kernel cache 文件。禁止在 RBF_LLS_Lasso 脚本中重新计算 RBF 相似性: ", path)
  }
  e <- new.env(parent = baseenv())
  nm <- load(path, envir = e)
  if (!"full_kernel_cache" %in% nm) stop("full_kernel_cache 对象缺失: ", path)
  obj <- get("full_kernel_cache", envir = e)
  needed <- c("D_full", "D_group")
  miss <- setdiff(needed, names(obj))
  if (length(miss) > 0) stop("full_kernel_cache 缺少字段: ", paste(miss, collapse = ", "))
  obj
}

extract_sigma_pair <- function(kernel_cache) {
  sigma_full <- if (!is.null(kernel_cache$sigma_full)) kernel_cache$sigma_full else kernel_cache$best_sigma_full_final
  sigma_group <- if (!is.null(kernel_cache$sigma_group)) kernel_cache$sigma_group else kernel_cache$best_sigma_group_final
  if (!is.finite(sigma_full) || sigma_full <= 0) stop("kernel cache 缺少有效 sigma_full")
  if (!is.finite(sigma_group) || sigma_group <= 0) stop("kernel cache 缺少有效 sigma_group")
  list(sigma_full = sigma_full, sigma_group = sigma_group)
}

restore_similarity_matrix_from_cache <- function(kernel_cache) {
  sigma_pair <- extract_sigma_pair(kernel_cache)
  sim_mat <- exp(-(kernel_cache$D_full^2) / (2 * sigma_pair$sigma_full^2) - (kernel_cache$D_group^2) / (2 * sigma_pair$sigma_group^2))
  sim_mat[!is.finite(sim_mat)] <- 0
  diag(sim_mat) <- 1
  sim_mat
}

build_neighbor_order <- function(sim_mat, K_max) {
  neighbor_order <- vector("list", nrow(sim_mat))
  for (i in seq_len(nrow(sim_mat))) {
    sim_vec <- sim_mat[i, ]
    sim_vec[i] <- -Inf
    ord <- order(sim_vec, decreasing = TRUE)
    ord <- ord[is.finite(sim_vec[ord])]
    neighbor_order[[i]] <- head(ord, K_max)
  }
  neighbor_order
}

init_counter_env <- function() {
  e <- new.env(parent = emptyenv())
  e$validation_fallback_count <- 0L
  e$final_fallback_count <- 0L
  e$lasso_fit_failures <- 0L
  e$pred_failures <- 0L
  e$validation_missing_count <- 0L
  e$real_missing_count <- 0L
  e$used_cached_validation <- FALSE
  e$used_cached_full_kernel <- TRUE
  e$used_cached_X_init <- TRUE
  e
}

compute_validation_abundance_nrmse <- function(pred, truth) {
  if (length(truth) == 0) return(NA_real_)
  denom <- stats::sd(truth)
  if (!is.finite(denom) || denom == 0) denom <- 1e-8
  sqrt(mean((pred - truth)^2)) / denom
}

compute_true_ratio_from_truth <- function(X_completed, truth_df, sumtable_fn) {
  X_true_ratio <- X_completed
  if (nrow(truth_df) > 0) {
    idx <- cbind(truth_df$row_index, truth_df$col_index)
    X_true_ratio[idx] <- truth_df$true_value
  }
  sumtable_fn(X_true_ratio)
}

compute_validation_ratio_nrmse <- function(X_train, X_init_train, pseudo_truth, predicted_values, st_true_ratio, sumtable_fn, cal_nrmse_fn) {
  row_idx <- pseudo_truth$row_index
  col_idx <- pseudo_truth$col_index
  X_pred_ratio <- X_init_train
  obs <- !is.na(X_train)
  X_pred_ratio[obs] <- X_train[obs]
  X_pred_ratio[cbind(row_idx, col_idx)] <- predicted_values
  st_pred <- sumtable_fn(X_pred_ratio)
  ratio_vals <- c(
    cal_nrmse_fn(st_true_ratio$FC.B.A, st_pred$FC.B.A),
    cal_nrmse_fn(st_true_ratio$FC.C.A, st_pred$FC.C.A),
    cal_nrmse_fn(st_true_ratio$FC.D.A, st_pred$FC.D.A)
  )
  mean(ratio_vals, na.rm = TRUE)
}

compute_validation_true_ratio <- function(X_train, X_init, pseudo_truth, sumtable_fn) {
  X_true_ratio <- X_init
  obs <- !is.na(X_train)
  X_true_ratio[obs] <- X_train[obs]
  if (!is.null(pseudo_truth) && nrow(pseudo_truth) > 0) {
    X_true_ratio[cbind(pseudo_truth$row_index, pseudo_truth$col_index)] <- pseudo_truth$true_value
  }
  sumtable_fn(X_true_ratio)
}

predict_lasso_for_row <- function(i, target_cols, X_obs, X_init, sim_mat, K, lambda_grid, neighbor_order = NULL, counters_env = NULL) {
  if (length(target_cols) == 0) {
    return(list(pred_matrix = matrix(numeric(0), nrow = 0, ncol = length(lambda_grid)), used_fallback = integer(0)))
  }
  if (!is.null(neighbor_order)) {
    nei <- head(neighbor_order[[i]], K)
  } else {
    sim_vec <- sim_mat[i, ]
    sim_vec[i] <- -Inf
    ord <- order(sim_vec, decreasing = TRUE)
    ord <- ord[is.finite(sim_vec[ord])]
    nei <- head(ord, K)
  }
  obs_cols <- which(!is.na(X_obs[i, ]))
  fallback_vec <- rep(FALSE, length(target_cols))

  neighbor_mean_fallback <- function(cols) {
    vals <- vapply(cols, function(j) {
      v <- as.numeric(X_init[nei, j])
      v <- v[is.finite(v)]
      if (length(v) > 0) mean(v) else NA_real_
    }, numeric(1))
    vals
  }
  row_mean_fallback <- mean(as.numeric(X_obs[i, obs_cols]), na.rm = TRUE)
  if (!is.finite(row_mean_fallback)) row_mean_fallback <- NA_real_
  rf_fallback <- as.numeric(X_init[i, target_cols])

  if (length(obs_cols) < 3 || length(nei) < 2) {
    neigh_vals <- neighbor_mean_fallback(target_cols)
    base_vals <- neigh_vals
    bad <- !is.finite(base_vals)
    if (any(bad) && is.finite(row_mean_fallback)) base_vals[bad] <- row_mean_fallback
    bad <- !is.finite(base_vals)
    base_vals[bad] <- rf_fallback[bad]
    pred_matrix <- matrix(rep(base_vals, each = length(lambda_grid)), nrow = length(target_cols), byrow = FALSE)
    fallback_vec[] <- TRUE
    if (!is.null(counters_env)) counters_env$pred_failures <- counters_env$pred_failures + length(target_cols)
    return(list(pred_matrix = pred_matrix, used_fallback = fallback_vec))
  }

  A_obs <- t(X_init[nei, obs_cols, drop = FALSE])
  y_obs <- as.numeric(X_obs[i, obs_cols])
  A_miss <- t(X_init[nei, target_cols, drop = FALSE])
  colnames(A_obs) <- paste0("V", seq_len(ncol(A_obs)))
  colnames(A_miss) <- colnames(A_obs)

  sds <- apply(A_obs, 2, sd, na.rm = TRUE)
  keep <- which(is.finite(sds) & sds > 1e-8)
  if (length(keep) > 0) {
    keep <- keep[apply(A_miss[, keep, drop = FALSE], 2, function(v) all(is.finite(v)))]
  }
  A_obs <- A_obs[, keep, drop = FALSE]
  A_miss <- A_miss[, keep, drop = FALSE]

  if (ncol(A_obs) < 1 || nrow(A_obs) < 3) {
    neigh_vals <- neighbor_mean_fallback(target_cols)
    base_vals <- neigh_vals
    bad <- !is.finite(base_vals)
    if (any(bad) && is.finite(row_mean_fallback)) base_vals[bad] <- row_mean_fallback
    bad <- !is.finite(base_vals)
    base_vals[bad] <- rf_fallback[bad]
    pred_matrix <- matrix(rep(base_vals, each = length(lambda_grid)), nrow = length(target_cols), byrow = FALSE)
    fallback_vec[] <- TRUE
    if (!is.null(counters_env)) counters_env$pred_failures <- counters_env$pred_failures + length(target_cols)
    return(list(pred_matrix = pred_matrix, used_fallback = fallback_vec))
  }

  A_obs <- as.matrix(A_obs)
  A_miss <- as.matrix(A_miss)
  fit <- tryCatch(
    glmnet::glmnet(
      x = A_obs,
      y = y_obs,
      alpha = 1,
      lambda = lambda_grid,
      family = "gaussian",
      intercept = TRUE,
      standardize = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    neigh_vals <- neighbor_mean_fallback(target_cols)
    base_vals <- neigh_vals
    bad <- !is.finite(base_vals)
    if (any(bad) && is.finite(row_mean_fallback)) base_vals[bad] <- row_mean_fallback
    bad <- !is.finite(base_vals)
    base_vals[bad] <- rf_fallback[bad]
    pred_matrix <- matrix(rep(base_vals, each = length(lambda_grid)), nrow = length(target_cols), byrow = FALSE)
    fallback_vec[] <- TRUE
    if (!is.null(counters_env)) {
      counters_env$lasso_fit_failures <- counters_env$lasso_fit_failures + 1L
      counters_env$pred_failures <- counters_env$pred_failures + length(target_cols)
    }
    return(list(pred_matrix = pred_matrix, used_fallback = fallback_vec))
  }

  pred_matrix <- tryCatch(
    predict(fit, newx = A_miss, s = lambda_grid),
    error = function(e) NULL
  )
  if (is.null(pred_matrix)) {
    neigh_vals <- neighbor_mean_fallback(target_cols)
    base_vals <- neigh_vals
    bad <- !is.finite(base_vals)
    if (any(bad) && is.finite(row_mean_fallback)) base_vals[bad] <- row_mean_fallback
    bad <- !is.finite(base_vals)
    base_vals[bad] <- rf_fallback[bad]
    pred_matrix <- matrix(rep(base_vals, each = length(lambda_grid)), nrow = length(target_cols), byrow = FALSE)
    fallback_vec[] <- TRUE
    if (!is.null(counters_env)) counters_env$pred_failures <- counters_env$pred_failures + length(target_cols)
    return(list(pred_matrix = pred_matrix, used_fallback = fallback_vec))
  }

  pred_matrix <- as.matrix(pred_matrix)
  if (nrow(pred_matrix) != length(target_cols)) pred_matrix <- t(pred_matrix)
  neigh_vals <- neighbor_mean_fallback(target_cols)
  for (rr in seq_len(nrow(pred_matrix))) {
    bad <- !is.finite(pred_matrix[rr, ])
    if (any(bad)) {
      fill_val <- neigh_vals[rr]
      if (!is.finite(fill_val)) fill_val <- row_mean_fallback
      if (!is.finite(fill_val)) fill_val <- rf_fallback[rr]
      pred_matrix[rr, bad] <- fill_val
      fallback_vec[rr] <- TRUE
    }
  }
  if (!is.null(counters_env)) counters_env$pred_failures <- counters_env$pred_failures + sum(fallback_vec)
  list(pred_matrix = pred_matrix, used_fallback = fallback_vec)
}

sample_positions_with_constraint <- function(candidate_idx, weights = NULL, n_select, row_obs_count, min_obs_after_mask) {
  if (n_select <= 0 || nrow(candidate_idx) == 0) return(matrix(numeric(0), ncol = 2))
  available <- seq_len(nrow(candidate_idx))
  selected <- list()
  working_obs_count <- row_obs_count
  while (length(selected) < n_select && length(available) > 0) {
    prob <- if (is.null(weights)) {
      rep(1 / length(available), length(available))
    } else {
      tmp_w <- weights[available]
      tmp_w[!is.finite(tmp_w) | tmp_w <= 0] <- 1e-8
      tmp_w / sum(tmp_w)
    }
    pick_pos <- sample(available, size = 1, replace = FALSE, prob = prob)
    row_idx <- candidate_idx[pick_pos, 1]
    if ((working_obs_count[row_idx] - 1) >= min_obs_after_mask) {
      selected[[length(selected) + 1L]] <- candidate_idx[pick_pos, , drop = FALSE]
      working_obs_count[row_idx] <- working_obs_count[row_idx] - 1
    }
    available <- setdiff(available, pick_pos)
  }
  if (length(selected) == 0) return(matrix(numeric(0), ncol = 2))
  do.call(rbind, selected)
}

make_pseudo_validation_sets_v2_fixed_MNAR_ratio <- function(X_miss, matrix_id, mv_r, mnar_r, repeat_id, B = 3, pseudo_rate = 0.05, min_obs_after_mask = 3, base_seed = 123, max_val_per_set = 3000) {
  all_sets <- vector("list", B)

  for (b in seq_len(B)) {
    ini_seed <- base_seed + as.integer(matrix_id) * 100 + as.integer(b)
    set.seed(ini_seed)
    seeds <- sample(1:10000, 20)

    row_obs_count <- rowSums(!is.na(X_miss))
    obs_idx <- which(!is.na(X_miss), arr.ind = TRUE)
    eligible_mask <- row_obs_count[obs_idx[, 1]] > min_obs_after_mask
    eligible_positions <- obs_idx[eligible_mask, , drop = FALSE]
    excluded_due_to_min_obs <- sum(!eligible_mask)
    planned_n_val <- floor(pseudo_rate * nrow(eligible_positions))
    planned_n_val <- min(planned_n_val, max_val_per_set)
    n_val <- planned_n_val
    n_val_mnar <- floor(n_val * mnar_r)
    n_val_mar <- n_val - n_val_mnar

    if (nrow(eligible_positions) == 0 || n_val <= 0) {
      obs_values <- numeric(0)
      q_low <- NA_real_
      V_mnar <- matrix(integer(0), ncol = 2)
      V_mar <- matrix(integer(0), ncol = 2)
      candidate_shortage <- TRUE
    } else {
      obs_values <- X_miss[cbind(eligible_positions[, 1], eligible_positions[, 2])]
      q_low <- as.numeric(stats::quantile(obs_values, probs = mv_r, na.rm = TRUE, names = FALSE))
      w_mnar <- stats::pnorm((q_low - obs_values) / 0.3)
      w_mnar <- pmax(w_mnar, 1e-8)

      V_mnar <- sample_positions_with_constraint(
        candidate_idx = eligible_positions,
        weights = w_mnar,
        n_select = n_val_mnar,
        row_obs_count = row_obs_count,
        min_obs_after_mask = min_obs_after_mask
      )

      selected_keys <- if (nrow(V_mnar) == 0) character(0) else paste(V_mnar[, 1], V_mnar[, 2], sep = "_")
      remaining_keys <- paste(eligible_positions[, 1], eligible_positions[, 2], sep = "_")
      remaining_positions <- eligible_positions[!(remaining_keys %in% selected_keys), , drop = FALSE]
      row_obs_after_mnar <- row_obs_count
      if (nrow(V_mnar) > 0) {
        for (kk in seq_len(nrow(V_mnar))) {
          row_obs_after_mnar[V_mnar[kk, 1]] <- row_obs_after_mnar[V_mnar[kk, 1]] - 1L
        }
      }

      V_mar <- sample_positions_with_constraint(
        candidate_idx = remaining_positions,
        weights = NULL,
        n_select = n_val_mar,
        row_obs_count = row_obs_after_mnar,
        min_obs_after_mask = min_obs_after_mask
      )
      candidate_shortage <- (nrow(V_mnar) < n_val_mnar) || (nrow(V_mar) < n_val_mar)
      if (candidate_shortage) {
        case_log_message(matrix_id, "candidate_shortage_or_constraint_limit=TRUE", "pseudo_set=", b, "planned_n_val=", planned_n_val, "n_val_mnar=", n_val_mnar, "n_val_mar=", n_val_mar, "actual_n_val=", nrow(V_mnar) + nrow(V_mar))
      }
    }

    V_val <- rbind(V_mnar, V_mar)
    pseudo_type <- c(rep("MNAR", nrow(V_mnar)), rep("MAR", nrow(V_mar)))
    if (nrow(V_val) > 1) {
      ord_shuffle <- sample(seq_len(nrow(V_val)))
      V_val <- V_val[ord_shuffle, , drop = FALSE]
      pseudo_type <- pseudo_type[ord_shuffle]
    }

    pseudo_truth <- data.frame(
      row_index = if (nrow(V_val) == 0) integer(0) else V_val[, 1],
      col_index = if (nrow(V_val) == 0) integer(0) else V_val[, 2],
      protein_id = if (nrow(V_val) == 0) character(0) else rownames(X_miss)[V_val[, 1]],
      sample_id = if (nrow(V_val) == 0) character(0) else colnames(X_miss)[V_val[, 2]],
      true_value = if (nrow(V_val) == 0) numeric(0) else X_miss[cbind(V_val[, 1], V_val[, 2])],
      pseudo_type = pseudo_type,
      pseudo_set_id = b,
      matrix_id = as.integer(matrix_id),
      MV = mv_r,
      MNAR = mnar_r,
      repeat_id = repeat_id,
      stringsAsFactors = FALSE
    )

    X_train <- X_miss
    if (nrow(V_val) > 0) {
      X_train[cbind(V_val[, 1], V_val[, 2])] <- NA
    }

    check_non_na_before <- if (nrow(pseudo_truth) > 0) all(!is.na(X_miss[cbind(pseudo_truth$row_index, pseudo_truth$col_index)])) else TRUE
    check_masked_now_na <- if (nrow(pseudo_truth) > 0) all(is.na(X_train[cbind(pseudo_truth$row_index, pseudo_truth$col_index)])) else TRUE
    original_na_mask <- is.na(X_miss)
    check_original_na_preserved <- all(is.na(X_train[original_na_mask]))
    check_true_value_match <- if (nrow(pseudo_truth) > 0) all(pseudo_truth$true_value == X_miss[cbind(pseudo_truth$row_index, pseudo_truth$col_index)]) else TRUE
    check_unique_positions <- if (nrow(pseudo_truth) > 0) !anyDuplicated(paste(pseudo_truth$row_index, pseudo_truth$col_index, sep = "_")) else TRUE
    row_remaining <- rowSums(!is.na(X_train))
    touched_rows <- unique(pseudo_truth$row_index)
    check_min_obs <- if (length(touched_rows) > 0) all(row_remaining[touched_rows] >= min_obs_after_mask) else TRUE

    all_sets[[b]] <- list(
      b = b,
      pseudo_set_id = b,
      V_mnar = V_mnar,
      V_mar = V_mar,
      V_val = V_val,
      X_train = X_train,
      pseudo_truth = pseudo_truth,
      truth_df = pseudo_truth,
      planned_n_val = planned_n_val,
      actual_n_val = nrow(V_val),
      n_val_mnar = nrow(V_mnar),
      n_val_mar = nrow(V_mar),
      pseudo_rate = pseudo_rate,
      mnar_rate = mnar_r,
      min_obs_after_mask = min_obs_after_mask,
      ini_seed = ini_seed,
      seeds = seeds,
      q_low = q_low,
      pseudo_generation_version = pseudo_generation_version,
      candidate_shortage = candidate_shortage,
      excluded_due_to_min_obs = excluded_due_to_min_obs,
      checks = list(
        non_na_before = check_non_na_before,
        masked_now_na = check_masked_now_na,
        original_na_preserved = check_original_na_preserved,
        true_value_match = check_true_value_match,
        unique_positions = check_unique_positions,
        min_obs_after_mask = check_min_obs,
        pseudo_type_valid = all(pseudo_truth$pseudo_type %in% c("MNAR", "MAR"))
      )
    )
  }
  list(
    pseudo_sets = all_sets,
    pseudo_generation_version = pseudo_generation_version
  )
}

pseudo_validation_case_path <- function(matrix_id) file.path(validation_cache_dir, sprintf("pseudo_validation_matrix_%03d.rds", as.integer(matrix_id)))

load_or_create_validation_cache <- function(matrix_id, X_obs, meta_row, B = 3, pseudo_rate = 0.05, min_obs_after_mask = 3, base_seed = 123, max_val_per_set = 3000) {
  local_path <- pseudo_validation_case_path(matrix_id)
  if (file.exists(local_path)) {
    obj <- readRDS(local_path)
    if (!identical(obj$pseudo_generation_version, pseudo_generation_version)) {
      obj <- NULL
    }
  } else {
    obj <- NULL
  }
  if (!is.null(obj)) {
    valid_sets <- vapply(obj$pseudo_sets, function(ps) identical(ps$pseudo_generation_version, pseudo_generation_version), logical(1))
    if (all(valid_sets)) {
      return(list(source = local_path, pseudo_obj = obj, blocks = obj$pseudo_sets, used_cached_validation = TRUE, cache_type = "local"))
    }
  }

  pseudo_sets_obj <- make_pseudo_validation_sets_v2_fixed_MNAR_ratio(
    X_miss = X_obs,
    matrix_id = matrix_id,
    mv_r = meta_row$MV,
    mnar_r = meta_row$MNAR,
    repeat_id = meta_row$repeat_id,
    B = B,
    pseudo_rate = pseudo_rate,
    min_obs_after_mask = min_obs_after_mask,
    base_seed = base_seed,
    max_val_per_set = max_val_per_set
  )
  pseudo_sets <- pseudo_sets_obj$pseudo_sets

  pseudo_obj <- list(
    matrix_id = as.integer(matrix_id),
    MV = meta_row$MV,
    MNAR = meta_row$MNAR,
    repeat_id = meta_row$repeat_id,
    B = B,
    pseudo_rate = pseudo_rate,
    max_val_per_set = max_val_per_set,
    mnar_rate = meta_row$MNAR,
    mv_rate_used = meta_row$MV,
    min_obs_after_mask = min_obs_after_mask,
    pseudo_generation_version = pseudo_generation_version,
    pseudo_sets = pseudo_sets
  )
  saveRDS(pseudo_obj, local_path)
  list(source = local_path, pseudo_obj = pseudo_obj, blocks = pseudo_sets, used_cached_validation = FALSE, cache_type = "local_created")
}

local_lasso_impute <- function(i, j, X_obs, X_init, sim_mat, K, lambda, neighbor_order = NULL, counters_env = NULL) {
  used_fallback <- FALSE
  if (!is.null(neighbor_order)) {
    nei <- head(neighbor_order[[i]], K)
  } else {
    sim_vec <- sim_mat[i, ]
    sim_vec[i] <- -Inf
    ord <- order(sim_vec, decreasing = TRUE)
    ord <- ord[is.finite(sim_vec[ord])]
    nei <- head(ord, K)
  }
  obs_cols <- which(!is.na(X_obs[i, ]))
  if (length(obs_cols) < 3 || length(nei) < 2) {
    used_fallback <- TRUE
    pred <- as.numeric(X_init[i, j])
    attr(pred, "used_fallback") <- used_fallback
    if (!is.null(counters_env)) counters_env$pred_failures <- counters_env$pred_failures + 1L
    return(pred)
  }

  X_train <- t(X_init[nei, obs_cols, drop = FALSE])
  y_train <- as.numeric(X_obs[i, obs_cols])
  x_new <- matrix(X_init[nei, j], nrow = 1)
  colnames(X_train) <- paste0("V", seq_len(ncol(X_train)))
  colnames(x_new) <- colnames(X_train)

  sds <- apply(X_train, 2, sd, na.rm = TRUE)
  keep <- which(is.finite(sds) & sds > 1e-8)
  if (length(keep) > 0) keep <- keep[is.finite(as.numeric(x_new[1, keep]))]
  X_train <- X_train[, keep, drop = FALSE]
  x_new <- x_new[, keep, drop = FALSE]
  if (ncol(X_train) < 1) {
    used_fallback <- TRUE
    pred <- as.numeric(X_init[i, j])
    attr(pred, "used_fallback") <- used_fallback
    if (!is.null(counters_env)) counters_env$pred_failures <- counters_env$pred_failures + 1L
    return(pred)
  }

  X_train <- as.matrix(X_train)
  x_new <- as.matrix(x_new)

  fit <- tryCatch(
    glmnet::glmnet(
      x = X_train,
      y = y_train,
      alpha = 1,
      lambda = lambda,
      family = "gaussian",
      intercept = TRUE,
      standardize = TRUE
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    used_fallback <- TRUE
    pred <- as.numeric(X_init[i, j])
    attr(pred, "used_fallback") <- used_fallback
    if (!is.null(counters_env)) {
      counters_env$lasso_fit_failures <- counters_env$lasso_fit_failures + 1L
      counters_env$pred_failures <- counters_env$pred_failures + 1L
    }
    return(pred)
  }

  pred <- tryCatch(
    as.numeric(predict(fit, newx = x_new, s = lambda)),
    error = function(e) NA_real_
  )
  if (!is.finite(pred)) {
    used_fallback <- TRUE
    pred <- as.numeric(X_init[i, j])
    if (!is.null(counters_env)) counters_env$pred_failures <- counters_env$pred_failures + 1L
  }
  attr(pred, "used_fallback") <- used_fallback
  pred
}

impute_RBF_LLS_Lasso <- function(X_obs, X_init, sim_mat, miss_pos, K, lambda, neighbor_order = NULL, counters_env = NULL) {
  X_imp <- X_init
  fallback_count <- 0L
  if (nrow(miss_pos) == 0) {
    attr(X_imp, "fallback_count") <- fallback_count
    return(X_imp)
  }
  for (idx in seq_len(nrow(miss_pos))) {
    i <- miss_pos[idx, 1]
    j <- miss_pos[idx, 2]
    pred <- local_lasso_impute(i = i, j = j, X_obs = X_obs, X_init = X_init, sim_mat = sim_mat, K = K, lambda = lambda, neighbor_order = neighbor_order, counters_env = counters_env)
    if (isTRUE(attr(pred, "used_fallback"))) fallback_count <- fallback_count + 1L
    X_imp[i, j] <- as.numeric(pred)
  }
  attr(X_imp, "fallback_count") <- fallback_count
  X_imp
}

select_best_rbf_lls_lasso_parameter <- function(validation_grid) {
  valid_grid <- validation_grid[is.finite(validation_grid$mean_validation_abundance_NRMSE), , drop = FALSE]
  if (nrow(valid_grid) == 0) stop("No finite mean_validation_abundance_NRMSE values in validation grid.")
  valid_grid <- valid_grid[order(valid_grid$mean_validation_abundance_NRMSE), , drop = FALSE]
  top_n <- max(1, ceiling(0.20 * nrow(valid_grid)))
  candidate_pool <- valid_grid[seq_len(top_n), , drop = FALSE]
  candidate_pool_ratio <- candidate_pool[is.finite(candidate_pool$mean_validation_ratio_NRMSE), , drop = FALSE]
  if (nrow(candidate_pool_ratio) > 0) {
    candidate_pool_ratio <- candidate_pool_ratio[order(candidate_pool_ratio$mean_validation_ratio_NRMSE, candidate_pool_ratio$K, candidate_pool_ratio$lambda, candidate_pool_ratio$grid_order), , drop = FALSE]
    return(candidate_pool_ratio[1, , drop = FALSE])
  }
  fallback_pool <- valid_grid[order(valid_grid$mean_validation_abundance_NRMSE, valid_grid$K, valid_grid$lambda, valid_grid$grid_order), , drop = FALSE]
  fallback_pool[1, , drop = FALSE]
}

run_validation_grid_rbf_lls_lasso <- function(matrix_id, X_true, X_init, sim_mat, validation_blocks, K_grid_coarse, lambda_grid_coarse, K_grid_fine, lambda_grid_fine, counters_env) {
  K_max <- max(c(K_grid_coarse, K_grid_fine))
  neighbor_order <- build_neighbor_order(sim_mat, K_max)
  counters_env$validation_missing_count <- sum(vapply(validation_blocks, function(b) nrow(b$truth_df), integer(1)))

  score_grid <- function(K_grid, lambda_grid, blocks) {
    grid_rows <- list()
    grid_counter <- 1L
    for (K in K_grid) {
      for (lambda in lambda_grid) {
        abun_metrics <- numeric(length(blocks))
        ratio_metrics <- numeric(length(blocks))
        fail_before <- counters_env$pred_failures
        fit_fail_before <- counters_env$lasso_fit_failures
        pred_total <- 0L

        for (b_idx in seq_along(blocks)) {
          block <- blocks[[b_idx]]
          valid_pos <- block$truth_df[, c("row_index", "col_index"), drop = FALSE]
          if (nrow(valid_pos) == 0) {
            abun_metrics[b_idx] <- NA_real_
            ratio_metrics[b_idx] <- NA_real_
            next
          }
          row_split <- split(seq_len(nrow(valid_pos)), valid_pos[, 1])
          pred_vals <- numeric(nrow(valid_pos))
          for (row_name in names(row_split)) {
            idxs <- row_split[[row_name]]
            i <- as.integer(row_name)
            cols <- block$truth_df$col_index[idxs]
            pred_res <- predict_lasso_for_row(
              i = i,
              target_cols = cols,
              X_obs = block$X_train,
              X_init = X_init,
              sim_mat = sim_mat,
              K = K,
              lambda_grid = lambda_grid,
              neighbor_order = neighbor_order,
              counters_env = counters_env
            )
            lambda_idx <- match(lambda, lambda_grid)
            pred_vals[idxs] <- pred_res$pred_matrix[, lambda_idx]
          }
          true_vals <- X_true[cbind(block$truth_df$row_index, block$truth_df$col_index)]
          abun_metrics[b_idx] <- compute_validation_abundance_nrmse(pred_vals, true_vals)
          st_true_ratio <- compute_validation_true_ratio(
            X_train = block$X_train,
            X_init = X_init,
            pseudo_truth = block$truth_df,
            sumtable_fn = SumTable
          )
          ratio_metrics[b_idx] <- compute_validation_ratio_nrmse(block$X_train, X_init, block$truth_df, pred_vals, st_true_ratio, SumTable, cal.nrmse)
          pred_total <- pred_total + nrow(valid_pos)
        }

        fail_delta <- counters_env$pred_failures - fail_before
        fit_fail_delta <- counters_env$lasso_fit_failures - fit_fail_before
        counters_env$validation_fallback_count <- counters_env$validation_fallback_count + fail_delta

        grid_rows[[grid_counter]] <- data.frame(
          method = "RBF-LLS-Lasso",
          matrix_id = matrix_id,
          K = K,
          lambda = lambda,
          grid_order = grid_counter,
          mean_validation_abundance_NRMSE = mean(abun_metrics, na.rm = TRUE),
          mean_validation_ratio_NRMSE = mean(ratio_metrics, na.rm = TRUE),
          validation_fallback_count = fail_delta,
          validation_total_predictions = pred_total,
          validation_fallback_rate = if (pred_total == 0) 0 else fail_delta / pred_total,
          lasso_fit_failures = fit_fail_delta,
          pred_failures = fail_delta,
          validation_abundance_NRMSE_b1 = if (length(abun_metrics) >= 1) abun_metrics[1] else NA_real_,
          validation_abundance_NRMSE_b2 = if (length(abun_metrics) >= 2) abun_metrics[2] else NA_real_,
          validation_abundance_NRMSE_b3 = if (length(abun_metrics) >= 3) abun_metrics[3] else NA_real_,
          validation_ratio_NRMSE_b1 = if (length(ratio_metrics) >= 1) ratio_metrics[1] else NA_real_,
          validation_ratio_NRMSE_b2 = if (length(ratio_metrics) >= 2) ratio_metrics[2] else NA_real_,
          validation_ratio_NRMSE_b3 = if (length(ratio_metrics) >= 3) ratio_metrics[3] else NA_real_,
          stringsAsFactors = FALSE
        )
        grid_counter <- grid_counter + 1L
      }
    }
    do.call(rbind, grid_rows)
  }

  coarse_blocks <- validation_blocks[seq_len(1)]
  coarse_grid <- score_grid(K_grid_coarse, lambda_grid_coarse, coarse_blocks)
  best_coarse <- select_best_rbf_lls_lasso_parameter(coarse_grid)
  K_grid_fine <- unique(sort(c(max(25, round(best_coarse$K * 0.75)), best_coarse$K, round(best_coarse$K * 1.5))))
  lambda_grid_fine <- unique(sort(c(best_coarse$lambda / 10, best_coarse$lambda / 3, best_coarse$lambda, best_coarse$lambda * 3, best_coarse$lambda * 10)))
  fine_grid <- score_grid(K_grid_fine, lambda_grid_fine, validation_blocks)
  fine_grid$stage <- "fine"
  coarse_grid$stage <- "coarse"
  rbind(coarse_grid, fine_grid)
}

run_final_imputation_rbf_lls_lasso <- function(X_miss, X_init, sim_mat, best_K, best_lambda, counters_env) {
  real_miss_pos <- which(is.na(X_miss), arr.ind = TRUE)
  counters_env$real_missing_count <- nrow(real_miss_pos)
  neighbor_order <- build_neighbor_order(sim_mat, best_K)
  fail_before <- counters_env$pred_failures
  X_imp <- if (nrow(real_miss_pos) == 0) X_init else impute_RBF_LLS_Lasso(X_obs = X_miss, X_init = X_init, sim_mat = sim_mat, miss_pos = real_miss_pos, K = best_K, lambda = best_lambda, neighbor_order = neighbor_order, counters_env = counters_env)
  obs <- !is.na(X_miss)
  X_imp[obs] <- X_miss[obs]
  final_fail_delta <- counters_env$pred_failures - fail_before
  counters_env$final_fallback_count <- final_fail_delta
  list(X_imp = X_imp, real_miss_pos = real_miss_pos, final_fallback_count = final_fail_delta, final_total_missing = nrow(real_miss_pos), final_fallback_rate = if (nrow(real_miss_pos) == 0) 0 else final_fail_delta / nrow(real_miss_pos))
}

compute_sumtable <- function(res) if (is.null(res)) NULL else SumTable(res = res)

calc_tp_fp_fadr <- function(sum_table, comparison = c("BA", "CA", "DA"), version = c("code", "paper")) {
  comparison <- match.arg(comparison)
  version <- match.arg(version)
  p_col <- switch(comparison, BA = "adj.p.B.A", CA = "adj.p.C.A", DA = "adj.p.D.A")
  sig <- !is.na(sum_table[[p_col]]) & (sum_table[[p_col]] < 0.05)
  positive <- if (version == "code") sum_table$species == "ECOLI" else sum_table$species %in% c("ECOLI", "YEAST")
  negative <- sum_table$species == "HUMAN"
  tp <- sum(sig & positive)
  fp <- sum(sig & negative)
  fadr <- if ((tp + fp) == 0) 0 else fp / (tp + fp)
  data.frame(TP = tp, FP = fp, FADR = fadr, stringsAsFactors = FALSE)
}

param_case_path <- function(matrix_id) file.path(param_dir, sprintf("RBF_LLS_Lasso_param_case_%03d.rds", as.integer(matrix_id)))
imputed_case_path <- function(matrix_id) file.path(imputed_dir, sprintf("RBF_LLS_Lasso_imputed_case_%03d.rds", as.integer(matrix_id)))
metrics_case_path <- function(matrix_id) file.path(metrics_dir, sprintf("RBF_LLS_Lasso_metrics_case_%03d.csv", as.integer(matrix_id)))

compute_case_metrics <- function(matrix_id, meta_row, X_imp, X_miss, ion_true, counters_env, elapsed_seconds) {
  st <- compute_sumtable(X_imp)
  abundance_val <- missForest::nrmse(X_imp, X_miss, ion_true[rownames(X_miss), , drop = FALSE])
  ratio_vals <- c(BA = cal.nrmse(st$ori.FC.B.A, st$FC.B.A), CA = cal.nrmse(st$ori.FC.C.A, st$FC.C.A), DA = cal.nrmse(st$ori.FC.D.A, st$FC.D.A))
  mae_vals <- c(BA = mean(abs(st$FC.B.A - st$ori.FC.B.A), na.rm = TRUE), CA = mean(abs(st$FC.C.A - st$ori.FC.C.A), na.rm = TRUE), DA = mean(abs(st$FC.D.A - st$ori.FC.D.A), na.rm = TRUE))
  tp_rows <- lapply(c("BA", "CA", "DA"), function(cmp) calc_tp_fp_fadr(st, comparison = cmp, version = "paper"))
  names(tp_rows) <- c("BA", "CA", "DA")
  rows <- list()
  for (cmp in c("BA", "CA", "DA")) {
    rows[[cmp]] <- data.frame(
      method = "RBF_LLS_Lasso",
      matrix_id = matrix_id,
      MV = meta_row$MV,
      MNAR = meta_row$MNAR,
      repeat_id = meta_row$repeat_id,
      comparison = cmp,
      abundance_NRMSE = abundance_val,
      ratio_NRMSE = unname(ratio_vals[[cmp]]),
      MAE = unname(mae_vals[[cmp]]),
      TP = tp_rows[[cmp]]$TP,
      FP = tp_rows[[cmp]]$FP,
      FADR = tp_rows[[cmp]]$FADR,
      time = elapsed_seconds,
      validation_fallback_count = counters_env$validation_fallback_count,
      final_fallback_count = counters_env$final_fallback_count,
      lasso_fit_failures = counters_env$lasso_fit_failures,
      pred_failures = counters_env$pred_failures,
      validation_missing_count = counters_env$validation_missing_count,
      real_missing_count = counters_env$real_missing_count,
      n_val = counters_env$validation_missing_count,
      n_val_mnar = NA_real_,
      n_val_mar = NA_real_,
      used_cached_validation = counters_env$used_cached_validation,
      used_cached_full_kernel = counters_env$used_cached_full_kernel,
      used_cached_X_init = counters_env$used_cached_X_init,
      pseudo_generation_version = pseudo_generation_version,
      selection_rule = "coarse_to_fine_grid_search_top20_abundance_then_min_ratio",
      K_candidates = paste(c(50, 100, 150, 200), collapse = ","),
      lambda_candidates = paste(c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10), collapse = ","),
      experiment_version = experiment_version,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

build_summary_by_mv_mnar <- function(abundance_df, ratio_df, mae_df, tp_df, time_df, extra_df) {
  methods <- sort(unique(abundance_df$method))
  mv_vals <- sort(unique(abundance_df$MV))
  mnar_vals <- sort(unique(abundance_df$MNAR))
  rows <- list(); counter <- 1L
  for (method in methods) {
    for (mv_val in mv_vals) {
      for (mnar_val in mnar_vals) {
        a_sub <- abundance_df[abundance_df$method == method & abundance_df$MV == mv_val & abundance_df$MNAR == mnar_val, , drop = FALSE]
        r_sub <- ratio_df[ratio_df$method == method & ratio_df$MV == mv_val & ratio_df$MNAR == mnar_val, , drop = FALSE]
        m_sub <- mae_df[mae_df$method == method & mae_df$MV == mv_val & mae_df$MNAR == mnar_val, , drop = FALSE]
        t_sub <- tp_df[tp_df$method == method & tp_df$MV == mv_val & tp_df$MNAR == mnar_val, , drop = FALSE]
        time_sub <- time_df[time_df$method == method & time_df$MV == mv_val & time_df$MNAR == mnar_val, , drop = FALSE]
        e_sub <- extra_df[extra_df$method == method & extra_df$MV == mv_val & extra_df$MNAR == mnar_val, , drop = FALSE]
        rows[[counter]] <- data.frame(method = method, MV = mv_val, MNAR = mnar_val, abundance_NRMSE_mean = mean(a_sub$abundance_NRMSE, na.rm = TRUE), ratio_NRMSE_mean = mean(r_sub$ratio_NRMSE, na.rm = TRUE), MAE_mean = mean(m_sub$MAE, na.rm = TRUE), TP_mean = mean(t_sub$TP, na.rm = TRUE), FP_mean = mean(t_sub$FP, na.rm = TRUE), FADR_mean = mean(t_sub$FADR, na.rm = TRUE), time_mean = mean(time_sub$elapsed_seconds, na.rm = TRUE), final_fallback_count_mean = mean(e_sub$final_fallback_count, na.rm = TRUE), lasso_fit_failures_mean = mean(e_sub$lasso_fit_failures, na.rm = TRUE), stringsAsFactors = FALSE)
        counter <- counter + 1L
      }
    }
  }
  do.call(rbind, rows)
}

build_summary_overall <- function(abundance_df, ratio_df, mae_df, tp_df, time_df, extra_df) {
  methods <- sort(unique(abundance_df$method))
  rows <- list(); counter <- 1L
  for (method in methods) {
    a_sub <- abundance_df[abundance_df$method == method, , drop = FALSE]
    r_sub <- ratio_df[ratio_df$method == method, , drop = FALSE]
    m_sub <- mae_df[mae_df$method == method, , drop = FALSE]
    t_sub <- tp_df[tp_df$method == method, , drop = FALSE]
    time_sub <- time_df[time_df$method == method, , drop = FALSE]
    e_sub <- extra_df[extra_df$method == method, , drop = FALSE]
    rows[[counter]] <- data.frame(method = method, abundance_NRMSE_mean = mean(a_sub$abundance_NRMSE, na.rm = TRUE), ratio_NRMSE_mean = mean(r_sub$ratio_NRMSE, na.rm = TRUE), MAE_mean = mean(m_sub$MAE, na.rm = TRUE), TP_mean = mean(t_sub$TP, na.rm = TRUE), FP_mean = mean(t_sub$FP, na.rm = TRUE), FADR_mean = mean(t_sub$FADR, na.rm = TRUE), time_mean = mean(time_sub$elapsed_seconds, na.rm = TRUE), final_fallback_count_mean = mean(e_sub$final_fallback_count, na.rm = TRUE), lasso_fit_failures_mean = mean(e_sub$lasso_fit_failures, na.rm = TRUE), stringsAsFactors = FALSE)
    counter <- counter + 1L
  }
  do.call(rbind, rows)
}

process_single_case <- function(matrix_id, meta_row, ion_miss, ion_rf, ion_true) {
  param_path <- param_case_path(matrix_id)
  imp_path <- imputed_case_path(matrix_id)
  metric_path <- metrics_case_path(matrix_id)

  if (file.exists(param_path) && file.exists(imp_path) && file.exists(metric_path)) {
    param_ok <- FALSE
    imp_ok <- FALSE
    metric_ok <- FALSE
    param_obj_check <- tryCatch(readRDS(param_path), error = function(e) NULL)
    if (!is.null(param_obj_check)) {
      param_ok <- identical(param_obj_check$pseudo_generation_version, pseudo_generation_version) &&
        identical(param_obj_check$selection_rule, "coarse_to_fine_grid_search_top20_abundance_then_min_ratio") &&
        identical(param_obj_check$K_candidates, paste(c(50, 100, 150, 200), collapse = ",")) &&
        identical(param_obj_check$experiment_version, experiment_version)
    }
    imp_obj_check <- tryCatch(readRDS(imp_path), error = function(e) NULL)
    if (!is.null(imp_obj_check)) {
      imp_ok <- identical(imp_obj_check$pseudo_generation_version, pseudo_generation_version) &&
        identical(imp_obj_check$selection_rule, "coarse_to_fine_grid_search_top20_abundance_then_min_ratio") &&
        identical(imp_obj_check$K_candidates, paste(c(50, 100, 150, 200), collapse = ",")) &&
        identical(imp_obj_check$experiment_version, experiment_version)
    }
    metric_df_check <- tryCatch(utils::read.csv(metric_path, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(metric_df_check) && nrow(metric_df_check) > 0) {
      metric_ok <- all(metric_df_check$pseudo_generation_version == pseudo_generation_version) &&
        all(metric_df_check$selection_rule == "coarse_to_fine_grid_search_top20_abundance_then_min_ratio") &&
        all(metric_df_check$K_candidates == paste(c(50, 100, 150, 200), collapse = ",")) &&
        all(metric_df_check$experiment_version == experiment_version)
    }
    if (param_ok && imp_ok && metric_ok) {
      case_log_message(matrix_id, "参数、填补矩阵和指标文件版本匹配，跳过。")
      return(utils::read.csv(metric_path, stringsAsFactors = FALSE))
    }
  }

  X_true <- ion_true
  X_obs <- ion_miss[[matrix_id]]
  X_init <- ion_rf[[matrix_id]]
  if (is.null(X_init)) stop("缺少已有 X_init 缓存文件。禁止在 RBF_LLS_Lasso 脚本中重新运行 RF/missForest。")

  kernel_cache <- load_full_kernel_cache_strict(matrix_id)
  sim_mat <- restore_similarity_matrix_from_cache(kernel_cache)
  counters_env <- init_counter_env()
  validation_res <- load_or_create_validation_cache(matrix_id = matrix_id, X_obs = X_obs, meta_row = meta_row, B = 3, pseudo_rate = 0.05, min_obs_after_mask = 3, base_seed = 123, max_val_per_set = 3000)
  counters_env$used_cached_validation <- isTRUE(validation_res$used_cached_validation)

  case_log_message(matrix_id, "开始处理。MV=", meta_row$MV, "MNAR=", meta_row$MNAR, "rep=", meta_row$repeat_id)
  case_log_message(matrix_id, "读取 X_true 路径: ", original_rf_rdata)
  case_log_message(matrix_id, "读取 X_obs 路径: ", original_rf_rdata)
  case_log_message(matrix_id, "读取 X_init 路径: ", original_rf_rdata)
  case_log_message(matrix_id, "读取 sim_mat/kernel 路径: ", file.path(full_kernel_dir, sprintf("matrix_%03d_full_kernel_cache.RData", as.integer(matrix_id))))
  case_log_message(matrix_id, "读取 valid_pos 路径: ", validation_res$source)
  for (ps in validation_res$blocks) {
    checks_ok <- all(unlist(ps$checks))
    case_log_message(
      matrix_id,
      "pseudo_set=", ps$pseudo_set_id,
      "B=", length(validation_res$blocks),
      "pseudo_rate=", ps$pseudo_rate,
      "mnar_rate=", ps$mnar_rate,
      "planned_n_val=", ps$planned_n_val,
      "actual_n_val=", ps$actual_n_val,
      "n_val_mnar=", ps$n_val_mnar,
      "n_val_mar=", ps$n_val_mar,
      "candidate_shortage=", ps$candidate_shortage,
      "excluded_due_to_min_obs=", ps$excluded_due_to_min_obs,
      "version=", ps$pseudo_generation_version,
      "checks_ok=", checks_ok
    )
  }

  K_grid_coarse <- c(50, 100, 200)
  lambda_grid_coarse <- c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10)
  K_grid_fine <- c(50, 100, 150, 200)
  lambda_grid_fine <- 10^seq(-4, 0, length.out = 10)
  case_log_message(matrix_id, "experiment_version=", experiment_version)
  case_log_message(matrix_id, "pseudo_generation_version=", pseudo_generation_version)
  case_log_message(matrix_id, "K_grid_coarse=", paste(K_grid_coarse, collapse = ","), "lambda_grid_coarse=", paste(signif(lambda_grid_coarse, 6), collapse = ","))
  case_log_message(matrix_id, "K_grid_fine_base=", paste(K_grid_fine, collapse = ","), "lambda_grid_fine_base=", paste(signif(lambda_grid_fine, 6), collapse = ","))

  case_start <- Sys.time()
  best_param_obj <- NULL
  skip_param <- FALSE
  skip_impute <- FALSE
  skip_metrics <- FALSE

  if (file.exists(param_path)) {
    best_param_obj <- readRDS(param_path)
    skip_param <- TRUE
    case_log_message(matrix_id, "参数文件已存在，跳过参数选择。best_K=", best_param_obj$best_K, "best_lambda=", signif(best_param_obj$best_lambda, 6), "best_score=", signif(best_param_obj$best_score, 6))
  } else {
    validation_grid <- run_validation_grid_rbf_lls_lasso(matrix_id = matrix_id, X_true = X_true, X_init = X_init, sim_mat = sim_mat, validation_blocks = validation_res$blocks, K_grid_coarse = K_grid_coarse, lambda_grid_coarse = lambda_grid_coarse, K_grid_fine = K_grid_fine, lambda_grid_fine = lambda_grid_fine, counters_env = counters_env)
    best_row <- select_best_rbf_lls_lasso_parameter(validation_grid)
    best_param_obj <- list(
      case_id = matrix_id,
      MV = meta_row$MV,
      MNAR = meta_row$MNAR,
      rep = meta_row$repeat_id,
      best_K = best_row$K,
      best_lambda = best_row$lambda,
      best_score = best_row$mean_validation_abundance_NRMSE,
      best_validation_abundance_NRMSE = best_row$mean_validation_abundance_NRMSE,
      best_validation_ratio_NRMSE = best_row$mean_validation_ratio_NRMSE,
      selection_rule = "coarse_to_fine_grid_search_top20_abundance_then_min_ratio",
      K_candidates = paste(c(50, 100, 150, 200), collapse = ","),
      lambda_candidates = paste(lambda_grid_coarse, collapse = ","),
      pseudo_generation_version = pseudo_generation_version,
      experiment_version = experiment_version,
      grid_results = validation_grid,
      time_param_select = as.numeric(difftime(Sys.time(), case_start, units = "secs")),
      validation_fallback_count = counters_env$validation_fallback_count,
      lasso_fit_failures = counters_env$lasso_fit_failures,
      pred_failures = counters_env$pred_failures,
      validation_missing_count = counters_env$validation_missing_count,
      validation_cache_source = validation_res$source,
      used_cached_validation = counters_env$used_cached_validation,
      used_cached_full_kernel = counters_env$used_cached_full_kernel,
      used_cached_X_init = counters_env$used_cached_X_init
    )
    saveRDS(best_param_obj, param_path)
    case_log_message(matrix_id, "参数选择完成。best_K=", best_param_obj$best_K, "best_lambda=", signif(best_param_obj$best_lambda, 6), "best_score=", signif(best_param_obj$best_score, 6))
  }

  if (file.exists(imp_path)) {
    imp_obj <- readRDS(imp_path)
    X_imp <- imp_obj$X_imp
    if (!is.null(imp_obj$counters)) {
      for (nm in names(imp_obj$counters)) counters_env[[nm]] <- imp_obj$counters[[nm]]
    }
    skip_impute <- TRUE
    case_log_message(matrix_id, "填补矩阵已存在，跳过正式填补。")
  } else {
    final_res <- run_final_imputation_rbf_lls_lasso(X_miss = X_obs, X_init = X_init, sim_mat = sim_mat, best_K = best_param_obj$best_K, best_lambda = best_param_obj$best_lambda, counters_env = counters_env)
    X_imp <- final_res$X_imp
    saveRDS(list(case_id = matrix_id, X_imp = X_imp, counters = as.list.environment(counters_env, all.names = TRUE), final_fallback_count = final_res$final_fallback_count, final_total_missing = final_res$final_total_missing, final_fallback_rate = final_res$final_fallback_rate, matrix_id = matrix_id, method = "RBF-LLS-Lasso", best_param = best_param_obj, pseudo_generation_version = pseudo_generation_version, selection_rule = "coarse_to_fine_grid_search_top20_abundance_then_min_ratio", K_candidates = paste(c(50, 100, 150, 200), collapse = ","), lambda_candidates = paste(lambda_grid_coarse, collapse = ","), experiment_version = experiment_version, created_at = as.character(Sys.time())), imp_path)
    case_log_message(matrix_id, "正式填补完成。real_missing_count=", counters_env$real_missing_count, "final_fallback_count=", counters_env$final_fallback_count)
  }

  if (file.exists(metric_path)) {
    skip_metrics <- TRUE
    case_log_message(matrix_id, "指标文件已存在，直接读取。")
    return(utils::read.csv(metric_path, stringsAsFactors = FALSE))
  }

  elapsed_seconds <- as.numeric(difftime(Sys.time(), case_start, units = "secs"))
  metrics_df <- compute_case_metrics(matrix_id = matrix_id, meta_row = meta_row, X_imp = X_imp, X_miss = X_obs, ion_true = ion_true, counters_env = counters_env, elapsed_seconds = elapsed_seconds)
  write_csv_safe(metrics_df, metric_path)
  case_log_message(matrix_id, "指标计算完成。skip_param_select=", skip_param, "skip_final_impute=", skip_impute, "skip_metric_calc=", skip_metrics, "validation_missing_count=", counters_env$validation_missing_count, "real_missing_count=", counters_env$real_missing_count, "best_K=", best_param_obj$best_K, "best_lambda=", signif(best_param_obj$best_lambda, 6), "best_score=", signif(best_param_obj$best_score, 6), "validation_fallback_count=", counters_env$validation_fallback_count, "final_fallback_count=", counters_env$final_fallback_count, "lasso_fit_failures=", counters_env$lasso_fit_failures, "pred_failures=", counters_env$pred_failures, "time=", signif(elapsed_seconds, 6))
  metrics_df
}

final_checks <- function(target_ids) {
  rows <- list()
  for (matrix_id in target_ids) {
    rows[[length(rows) + 1L]] <- data.frame(matrix_id = matrix_id, param_exists = file.exists(param_case_path(matrix_id)), imputed_exists = file.exists(imputed_case_path(matrix_id)), metrics_exists = file.exists(metrics_case_path(matrix_id)), stringsAsFactors = FALSE)
  }
  checks <- do.call(rbind, rows)
  write_csv_safe(checks, file.path(summary_dir, "RBF_LLS_Lasso_final_check_report.csv"))
}

collect_and_write_summary <- function(metrics_all) {
  metrics_all$method <- "RBF_LLS_Lasso"
  repeat_col <- if ("repeat_id" %in% names(metrics_all)) "repeat_id" else "repeat"
  write_csv_safe(metrics_all, file.path(summary_dir, "RBF_LLS_Lasso_all_metrics.csv"))

  abundance_df <- unique(metrics_all[, c("matrix_id", "MV", "MNAR", repeat_col, "method", "abundance_NRMSE")])
  ratio_df <- metrics_all[, c("matrix_id", "MV", "MNAR", repeat_col, "method", "comparison", "ratio_NRMSE")]
  mae_df <- metrics_all[, c("matrix_id", "MV", "MNAR", repeat_col, "method", "comparison", "MAE")]
  tp_df <- metrics_all[, c("matrix_id", "MV", "MNAR", repeat_col, "method", "comparison", "TP", "FP", "FADR")]
  time_df <- unique(metrics_all[, c("matrix_id", "MV", "MNAR", repeat_col, "method", "time")])
  names(time_df)[names(time_df) == "time"] <- "elapsed_seconds"
  extra_df <- unique(metrics_all[, c("matrix_id", "MV", "MNAR", repeat_col, "method", "validation_fallback_count", "final_fallback_count", "lasso_fit_failures", "pred_failures", "validation_missing_count", "real_missing_count")])
  names(abundance_df)[names(abundance_df) == repeat_col] <- "repeat_id"
  names(ratio_df)[names(ratio_df) == repeat_col] <- "repeat_id"
  names(mae_df)[names(mae_df) == repeat_col] <- "repeat_id"
  names(tp_df)[names(tp_df) == repeat_col] <- "repeat_id"
  names(time_df)[names(time_df) == repeat_col] <- "repeat_id"
  names(extra_df)[names(extra_df) == repeat_col] <- "repeat_id"

  write_csv_safe(abundance_df, file.path(summary_dir, "RBF_LLS_Lasso_abundance_NRMSE.csv"))
  write_csv_safe(ratio_df, file.path(summary_dir, "RBF_LLS_Lasso_ratio_NRMSE.csv"))
  write_csv_safe(mae_df, file.path(summary_dir, "RBF_LLS_Lasso_MAE.csv"))
  write_csv_safe(tp_df, file.path(summary_dir, "RBF_LLS_Lasso_TP_FP_FADR.csv"))
  write_csv_safe(time_df, file.path(summary_dir, "RBF_LLS_Lasso_time.csv"))
  write_csv_safe(extra_df, file.path(summary_dir, "RBF_LLS_Lasso_extra_counters.csv"))

  summary_overall <- build_summary_overall(abundance_df, ratio_df, mae_df, tp_df, time_df, extra_df)
  summary_by_mv_mnar <- build_summary_by_mv_mnar(abundance_df, ratio_df, mae_df, tp_df, time_df, extra_df)
  write_csv_safe(summary_overall, file.path(summary_dir, "RBF_LLS_Lasso_summary_overall.csv"))
  write_csv_safe(summary_by_mv_mnar, file.path(summary_dir, "RBF_LLS_Lasso_summary_by_MV_MNAR.csv"))
}

main <- function() {
  ensure_dir(output_root_dir)
  ensure_dir(run_dir)
  ensure_dir(log_dir)
  ensure_dir(param_dir)
  ensure_dir(validation_cache_dir)
  ensure_dir(imputed_dir)
  ensure_dir(metrics_dir)
  ensure_dir(summary_dir)
  write_run_manifest()
  check_and_load_packages(required_packages)

  if (!file.exists(function_file)) stop("Missing function file: ", function_file)
  if (!dir.exists(full_kernel_dir)) stop("Missing full kernel cache dir: ", full_kernel_dir)
  source(function_file)
  main_inputs <- load_main_inputs_strict()

  ion <- get("ion", envir = main_inputs)
  ion_miss <- get("ion_miss", envir = main_inputs)
  ion_rf <- get("ion_rf", envir = main_inputs)
  mv <- get("mv", envir = main_inputs)
  mnar <- get("mnar", envir = main_inputs)
  idx <- get("idx", envir = main_inputs)
  meta <- build_meta_table(mv, mnar, idx)

  target_ids <- parse_target_ids(Sys.getenv("RBF_LLS_LASSO_TARGET_IDS", unset = ""), max_id = 90)
  skip_summary <- identical(Sys.getenv("RBF_LLS_LASSO_SKIP_SUMMARY", unset = "0"), "1")
  main_log_message("Starting RBF-LLS-Lasso model. run_dir=", run_dir)
  main_log_message("目标 case IDs:", paste(target_ids, collapse = ","))
  main_log_message("pseudo_generation_version=", pseudo_generation_version)
  main_log_message("shared_validation_cache_dir=", shared_validation_cache_dir)
  main_log_message("skip_summary=", skip_summary)
  main_log_message("Reusing existing RF results, missing matrices, and RBF similarity caches.")

  metrics_list <- list()
  for (matrix_id in target_ids) {
    meta_row <- meta[meta$matrix_id == matrix_id, , drop = FALSE]
    metrics_list[[as.character(matrix_id)]] <- process_single_case(matrix_id = matrix_id, meta_row = meta_row, ion_miss = ion_miss, ion_rf = ion_rf, ion_true = ion)
  }

  metrics_all <- do.call(rbind, metrics_list)
  if (!skip_summary) {
    collect_and_write_summary(metrics_all)
    final_checks(target_ids)
    main_log_message("RBF_LLS_Lasso 运行完成。输出目录:", run_dir)
  } else {
    main_log_message("RBF_LLS_Lasso worker 完成，仅处理 case，不写汇总。")
  }
}

main()
