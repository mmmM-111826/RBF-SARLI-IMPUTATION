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
v2_result_dir <- results_rbf_sarli_dir
v2_cache_dir <- file.path(v2_result_dir, "cache")
v2_csv_dir <- file.path(v2_result_dir, "csv")
v2_log_dir <- file.path(v2_result_dir, "logs")
original_rf_rdata <- rf_aggregate_file
required_packages <- c("missForest", "MASS", "parallel")

install_and_load <- function(pkgs) {
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

ensure_parent_dir <- function(path) {
  ensure_dir(dirname(path))
}

timestamp_string <- function() {
  format(Sys.time(), "%Y%m%d_%H%M%S")
}

backup_existing <- function(path) {
  if (file.exists(path)) {
    backup_path <- paste0(path, ".bak_", timestamp_string())
    ok <- file.copy(path, backup_path, overwrite = FALSE)
    if (!ok) {
      warning(sprintf("Failed to create backup for %s", path))
    }
  }
}

write_csv_safe <- function(df, path) {
  if ("repeat_id" %in% names(df)) {
    names(df)[names(df) == "repeat_id"] <- "repeat"
  }
  ensure_parent_dir(path)
  backup_existing(path)
  utils::write.csv(df, path, row.names = FALSE, na = "")
  timestamped_path <- file.path(dirname(path), paste0(tools::file_path_sans_ext(basename(path)), "_", timestamp_string(), ".csv"))
  utils::write.csv(df, timestamped_path, row.names = FALSE, na = "")
  invisible(path)
}

save_rdata_safe <- function(objects, path, envir = parent.frame()) {
  ensure_parent_dir(path)
  backup_existing(path)
  save(list = objects, file = path, envir = envir)
  timestamped_path <- file.path(dirname(path), paste0(tools::file_path_sans_ext(basename(path)), "_", timestamp_string(), ".RData"))
  save(list = objects, file = timestamped_path, envir = envir)
  invisible(path)
}

log_file <- file.path(v2_log_dir, "05_run_RBF_SARLI.log")
log_message <- function(...) {
  ensure_parent_dir(log_file)
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = " "))
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}

matrix_log_file <- function(r) {
  file.path(v2_log_dir, sprintf("matrix_%03d_RBF_SARLI.log", r))
}

matrix_log_message <- function(r, ...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | matrix ", r, " | ", paste(..., collapse = " "))
  cat(msg, "\n", file = matrix_log_file(r), append = TRUE)
}

# Original-function reuse helper -------------------------------------------------
row_standardize <- function(X) {
  X_mat <- as.matrix(X)
  row_means <- rowMeans(X_mat)
  row_sds <- apply(X_mat, 1, sd)
  row_sds[is.na(row_sds) | row_sds == 0] <- 1e-8
  Z <- sweep(X_mat, 1, row_means, "-")
  Z <- sweep(Z, 1, row_sds, "/")
  Z[is.na(Z) | is.nan(Z) | is.infinite(Z)] <- 0
  Z <- as.matrix(Z)
  rownames(Z) <- rownames(X)
  colnames(Z) <- colnames(X)
  Z
}

compute_validation_abundance_nrmse <- function(pred, truth) {
  if (length(truth) == 0) {
    return(NA_real_)
  }
  denom <- stats::sd(truth)
  if (!is.finite(denom) || denom == 0) {
    denom <- 1e-8
  }
  sqrt(mean((pred - truth)^2)) / denom
}

# RBF-SARLI new group-kernel part ------------------------------------------------------
compute_product_distance_info <- function(X_ref) {
  Z_full <- row_standardize(X_ref)
  D_full <- as.matrix(dist(Z_full, method = "euclidean"))

  full_vals <- D_full[upper.tri(D_full)]
  full_vals <- full_vals[is.finite(full_vals) & full_vals > 0]
  sigma0_full <- if (length(full_vals) == 0) 1 else stats::median(full_vals)

  A_idx <- 1:8
  B_idx <- 9:16
  C_idx <- 17:24
  D_idx <- 25:32

  mean_A <- rowMeans(X_ref[, A_idx, drop = FALSE])
  mean_B <- rowMeans(X_ref[, B_idx, drop = FALSE])
  mean_C <- rowMeans(X_ref[, C_idx, drop = FALSE])
  mean_D <- rowMeans(X_ref[, D_idx, drop = FALSE])

  C_group <- cbind(
    BA = mean_B - mean_A,
    CA = mean_C - mean_A,
    DA = mean_D - mean_A
  )

  C_group <- scale(C_group)
  C_group[is.na(C_group) | is.nan(C_group) | is.infinite(C_group)] <- 0
  rownames(C_group) <- rownames(X_ref)

  D_group <- as.matrix(dist(C_group, method = "euclidean"))

  group_vals <- D_group[upper.tri(D_group)]
  group_vals <- group_vals[is.finite(group_vals) & group_vals > 0]
  sigma0_group <- if (length(group_vals) == 0) 1 else stats::median(group_vals)

  rownames(D_full) <- rownames(X_ref)
  colnames(D_full) <- rownames(X_ref)
  rownames(D_group) <- rownames(X_ref)
  colnames(D_group) <- rownames(X_ref)

  list(
    D_full = D_full,
    D_group = D_group,
    sigma0_full = sigma0_full,
    sigma0_group = sigma0_group
  )
}

build_product_kernel_info <- function(distance_info, c_sigma) {
  sigma_full <- c_sigma * distance_info$sigma0_full
  sigma_group <- distance_info$sigma0_group

  if (!is.finite(sigma_full) || sigma_full <= 0) sigma_full <- 1
  if (!is.finite(sigma_group) || sigma_group <= 0) sigma_group <- 1

  Q <- (distance_info$D_full^2) / (2 * sigma_full^2) +
       (distance_info$D_group^2) / (2 * sigma_group^2)

  diag(Q) <- Inf

  neighbor_order <- vector("list", nrow(Q))
  for (i in seq_len(nrow(Q))) {
    ord <- order(Q[i, ], decreasing = FALSE)
    ord <- ord[is.finite(Q[i, ord])]
    neighbor_order[[i]] <- ord
  }
  names(neighbor_order) <- rownames(Q)

  list(
    neighbor_order = neighbor_order,
    sigma_full = sigma_full,
    sigma_group = sigma_group
  )
}

safe_solve_beta <- function(A_c, y_c, s_vec, lambda) {
  P <- diag(1 / (s_vec + 1e-8), nrow = length(s_vec))
  lhs <- crossprod(A_c) + lambda * P
  rhs <- crossprod(A_c, y_c)
  fallback <- FALSE
  beta <- tryCatch(
    solve(lhs, rhs),
    error = function(e) {
      fallback <<- TRUE
      MASS::ginv(lhs) %*% rhs
    }
  )
  list(beta = as.numeric(beta), fallback = fallback)
}

fit_product_rbf_ridge_model <- function(i, X_obs, X_ref, distance_info, product_kernel_info, K, lambda) {
  O_i <- which(!is.na(X_obs[i, ]))
  if (length(O_i) < 3) {
    return(list(ok = FALSE, fallback = TRUE, reason = "too_few_observed"))
  }

  K_eff <- min(K, length(product_kernel_info$neighbor_order[[i]]))
  if (K_eff < 1) {
    return(list(ok = FALSE, fallback = TRUE, reason = "no_neighbors"))
  }

  N_i <- product_kernel_info$neighbor_order[[i]][seq_len(K_eff)]
  y <- as.numeric(X_obs[i, O_i])
  A <- t(as.matrix(X_ref[N_i, O_i, drop = FALSE]))
  if (any(!is.finite(y)) || any(!is.finite(A))) {
    return(list(ok = FALSE, fallback = TRUE, reason = "non_finite_inputs"))
  }

  d_full_vec <- as.numeric(distance_info$D_full[i, N_i])
  d_group_vec <- as.numeric(distance_info$D_group[i, N_i])

  s_vec <- exp(
    - (d_full_vec^2) / (2 * product_kernel_info$sigma_full^2) -
      (d_group_vec^2) / (2 * product_kernel_info$sigma_group^2)
  )
  s_vec[!is.finite(s_vec)] <- 1e-8
  s_vec <- pmax(s_vec, 1e-8)

  A_mean <- colMeans(A)
  y_mean <- mean(y)
  A_c <- sweep(A, 2, A_mean, "-")
  y_c <- y - y_mean

  beta_res <- safe_solve_beta(A_c, y_c, s_vec, lambda)
  beta <- beta_res$beta
  if (any(!is.finite(beta))) {
    return(list(ok = FALSE, fallback = TRUE, reason = "non_finite_beta"))
  }

  beta0 <- y_mean - sum(A_mean * beta)
  list(
    ok = TRUE,
    fallback = isTRUE(beta_res$fallback),
    reason = if (isTRUE(beta_res$fallback)) "ginv" else "none",
    beta = beta,
    beta0 = beta0,
    neighbors = N_i
  )
}

predict_with_model <- function(model_fit, X_ref, target_cols, fallback_row) {
  preds <- numeric(length(target_cols))
  fallback_count <- 0L
  for (k in seq_along(target_cols)) {
    j <- target_cols[k]
    x_hat <- model_fit$beta0 + sum(as.numeric(X_ref[model_fit$neighbors, j]) * model_fit$beta)
    if (!is.finite(x_hat)) {
      preds[k] <- fallback_row[j]
      fallback_count <- fallback_count + 1L
    } else {
      preds[k] <- x_hat
    }
  }
  list(predictions = preds, fallback_count = fallback_count)
}

predict_positions_grouped_v2 <- function(position_df, X_obs, X_ref, distance_info, product_kernel_info, K, lambda) {
  if (nrow(position_df) == 0) {
    return(list(predictions = numeric(0), fallback_count = 0L, total_predictions = 0L))
  }

  predictions <- numeric(nrow(position_df))
  fallback_count <- 0L
  row_split <- split(seq_len(nrow(position_df)), position_df$row_index)

  for (row_name in names(row_split)) {
    idxs <- row_split[[row_name]]
    i <- as.integer(row_name)
    model_fit <- fit_product_rbf_ridge_model(
      i = i,
      X_obs = X_obs,
      X_ref = X_ref,
      distance_info = distance_info,
      product_kernel_info = product_kernel_info,
      K = K,
      lambda = lambda
    )

    cols <- position_df$col_index[idxs]
    if (!isTRUE(model_fit$ok)) {
      predictions[idxs] <- as.numeric(X_ref[i, cols])
      fallback_count <- fallback_count + length(cols)
      next
    }

    batch_pred <- predict_with_model(
      model_fit = model_fit,
      X_ref = X_ref,
      target_cols = cols,
      fallback_row = as.numeric(X_ref[i, ])
    )
    predictions[idxs] <- batch_pred$predictions
    fallback_count <- fallback_count + as.integer(isTRUE(model_fit$fallback)) + batch_pred$fallback_count
  }

  list(
    predictions = predictions,
    fallback_count = fallback_count,
    total_predictions = nrow(position_df)
  )
}

# V1 reused pseudo-validation construction --------------------------------------
sample_positions_with_constraint <- function(candidate_idx, weights = NULL, n_select, row_obs_count, min_obs_after_mask) {
  if (n_select <= 0 || nrow(candidate_idx) == 0) {
    return(matrix(numeric(0), ncol = 2))
  }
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
  if (length(selected) == 0) {
    return(matrix(numeric(0), ncol = 2))
  }
  do.call(rbind, selected)
}

make_pseudo_validation_sets <- function(X_miss, mv_r, mnar_r, r, B = 3, pseudo_rate = 0.05, min_obs_after_mask = 3) {
  all_sets <- vector("list", B)
  for (b in seq_len(B)) {
    set.seed(100000 + 1000 * r + b)
    row_obs_count <- rowSums(!is.na(X_miss))
    obs_idx <- which(!is.na(X_miss), arr.ind = TRUE)
    eligible_mask <- row_obs_count[obs_idx[, 1]] > min_obs_after_mask
    eligible_positions <- obs_idx[eligible_mask, , drop = FALSE]

    n_val <- floor(pseudo_rate * nrow(eligible_positions))
    if (n_val < 1 || nrow(eligible_positions) == 0) {
      V_mnar <- matrix(numeric(0), ncol = 2)
      V_mar <- matrix(numeric(0), ncol = 2)
      V_val <- matrix(numeric(0), ncol = 2)
      pseudo_truth <- data.frame(
        row_index = integer(0),
        col_index = integer(0),
        protein_id = character(0),
        sample_id = character(0),
        true_value = numeric(0),
        pseudo_type = character(0),
        stringsAsFactors = FALSE
      )
      X_train <- X_miss
    } else {
      n_val_mnar <- floor(n_val * mnar_r)
      n_val_mar <- n_val - n_val_mnar

      obs_values <- X_miss[eligible_positions]
      q_low <- as.numeric(stats::quantile(obs_values, probs = mv_r, na.rm = TRUE, names = FALSE))
      w_mnar <- stats::pnorm((q_low - obs_values) / 0.3)
      w_mnar <- pmax(w_mnar, 1e-8)

      V_mnar <- sample_positions_with_constraint(eligible_positions, w_mnar, n_val_mnar, row_obs_count, min_obs_after_mask)

      selected_keys <- if (nrow(V_mnar) == 0) character(0) else paste(V_mnar[, 1], V_mnar[, 2], sep = "_")
      remaining_mask <- !(paste(eligible_positions[, 1], eligible_positions[, 2], sep = "_") %in% selected_keys)
      remaining_positions <- eligible_positions[remaining_mask, , drop = FALSE]

      updated_row_obs <- row_obs_count
      if (nrow(V_mnar) > 0) {
        for (kk in seq_len(nrow(V_mnar))) {
          updated_row_obs[V_mnar[kk, 1]] <- updated_row_obs[V_mnar[kk, 1]] - 1
        }
      }

      V_mar <- sample_positions_with_constraint(remaining_positions, NULL, n_val_mar, updated_row_obs, min_obs_after_mask)
      V_val <- rbind(V_mnar, V_mar)
      pseudo_type <- c(rep("MNAR", nrow(V_mnar)), rep("MAR", nrow(V_mar)))

      pseudo_truth <- data.frame(
        row_index = if (nrow(V_val) == 0) integer(0) else V_val[, 1],
        col_index = if (nrow(V_val) == 0) integer(0) else V_val[, 2],
        protein_id = if (nrow(V_val) == 0) character(0) else rownames(X_miss)[V_val[, 1]],
        sample_id = if (nrow(V_val) == 0) character(0) else colnames(X_miss)[V_val[, 2]],
        true_value = if (nrow(V_val) == 0) numeric(0) else X_miss[V_val],
        pseudo_type = pseudo_type,
        stringsAsFactors = FALSE
      )

      X_train <- X_miss
      if (nrow(V_val) > 0) {
        X_train[V_val] <- NA
      }
    }

    all_sets[[b]] <- list(
      b = b,
      V_mnar = V_mnar,
      V_mar = V_mar,
      V_val = V_val,
      pseudo_truth = pseudo_truth,
      X_train = X_train
    )
  }
  all_sets
}

# RBF-SARLI ratio-aware selection part -------------------------------------------------
compute_validation_ratio_nrmse <- function(X_train, X_RF_train, pseudo_truth, predicted_values, st_true_ratio, sumtable_fn, cal_nrmse_fn) {
  row_idx <- pseudo_truth$row_index
  col_idx <- pseudo_truth$col_index

  X_pred_ratio <- X_RF_train
  obs <- !is.na(X_train)
  X_pred_ratio[obs] <- X_train[obs]
  X_pred_ratio[cbind(row_idx, col_idx)] <- predicted_values

  st_pred <- sumtable_fn(X_pred_ratio)

  ratio_vals <- c(
    cal_nrmse_fn(st_true_ratio$FC.B.A, st_pred$FC.B.A),
    cal_nrmse_fn(st_true_ratio$FC.C.A, st_pred$FC.C.A),
    cal_nrmse_fn(st_true_ratio$FC.D.A, st_pred$FC.D.A)
  )

  rm(X_pred_ratio, st_pred)
  gc(verbose = FALSE)
  mean(ratio_vals, na.rm = TRUE)
}

select_best_v2_parameter <- function(validation_grid) {
  valid_grid <- validation_grid[is.finite(validation_grid$mean_validation_abundance_NRMSE), , drop = FALSE]
  if (nrow(valid_grid) == 0) {
    stop("No finite mean_validation_abundance_NRMSE values in validation grid.")
  }
  valid_grid <- valid_grid[order(valid_grid$mean_validation_abundance_NRMSE), , drop = FALSE]
  top_n <- min(nrow(valid_grid), max(10, ceiling(0.20 * nrow(valid_grid))))
  candidate_pool <- valid_grid[seq_len(top_n), , drop = FALSE]
  candidate_pool <- candidate_pool[is.finite(candidate_pool$mean_validation_ratio_NRMSE), , drop = FALSE]

  if (nrow(candidate_pool) > 0) {
    candidate_pool <- candidate_pool[order(
      candidate_pool$mean_validation_ratio_NRMSE,
      -candidate_pool$lambda,
      candidate_pool$K,
      abs(candidate_pool$c_sigma - 1),
      candidate_pool$grid_order
    ), , drop = FALSE]
    return(candidate_pool[1, , drop = FALSE])
  }

  fallback_pool <- valid_grid[seq_len(top_n), , drop = FALSE]
  fallback_pool <- fallback_pool[order(
    -fallback_pool$lambda,
    fallback_pool$K,
    abs(fallback_pool$c_sigma - 1),
    fallback_pool$mean_validation_abundance_NRMSE,
    fallback_pool$grid_order
  ), , drop = FALSE]
  fallback_pool[1, , drop = FALSE]
}

run_validation_grid_v2 <- function(X_miss, pseudo_sets, K_candidates, c_sigma_candidates, lambda_candidates, r, mv_r, mnar_r, sumtable_fn, cal_nrmse_fn) {
  grid_rows <- list()
  grid_counter <- 1L

  for (b_idx in seq_along(pseudo_sets)) {
    pseudo_set <- pseudo_sets[[b_idx]]
    X_train <- pseudo_set$X_train
    truth_df <- pseudo_set$pseudo_truth

    if (nrow(truth_df) == 0) {
      pseudo_sets[[b_idx]]$prepared <- NULL
      next
    }

    set.seed(3000000 + r * 1000 + pseudo_set$b)
    X_RF_train <- missForest::missForest(X_train)$ximp
    distance_info <- compute_product_distance_info(X_RF_train)

    X_true_ratio <- X_RF_train
    obs <- !is.na(X_train)
    X_true_ratio[obs] <- X_train[obs]
    X_true_ratio[cbind(truth_df$row_index, truth_df$col_index)] <- truth_df$true_value
    st_true_ratio <- sumtable_fn(X_true_ratio)

    pseudo_sets[[b_idx]]$prepared <- list(
      X_train = X_train,
      truth_df = truth_df,
      X_RF_train = X_RF_train,
      distance_info = distance_info,
      st_true_ratio = st_true_ratio
    )
  }

  for (K in K_candidates) {
    for (c_sigma in c_sigma_candidates) {
      for (lambda in lambda_candidates) {
        abun_metrics <- numeric(length(pseudo_sets))
        ratio_metrics <- numeric(length(pseudo_sets))
        sigma0_full_vals <- numeric(length(pseudo_sets))
        sigma0_group_vals <- numeric(length(pseudo_sets))
        fallback_total <- 0
        pred_total <- 0

        for (b_idx in seq_along(pseudo_sets)) {
          prepared <- pseudo_sets[[b_idx]]$prepared
          if (is.null(prepared)) {
            abun_metrics[b_idx] <- NA_real_
            ratio_metrics[b_idx] <- NA_real_
            sigma0_full_vals[b_idx] <- NA_real_
            sigma0_group_vals[b_idx] <- NA_real_
            next
          }

          product_kernel_info <- build_product_kernel_info(prepared$distance_info, c_sigma)
          batch <- predict_positions_grouped_v2(
            position_df = prepared$truth_df,
            X_obs = prepared$X_train,
            X_ref = prepared$X_RF_train,
            distance_info = prepared$distance_info,
            product_kernel_info = product_kernel_info,
            K = K,
            lambda = lambda
          )

          abun_metrics[b_idx] <- compute_validation_abundance_nrmse(batch$predictions, prepared$truth_df$true_value)
          ratio_metrics[b_idx] <- compute_validation_ratio_nrmse(prepared$X_train, prepared$X_RF_train, prepared$truth_df, batch$predictions, prepared$st_true_ratio, sumtable_fn, cal_nrmse_fn)
          sigma0_full_vals[b_idx] <- prepared$distance_info$sigma0_full
          sigma0_group_vals[b_idx] <- prepared$distance_info$sigma0_group
          fallback_total <- fallback_total + batch$fallback_count
          pred_total <- pred_total + batch$total_predictions

          rm(product_kernel_info, batch)
          gc(verbose = FALSE)
        }

        grid_rows[[grid_counter]] <- data.frame(
          matrix_id = r,
          MV = mv_r,
          MNAR = mnar_r,
          K = K,
          c_sigma = c_sigma,
          lambda = lambda,
          grid_order = grid_counter,
          mean_validation_abundance_NRMSE = mean(abun_metrics, na.rm = TRUE),
          mean_validation_ratio_NRMSE = mean(ratio_metrics, na.rm = TRUE),
          validation_fallback_count = fallback_total,
          validation_total_predictions = pred_total,
          validation_fallback_rate = if (pred_total == 0) 0 else fallback_total / pred_total,
          sigma0_full_mean = mean(sigma0_full_vals, na.rm = TRUE),
          sigma0_group_mean = mean(sigma0_group_vals, na.rm = TRUE),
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
  }

  for (b_idx in seq_along(pseudo_sets)) {
    prepared <- pseudo_sets[[b_idx]]$prepared
    if (!is.null(prepared)) {
      rm(prepared)
      pseudo_sets[[b_idx]]$prepared <- NULL
    }
  }
  gc(verbose = FALSE)

  do.call(rbind, grid_rows)
}

run_final_imputation_v2 <- function(X_miss, X_RF, best_K, best_c_sigma, best_lambda) {
  distance_info_final <- compute_product_distance_info(X_RF)
  product_kernel_info_final <- build_product_kernel_info(distance_info_final, best_c_sigma)
  best_sigma_full_final <- product_kernel_info_final$sigma_full
  best_sigma_group_final <- product_kernel_info_final$sigma_group

  mis_idx <- which(is.na(X_miss), arr.ind = TRUE)
  X_imp <- X_miss
  fallback_count <- 0L
  total_missing <- nrow(mis_idx)

  if (nrow(mis_idx) > 0) {
    position_df <- data.frame(
      row_index = mis_idx[, 1],
      col_index = mis_idx[, 2],
      stringsAsFactors = FALSE
    )
    batch <- predict_positions_grouped_v2(
      position_df = position_df,
      X_obs = X_miss,
      X_ref = X_RF,
      distance_info = distance_info_final,
      product_kernel_info = product_kernel_info_final,
      K = best_K,
      lambda = best_lambda
    )
    for (pp in seq_len(nrow(position_df))) {
      X_imp[position_df$row_index[pp], position_df$col_index[pp]] <- batch$predictions[pp]
    }
    fallback_count <- batch$fallback_count
  }

  obs <- !is.na(X_miss)
  X_imp[obs] <- X_miss[obs]

  list(
    X_imp = X_imp,
    best_sigma_full_final = best_sigma_full_final,
    best_sigma_group_final = best_sigma_group_final,
    final_fallback_count = fallback_count,
    final_total_missing = total_missing,
    final_fallback_rate = if (total_missing == 0) 0 else fallback_count / total_missing
  )
}

process_single_matrix_v2 <- function(r, ion_miss, ion_rf, mv, mnar, idx, K_candidates, c_sigma_candidates, lambda_candidates, v2_cache_dir) {
  cache_file <- file.path(v2_cache_dir, sprintf("matrix_%03d_RBF_SARLI_result.RData", r))
  if (file.exists(cache_file)) {
    load(cache_file)
    matrix_log_message(r, "loaded cached RBF-SARLI result")
    return(list(
      matrix_id = r,
      ok = TRUE,
      ion_rbf_lls_v2_r = ion_rbf_lls_v2_r,
      best_param_v2_r = best_param_v2_r,
      validation_grid_result_v2_r = validation_grid_result_v2_r,
      fallback_info_v2_r = fallback_info_v2_r,
      cached = TRUE
    ))
  }

  matrix_log_message(r, "RBF-SARLI processing started")
  result <- tryCatch(
    {
      X_miss <- ion_miss[[r]]
      X_RF <- ion_rf[[r]]
      if (is.null(X_RF)) {
        stop("RF baseline missing for matrix ", r)
      }

      pseudo_sets <- make_pseudo_validation_sets(X_miss, mv[r], mnar[r], r, B = 3, pseudo_rate = 0.05, min_obs_after_mask = 3)
      local_SumTable <- SumTable
      local_cal_nrmse <- cal.nrmse
      validation_grid_result_v2_r <- run_validation_grid_v2(X_miss, pseudo_sets, K_candidates, c_sigma_candidates, lambda_candidates, r, mv[r], mnar[r], sumtable_fn = local_SumTable, cal_nrmse_fn = local_cal_nrmse)
      matrix_log_message(r, "RBF-SARLI validation grid completed")

      best_row <- select_best_v2_parameter(validation_grid_result_v2_r)
      final_res <- run_final_imputation_v2(X_miss, X_RF, best_row$K, best_row$c_sigma, best_row$lambda)
      matrix_log_message(r, "RBF-SARLI final imputation completed")

      best_param_v2_r <- data.frame(
        matrix_id = r,
        MV = mv[r],
        MNAR = mnar[r],
        repeat_id = idx[r],
        best_K = best_row$K,
        best_c_sigma = best_row$c_sigma,
        best_sigma_full_final = final_res$best_sigma_full_final,
        best_sigma_group_final = final_res$best_sigma_group_final,
        best_lambda = best_row$lambda,
        best_validation_abundance_NRMSE = best_row$mean_validation_abundance_NRMSE,
        best_validation_ratio_NRMSE = best_row$mean_validation_ratio_NRMSE,
        validation_fallback_count = best_row$validation_fallback_count,
        validation_fallback_rate = best_row$validation_fallback_rate,
        final_fallback_count = final_res$final_fallback_count,
        final_fallback_rate = final_res$final_fallback_rate,
        stringsAsFactors = FALSE
      )

      fallback_info_v2_r <- data.frame(
        matrix_id = r,
        MV = mv[r],
        MNAR = mnar[r],
        repeat_id = idx[r],
        validation_fallback_count = best_row$validation_fallback_count,
        validation_total_predictions = best_row$validation_total_predictions,
        validation_fallback_rate = best_row$validation_fallback_rate,
        final_fallback_count = final_res$final_fallback_count,
        final_total_missing = final_res$final_total_missing,
        final_fallback_rate = final_res$final_fallback_rate,
        stringsAsFactors = FALSE
      )

      ion_rbf_lls_v2_r <- final_res$X_imp
      save(ion_rbf_lls_v2_r, best_param_v2_r, validation_grid_result_v2_r, fallback_info_v2_r, file = cache_file)
      rm(pseudo_sets, final_res, X_miss, X_RF)
      gc(verbose = FALSE)
      matrix_log_message(r, "RBF-SARLI completed and cached")

      list(
        matrix_id = r,
        ok = TRUE,
        ion_rbf_lls_v2_r = ion_rbf_lls_v2_r,
        best_param_v2_r = best_param_v2_r,
        validation_grid_result_v2_r = validation_grid_result_v2_r,
        fallback_info_v2_r = fallback_info_v2_r,
        cached = FALSE
      )
    },
    error = function(e) {
      matrix_log_message(r, "RBF-SARLI failed |", conditionMessage(e))
      list(matrix_id = r, ok = FALSE, error = conditionMessage(e))
    }
  )
  result
}

parse_target_ids <- function(x, max_id = 90) {
  x <- trimws(x)

  if (!nzchar(x)) {
    return(seq_len(max_id))
  }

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

main <- function() {
  ensure_dir(v2_result_dir)
  ensure_dir(v2_cache_dir)
  ensure_dir(v2_csv_dir)
  ensure_dir(v2_log_dir)
  install_and_load(required_packages)

  if (!file.exists(function_file)) stop("Missing function file: ", function_file)
  if (!file.exists(original_rf_rdata)) stop("Missing original RF reproduced results: ", original_rf_rdata)

  source(function_file)
  load(original_rf_rdata)

  log_message("Starting RBF-SARLI RF-RBF-LLS run with group product kernel and ratio-aware selection.")
  log_message("validation positions are sampled only from observed entries of ion_miss[[r]].")
  log_message("true missing entries from addMiss are used only in final evaluation.")

  K_candidates <- c(50, 100, 150, 200)
  c_sigma_candidates <- c(0.5, 1, 2, 4)
  lambda_candidates <- c(1e-4, 1e-3, 1e-2, 1e-1, 1, 10)

  target_ids_env <- Sys.getenv("RF_RBF_LLS_TARGET_IDS", unset = "")
  target_ids <- parse_target_ids(target_ids_env, max_id = 90)

  completed_ids <- integer(0)
  cache_files <- list.files(v2_cache_dir, pattern = "^matrix_[0-9]{3}_RBF_SARLI_result\\.RData$", full.names = FALSE)
  if (length(cache_files) > 0) {
    completed_ids <- sort(unique(as.integer(sub("^matrix_([0-9]{3})_.*$", "\\1", cache_files))))
    completed_ids <- completed_ids[is.finite(completed_ids)]
  }
  pending_ids <- setdiff(target_ids, completed_ids)

  log_message("Target RBF-SARLI matrix count:", length(target_ids), "| IDs:", paste(target_ids, collapse = ","))
  log_message("Already cached RBF-SARLI matrices:", length(completed_ids), "| IDs:", if (length(completed_ids) == 0) "none" else paste(completed_ids, collapse = ","))
  log_message("Pending RBF-SARLI matrices:", length(pending_ids), "| IDs:", if (length(pending_ids) == 0) "none" else paste(pending_ids, collapse = ","))

  workers_env <- Sys.getenv("RF_RBF_LLS_WORKERS", unset = "1")
  n_workers <- suppressWarnings(as.integer(workers_env))
  if (!is.finite(n_workers) || is.na(n_workers) || n_workers < 1) n_workers <- 1
  n_workers <- min(n_workers, length(pending_ids))
  log_message("Using stable parallel execution for RBF-SARLI with", n_workers, "workers.")

  results <- vector("list", length(target_ids))
  if (length(completed_ids) > 0) {
    for (r in completed_ids) {
      cache_file <- file.path(v2_cache_dir, sprintf("matrix_%03d_RBF_SARLI_result.RData", r))
      if (file.exists(cache_file)) {
        load(cache_file)
        results[[r]] <- list(
          matrix_id = r,
          ok = TRUE,
          ion_rbf_lls_v2_r = ion_rbf_lls_v2_r,
          best_param_v2_r = best_param_v2_r,
          validation_grid_result_v2_r = validation_grid_result_v2_r,
          fallback_info_v2_r = fallback_info_v2_r,
          cached = TRUE
        )
        log_message("Loaded cached RBF-SARLI matrix", r, "result.")
      }
    }
  }

  failed_matrices_v2 <- integer(0)
  if (length(pending_ids) > 0) {
    if (n_workers == 1L) {
      for (r in pending_ids) {
        res <- process_single_matrix_v2(r, ion_miss, ion_rf, mv, mnar, idx, K_candidates, c_sigma_candidates, lambda_candidates, v2_cache_dir)
        results[[r]] <- res
        if (is.null(res) || !isTRUE(res$ok)) {
          failed_matrices_v2 <- c(failed_matrices_v2, r)
          log_message("Recorded failed RBF-SARLI matrix", r)
        } else if (isTRUE(res$cached)) {
          log_message("Skipped cached RBF-SARLI matrix", r)
        } else {
          log_message("Collected successful RBF-SARLI matrix", r)
        }
      }
    } else {
      cl <- parallel::makeCluster(n_workers, type = "PSOCK")
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterExport(cl, varlist = c("function_file"), envir = environment())
      parallel::clusterEvalQ(cl, {
        options(stringsAsFactors = FALSE)
        suppressPackageStartupMessages(library(missForest))
        suppressPackageStartupMessages(library(MASS))
        source(function_file)
        NULL
      })
      parallel::clusterExport(
        cl,
        varlist = c(
          "function_file", "v2_cache_dir", "v2_log_dir", "ion_miss", "ion_rf", "mv", "mnar", "idx",
          "K_candidates", "c_sigma_candidates", "lambda_candidates",
          "timestamp_string", "matrix_log_file", "matrix_log_message",
          "row_standardize", "compute_validation_abundance_nrmse", "compute_product_distance_info",
          "build_product_kernel_info", "safe_solve_beta", "fit_product_rbf_ridge_model",
          "predict_with_model", "predict_positions_grouped_v2", "sample_positions_with_constraint",
          "make_pseudo_validation_sets", "compute_validation_ratio_nrmse", "select_best_v2_parameter",
          "run_validation_grid_v2", "run_final_imputation_v2", "process_single_matrix_v2"
        ),
        envir = environment()
      )
      parallel_results <- parallel::parLapplyLB(cl, pending_ids, function(r) {
        process_single_matrix_v2(r, ion_miss, ion_rf, mv, mnar, idx, K_candidates, c_sigma_candidates, lambda_candidates, v2_cache_dir)
      })
      names(parallel_results) <- as.character(pending_ids)
      for (r in pending_ids) {
        res <- parallel_results[[as.character(r)]]
        results[[r]] <- res
        if (is.null(res) || !isTRUE(res$ok)) {
          failed_matrices_v2 <- c(failed_matrices_v2, r)
          log_message("Recorded failed RBF-SARLI matrix", r)
        } else if (isTRUE(res$cached)) {
          log_message("Skipped cached RBF-SARLI matrix", r)
        } else {
          log_message("Collected successful RBF-SARLI matrix", r)
        }
      }
    }
  }

  ion_rbf_lls_v2 <- vector("list", 90)
  parameter_selection_per_matrix_v2 <- vector("list", 90)
  validation_all_results_v2 <- vector("list", 90)
  fallback_summary_v2 <- vector("list", 90)

  cache_files_all <- list.files(v2_cache_dir, pattern = "^matrix_[0-9]{3}_RBF_SARLI_result\\.RData$", full.names = TRUE)
  cache_ids_all <- sort(unique(as.integer(sub("^matrix_([0-9]{3})_.*$", "\\1", basename(cache_files_all)))))
  cache_ids_all <- cache_ids_all[is.finite(cache_ids_all) & !is.na(cache_ids_all)]

  for (r in cache_ids_all) {
    cache_file <- file.path(v2_cache_dir, sprintf("matrix_%03d_RBF_SARLI_result.RData", r))
    if (!file.exists(cache_file)) next
    load(cache_file)
    ion_rbf_lls_v2[[r]] <- ion_rbf_lls_v2_r
    parameter_selection_per_matrix_v2[[r]] <- best_param_v2_r
    validation_all_results_v2[[r]] <- validation_grid_result_v2_r
    fallback_summary_v2[[r]] <- fallback_info_v2_r
  }

  failed_matrices_v2 <- setdiff(target_ids, cache_ids_all)

  parameter_selection_per_matrix_v2 <- do.call(rbind, parameter_selection_per_matrix_v2[!vapply(parameter_selection_per_matrix_v2, is.null, logical(1))])
  validation_all_results_v2 <- do.call(rbind, validation_all_results_v2[!vapply(validation_all_results_v2, is.null, logical(1))])
  fallback_summary_v2 <- do.call(rbind, fallback_summary_v2[!vapply(fallback_summary_v2, is.null, logical(1))])

  write_csv_safe(parameter_selection_per_matrix_v2, file.path(v2_csv_dir, "RBF_SARLI_parameter_selection.csv"))
  write_csv_safe(validation_all_results_v2, file.path(v2_csv_dir, "RBF_SARLI_validation_all_results.csv"))
  write_csv_safe(fallback_summary_v2, file.path(v2_csv_dir, "RBF_SARLI_fallback_summary.csv"))

  save_rdata_safe(
    objects = c("ion_rbf_lls_v2", "parameter_selection_per_matrix_v2", "validation_all_results_v2", "fallback_summary_v2", "failed_matrices_v2"),
    path = file.path(v2_result_dir, "new_RBF_SARLI_results.RData"),
    envir = environment()
  )

  if (length(failed_matrices_v2) > 0) {
    log_message("RBF-SARLI completed with failed matrices:", paste(failed_matrices_v2, collapse = ","))
  } else {
    log_message("RBF-SARLI completed successfully for all matrices.")
  }
}

if (Sys.getenv("RF_RBF_LLS_SKIP_MAIN") != "1") {
  main()
}
