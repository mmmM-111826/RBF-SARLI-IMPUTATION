suppressPackageStartupMessages({
  if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx", repos = "https://cloud.r-project.org")
  if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr", repos = "https://cloud.r-project.org")
  if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2", repos = "https://cloud.r-project.org")
  if (!requireNamespace("missForest", quietly = TRUE)) install.packages("missForest", repos = "https://cloud.r-project.org")
  if (!requireNamespace("MSnbase", quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install("MSnbase", ask = FALSE, update = FALSE)
  }
  if (!requireNamespace("pcaMethods", quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install("pcaMethods", ask = FALSE, update = FALSE)
  }
  if (!requireNamespace("VIM", quietly = TRUE)) install.packages("VIM", repos = "https://cloud.r-project.org")
  if (!requireNamespace("tictoc", quietly = TRUE)) install.packages("tictoc", repos = "https://cloud.r-project.org")
  if (!requireNamespace("pROC", quietly = TRUE)) install.packages("pROC", repos = "https://cloud.r-project.org")
  if (!requireNamespace("future.apply", quietly = TRUE)) install.packages("future.apply", repos = "https://cloud.r-project.org")
  if (!requireNamespace("xgboost", quietly = TRUE)) install.packages("xgboost", repos = "https://cloud.r-project.org")
})

suppressPackageStartupMessages({
  library(openxlsx)
  library(dplyr)
  library(ggplot2)
  library(missForest)
  library(MSnbase)
  library(pcaMethods)
  library(VIM)
  library(tictoc)
  library(pROC)
  library(future.apply)
  library(xgboost)
})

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
input_dir <- data_dir
output_dir <- results_rf_knn_xgb_dir
cache_dir <- file.path(output_dir, "cache")
rf_cache_dir <- file.path(cache_dir, "rf_baseline")
new_cache_dir <- file.path(cache_dir, "new_model")
log_dir <- file.path(cache_dir, "logs")
results_dir <- file.path(output_dir, "results")
figures_dir <- file.path(output_dir, "figures")

for (dir_path in c(output_dir, cache_dir, rf_cache_dir, new_cache_dir, log_dir, results_dir, figures_dir)) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
}

source(original_functions_file, local = .GlobalEnv)

safe_sd <- function(x) {
  y <- stats::sd(x, na.rm = TRUE)
  if (is.na(y)) 0 else y
}

safe_mean <- function(x) {
  y <- mean(x, na.rm = TRUE)
  if (is.nan(y) || is.na(y)) NA_real_ else y
}

parse_dataset_name <- function(x) {
  m <- regexec("MV_([0-9.]+)_MNAR_([0-9.]+)_([0-9]+)", x)
  parts <- regmatches(x, m)[[1]]
  data.frame(
    dataset = x,
    MV_rate = as.numeric(parts[2]),
    MNAR_rate = as.numeric(parts[3]),
    repeat_id = as.integer(parts[4]),
    stringsAsFactors = FALSE
  )
}

get_knn_neighbors_by_original_logic <- function(X_complete, k = 10) {
  X <- as.matrix(X_complete)
  n <- nrow(X)
  p <- ncol(X)

  col_min <- apply(X, 2, min, na.rm = TRUE)
  col_max <- apply(X, 2, max, na.rm = TRUE)
  col_rng <- col_max - col_min
  col_rng[col_rng == 0] <- 1

  Z <- sweep(X, 2, col_min, "-")
  Z <- sweep(Z, 2, col_rng, "/")

  D <- as.matrix(dist(Z, method = "manhattan")) / p
  diag(D) <- Inf

  knn_idx <- matrix(NA_integer_, nrow = n, ncol = k)
  knn_dist <- matrix(NA_real_, nrow = n, ncol = k)

  for (i in seq_len(n)) {
    ord <- order(D[i, ])[1:k]
    knn_idx[i, ] <- ord
    knn_dist[i, ] <- D[i, ord]
  }

  rownames(knn_idx) <- rownames(X)
  rownames(knn_dist) <- rownames(X)

  list(idx = knn_idx, dist = knn_dist)
}

make_rf_knn_neighbor_features <- function(X_base, X_rf, knn_info, mask_pos) {
  X_base <- as.matrix(X_base)
  X_rf <- as.matrix(X_rf)
  idx <- which(mask_pos, arr.ind = TRUE)

  row_mean <- rowMeans(X_base, na.rm = TRUE)
  row_sd <- apply(X_base, 1, safe_sd)
  row_missrate <- rowMeans(is.na(X_base))

  col_mean <- colMeans(X_base, na.rm = TRUE)
  col_sd <- apply(X_base, 2, safe_sd)
  col_missrate <- colMeans(is.na(X_base))

  global_mean <- mean(X_base, na.rm = TRUE)

  row_mean[is.na(row_mean)] <- global_mean
  row_sd[is.na(row_sd)] <- 0
  col_mean[is.na(col_mean)] <- global_mean
  col_sd[is.na(col_sd)] <- 0

  eps <- 1e-8
  feat_list <- vector("list", nrow(idx))

  for (a in seq_len(nrow(idx))) {
    i <- idx[a, 1]
    j <- idx[a, 2]

    nb <- knn_info$idx[i, ]
    dst <- knn_info$dist[i, ]
    nb_values <- X_rf[nb, j]
    w <- 1 / (dst + eps)

    knn_mean <- mean(nb_values, na.rm = TRUE)
    knn_median <- median(nb_values, na.rm = TRUE)
    knn_wmean <- sum(w * nb_values, na.rm = TRUE) / sum(w, na.rm = TRUE)
    knn_sd <- sd(nb_values, na.rm = TRUE)
    if (is.na(knn_sd)) knn_sd <- 0

    rf_pred <- X_rf[i, j]

    feat_list[[a]] <- data.frame(
      rf_pred = rf_pred,
      knn_mean = knn_mean,
      knn_median = knn_median,
      knn_wmean = knn_wmean,
      knn_sd = knn_sd,
      diff_rf_knn_mean = rf_pred - knn_mean,
      diff_rf_knn_median = rf_pred - knn_median,
      diff_rf_knn_wmean = rf_pred - knn_wmean,
      knn_min_dist = min(dst, na.rm = TRUE),
      knn_mean_dist = mean(dst, na.rm = TRUE),
      row_mean = row_mean[i],
      row_sd = row_sd[i],
      row_missrate = row_missrate[i],
      col_mean = col_mean[j],
      col_sd = col_sd[j],
      col_missrate = col_missrate[j]
    )
  }

  feat <- do.call(rbind, feat_list)
  feat
}

get_auc_from_sumtable <- function(df, rank_col) {
  tmp <- df[, c(rank_col, "species")]
  tmp$DE <- grepl("ECOLI|YEAST", tmp$species)
  ord <- order(tmp[[rank_col]], decreasing = FALSE)
  tmp <- tmp[ord, , drop = FALSE]
  score <- rev(seq_len(nrow(tmp)))
  as.numeric(pROC::auc(pROC::roc(tmp$DE, score, direction = "<", quiet = TRUE)))
}

evaluate_method <- function(imputed_list, ion_miss, ion, time_vec, method_name) {
  sum_list <- lapply(imputed_list, SumTable)
  out <- vector("list", length(imputed_list))

  for (i in seq_along(imputed_list)) {
    dataset_name <- names(ion_miss)[i]
    meta <- parse_dataset_name(dataset_name)
    X_true <- ion[rownames(ion_miss[[i]]), , drop = FALSE]
    sum_df <- sum_list[[i]]

    tp_code_b <- sum(sum_df$adj.p.B.A < 0.05 & sum_df$species == "ECOLI")
    tp_code_c <- sum(sum_df$adj.p.C.A < 0.05 & sum_df$species == "ECOLI")
    tp_code_d <- sum(sum_df$adj.p.D.A < 0.05 & sum_df$species == "ECOLI")

    fp_b <- sum(sum_df$adj.p.B.A < 0.05 & sum_df$species == "HUMAN")
    fp_c <- sum(sum_df$adj.p.C.A < 0.05 & sum_df$species == "HUMAN")
    fp_d <- sum(sum_df$adj.p.D.A < 0.05 & sum_df$species == "HUMAN")

    tp_paper_b <- sum(sum_df$adj.p.B.A < 0.05 & sum_df$species %in% c("ECOLI", "YEAST"))
    tp_paper_c <- sum(sum_df$adj.p.C.A < 0.05 & sum_df$species %in% c("ECOLI", "YEAST"))
    tp_paper_d <- sum(sum_df$adj.p.D.A < 0.05 & sum_df$species %in% c("ECOLI", "YEAST"))

    out[[i]] <- cbind(
      meta,
      data.frame(
        method = method_name,
        time = time_vec[i],
        NRMSE_abundance = missForest::nrmse(imputed_list[[i]], ion_miss[[i]], X_true),
        MAE.B.A = mean(abs(sum_df$FC.B.A - sum_df$ori.FC.B.A)),
        MAE.C.A = mean(abs(sum_df$FC.C.A - sum_df$ori.FC.C.A)),
        MAE.D.A = mean(abs(sum_df$FC.D.A - sum_df$ori.FC.D.A)),
        NRMSE.B.A = cal.nrmse(sum_df$ori.FC.B.A, sum_df$FC.B.A),
        NRMSE.C.A = cal.nrmse(sum_df$ori.FC.C.A, sum_df$FC.C.A),
        NRMSE.D.A = cal.nrmse(sum_df$ori.FC.D.A, sum_df$FC.D.A),
        TP_code.B.A = tp_code_b,
        TP_code.C.A = tp_code_c,
        TP_code.D.A = tp_code_d,
        FP.B.A = fp_b,
        FP.C.A = fp_c,
        FP.D.A = fp_d,
        FADR_code.B.A = fp_b / (tp_code_b + fp_b),
        FADR_code.C.A = fp_c / (tp_code_c + fp_c),
        FADR_code.D.A = fp_d / (tp_code_d + fp_d),
        TP_paper.B.A = tp_paper_b,
        TP_paper.C.A = tp_paper_c,
        TP_paper.D.A = tp_paper_d,
        FADR_paper.B.A = fp_b / (tp_paper_b + fp_b),
        FADR_paper.C.A = fp_c / (tp_paper_c + fp_c),
        FADR_paper.D.A = fp_d / (tp_paper_d + fp_d),
        AUC.B.A = get_auc_from_sumtable(sum_df, "adj.p.B.A"),
        AUC.C.A = get_auc_from_sumtable(sum_df, "adj.p.C.A"),
        AUC.D.A = get_auc_from_sumtable(sum_df, "adj.p.D.A"),
        stringsAsFactors = FALSE
      )
    )
  }

  metrics <- bind_rows(out)
  list(metrics = metrics, sum_list = sum_list)
}

metric_cols <- c(
  "time", "NRMSE_abundance", "MAE.B.A", "MAE.C.A", "MAE.D.A",
  "NRMSE.B.A", "NRMSE.C.A", "NRMSE.D.A",
  "TP_code.B.A", "TP_code.C.A", "TP_code.D.A",
  "FP.B.A", "FP.C.A", "FP.D.A",
  "FADR_code.B.A", "FADR_code.C.A", "FADR_code.D.A",
  "TP_paper.B.A", "TP_paper.C.A", "TP_paper.D.A",
  "FADR_paper.B.A", "FADR_paper.C.A", "FADR_paper.D.A",
  "AUC.B.A", "AUC.C.A", "AUC.D.A"
)

summarise_metrics <- function(df, group_vars) {
  df %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      across(
        all_of(metric_cols),
        list(mean = ~ mean(.x, na.rm = TRUE), sd = ~ sd(.x, na.rm = TRUE)),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
}

compute_improvement <- function(rf_df, new_df) {
  join_vars <- c("dataset", "MV_rate", "MNAR_rate", "repeat_id")
  merged <- rf_df %>%
    select(all_of(join_vars), all_of(metric_cols)) %>%
    rename_with(~ paste0(.x, "_RF"), all_of(metric_cols)) %>%
    inner_join(
      new_df %>% select(all_of(join_vars), all_of(metric_cols)) %>% rename_with(~ paste0(.x, "_New"), all_of(metric_cols)),
      by = join_vars
    )

  smaller_better <- c(
    "time", "NRMSE_abundance", "MAE.B.A", "MAE.C.A", "MAE.D.A",
    "NRMSE.B.A", "NRMSE.C.A", "NRMSE.D.A",
    "FP.B.A", "FP.C.A", "FP.D.A",
    "FADR_code.B.A", "FADR_code.C.A", "FADR_code.D.A",
    "FADR_paper.B.A", "FADR_paper.C.A", "FADR_paper.D.A"
  )
  larger_better <- c(
    "TP_code.B.A", "TP_code.C.A", "TP_code.D.A",
    "TP_paper.B.A", "TP_paper.C.A", "TP_paper.D.A",
    "AUC.B.A", "AUC.C.A", "AUC.D.A"
  )

  for (m in smaller_better) {
    merged[[paste0(m, "_ImprovementPct")]] <- (merged[[paste0(m, "_RF")]] - merged[[paste0(m, "_New")]]) / merged[[paste0(m, "_RF")]] * 100
  }
  for (m in larger_better) {
    merged[[paste0(m, "_Improvement")]] <- merged[[paste0(m, "_New")]] - merged[[paste0(m, "_RF")]]
  }
  merged
}

plot_two_method_metric <- function(metrics_df, y_col, y_label, file_name, aggregate_fun = mean) {
  agg <- metrics_df %>%
    group_by(method, MV_rate, MNAR_rate) %>%
    summarise(value = aggregate_fun(.data[[y_col]], na.rm = TRUE), .groups = "drop")

  p <- ggplot(agg, aes(x = interaction(MV_rate, MNAR_rate, sep = "-"), y = value, fill = method)) +
    geom_col(position = "dodge") +
    theme_bw(base_size = 12) +
    xlab("MV-MNAR") +
    ylab(y_label) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(filename = file.path(figures_dir, file_name), plot = p, width = 12, height = 6, dpi = 300)
}

cat("Stage 1: data processing and missing matrix generation\n")
ion <- openxlsx::read.xlsx(file.path(input_dir, "56 biological replicates_quantitative data.xlsx"))
rownames(ion) <- ion$ID
ion <- ion[, c(-1, -2)]
ion <- ion[, 1:32]
ion[ion <= 10] <- NA
ion <- ion[rowSums(is.na(ion)) == 0, ]

mv <- c(rep(0.1, 30), rep(0.2, 30), rep(0.3, 30))
mnar <- c(rep(c(rep(0.2, 10), rep(0.5, 10), rep(0.8, 10)), 3))
idx <- rep(1:10, 9)

set.seed(233)
pick.seeds <- sample(1:10000, 90)
ion_miss <- vector("list", 90)
for (i in seq_len(90)) {
  tmp <- addMiss(ion, MV.rate = mv[i], MNAR.ratio = mnar[i], ini.seed = pick.seeds[i])
  tmp <- tmp[rowSums(is.na(tmp)) < ncol(tmp), , drop = FALSE]
  ion_miss[[i]] <- tmp
}
names(ion_miss) <- paste0("MV_", mv, "_MNAR_", mnar, "_", idx)

save(ion, ion_miss, file = file.path(results_dir, "stage1_ion_and_missing.RData"))

available_cores <- parallel::detectCores(logical = TRUE)
workers <- min(max(available_cores - 2, 1), 4)
future::plan(future::multisession, workers = workers)

cat("Stage 2: original RF baseline with cache\n")
run_rf_one <- function(r) {
  cache_file <- file.path(rf_cache_dir, sprintf("rf_%03d.rds", r))
  if (file.exists(cache_file)) {
    return(readRDS(cache_file))
  }

  t0 <- Sys.time()
  obj <- missForest::missForest(ion_miss[[r]])
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res <- list(index = r, dataset = names(ion_miss)[r], ximp = obj$ximp, time = elapsed)
  saveRDS(res, cache_file)
  res
}

rf_results_raw <- future.apply::future_lapply(seq_along(ion_miss), function(r) {
  tryCatch(
    run_rf_one(r),
    error = function(e) {
      writeLines(as.character(e), con = file.path(log_dir, sprintf("error_rf_%03d.txt", r)))
      NULL
    }
  )
}, future.seed = TRUE)

rf_ok <- !vapply(rf_results_raw, is.null, logical(1))
if (!all(rf_ok)) stop(sprintf("RF baseline failed for datasets: %s", paste(which(!rf_ok), collapse = ",")))

ion_rf <- vector("list", length(ion_miss))
time_rf <- numeric(length(ion_miss))
for (obj in rf_results_raw) {
  ion_rf[[obj$index]] <- obj$ximp
  time_rf[obj$index] <- obj$time
}
names(ion_rf) <- names(ion_miss)
save(ion, ion_miss, ion_rf, time_rf, file = file.path(results_dir, "original_RF_results.RData"))

cat("Stage 3: RF + KNN10 + XGBoost residual model with cache\n")
run_new_one <- function(r) {
  cache_file <- file.path(new_cache_dir, sprintf("new_%03d.rds", r))
  if (file.exists(cache_file)) {
    return(readRDS(cache_file))
  }

  X_true <- ion[rownames(ion_miss[[r]]), , drop = FALSE]
  X_miss <- ion_miss[[r]]
  M_test <- is.na(X_miss)

  set.seed(1000 + r)
  obs_pos <- which(!is.na(X_miss))
  cal_size <- floor(length(obs_pos) * 0.05)
  cal_pos <- sample(obs_pos, size = cal_size)
  M_cal <- matrix(FALSE, nrow = nrow(X_miss), ncol = ncol(X_miss))
  M_cal[cal_pos] <- TRUE
  X_cal_miss <- X_miss
  X_cal_miss[M_cal] <- NA

  t0 <- Sys.time()
  rf_cal <- missForest::missForest(X_cal_miss)
  X_rf_cal <- rf_cal$ximp

  knn_cal <- get_knn_neighbors_by_original_logic(X_rf_cal, k = 10)
  feat_cal <- make_rf_knn_neighbor_features(X_cal_miss, X_rf_cal, knn_cal, M_cal)
  y_cal <- as.matrix(X_true)[M_cal] - as.matrix(X_rf_cal)[M_cal]

  set.seed(2024 + r)
  train_idx <- sample(seq_len(nrow(feat_cal)), size = floor(0.8 * nrow(feat_cal)))
  dtrain <- xgboost::xgb.DMatrix(data = as.matrix(feat_cal[train_idx, , drop = FALSE]), label = y_cal[train_idx])
  dvalid <- xgboost::xgb.DMatrix(data = as.matrix(feat_cal[-train_idx, , drop = FALSE]), label = y_cal[-train_idx])

  params <- list(
    objective = "reg:squarederror",
    eta = 0.05,
    max_depth = 3,
    min_child_weight = 5,
    subsample = 0.8,
    colsample_bytree = 0.8
  )

  xgb_fit <- xgboost::xgb.train(
    params = params,
    data = dtrain,
    nrounds = 500,
    watchlist = list(train = dtrain, valid = dvalid),
    early_stopping_rounds = 30,
    verbose = 0
  )

  X_rf_main <- ion_rf[[r]]
  knn_main <- get_knn_neighbors_by_original_logic(X_rf_main, k = 10)
  feat_test <- make_rf_knn_neighbor_features(X_miss, X_rf_main, knn_main, M_test)
  dtest <- xgboost::xgb.DMatrix(data = as.matrix(feat_test))
  resid_pred <- predict(xgb_fit, dtest)
  low <- quantile(y_cal, 0.01, na.rm = TRUE)
  high <- quantile(y_cal, 0.99, na.rm = TRUE)
  resid_pred_clip <- pmin(pmax(resid_pred, low), high)

  X_final <- X_rf_main
  X_final[M_test] <- as.matrix(X_rf_main)[M_test] + resid_pred_clip

  imp <- xgboost::xgb.importance(model = xgb_fit)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  res <- list(
    index = r,
    dataset = names(ion_miss)[r],
    ximp = X_final,
    time = elapsed,
    feature_importance = imp,
    best_iteration = xgb_fit$best_iteration,
    train_rows = nrow(feat_cal),
    test_missing_n = sum(M_test)
  )
  saveRDS(res, cache_file)
  res
}

new_results_raw <- future.apply::future_lapply(seq_along(ion_miss), function(r) {
  tryCatch(
    run_new_one(r),
    error = function(e) {
      writeLines(as.character(e), con = file.path(log_dir, sprintf("error_new_%03d.txt", r)))
      NULL
    }
  )
}, future.seed = TRUE)

new_ok <- !vapply(new_results_raw, is.null, logical(1))
if (!all(new_ok)) stop(sprintf("New model failed for datasets: %s", paste(which(!new_ok), collapse = ",")))

ion_rf_knn10_xgb <- vector("list", length(ion_miss))
time_new <- numeric(length(ion_miss))
importance_list <- vector("list", length(ion_miss))
for (obj in new_results_raw) {
  ion_rf_knn10_xgb[[obj$index]] <- obj$ximp
  time_new[obj$index] <- obj$time
  importance_list[[obj$index]] <- cbind(dataset = obj$dataset, obj$feature_importance)
}
names(ion_rf_knn10_xgb) <- names(ion_miss)

save(ion_rf_knn10_xgb, time_new, file = file.path(results_dir, "RF_kNN_XGBoost_results.RData"))

cat("Evaluation and export\n")
rf_eval <- evaluate_method(ion_rf, ion_miss, ion, time_rf, "RF")
new_eval <- evaluate_method(ion_rf_knn10_xgb, ion_miss, ion, time_new, "RF-kNN-XGBoost")
metrics_all <- bind_rows(rf_eval$metrics, new_eval$metrics)

summary_condition <- summarise_metrics(metrics_all, c("method", "MV_rate", "MNAR_rate"))
summary_overall <- summarise_metrics(metrics_all, c("method"))
improvement_df <- compute_improvement(rf_eval$metrics, new_eval$metrics)
importance_df <- bind_rows(importance_list)

openxlsx::write.xlsx(metrics_all, file = file.path(results_dir, "metric_repeat_level.xlsx"), overwrite = TRUE)
openxlsx::write.xlsx(summary_condition, file = file.path(results_dir, "metric_summary_by_condition.xlsx"), overwrite = TRUE)
openxlsx::write.xlsx(summary_overall, file = file.path(results_dir, "metric_overall_summary.xlsx"), overwrite = TRUE)
openxlsx::write.xlsx(improvement_df, file = file.path(results_dir, "RF_vs_RF_kNN_XGBoost_improvement.xlsx"), overwrite = TRUE)
openxlsx::write.xlsx(importance_df, file = file.path(results_dir, "xgboost_feature_importance.xlsx"), overwrite = TRUE)

plot_two_method_metric(metrics_all, "NRMSE_abundance", "Abundance NRMSE", "abundance_NRMSE_comparison.png")
metrics_all$ratio_NRMSE_mean <- rowMeans(metrics_all[, c("NRMSE.B.A", "NRMSE.C.A", "NRMSE.D.A")], na.rm = TRUE)
plot_two_method_metric(metrics_all, "ratio_NRMSE_mean", "Ratio NRMSE", "ratio_NRMSE_comparison.png")
metrics_all$FADR_code_mean <- rowMeans(metrics_all[, c("FADR_code.B.A", "FADR_code.C.A", "FADR_code.D.A")], na.rm = TRUE)
plot_two_method_metric(metrics_all, "FADR_code_mean", "FADR (code)", "FADR_comparison.png")
metrics_all$TP_code_mean <- rowMeans(metrics_all[, c("TP_code.B.A", "TP_code.C.A", "TP_code.D.A")], na.rm = TRUE)
plot_two_method_metric(metrics_all, "TP_code_mean", "TP (code)", "TP_comparison.png")
metrics_all$AUC_mean <- rowMeans(metrics_all[, c("AUC.B.A", "AUC.C.A", "AUC.D.A")], na.rm = TRUE)
plot_two_method_metric(metrics_all, "AUC_mean", "AUC", "AUC_comparison.png")

session_lines <- capture.output(sessionInfo())
writeLines(session_lines, con = file.path(results_dir, "sessionInfo.txt"))

report_lines <- c(
  sprintf("ion dimension after original filtering: %d x %d", nrow(ion), ncol(ion)),
  sprintf("Missing datasets generated: %d", length(ion_miss)),
  sprintf("Original RF completed: %s", length(ion_rf) == 90),
  sprintf("New model completed: %s", length(ion_rf_knn10_xgb) == 90),
  "New model used k=10 row neighbors from original-style range-normalized Manhattan distance.",
  "Model features excluded species, ID, PepNum, and theoretical fold-change.",
  "XGBoost residual training used only pseudo-missing calibration positions.",
  "True values at real missing positions were used only for final evaluation.",
  sprintf("Parallel workers used: %d", workers),
  "Checkpoint caching enabled for RF baseline and new model per dataset."
)
writeLines(report_lines, con = file.path(results_dir, "final_report.txt"))

cat("All tasks finished successfully.\n")
