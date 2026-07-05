evaluate_one_method_one_dataset <- function(method_name, r, imputed_matrix, X_miss, X_true, time_value) {
  X_true_aligned <- X_true[rownames(imputed_matrix), colnames(imputed_matrix), drop = FALSE]
  sum_tbl <- SumTable(imputed_matrix)
  metric_row <- evaluate_sumtable_metrics(sum_tbl, time_value)
  metric_row$Method <- method_name
  metric_row$r <- r
  metric_row$dataset_name <- names(X_miss_all)[r]
  metric_row$mv <- dataset_info$mv[r]
  metric_row$mnar <- dataset_info$mnar[r]
  metric_row$rep <- dataset_info$rep[r]
  metric_row$abundance_NRMSE <- missForest::nrmse(imputed_matrix, X_miss, X_true_aligned)
  metric_row
}

run_stage5_evaluate <- function() {
  if (file.exists(eval_file) && !isTRUE(force_rerun_eval)) {
    log_message("Stage 5 cache found, reusing ", eval_file)
    return(invisible(eval_file))
  }

  stage1_env <- load_stage1_workspace()
  missing_env <- load_missing_workspace()
  rf_env <- load_rf_workspace()
  rowcol_env <- load_rowcol_workspace()

  ion <- stage1_env$ion
  X_miss_all <- missing_env$ion_miss
  dataset_info <<- missing_env$dataset_info
  ion_rf <- rf_env$ion_rf
  ion_rowcol <- rowcol_env$ion_rowcol
  time_rf <- rf_env$time_rf
  time_new <- rowcol_env$time_new

  rf_metrics <- lapply(seq_along(X_miss_all), function(r) {
    evaluate_one_method_one_dataset("RF", r, ion_rf[[r]], X_miss_all[[r]], ion, time_rf[r])
  })
  rowcol_metrics <- lapply(seq_along(X_miss_all), function(r) {
    evaluate_one_method_one_dataset("RF-RowCol", r, ion_rowcol[[r]], X_miss_all[[r]], ion, time_new[r])
  })

  metric_repeat_level <- do.call(rbind, c(rf_metrics, rowcol_metrics))
  metric_repeat_level <- metric_repeat_level[, c("Method", "r", "dataset_name", "mv", "mnar", "rep", "time", "abundance_NRMSE", setdiff(colnames(metric_repeat_level), c("Method", "r", "dataset_name", "mv", "mnar", "rep", "time", "abundance_NRMSE")))]

  metric_summary_by_condition <- aggregate(
    metric_repeat_level[, vapply(metric_repeat_level, is.numeric, logical(1)), drop = FALSE],
    by = list(Method = metric_repeat_level$Method, mv = metric_repeat_level$mv, mnar = metric_repeat_level$mnar),
    FUN = function(x) mean(x, na.rm = TRUE)
  )

  overall_metrics <- c(
    "time", "abundance_NRMSE", "MAE.B.A", "MAE.C.A", "MAE.D.A", "NRMSE.B.A", "NRMSE.C.A", "NRMSE.D.A",
    "TP_code.B.A", "TP_code.C.A", "TP_code.D.A", "TP_paper.B.A", "TP_paper.C.A", "TP_paper.D.A",
    "FP.B.A", "FP.C.A", "FP.D.A", "FADR_code.B.A", "FADR_code.C.A", "FADR_code.D.A",
    "FADR_paper.B.A", "FADR_paper.C.A", "FADR_paper.D.A", "AUC.B.A", "AUC.C.A", "AUC.D.A"
  )
  metric_overall_summary <- summarise_numeric_by_method(metric_repeat_level, overall_metrics)

  rf_only <- metric_repeat_level[metric_repeat_level$Method == "RF", ]
  rowcol_only <- metric_repeat_level[metric_repeat_level$Method == "RF-RowCol", ]
  common_cols <- intersect(colnames(rf_only), colnames(rowcol_only))
  improvement <- merge(rf_only[, common_cols], rowcol_only[, common_cols], by = c("r", "dataset_name", "mv", "mnar", "rep"), suffixes = c(".RF", ".ROWCOL"))
  improvement$delta_abundance_NRMSE <- improvement$abundance_NRMSE.ROWCOL - improvement$abundance_NRMSE.RF
  improvement$delta_AUC_D.A <- improvement$AUC.D.A.ROWCOL - improvement$AUC.D.A.RF

  alpha_Kcol_selection_summary <- data.frame(
    r = rowcol_env$rowcol_status_table$r,
    dataset_name = rowcol_env$rowcol_status_table$dataset_name,
    mv = rowcol_env$rowcol_status_table$mv,
    mnar = rowcol_env$rowcol_status_table$mnar,
    rep = rowcol_env$rowcol_status_table$rep,
    alpha_selected = rowcol_env$alpha_selected,
    K_col_selected = rowcol_env$K_col_selected,
    success = rowcol_env$rowcol_status_table$success
  )

  fallback_summary <- rowcol_env$fallback_summary
  runtime_summary <- data.frame(
    r = dataset_info$r,
    dataset_name = dataset_info$dataset_name,
    mv = dataset_info$mv,
    mnar = dataset_info$mnar,
    rep = dataset_info$rep,
    time_rf = time_rf,
    time_new = time_new
  )

  save(metric_repeat_level, metric_summary_by_condition, metric_overall_summary, improvement, alpha_Kcol_selection_summary, fallback_summary, runtime_summary, file = eval_file)
  log_message("Stage 5 completed.")
  invisible(eval_file)
}
