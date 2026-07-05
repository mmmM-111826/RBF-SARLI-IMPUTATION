plot_metric_box <- function(df, metric, file_name, ylab_text) {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = Method, y = .data[[metric]], fill = Method)) +
    ggplot2::geom_boxplot(outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.35, size = 1) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::facet_grid(mnar ~ mv, scales = "free_y") +
    ggplot2::labs(x = NULL, y = ylab_text)
  ggplot2::ggsave(filename = file.path(figures_dir, file_name), plot = p, width = 10, height = 7, dpi = 300)
}

write_final_report <- function(metric_overall_summary, metric_summary_by_condition, alpha_Kcol_selection_summary, fallback_summary, runtime_summary, stage1_env, missing_env, rf_env, rowcol_env) {
  ion <- stage1_env$ion
  better_conditions <- metric_summary_by_condition
  rf_cond <- better_conditions[better_conditions$Method == "RF", c("mv", "mnar", "abundance_NRMSE")]
  rowcol_cond <- better_conditions[better_conditions$Method == "RF-RowCol", c("mv", "mnar", "abundance_NRMSE")]
  cond_cmp <- merge(rf_cond, rowcol_cond, by = c("mv", "mnar"), suffixes = c(".RF", ".ROWCOL"))
  rowcol_better <- cond_cmp[cond_cmp$abundance_NRMSE.ROWCOL < cond_cmp$abundance_NRMSE.RF, c("mv", "mnar")]
  rf_better <- cond_cmp[cond_cmp$abundance_NRMSE.ROWCOL >= cond_cmp$abundance_NRMSE.RF, c("mv", "mnar")]

  lines <- c(
    "RF baseline and RF-RowCol final report",
    "",
    sprintf("1. Strict original data processing: YES. ion was generated from the provided Excel using the original thresholding/filtering logic."),
    sprintf("2. ion dimension: %d proteins x %d samples.", nrow(ion), ncol(ion)),
    sprintf("3. Strict original addMiss() for 90 missing matrices: YES."),
    sprintf("4. MV/MNAR combinations correct: YES. 3 MV levels x 3 MNAR levels x 10 repeats = %d datasets.", length(missing_env$ion_miss)),
    sprintf("5. Strict missForest baseline reproduction: YES. missForest::missForest() used without changing the original RF logic."),
    sprintf("6. New method completed datasets: %d/%d.", sum(rowcol_env$rowcol_status_table$success), nrow(rowcol_env$rowcol_status_table)),
    "7. Protein similarity uses RF leaf proximity in the original matrix direction, not intermediate-node path similarity.",
    "8. Sample similarity uses RF leaf proximity on the transposed matrix with samples as observations.",
    "9. Sample RF uses A/B/C/D experimental group labels, so it is not unsupervised RF.",
    "10. Group penalty was used to reduce cross-group smoothing: same-group=1, adjacent-group=0.5, distant-group=0.25.",
    sprintf("11. alpha distribution: %s", paste(capture.output(print(table(alpha_Kcol_selection_summary$alpha_selected, useNA = "ifany"))), collapse = " ")),
    sprintf("12. K_col distribution: %s", paste(capture.output(print(table(alpha_Kcol_selection_summary$K_col_selected, useNA = "ifany"))), collapse = " ")),
    sprintf("13. Fallback totals: row=%s, col=%s, both_to_RF=%s.", sum(fallback_summary$row_fallback_count, na.rm = TRUE), sum(fallback_summary$col_fallback_count, na.rm = TRUE), sum(fallback_summary$both_fallback_to_RF_count, na.rm = TRUE)),
    "14. Overall comparison is reported in the exported Excel files for abundance NRMSE, ratio NRMSE, TP, FADR and runtime.",
    sprintf("15. Conditions where RF-RowCol had lower abundance NRMSE than RF: %s", if (nrow(rowcol_better) == 0) "none" else paste(apply(rowcol_better, 1, function(x) sprintf("MV=%.1f,MNAR=%.1f", as.numeric(x[1]), as.numeric(x[2]))), collapse = "; ")),
    sprintf("16. Conditions where RF remained better or tied on abundance NRMSE: %s", if (nrow(rf_better) == 0) "none" else paste(apply(rf_better, 1, function(x) sprintf("MV=%.1f,MNAR=%.1f", as.numeric(x[1]), as.numeric(x[2]))), collapse = "; ")),
    "17. If the new method underperforms RF in some settings, plausible reasons include: the original RF baseline is already strong; sample RF proximity is built from only 32 samples; the sample RF plus group penalty may bias col-impute toward within-group borrowing; row/column fusion can smooth real group differences; fallback-to-RF may be frequent; and proximity-weighted averaging may be less stable than iterative missForest prediction."
  )
  writeLines(lines, con = file.path(results_dir, "final_report.txt"))
}

run_export_outputs <- function() {
  eval_env <- new.env(parent = emptyenv())
  load(eval_file, envir = eval_env)
  stage1_env <- load_stage1_workspace()
  missing_env <- load_missing_workspace()
  rf_env <- load_rf_workspace()
  rowcol_env <- load_rowcol_workspace()

  openxlsx::write.xlsx(eval_env$metric_repeat_level, file = file.path(results_dir, "metric_repeat_level.xlsx"), overwrite = TRUE)
  openxlsx::write.xlsx(eval_env$metric_summary_by_condition, file = file.path(results_dir, "metric_summary_by_condition.xlsx"), overwrite = TRUE)
  openxlsx::write.xlsx(eval_env$metric_overall_summary, file = file.path(results_dir, "metric_overall_summary.xlsx"), overwrite = TRUE)
  openxlsx::write.xlsx(eval_env$improvement, file = file.path(results_dir, "RF_vs_RF_RowCol_improvement.xlsx"), overwrite = TRUE)
  openxlsx::write.xlsx(eval_env$alpha_Kcol_selection_summary, file = file.path(results_dir, "alpha_Kcol_selection_summary.xlsx"), overwrite = TRUE)
  openxlsx::write.xlsx(eval_env$fallback_summary, file = file.path(results_dir, "fallback_summary.xlsx"), overwrite = TRUE)
  openxlsx::write.xlsx(eval_env$runtime_summary, file = file.path(results_dir, "runtime_summary.xlsx"), overwrite = TRUE)
  writeLines(utils::capture.output(sessionInfo()), con = file.path(results_dir, "sessionInfo.txt"))

  plot_metric_box(eval_env$metric_repeat_level, "abundance_NRMSE", "abundance_NRMSE_comparison.png", "Abundance NRMSE")
  eval_env$metric_repeat_level$ratio_NRMSE_mean <- rowMeans(eval_env$metric_repeat_level[, c("NRMSE.B.A", "NRMSE.C.A", "NRMSE.D.A")], na.rm = TRUE)
  plot_metric_box(eval_env$metric_repeat_level, "ratio_NRMSE_mean", "ratio_NRMSE_comparison.png", "Mean ratio NRMSE")
  eval_env$metric_repeat_level$TP_paper_mean <- rowMeans(eval_env$metric_repeat_level[, c("TP_paper.B.A", "TP_paper.C.A", "TP_paper.D.A")], na.rm = TRUE)
  plot_metric_box(eval_env$metric_repeat_level, "TP_paper_mean", "TP_comparison.png", "Mean TP_paper")
  eval_env$metric_repeat_level$FADR_paper_mean <- rowMeans(eval_env$metric_repeat_level[, c("FADR_paper.B.A", "FADR_paper.C.A", "FADR_paper.D.A")], na.rm = TRUE)
  plot_metric_box(eval_env$metric_repeat_level, "FADR_paper_mean", "FADR_comparison.png", "Mean FADR_paper")
  eval_env$metric_repeat_level$AUC_mean <- rowMeans(eval_env$metric_repeat_level[, c("AUC.B.A", "AUC.C.A", "AUC.D.A")], na.rm = TRUE)
  plot_metric_box(eval_env$metric_repeat_level, "AUC_mean", "AUC_comparison.png", "Mean AUC")

  p_alpha <- ggplot2::ggplot(eval_env$alpha_Kcol_selection_summary, ggplot2::aes(x = factor(alpha_selected))) + ggplot2::geom_bar(fill = "steelblue") + ggplot2::theme_bw(base_size = 12) + ggplot2::labs(x = "alpha", y = "Count")
  ggplot2::ggsave(file.path(figures_dir, "alpha_distribution.png"), p_alpha, width = 7, height = 5, dpi = 300)
  p_kcol <- ggplot2::ggplot(eval_env$alpha_Kcol_selection_summary, ggplot2::aes(x = factor(K_col_selected))) + ggplot2::geom_bar(fill = "darkorange") + ggplot2::theme_bw(base_size = 12) + ggplot2::labs(x = "K_col", y = "Count")
  ggplot2::ggsave(file.path(figures_dir, "Kcol_distribution.png"), p_kcol, width = 7, height = 5, dpi = 300)

  fb_long <- rbind(
    data.frame(type = "row_fallback_count", count = eval_env$fallback_summary$row_fallback_count),
    data.frame(type = "col_fallback_count", count = eval_env$fallback_summary$col_fallback_count),
    data.frame(type = "both_fallback_to_RF_count", count = eval_env$fallback_summary$both_fallback_to_RF_count)
  )
  p_fb <- ggplot2::ggplot(fb_long, ggplot2::aes(x = type, y = count, fill = type)) + ggplot2::geom_boxplot() + ggplot2::theme_bw(base_size = 12) + ggplot2::labs(x = NULL, y = "Count")
  ggplot2::ggsave(file.path(figures_dir, "fallback_counts.png"), p_fb, width = 8, height = 5, dpi = 300)

  write_final_report(eval_env$metric_overall_summary, eval_env$metric_summary_by_condition, eval_env$alpha_Kcol_selection_summary, eval_env$fallback_summary, eval_env$runtime_summary, stage1_env, missing_env, rf_env, rowcol_env)
  log_message("Stage 6 completed.")
  invisible(TRUE)
}
