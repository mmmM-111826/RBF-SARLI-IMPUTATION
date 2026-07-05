# The paper reports TP_paper.* and FADR_paper.* (E. coli/yeast as TP, human as FP).
rmse_vec <- function(pred, truth) {
  sqrt(mean((pred - truth)^2, na.rm = TRUE))
}

make_dataset_name <- function(mv_value, mnar_value, rep_id) {
  sprintf("MV_%.1f_MNAR_%.1f_rep%02d", mv_value, mnar_value, rep_id)
}

compute_species_vec <- function(protein_ids) {
  gsub(".*_", "", protein_ids)
}

compute_fold_change_table <- function(mat) {
  a <- 2^mat[, 1:8, drop = FALSE]
  b <- 2^mat[, 9:16, drop = FALSE]
  c_mat <- 2^mat[, 17:24, drop = FALSE]
  d <- 2^mat[, 25:32, drop = FALSE]

  out <- data.frame(
    FC.B.A = rowMeans(b) / rowMeans(a),
    FC.C.A = rowMeans(c_mat) / rowMeans(a),
    FC.D.A = rowMeans(d) / rowMeans(a),
    row.names = rownames(mat),
    check.names = FALSE
  )
  out
}

compute_ratio_proxy <- function(true_ref_matrix, pred_ref_matrix, affected_rows) {
  affected_rows <- unique(affected_rows)
  true_fc <- compute_fold_change_table(true_ref_matrix[affected_rows, , drop = FALSE])
  pred_fc <- compute_fold_change_table(pred_ref_matrix[affected_rows, , drop = FALSE])
  mean(c(
    cal.nrmse(true_fc$FC.B.A, pred_fc$FC.B.A),
    cal.nrmse(true_fc$FC.C.A, pred_fc$FC.C.A),
    cal.nrmse(true_fc$FC.D.A, pred_fc$FC.D.A)
  ), na.rm = TRUE)
}

compute_auc_single <- function(adj_p, species, positive_species = c("ECOLI", "YEAST")) {
  keep <- !is.na(adj_p) & species %in% c("HUMAN", positive_species)
  if (!any(keep)) {
    return(NA_real_)
  }

  de <- species[keep] %in% positive_species
  bg <- species[keep] == "HUMAN"
  valid <- de | bg
  de <- de[valid]
  scores <- -log10(adj_p[keep][valid])

  if (length(unique(de)) < 2L || all(!is.finite(scores))) {
    return(NA_real_)
  }

  roc_obj <- pROC::roc(response = de, predictor = scores, quiet = TRUE, direction = "<")
  as.numeric(pROC::auc(roc_obj))
}

evaluate_sumtable_metrics <- function(sum_tbl, time_value) {
  species <- sum_tbl$species

  tp_code_b <- sum(sum_tbl$adj.p.B.A < 0.05 & species == "ECOLI", na.rm = TRUE)
  tp_code_c <- sum(sum_tbl$adj.p.C.A < 0.05 & species == "ECOLI", na.rm = TRUE)
  tp_code_d <- sum(sum_tbl$adj.p.D.A < 0.05 & species == "ECOLI", na.rm = TRUE)

  tp_paper_b <- sum(sum_tbl$adj.p.B.A < 0.05 & species %in% c("ECOLI", "YEAST"), na.rm = TRUE)
  tp_paper_c <- sum(sum_tbl$adj.p.C.A < 0.05 & species %in% c("ECOLI", "YEAST"), na.rm = TRUE)
  tp_paper_d <- sum(sum_tbl$adj.p.D.A < 0.05 & species %in% c("ECOLI", "YEAST"), na.rm = TRUE)

  fp_b <- sum(sum_tbl$adj.p.B.A < 0.05 & species == "HUMAN", na.rm = TRUE)
  fp_c <- sum(sum_tbl$adj.p.C.A < 0.05 & species == "HUMAN", na.rm = TRUE)
  fp_d <- sum(sum_tbl$adj.p.D.A < 0.05 & species == "HUMAN", na.rm = TRUE)

  data.frame(
    time = time_value,
    MAE.B.A = mean(abs(sum_tbl$FC.B.A - sum_tbl$ori.FC.B.A), na.rm = TRUE),
    MAE.C.A = mean(abs(sum_tbl$FC.C.A - sum_tbl$ori.FC.C.A), na.rm = TRUE),
    MAE.D.A = mean(abs(sum_tbl$FC.D.A - sum_tbl$ori.FC.D.A), na.rm = TRUE),
    NRMSE.B.A = cal.nrmse(sum_tbl$ori.FC.B.A, sum_tbl$FC.B.A),
    NRMSE.C.A = cal.nrmse(sum_tbl$ori.FC.C.A, sum_tbl$FC.C.A),
    NRMSE.D.A = cal.nrmse(sum_tbl$ori.FC.D.A, sum_tbl$FC.D.A),
    TP_code.B.A = tp_code_b,
    TP_code.C.A = tp_code_c,
    TP_code.D.A = tp_code_d,
    TP_paper.B.A = tp_paper_b,
    TP_paper.C.A = tp_paper_c,
    TP_paper.D.A = tp_paper_d,
    FP.B.A = fp_b,
    FP.C.A = fp_c,
    FP.D.A = fp_d,
    FADR_code.B.A = ifelse(tp_code_b + fp_b == 0, NA_real_, fp_b / (tp_code_b + fp_b)),
    FADR_code.C.A = ifelse(tp_code_c + fp_c == 0, NA_real_, fp_c / (tp_code_c + fp_c)),
    FADR_code.D.A = ifelse(tp_code_d + fp_d == 0, NA_real_, fp_d / (tp_code_d + fp_d)),
    FADR_paper.B.A = ifelse(tp_paper_b + fp_b == 0, NA_real_, fp_b / (tp_paper_b + fp_b)),
    FADR_paper.C.A = ifelse(tp_paper_c + fp_c == 0, NA_real_, fp_c / (tp_paper_c + fp_c)),
    FADR_paper.D.A = ifelse(tp_paper_d + fp_d == 0, NA_real_, fp_d / (tp_paper_d + fp_d)),
    AUC.B.A = compute_auc_single(sum_tbl$adj.p.B.A, species),
    AUC.C.A = compute_auc_single(sum_tbl$adj.p.C.A, species),
    AUC.D.A = compute_auc_single(sum_tbl$adj.p.D.A, species),
    check.names = FALSE
  )
}

summarise_numeric_by_method <- function(df, metrics) {
  stats <- lapply(metrics, function(metric) {
    aggregate(df[[metric]], by = list(Method = df$Method), function(x) c(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE)))
  })
  out <- Reduce(function(left, right) merge(left, right, by = "Method", all = TRUE), stats)
  for (i in seq_along(metrics)) {
    names(out)[(2 * i):(2 * i + 1)] <- c(paste0(metrics[i], ".mean"), paste0(metrics[i], ".sd"))
  }
  out
}
