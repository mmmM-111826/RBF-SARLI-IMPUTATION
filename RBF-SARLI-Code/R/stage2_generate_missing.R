run_stage2_generate_missing <- function() {
  ensure_dir(cache_missing_dir)
  if (file.exists(missing_file) && !isTRUE(force_rerun_missing)) {
    log_message("Stage 2 cache found, reusing ", missing_file)
    return(invisible(missing_file))
  }

  stage1_env <- load_stage1_workspace()
  ion <- stage1_env$ion

  mv <- c(rep(0.1, 30), rep(0.2, 30), rep(0.3, 30))
  mnar <- c(rep(c(rep(0.2, 10), rep(0.5, 10), rep(0.8, 10)), 3))
  idx <- c(rep(1:10, 9))
  set.seed(seed_stage2_pick)
  pick_seeds <- sample(1:10000, 90)

  ion_miss <- vector("list", 90)
  dataset_info <- data.frame(
    r = seq_len(90),
    mv = mv,
    mnar = mnar,
    rep = idx,
    seed = pick_seeds,
    dataset_name = character(90),
    n_rows = integer(90),
    n_cols = integer(90),
    actual_missing_rate = numeric(90),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(90)) {
    tmp <- addMiss(ion, MV.rate = mv[i], MNAR.ratio = mnar[i], ini.seed = pick_seeds[i])
    tmp <- tmp[rowSums(is.na(tmp)) < ncol(tmp), , drop = FALSE]
    tmp <- as.data.frame(tmp)
    tmp <- tmp[, colnames(ion), drop = FALSE]
    dataset_name <- make_dataset_name(mv[i], mnar[i], idx[i])
    ion_miss[[i]] <- tmp
    dataset_info$dataset_name[i] <- dataset_name
    dataset_info$n_rows[i] <- nrow(tmp)
    dataset_info$n_cols[i] <- ncol(tmp)
    dataset_info$actual_missing_rate[i] <- mean(is.na(tmp))
  }
  names(ion_miss) <- dataset_info$dataset_name
  missing_rate_table <- dataset_info[, c("r", "dataset_name", "mv", "mnar", "rep", "actual_missing_rate", "n_rows", "n_cols")]

  save(ion_miss, mv, mnar, idx, pick_seeds, dataset_info, missing_rate_table, file = missing_file)
  log_message("Stage 2 completed with 90 missing matrices.")
  invisible(missing_file)
}
