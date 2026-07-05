run_stage3_rf_baseline <- function() {
  ensure_dir(cache_rf_dir)
  ensure_dir(cache_logs_dir)

  missing_env <- load_missing_workspace()
  stage1_env <- load_stage1_workspace()
  ion <- stage1_env$ion
  ion_miss <- missing_env$ion_miss
  dataset_info <- missing_env$dataset_info

  run_one_rf <- function(r) {
    dataset_name <- names(ion_miss)[r]
    out_file <- file.path(cache_rf_dir, sprintf("rf_result_r%03d.rds", r))
    if (file.exists(out_file) && !isTRUE(force_rerun_rf)) {
      return(readRDS(out_file))
    }

    X_miss <- ion_miss[[r]]
    started <- Sys.time()
    result <- tryCatch({
      rf_obj <- missForest::missForest(X_miss)
      elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
      list(
        r = r,
        dataset_name = dataset_name,
        X_rf = rf_obj$ximp,
        time_rf = elapsed,
        missForest_obj_summary = list(OOBerror = rf_obj$OOBerror, error = rf_obj$error),
        success = TRUE,
        error = NULL
      )
    }, error = function(err) {
      write_error_log("rf", r, dataset_name, err)
      list(
        r = r,
        dataset_name = dataset_name,
        X_rf = NULL,
        time_rf = NA_real_,
        missForest_obj_summary = NULL,
        success = FALSE,
        error = conditionMessage(err)
      )
    })

    save_rds_safely(result, out_file)
    result
  }

  if (workers <= 1L) {
    rf_results <- lapply(seq_along(ion_miss), run_one_rf)
  } else {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = seed_parallel_base)
    parallel::clusterEvalQ(cl, {library(missForest)})
    parallel::clusterExport(cl, varlist = c(
      "ion_miss", "cache_rf_dir", "cache_logs_dir", "force_rerun_rf", "write_error_log", "save_rds_safely"
    ), envir = environment())
    rf_results <- parallel::parLapply(cl, seq_along(ion_miss), function(r) {
      dataset_name <- names(ion_miss)[r]
      out_file <- file.path(cache_rf_dir, sprintf("rf_result_r%03d.rds", r))
      if (file.exists(out_file) && !isTRUE(force_rerun_rf)) {
        return(readRDS(out_file))
      }
      X_miss <- ion_miss[[r]]
      started <- Sys.time()
      result <- tryCatch({
        rf_obj <- missForest::missForest(X_miss)
        elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
        list(
          r = r,
          dataset_name = dataset_name,
          X_rf = rf_obj$ximp,
          time_rf = elapsed,
          missForest_obj_summary = list(OOBerror = rf_obj$OOBerror, error = rf_obj$error),
          success = TRUE,
          error = NULL
        )
      }, error = function(err) {
        write_error_log("rf", r, dataset_name, err)
        list(
          r = r,
          dataset_name = dataset_name,
          X_rf = NULL,
          time_rf = NA_real_,
          missForest_obj_summary = NULL,
          success = FALSE,
          error = conditionMessage(err)
        )
      })
      save_rds_safely(result, out_file)
      result
    })
  }

  ion_rf <- vector("list", length(rf_results))
  time_rf <- rep(NA_real_, length(rf_results))
  rf_status_table <- dataset_info[, c("r", "dataset_name", "mv", "mnar", "rep")]
  rf_status_table$success <- FALSE
  rf_status_table$error <- NA_character_
  for (i in seq_along(rf_results)) {
    rf_status_table$success[i] <- isTRUE(rf_results[[i]]$success)
    rf_status_table$error[i] <- if (isTRUE(rf_results[[i]]$success)) NA_character_ else rf_results[[i]]$error
    ion_rf[[i]] <- rf_results[[i]]$X_rf
    time_rf[i] <- rf_results[[i]]$time_rf
  }
  names(ion_rf) <- names(ion_miss)

  save(ion_rf, time_rf, rf_status_table, file = rf_aggregate_file)
  log_message("Stage 3 completed. RF successes = ", sum(rf_status_table$success), "/", nrow(rf_status_table), ".")
  invisible(rf_aggregate_file)
}
