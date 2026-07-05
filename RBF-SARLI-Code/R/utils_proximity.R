build_group_penalty_matrix <- function(sample_group) {
  groups <- as.character(sample_group)
  n <- length(groups)
  mat <- matrix(0, nrow = n, ncol = n)
  rownames(mat) <- colnames(mat) <- names(sample_group)

  group_index <- setNames(seq_along(levels(sample_group)), levels(sample_group))
  for (j in seq_len(n)) {
    for (k in seq_len(n)) {
      dist <- abs(group_index[[groups[j]]] - group_index[[groups[k]]])
      mat[j, k] <- if (dist == 0) 1 else if (dist == 1) 0.5 else 0.25
    }
  }
  diag(mat) <- 0
  mat
}

extract_terminal_nodes <- function(rf_model, x_train) {
  pred <- predict(rf_model, x_train, nodes = TRUE)
  nodes <- attr(pred, "nodes")
  if (is.null(nodes)) {
    stop("Unable to extract terminal node matrix from randomForest predictions.", call. = FALSE)
  }
  nodes
}

build_topk_neighbors_from_nodes <- function(nodes, top_k) {
  n <- nrow(nodes)
  ntree <- ncol(nodes)
  counts <- vector("list", n)

  for (tree_idx in seq_len(ntree)) {
    leaf_ids <- nodes[, tree_idx]
    groups <- split(seq_len(n), leaf_ids)
    for (members in groups) {
      if (length(members) < 2L) {
        next
      }
      for (ii in seq_along(members)) {
        i <- members[ii]
        others <- members[-ii]
        if (length(others) == 0L) {
          next
        }
        cur <- counts[[i]]
        if (is.null(cur)) {
          cur <- integer(0)
          names(cur) <- character(0)
        }
        key <- as.character(others)
        matched <- match(key, names(cur))
        new_mask <- is.na(matched)
        if (any(new_mask)) {
          add_vals <- rep.int(0L, sum(new_mask))
          names(add_vals) <- key[new_mask]
          cur <- c(cur, add_vals)
          matched <- match(key, names(cur))
        }
        cur[matched] <- cur[matched] + 1L
        counts[[i]] <- cur
      }
    }
  }

  neighbors <- vector("list", n)
  for (i in seq_len(n)) {
    cur <- counts[[i]]
    if (is.null(cur) || length(cur) == 0L) {
      neighbors[[i]] <- data.frame(neighbor_idx = integer(0), weight = numeric(0))
      next
    }
    ord <- order(cur, decreasing = TRUE)
    keep <- ord[seq_len(min(top_k, length(ord)))]
    neighbors[[i]] <- data.frame(
      neighbor_idx = as.integer(names(cur)[keep]),
      weight = as.numeric(cur[keep]) / ntree
    )
  }
  neighbors
}

compute_row_leaf_neighbors <- function(X_init, ntree = 100L, top_k = 20L) {
  x_cols <- ncol(X_init)
  out <- vector("list", x_cols)
  for (j in seq_len(x_cols)) {
    x_train <- X_init[, -j, drop = FALSE]
    y_train <- X_init[, j]
    rf_model <- randomForest::randomForest(x = x_train, y = y_train, ntree = ntree, keep.forest = TRUE)
    nodes <- extract_terminal_nodes(rf_model, x_train)
    out[[j]] <- build_topk_neighbors_from_nodes(nodes, top_k = top_k)
  }
  names(out) <- colnames(X_init)
  out
}

compute_sample_proximity <- function(X_init, sample_group, ntree = 100L) {
  sample_mat <- t(X_init)
  rf_sample <- randomForest::randomForest(
    x = sample_mat,
    y = sample_group,
    ntree = ntree,
    proximity = TRUE,
    keep.forest = TRUE
  )
  prox <- rf_sample$proximity
  rownames(prox) <- colnames(X_init)
  colnames(prox) <- colnames(X_init)
  prox
}

prepare_top_col_neighbors <- function(sample_proximity, penalty_matrix, k_col) {
  adj <- sample_proximity * penalty_matrix
  diag(adj) <- 0
  neighbors <- vector("list", ncol(adj))
  for (j in seq_len(ncol(adj))) {
    vals <- adj[j, ]
    ord <- order(vals, decreasing = TRUE)
    ord <- ord[vals[ord] > 0]
    ord <- ord[seq_len(min(k_col, length(ord)))]
    neighbors[[j]] <- data.frame(neighbor_idx = ord, weight = vals[ord])
  }
  names(neighbors) <- colnames(adj)
  neighbors
}

row_impute_value <- function(i, j, row_neighbors_by_col, X_obs, rf_fallback_matrix) {
  nb <- row_neighbors_by_col[[j]][[i]]
  if (nrow(nb) == 0L) {
    return(list(value = rf_fallback_matrix[i, j], used_fallback = TRUE, has_neighbor = FALSE))
  }
  obs_vals <- X_obs[nb$neighbor_idx, j]
  keep <- !is.na(obs_vals) & is.finite(nb$weight) & nb$weight > 0
  if (!any(keep)) {
    return(list(value = rf_fallback_matrix[i, j], used_fallback = TRUE, has_neighbor = FALSE))
  }
  value <- sum(nb$weight[keep] * obs_vals[keep]) / sum(nb$weight[keep])
  list(value = value, used_fallback = FALSE, has_neighbor = TRUE)
}

col_impute_value <- function(i, j, col_neighbors_by_k, X_obs, row_value, row_available, rf_fallback_matrix) {
  nb <- col_neighbors_by_k[[j]]
  if (nrow(nb) == 0L) {
    if (row_available) {
      return(list(value = row_value, used_col_fallback = TRUE, used_rf_fallback = FALSE))
    }
    return(list(value = rf_fallback_matrix[i, j], used_col_fallback = TRUE, used_rf_fallback = TRUE))
  }
  obs_vals <- X_obs[i, nb$neighbor_idx]
  keep <- !is.na(obs_vals) & is.finite(nb$weight) & nb$weight > 0
  if (!any(keep)) {
    if (row_available) {
      return(list(value = row_value, used_col_fallback = TRUE, used_rf_fallback = FALSE))
    }
    return(list(value = rf_fallback_matrix[i, j], used_col_fallback = TRUE, used_rf_fallback = TRUE))
  }
  value <- sum(nb$weight[keep] * obs_vals[keep]) / sum(nb$weight[keep])
  list(value = value, used_col_fallback = FALSE, used_rf_fallback = FALSE)
}

build_calibration_masks <- function(X_miss, mv_value, mnar_value, seed, cal_rate = 0.05, valid_fraction = 0.4) {
  set.seed(seed)
  obs_pos <- which(!is.na(X_miss))
  n_cal <- floor(length(obs_pos) * cal_rate)
  n_mnar <- floor(n_cal * mnar_value)
  n_mar <- n_cal - n_mnar
  observed_values <- as.matrix(X_miss)[obs_pos]
  q <- stats::quantile(observed_values, probs = mv_value, na.rm = TRUE)
  score <- stats::pnorm((q - observed_values) / 0.3)
  score[!is.finite(score)] <- 0
  if (sum(score) <= 0) {
    score <- rep(1, length(score))
  }

  mnar_idx <- if (n_mnar > 0L) sample(seq_along(obs_pos), size = n_mnar, prob = score, replace = FALSE) else integer(0)
  remaining <- setdiff(seq_along(obs_pos), mnar_idx)
  mar_idx <- if (n_mar > 0L) sample(remaining, size = n_mar, replace = FALSE) else integer(0)
  cal_idx <- sort(c(mnar_idx, mar_idx))
  valid_n <- max(1L, floor(length(cal_idx) * valid_fraction))
  valid_pick <- sample(seq_along(cal_idx), size = valid_n, replace = FALSE)
  valid_idx <- cal_idx[valid_pick]

  list(
    M_cal = obs_pos[cal_idx],
    M_valid = obs_pos[valid_idx],
    n_cal = length(cal_idx),
    n_valid = length(valid_idx),
    n_mnar = length(mnar_idx),
    n_mar = length(mar_idx),
    q = unname(q),
    seed = seed
  )
}
