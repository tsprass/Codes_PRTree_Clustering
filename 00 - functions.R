# ==============================================================================
# 00 - functions.R
# Shared helper functions for Cross-Prediction Symmetry Distance clustering
# (PRTree and benchmark dissimilarities, clustering wrappers, validation metrics,
# and per-replication diagnostics).
#
# Not meant to be run directly; sourced by scripts 01 through 07.
# ==============================================================================

# ------------------------------------------------------------------------------
# Preprocessing and Lag Construction
# ------------------------------------------------------------------------------

#' Standardize a numeric series to zero mean and unit standard deviation
standardize_series <- function(y) {
  m <- mean(y, na.rm = TRUE)
  s <- sd(y, na.rm = TRUE)
  if (is.na(s) || s == 0) {
    return(rep(0, length(y)))
  }
  (y - m) / s
}

#' Construct aligned response vector and lagged endogenous predictor matrix
build_lags <- function(y, k_lag) {
  E <- stats::embed(y, k_lag + 1L)
  y_aligned <- E[, 1L]
  X_lag <- E[, -1L, drop = FALSE]
  colnames(X_lag) <- paste0("lag", seq_len(k_lag))
  list(y = y_aligned, X_lag = X_lag)
}

#' Euclidean distance between two numeric vectors
euclidean_dist <- function(x, y) {
  sqrt(sum((x - y)^2))
}

# ------------------------------------------------------------------------------
# PRTree Cross-Prediction Dissimilarity
# ------------------------------------------------------------------------------

#' Fit a Probabilistic Regression Tree and retain prediction-essential fields
fit_prtree_compact <- function(y, X, ...) {
  tree <- PRTree::pr_tree(y = y, X = X, ...)
  cls <- class(tree)
  keep <- c(
    "nodes_matrix_info", "gamma", "dist",
    "fill_type", "regions", "sigma", "yhat",
    "n_feat"
  )
  tree <- tree[keep]
  class(tree) <- cls
  tree
}

#' Compute the symmetric cross-prediction dissimilarity matrix (Algorithm 1)
#'
#' Dist(i, j) = 0.5 * [delta(T_j(X_i), T_i(X_i)) + delta(T_i(X_j), T_j(X_j))]
compute_dist_prtree <- function(trees, X_list) {
  total <- length(trees)
  series_names <- names(trees)
  D <- matrix(0, nrow = total, ncol = total,
              dimnames = list(series_names, series_names))
  self_pred <- lapply(trees, `[[`, "yhat")

  for (i in seq_len(total - 1L)) {
    for (j in seq.int(i + 1L, total)) {
      pred_ji <- stats::predict(trees[[j]], newdata = X_list[[i]])
      pred_ij <- stats::predict(trees[[i]], newdata = X_list[[j]])

      d_ji <- euclidean_dist(pred_ji, self_pred[[i]])
      d_ij <- euclidean_dist(pred_ij, self_pred[[j]])

      D[i, j] <- 0.5 * (d_ji + d_ij)
      D[j, i] <- D[i, j]
    }
  }

  stats::as.dist(D)
}

# ------------------------------------------------------------------------------
# Benchmark Dissimilarity Measures
# ------------------------------------------------------------------------------

#' Dynamic Time Warping (DTW) normalized dissimilarity (symmetric2 step pattern)
compute_dist_dtw <- function(Y, window_size = NULL) {
  if (!requireNamespace("dtw", quietly = TRUE)) {
    stop("Package 'dtw' is required to compute DTW dissimilarity.")
  }
  Y <- as.matrix(Y)
  total <- ncol(Y)
  D <- matrix(0, nrow = total, ncol = total,
              dimnames = list(colnames(Y), colnames(Y)))

  for (i in seq_len(total - 1L)) {
    for (j in seq.int(i + 1L, total)) {
      args <- list(
        x = Y[, i],
        y = Y[, j],
        step.pattern = dtw::symmetric2,
        distance.only = TRUE
      )
      if (!is.null(window_size)) {
        args$window.type <- "sakoechiba"
        args$window.size <- window_size
      }
      fit <- do.call(dtw::dtw, args)
      dij <- fit$normalizedDistance
      if (is.null(dij) || !is.finite(dij)) {
        dij <- fit$distance / (2 * nrow(Y))
      }
      D[i, j] <- dij
      D[j, i] <- dij
    }
  }

  stats::as.dist(D)
}

#' Correlation-based dissimilarity: sqrt(2 * (1 - rho_ij))
compute_dist_correlation <- function(Y) {
  R <- stats::cor(as.matrix(Y), use = "pairwise.complete.obs")
  R[R > 1] <- 1
  R[R < -1] <- -1
  D2 <- 2 * (1 - R)
  D2[D2 < 0] <- 0
  D <- sqrt(D2)
  diag(D) <- 0
  stats::as.dist(D)
}

#' Autocorrelation-function (ACF) dissimilarity (Euclidean distance on lags 1..lag_max)
compute_dist_acf <- function(Y, lag_max = 24L) {
  Y <- as.matrix(Y)
  lag_max <- min(as.integer(lag_max), nrow(Y) - 1L)

  acf_mat <- vapply(seq_len(ncol(Y)), function(j) {
    as.numeric(
      stats::acf(Y[, j], lag.max = lag_max, plot = FALSE,
                 na.action = stats::na.pass)$acf[-1L]
    )
  }, numeric(lag_max))

  colnames(acf_mat) <- colnames(Y)
  stats::dist(t(acf_mat), method = "euclidean")
}

#' Validate finiteness and symmetry of a dissimilarity object
validate_dissimilarity <- function(d, name = "dissimilarity") {
  D <- as.matrix(d)
  if (any(!is.finite(D))) {
    stop("Dissimilarity matrix '", name, "' contains non-finite values.")
  }
  if (!isTRUE(all.equal(D, t(D), tolerance = 1e-10))) {
    stop("Dissimilarity matrix '", name, "' is not symmetric.")
  }
  diag(D) <- 0
  stats::as.dist(D)
}

# ------------------------------------------------------------------------------
# Clustering Algorithms and Validation Metrics
# ------------------------------------------------------------------------------

#' Obtain a k-cluster partition from a dissimilarity matrix
get_partition <- function(d, algorithm, k) {
  if (algorithm == "pam") {
    cluster::pam(d, k = k, diss = TRUE)$clustering
  } else {
    stats::cutree(stats::hclust(d = d, method = algorithm), k = k)
  }
}

#' Normalized Mutual Information (NMI)
calc_nmi <- function(labels_true, labels_pred) {
  tab <- table(as.factor(labels_true), as.factor(labels_pred))
  n_obs <- sum(tab)
  p_ij <- tab / n_obs
  p_i <- rowSums(p_ij)
  p_j <- colSums(p_ij)

  MI <- 0
  for (i in seq_len(nrow(p_ij))) {
    for (j in seq_len(ncol(p_ij))) {
      if (p_ij[i, j] > 0) {
        MI <- MI + p_ij[i, j] * log(p_ij[i, j] / (p_i[i] * p_j[j]))
      }
    }
  }

  H_true <- -sum(p_i[p_i > 0] * log(p_i[p_i > 0]))
  H_pred <- -sum(p_j[p_j > 0] * log(p_j[p_j > 0]))
  if (H_true == 0 || H_pred == 0) return(NA_real_)
  MI / sqrt(H_true * H_pred)
}

#' Mean Silhouette coefficient
calc_silhouette_mean <- function(d, clusters) {
  sil <- cluster::silhouette(as.integer(as.factor(clusters)),
                             dmatrix = as.matrix(d))
  mean(sil[, "sil_width"])
}

#' Medoid-based Davies-Bouldin index from a general dissimilarity matrix
calc_db_medoid <- function(d, clusters) {
  D <- as.matrix(d)
  clusters <- as.factor(clusters)
  cl_levels <- levels(clusters)
  k <- length(cl_levels)
  if (k < 2L) return(NA_real_)

  medoids <- sapply(cl_levels, function(cl) {
    idx <- which(clusters == cl)
    if (length(idx) == 1L) return(idx)
    subD <- D[idx, idx, drop = FALSE]
    idx[which.min(rowSums(subD))]
  })

  S <- sapply(seq_along(cl_levels), function(h) {
    idx <- which(clusters == cl_levels[h])
    mean(D[idx, medoids[h]])
  })

  M <- matrix(NA_real_, nrow = k, ncol = k)
  R <- matrix(NA_real_, nrow = k, ncol = k)
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      if (i != j) {
        M[i, j] <- D[medoids[i], medoids[j]]
        if (M[i, j] != 0) {
          R[i, j] <- (S[i] + S[j]) / M[i, j]
        }
      }
    }
  }

  D_i <- apply(R, 1L, function(x) max(x, na.rm = TRUE))
  mean(D_i, na.rm = TRUE)
}

#' Evaluate a dissimilarity matrix across all clustering algorithms
evaluate_dissimilarity <- function(
    d,
    measure_name,
    true_labels,
    k,
    seed,
    algorithms = c(
      "pam", "ward.D", "ward.D2", "single", "complete",
      "average", "mcquitty", "median", "centroid"
    )
) {
  rows <- lapply(algorithms, function(alg) {
    cl <- get_partition(d, algorithm = alg, k = k)
    data.frame(
      Seed = seed,
      Dissimilarity = measure_name,
      Algorithm = alg,
      Method = paste(measure_name, alg, sep = " + "),
      ARI = mclust::adjustedRandIndex(true_labels, cl),
      NMI = calc_nmi(true_labels, cl),
      Silhouette = calc_silhouette_mean(d, cl),
      DB = calc_db_medoid(d, cl),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# ------------------------------------------------------------------------------
# Replication-Level Partition Diagnostics
# ------------------------------------------------------------------------------

#' Diagnose series-level misclassifications using exact optimal label alignment
diagnose_partition <- function(d, ids, true_labels, k, seed, algorithm = "pam") {
  D <- as.matrix(d)
  if (algorithm == "pam") {
    fit <- cluster::pam(d, k = k, diss = TRUE)
    grp <- as.integer(fit$clustering)
    medoids <- fit$id.med
  } else {
    grp <- as.integer(get_partition(d, algorithm = algorithm, k = k))
    medoids <- integer()
  }

  tab <- table(True = true_labels, Found = grp)
  classes <- rownames(tab)
  groups <- colnames(tab)

  permute_vec <- function(x) {
    if (length(x) == 1L) return(matrix(x, nrow = 1L))
    do.call(rbind, lapply(x, function(i) cbind(i, permute_vec(setdiff(x, i)))))
  }
  candidates <- permute_vec(seq_along(classes))
  scores <- apply(candidates, 1L, function(p) {
    sum(tab[cbind(p, seq_along(groups))])
  })
  opt_perms <- candidates[scores == max(scores), , drop = FALSE]
  aligned_label <- classes[opt_perms[1L, match(grp, groups)]]
  sil <- cluster::silhouette(grp, dmatrix = D)

  rows <- lapply(seq_along(ids), function(i) {
    others <- setdiff(seq_along(ids), i)
    same_true <- others[true_labels[others] == true_labels[i]]
    rivals <- setdiff(classes, true_labels[i])
    mean_rival <- vapply(rivals, function(cl) {
      mean(D[i, true_labels == cl])
    }, numeric(1L))
    best_rival <- which.min(mean_rival)
    d_true <- mean(D[i, same_true])
    d_rival <- mean_rival[best_rival]
    dest_col <- match(grp[i], groups)
    dest_counts <- tab[, dest_col]
    nn_idx <- others[which.min(D[i, others])]
    possible_labels <- unique(classes[opt_perms[, dest_col]])

    d_med_dest <- d_med_exp <- NA_real_
    med_dest <- med_exp <- NA_character_
    if (length(medoids) > 0L) {
      m_dest <- medoids[grp[medoids] == grp[i]]
      g_exp <- groups[match(true_labels[i], classes[opt_perms[1L, ]])]
      m_exp <- medoids[grp[medoids] == as.integer(g_exp)]
      d_med_dest <- D[i, m_dest]
      d_med_exp <- D[i, m_exp]
      med_dest <- ids[m_dest]
      med_exp <- ids[m_exp]
    }

    data.frame(
      Seed = seed,
      Algorithm = algorithm,
      Series = ids[i],
      True_Cluster = true_labels[i],
      PRTree_Cluster = grp[i],
      Aligned_Cluster = aligned_label[i],
      Error = true_labels[i] != aligned_label[i],
      Possible_Labels = paste(possible_labels, collapse = ", "),
      Error_All_Alignments = !(true_labels[i] %in% possible_labels),
      Dest_Composition = paste(
        paste(names(dest_counts)[dest_counts > 0],
              dest_counts[dest_counts > 0], sep = "="),
        collapse = ", "
      ),
      Dest_Series = paste(ids[grp == grp[i]], collapse = ", "),
      Same_True_Outside = sum(grp[same_true] != grp[i]),
      Other_True_Inside = sum(grp == grp[i] & true_labels != true_labels[i]),
      Nearest_Neighbor = ids[nn_idx],
      NN_True_Cluster = true_labels[nn_idx],
      NN_Dist = D[i, nn_idx],
      Closest_Rival_Cluster = rivals[best_rival],
      Mean_Dist_True = d_true,
      Mean_Dist_Rival = unname(d_rival),
      Margin_True = unname(d_rival - d_true),
      Silhouette = as.numeric(sil[i, "sil_width"]),
      Dest_Medoid = med_dest,
      Dist_Dest_Medoid = d_med_dest,
      Expected_Medoid = med_exp,
      Dist_Expected_Medoid = d_med_exp,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
