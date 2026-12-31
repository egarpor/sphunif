

#' @title K-fold data-driven tuning of uniformity tests
#'
#' @description Internal functions implementing the \eqn{K}-fold procedure of
#' Fernández-de-Marcos and García-Portugués (2023, Definition 2) for selecting
#' the parameter of a uniformity test in a data-driven way. They are called by
#' \code{\link{unif_test}} when \code{tune = TRUE}:
#' \enumerate{
#'   \item \code{k_fold_split} splits the sample \eqn{\mathcal{S}} into
#'   \eqn{K} random disjoint subsamples \eqn{\mathcal{S}_1, \ldots,
#'   \mathcal{S}_K} of (roughly) equal sizes. \code{check_folds} validates a
#'   user-supplied partition.
#'   \item \code{lambda_hat} selects, on each fold \eqn{\mathcal{S}_k}, the
#'   parameter of the grid \eqn{\Lambda} maximizing the power proxy
#'   \eqn{T_{|\mathcal{S}_k|}(\lambda; \mathcal{S}_k) /
#'   \sqrt{\mathrm{Var}_{H_0}[T_{|\mathcal{S}_k|}(\lambda)]}}{
#'   T_{|S_k|}(\lambda; S_k) / sqrt(Var_H0[T_{|S_k|}(\lambda)])}.
#'   For the stereographic statistic with \eqn{p = 3}, whose
#'   null variance is infinite, the unstandardized score
#'   \eqn{T_{|\mathcal{S}_k|}(\lambda; \mathcal{S}_k)}{T_{|S_k|}(\lambda; S_k)}
#'   is used.
#'   \item \code{unif_test_kfold} tests on each complementary sample
#'   \eqn{\mathcal{S} \setminus \mathcal{S}_k}{S \ S_k} with the selected
#'   parameter by calling \code{\link{unif_test}} (\code{tune = FALSE}), so the
#'   calibration (asymptotic or Monte Carlo with sample size
#'   \eqn{n - |\mathcal{S}_k|}{n - |S_k|}) is shared with the fixed-parameter
#'   tests. The \eqn{K} p-values are aggregated by \code{p_val_hmp}.
#'   \item \code{p_val_hmp} computes the asymptotically exact Harmonic Mean
#'   P-value of Wilson (2019) for the \eqn{K} fold p-values.
#' }
#' @param n sample size.
#' @param K_fold number of folds \eqn{K}, \eqn{2 \le K \le n / 2}.
#' @param folds list of length \eqn{K} with the indexes of the observations in
#' each fold.
#' @param p ambient dimension.
#' @param type character vector of tunable statistics: a subset of
#' \code{names(tune_params)}.
#' @param Poisson_rho,Softmax_kappa,Stereo_a grids of parameters
#' \eqn{\Lambda} for the Poisson, Softmax, and Stereo tests. Only the grids of
#' the statistics in \code{type} are used, and they must have at least two
#' values. Default to the corresponding
#' elements of the internal list \code{tune_default_grids}.
#' @param null_variance either \code{NULL} (default) or a named list with the
#' null variances for each \code{type}. Each element is either a vector with the
#' length of the grid of parameters of \code{type}, used for all folds, or a
#' matrix as returned by \code{null_var_Sobolev(n = sizes, ...)}, with
#' rownames containing the fold sizes. The (col)names, if not \code{NULL},
#' must be those given by \code{null_var_Sobolev}.
#' @param p_vals matrix of size \code{c(K, length(type))} or a vector of length
#' \eqn{K} with the p-values of each fold.
#' @param M number of Monte Carlo replicates. If not \code{NULL}, p-values are
#' floored at \code{1 / M} before aggregation (for Monte Carlo p-values).
#' @param p_value type of \eqn{p}-value computation of the tests on
#' \eqn{\mathcal{S} \setminus \mathcal{S}_k}{S \ S_k}. Either \code{"asymp"}
#' (default) for the asymptotic null distribution or \code{"MC"} for
#' the Monte Carlo approximation of the exact null distribution with sample size
#' \eqn{n - |\mathcal{S}_k|}{n - |S_k|}. \code{"crit_val"} is not supported,
#' since the aggregation requires the fold p-values.
#' @param stats_MC \code{NULL} (default), a data frame used for all the folds,
#' or a list of data frames named by the sample sizes
#' \eqn{n - |\mathcal{S}_k|}{n - |S_k|}. The data frames contain the columns
#' returned by \code{\link{unif_stat_MC}} for the grids of parameters (e.g.,
#' \code{"Poisson.1"}, \code{"Poisson.2"}, ...). If \code{NULL} and
#' \code{p_value = "MC"}, the statistics are simulated once for each sample
#' size, for the parameters selected in its folds.
#' @param data_name name of the data, for the \code{htest} objects.
#' @param ... further arguments passed to \code{\link{unif_test}}.
#' @inheritParams unif_test
#' @inheritParams null_var_Sobolev
#' @return
#' \itemize{
#'   \item \code{k_fold_split}: a list of length \code{K_fold} with the
#'   indexes of the observations in each fold.
#'   \item \code{check_folds}: the validated \code{folds}, invisibly.
#'   \item \code{lambda_hat}: a matrix of size \code{c(K, length(type))} with
#'   the selected parameters.
#'   \item \code{p_val_hmp}: a vector of length \code{ncol(p_vals)} with the
#'   aggregated p-values.
#'   \item \code{unif_test_kfold}: a \code{type}-named list of \code{htest}
#'   objects.
#' }
#' @references
#' Fernández-de-Marcos, A. and García-Portugués, E. (2023) On new omnibus tests
#' of uniformity on the hypersphere. \emph{Test}, 32(4):1508--1529.
#' \doi{10.1007/s11749-023-00882-x}
#'
#' Wilson, D. J. (2019) The harmonic mean p-value for combining dependent
#' tests. \emph{Proceedings of the National Academy of Sciences},
#' 116(4):1195--1200. \doi{10.1073/pnas.1814092116}
#' @name unif_test_kfold
#' @keywords internal
NULL


# Tunable statistics and the name of their parameter argument
tune_params <- c("Poisson" = "Poisson_rho",
                 "Softmax" = "Softmax_kappa",
                 "Stereo" = "Stereo_a")


# Default grids (Section 4 in Fernández-de-Marcos and García-Portugués (2023),
# except for the Poisson grid, which stops at rho = 0.96 instead of 0.98 due to
# asymptotic calibration reasons)
tune_default_grids <- list(
  "Poisson" = seq_len(48) / 50,
  "Softmax" = c(0.01, seq(0.1, 5, by = 0.1), seq(5.2, 10, by = 0.2), 11:20,
                seq(25, 50, by = 5)),
  "Stereo" = seq(-1, 1, by = 0.25)
)


#' @rdname unif_test_kfold
#' @keywords internal
k_fold_split <- function(n, K_fold) {

  # Check K_fold
  if (K_fold < 2) {

    stop(paste0("The number of folds (K_fold = ", K_fold,
                ") must be at least 2."))

  }
  if (K_fold > n / 2) {

    stop(paste0("The number of folds (K_fold = ", K_fold, ") must be lower ",
                "or equal than half of the sample size (n / 2 = ", n / 2,
                ")."))

  }

  # Random partition into K_fold folds whose sizes differ at most by one
  rand_order <- sample.int(n)
  folds <- unname(split(rand_order, cut(seq_len(n), breaks = K_fold,
                                        labels = FALSE)))
  return(folds)

}


#' @rdname unif_test_kfold
#' @keywords internal
check_folds <- function(folds, n) {

  # Structure
  if (!is.list(folds) || length(folds) < 2) {

    stop("folds must be a list with at least two folds.")

  }
  if (!all(vapply(folds, function(f) is.numeric(f) && all(f == round(f)),
                  logical(1)))) {

    stop("folds must contain integer indexes.")

  }

  # Partition of 1:n
  idx <- unlist(folds)
  if (length(idx) != n || !setequal(idx, seq_len(n))) {

    stop(paste0("folds must be a partition of the observations 1, ..., n = ",
                n, ": each index must appear in exactly one fold."))

  }

  # At least two observations in each fold
  if (any(lengths(folds) < 2)) {

    stop("Each fold must contain at least two observations.")

  }
  invisible(folds)

}


# Subset of observations of data, in any of the formats accepted by
# unif_test(): vector, matrix, or 3-dimensional array
subset_obs <- function(data, idx) {

  switch(as.character(length(dim(data))),
         "0" = data[idx],
         "2" = data[idx, , drop = FALSE],
         "3" = data[idx, , , drop = FALSE],
         stop("data must be a vector, matrix, or a 3-dimensional array."))

}


#' @rdname unif_test_kfold
#' @keywords internal
lambda_hat <- function(data, p, type, folds,
                       Poisson_rho = tune_default_grids$Poisson,
                       Softmax_kappa = tune_default_grids$Softmax,
                       Stereo_a = tune_default_grids$Stereo,
                       null_variance = NULL, K_max = 1e3) {

  # Grids of parameters, by statistic, with at least two values to select from
  grids <- list("Poisson" = Poisson_rho, "Softmax" = Softmax_kappa,
                "Stereo" = Stereo_a)
  short_grid <- lengths(grids[type]) < 2
  if (any(short_grid)) {

    stop(paste0("The grids of parameters of the K-fold tests must have at ",
                "least two values. Grids with less values: ",
                paste(type[short_grid], collapse = ", "), "."))

  }

  # Fold sizes |S_k|
  sizes <- lengths(folds)
  K <- length(folds)

  # Null variances for each fold size: list of matrices
  # c(length(unique(sizes)), length(grid)) with rownames the sizes
  u_sizes <- unique(sizes)
  var_k <- lapply(type, function(t) {

    grid <- grids[[t]]
    if (is.null(null_variance[[t]])) {

      var_args <- list(n = u_sizes, p = p, type = t, K_max = K_max)
      var_args[[tune_params[[t]]]] <- grid
      v <- do.call(what = null_var_Sobolev, args = var_args)
      v <- matrix(v, nrow = length(u_sizes), ncol = length(grid),
                  dimnames = list(u_sizes, NULL))

    } else {

      # Names of the grid as given by null_var_Sobolev(), checked if present
      v <- null_variance[[t]]
      grid_names <- paste0(t, ".", seq_along(grid))
      v_names <- if (is.matrix(v)) colnames(v) else names(v)
      if (!is.null(v_names) && !identical(v_names, grid_names)) {

        stop(paste0("The names of the grid of parameters in null_variance[[\"",
                    t, "\"]] must be NULL or \"",
                    paste(grid_names, collapse = "\", \""), "\"."))

      }
      if (is.matrix(v)) {

        if (ncol(v) != length(grid)) {

          stop(paste0("null_variance[[\"", t, "\"]] must have ",
                      length(grid), " columns, the length of its grid of ",
                      "parameters."))

        }
        if (!all(as.character(u_sizes) %in% rownames(v))) {

          stop(paste0("null_variance[[\"", t, "\"]] must have rownames ",
                      "containing the fold sizes (",
                      paste(u_sizes, collapse = ", "), ")."))

        }

      } else {

        if (length(v) != length(grid)) {

          stop(paste0("null_variance[[\"", t, "\"]] must have the same ",
                      "length as its grid of parameters (", length(grid),
                      ")."))

        }
        v <- matrix(v, nrow = length(u_sizes), ncol = length(grid),
                    byrow = TRUE, dimnames = list(u_sizes, NULL))

      }

    }
    return(v)

  })
  names(var_k) <- type

  # Select the parameter maximizing the power proxy on each fold S_k
  lambda <- matrix(NA_real_, nrow = K, ncol = length(type),
                   dimnames = list(NULL, type))
  for (k in seq_len(K)) {

    S_k <- subset_obs(data = data, idx = folds[[k]])
    for (t in type) {

      # Statistics on S_k for the whole grid
      grid <- grids[[t]]
      stat_args <- list(data = S_k, type = t)
      stat_args[[tune_params[[t]]]] <- grid
      stat_k <- as.numeric(do.call(what = unif_stat, args = stat_args)[1, ])

      # Power proxy (unstandardized if the null variance is not finite)
      v <- var_k[[t]][as.character(sizes[k]), ]
      score <- if (all(is.finite(v))) stat_k / sqrt(v) else stat_k
      lambda[k, t] <- grid[which.max(score)]

    }

  }
  return(lambda)

}


#' @rdname unif_test_kfold
#' @keywords internal
p_val_hmp <- function(p_vals, M = NULL) {

  # As matrix with one column per test
  p_vals <- as.matrix(p_vals)

  # Avoid zero Monte Carlo p-values
  if (!is.null(M)) {

    p_vals <- pmax(p_vals, 1 / M)

  }

  # Asymptotically exact HMP with equal weights 1 / K
  K <- nrow(p_vals)
  p_hmp <- apply(p_vals, 2, function(p) {

    # A zero p-value, or p-values so small that sum(1 / p) overflows, give a
    # zero harmonic mean
    if (any(p == 0) || !is.finite(sum(1 / p))) {

      return(0)

    }
    unname(harmonicmeanp::p.hmp(p = p, L = K))

  })
  names(p_hmp) <- colnames(p_vals)
  return(p_hmp)

}


#' @rdname unif_test_kfold
#' @keywords internal
unif_test_kfold <- function(data, p, type, folds,
                            Poisson_rho = tune_default_grids$Poisson,
                            Softmax_kappa = tune_default_grids$Softmax,
                            Stereo_a = tune_default_grids$Stereo,
                            p_value = "asymp", alpha = c(0.10, 0.05, 0.01),
                            M = 1e4, stats_MC = NULL, K_max = 1e4,
                            null_variance = NULL, data_name = "data", ...) {

  # Only p-values can be aggregated
  if (!(p_value %in% c("asymp", "MC"))) {

    stop("p_value must be \"asymp\" or \"MC\" for the K-fold tests.")

  }

  # Grids of parameters, by statistic
  grids <- list("Poisson" = Poisson_rho, "Softmax" = Softmax_kappa,
                "Stereo" = Stereo_a)

  # Step (ii.a): parameter selection on each fold
  K <- length(folds)
  lambda <- lambda_hat(data = data, p = p, type = type, folds = folds,
                       Poisson_rho = Poisson_rho,
                       Softmax_kappa = Softmax_kappa, Stereo_a = Stereo_a,
                       null_variance = null_variance, K_max = K_max)

  # Monte Carlo null statistics for the sample sizes n - |S_k| of the tests
  # on S \ S_k: a list named by the sample sizes
  sizes_test <- sum(lengths(folds)) - lengths(folds)
  if (p_value == "MC") {

    stats_MC <- stats_MC_sizes(stats_MC = stats_MC, sizes = sizes_test,
                               type = type, grids = grids, lambda = lambda,
                               p = p, M = M, ...)

  }

  # Step (ii.b): test on S \ S_k with the selected parameters, sharing the
  # calibration of the fixed-parameter unif_test()
  fold_tests <- lapply(seq_len(K), function(k) {

    test_args <- list(data = subset_obs(data = data, idx = -folds[[k]]),
                      type = type, p_value = p_value, alpha = alpha, M = M,
                      K_max = K_max, tune = FALSE)
    for (t in type) {

      test_args[[tune_params[[t]]]] <- lambda[k, t]

    }

    # Monte Carlo statistics for the sample size n - |S_k| and the selected
    # parameters
    if (p_value == "MC") {

      test_args$stats_MC <- stats_MC_fold(
        stats_MC = stats_MC[[as.character(sizes_test[k])]], type = type,
        grids = grids, lambda = lambda[k, ])

    }

    test_k <- do.call(what = unif_test, args = c(test_args, list(...)))
    if (length(type) == 1) {

      test_k <- list(test_k)
      names(test_k) <- type

    }
    return(test_k)

  })

  # Fold statistics and p-values
  fold_stat <- sapply(type, function(t) {
    vapply(fold_tests, function(test_k) unname(test_k[[t]]$statistic),
           numeric(1))
  })
  fold_p <- sapply(type, function(t) {
    vapply(fold_tests, function(test_k) test_k[[t]]$p.value, numeric(1))
  })
  fold_stat <- matrix(fold_stat, nrow = K, dimnames = list(NULL, type))
  fold_p <- matrix(fold_p, nrow = K, dimnames = list(NULL, type))

  # Step (iii): HMP aggregation
  p_val <- p_val_hmp(p_vals = fold_p,
                     M = if (p_value == "MC") M else NULL)

  # htest objects
  test <- lapply(type, function(t) {

    # Method and alternative from the fold tests, without the parameter value
    method <- sub(pattern = " with [[:alpha:]]+ = .*$", replacement = "",
                  x = fold_tests[[1]][[t]]$method)
    method <- paste0(method, " (K-fold, K = ", K, ")")
    reject <- p_val[t] < alpha
    names(reject) <- alpha
    param <- list(grids[[t]])
    names(param) <- tune_params[[t]]
    test_t <- list(p.value = unname(p_val[t]),
                   alternative = fold_tests[[1]][[t]]$alternative,
                   method = method, data.name = data_name, reject = reject,
                   crit_val = NA, param = param,
                   fold_statistics = fold_stat[, t],
                   fold_params = lambda[, t],
                   fold_p.values = fold_p[, t], folds = folds)
    class(test_t) <- "htest"
    return(test_t)

  })
  names(test) <- type
  return(test)

}


# Monte Carlo null statistics for each of the sample sizes in sizes, as a list
# named by the sample sizes, with the columns of unif_stat_MC() for the whole
# grids of parameters. A data frame is used for all the sample sizes. If
# stats_MC = NULL, they are simulated once for each sample size, only for the
# parameters selected in the folds with that sample size
stats_MC_sizes <- function(stats_MC, sizes, type, grids, lambda, p, M, ...) {

  u_sizes <- sort(unique(sizes))
  if (is.data.frame(stats_MC)) {

    # A data frame is the null distribution at a single sample size
    if (length(u_sizes) == 1) {

      message(paste0("stats_MC is used as the null distribution of the ",
                     "K-fold tests, at sample size ", u_sizes, "."))

    } else {

      warning(paste0("stats_MC is used as the null distribution of the ",
                     "K-fold tests, whose sample sizes are ",
                     paste(u_sizes, collapse = " and "), ": it is only ",
                     "exact for the sample size of its simulation. Give ",
                     "stats_MC as a list named by these sample sizes."))

    }
    stats_MC <- rep(list(stats_MC), length(u_sizes))
    names(stats_MC) <- u_sizes

  } else if (is.null(stats_MC)) {

    stats_MC <- lapply(u_sizes, function(m) {

      # Selected parameters in the folds with sample size m
      lambda_m <- lapply(type, function(t) {
        sort(unique(lambda[sizes == m, t]))
      })
      names(lambda_m) <- type
      MC_args <- list(n = m, type = type, p = p, M = M, r_H1 = NULL,
                      crit_val = NULL, return_stats = TRUE,
                      stats_sorted = TRUE)
      for (t in type) {

        MC_args[[tune_params[[t]]]] <- lambda_m[[t]]

      }
      stats_m <- do.call(what = unif_stat_MC,
                         args = c(MC_args, list(...)))$stats_MC

      # Rename the columns as those for the whole grids
      for (t in type) {

        n_lambda <- length(lambda_m[[t]])
        old <- if (n_lambda == 1) t else paste0(t, ".", seq_len(n_lambda))
        new <- paste0(t, ".", match(lambda_m[[t]], grids[[t]]))
        colnames(stats_m)[match(old, colnames(stats_m))] <- new

      }
      return(stats_m)

    })
    names(stats_MC) <- u_sizes

  } else {

    missing_sizes <- !(as.character(u_sizes) %in% names(stats_MC))
    if (any(missing_sizes)) {

      stop(paste0("stats_MC misses the sample sizes of the K-fold tests: ",
                  paste(u_sizes[missing_sizes], collapse = ", "), "."))

    }

  }
  return(stats_MC)

}


# Columns of a cached stats_MC (computed for the whole grids by unif_stat_MC)
# corresponding to the selected parameters, renamed as the tests' names
stats_MC_fold <- function(stats_MC, type, grids, lambda) {

  cols <- vapply(type, function(t) {

    grid <- grids[[t]]
    paste0(t, ".", which(grid == lambda[[t]]))

  }, character(1))
  missing_cols <- !(cols %in% colnames(stats_MC))
  if (any(missing_cols)) {

    stop(paste0("stats_MC must contain the columns returned by ",
                "unif_stat_MC() for the grids of parameters. stats_MC ",
                "misses: \"", paste(cols[missing_cols], collapse = "\", \""),
                "\"."))

  }
  stats_MC <- stats_MC[, cols, drop = FALSE]
  colnames(stats_MC) <- type
  return(stats_MC)

}
