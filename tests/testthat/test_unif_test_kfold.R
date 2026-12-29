
# K-fold data-driven tuning in unif_test(tune = TRUE)

# Shared samples and grids (helper-kfold.R)
n <- n_kf
K <- K_kf
samp_cir <- samp_kf_cir
samp_sph <- samp_kf_sph
samp_hyp <- samp_kf_hyp
grid <- grid_kf

# Data in the internal format of unif_test()
to_internal <- function(X) {
  if (ncol(X) == 1) X else array(X, dim = c(nrow(X), ncol(X), 1))
}

## (A) Sample splitting

test_that("k_fold_split gives a balanced partition of 1:n", {

  for (nn in c(10, 43, 100)) {
    for (KK in c(2, 3, 5)) {

      folds <- k_fold_split(n = nn, K_fold = KK)
      expect_length(folds, KK)
      expect_equal(sort(unlist(folds)), seq_len(nn))
      expect_lte(diff(range(lengths(folds))), 1)

    }
  }

})

test_that("k_fold_split errors for K < 2 or K > n / 2", {

  expect_error(k_fold_split(n = 10, K_fold = 1))
  expect_error(k_fold_split(n = 10, K_fold = 6))
  expect_silent(k_fold_split(n = 10, K_fold = 5))

})

test_that("k_fold_split is reproducible with set.seed", {

  set.seed(1)
  f1 <- k_fold_split(n = 30, K_fold = 3)
  set.seed(1)
  f2 <- k_fold_split(n = 30, K_fold = 3)
  expect_equal(f1, f2)

})

test_that("check_folds rejects invalid partitions", {

  expect_silent(check_folds(list(1:3, 4:6), n = 6))
  expect_error(check_folds(list(1:6), n = 6))
  expect_error(check_folds(1:6, n = 6))
  expect_error(check_folds(list(1:3, 3:6), n = 6))
  expect_error(check_folds(list(1:3, 4:5), n = 6))
  expect_error(check_folds(list(1:3, 4:7), n = 6))
  expect_error(check_folds(list(c(1, 2.5, 3), 4:6), n = 6))
  expect_error(check_folds(list(1, 2:6), n = 6))
  expect_error(quiet(unif_test(samp_sph, type = "Poisson", tune = TRUE,
                               folds = list(1:3, 4:6))))

})

test_that("Given folds equal those generated with the same seed", {

  set.seed(42)
  folds <- k_fold_split(n = n, K_fold = K)
  t1 <- quiet(unif_test(samp_sph, type = "Poisson", tune = TRUE,
                        folds = folds, Poisson_rho = grid$Poisson))
  set.seed(42)
  t2 <- quiet(unif_test(samp_sph, type = "Poisson", tune = TRUE, K_fold = K,
                        Poisson_rho = grid$Poisson))
  expect_equal(t1, t2)
  expect_equal(t1$folds, folds)

})

## (B.a) Parameter selection

test_that("lambda_hat maximizes T / sqrt(Var_H0) with the fold sizes", {

  set.seed(1)
  folds <- k_fold_split(n = n, K_fold = K)
  expect_gt(length(unique(lengths(folds))), 1) # Different fold sizes

  for (X in list(samp_cir, samp_sph[, , 1], samp_hyp[, , 1])) {

    p <- max(ncol(X), 2)
    types <- if (p == 2) c("Poisson", "Softmax") else
      c("Poisson", "Softmax", "Stereo")
    data <- to_internal(X)
    lambda <- lambda_hat(data = data, p = p, type = types, folds = folds,
                         Poisson_rho = grid$Poisson,
                         Softmax_kappa = grid$Softmax, Stereo_a = grid$Stereo)
    expect_equal(dim(lambda), c(K, length(types)))
    expect_equal(colnames(lambda), types)

    for (t in types) {
      for (k in seq_len(K)) {

        S_k <- if (p == 2) data[folds[[k]], , drop = FALSE] else
          data[folds[[k]], , , drop = FALSE]
        args <- list(data = S_k, type = t)
        args[[tune_params[[t]]]] <- grid[[t]]
        stat <- as.numeric(do.call(unif_stat, args))
        args$data <- NULL
        args$n <- length(folds[[k]])
        args$p <- p
        v <- do.call(null_var_Sobolev, args)
        score <- if (all(is.finite(v))) stat / sqrt(v) else stat
        expect_equal(unname(lambda[k, t]), grid[[t]][which.max(score)])

      }
    }

  }

})

test_that("lambda_hat uses the unstandardized score for Stereo with p = 3", {

  folds <- list(1:21, 22:43)
  data <- to_internal(samp_sph[, , 1])
  lambda <- lambda_hat(data = data, p = 3, type = "Stereo", folds = folds,
                       Stereo_a = grid$Stereo)
  for (k in 1:2) {

    stat <- as.numeric(unif_stat(data[folds[[k]], , , drop = FALSE],
                                 type = "Stereo", Stereo_a = grid$Stereo))
    expect_equal(unname(lambda[k, "Stereo"]), grid$Stereo[which.max(stat)])

  }

})

test_that("lambda_hat uses the default grids if not given", {

  folds <- list(1:21, 22:43)
  data <- to_internal(samp_sph[, , 1])
  types <- c("Poisson", "Softmax", "Stereo")
  expect_equal(lambda_hat(data = data, p = 4, type = types, folds = folds),
               lambda_hat(data = data, p = 4, type = types, folds = folds,
                          Poisson_rho = tune_default_grids$Poisson,
                          Softmax_kappa = tune_default_grids$Softmax,
                          Stereo_a = tune_default_grids$Stereo))
  lambda <- lambda_hat(data = data, p = 3, type = c("Poisson", "Softmax"),
                       folds = folds, Poisson_rho = grid$Poisson)
  expect_true(all(lambda[, "Poisson"] %in% grid$Poisson))
  expect_true(all(lambda[, "Softmax"] %in% tune_default_grids$Softmax))

})

test_that("lambda_hat errors with a wrong null_variance", {

  folds <- list(1:21, 22:43)
  data <- to_internal(samp_sph[, , 1])
  lambda_pois <- function(v) {
    lambda_hat(data = data, p = 3, type = "Poisson", folds = folds,
               Poisson_rho = grid$Poisson, null_variance = list("Poisson" = v))
  }

  # Wrong dimensions
  expect_error(lambda_pois(1:2), "same length as its grid")
  expect_error(lambda_pois(matrix(1, 2, 2,
                                  dimnames = list(c("21", "22"), NULL))),
               "must have 3 columns")

  # Correct null variances (rownames 21 and 22, colnames Poisson.1-3)
  v <- null_var_Sobolev(n = 21:22, p = 3, type = "Poisson",
                        Poisson_rho = grid$Poisson)
  lambda <- lambda_pois(v)

  # Rownames: required and containing all the fold sizes, in any order and
  # possibly with extra sizes
  v_no_rows <- v
  rownames(v_no_rows) <- NULL
  expect_error(lambda_pois(v_no_rows), "rownames containing the fold sizes")
  v_wrong_rows <- v
  rownames(v_wrong_rows) <- c("21", "23")
  expect_error(lambda_pois(v_wrong_rows), "rownames containing the fold sizes")
  expect_error(lambda_pois(v[1, , drop = FALSE]),
               "rownames containing the fold sizes")
  expect_equal(lambda_pois(v[2:1, ]), lambda)
  v_extra <- null_var_Sobolev(n = 20:23, p = 3, type = "Poisson",
                              Poisson_rho = grid$Poisson)
  expect_equal(lambda_pois(v_extra), lambda)

  # Colnames: NULL or those of null_var_Sobolev(), in the order of the grid
  v_no_cols <- v
  colnames(v_no_cols) <- NULL
  expect_equal(lambda_pois(v_no_cols), lambda)
  v_wrong_type <- v
  colnames(v_wrong_type) <- paste0("Softmax.", 1:3)
  expect_error(lambda_pois(v_wrong_type), "must be NULL or \"Poisson.1\"")
  expect_error(lambda_pois(v[, 3:1]), "must be NULL or \"Poisson.1\"")
  v_wrong_names <- v
  colnames(v_wrong_names) <- grid$Poisson
  expect_error(lambda_pois(v_wrong_names), "must be NULL or \"Poisson.1\"")

  # The same for the names of a vector
  expect_equal(lambda_pois(v["21", ]), lambda_pois(unname(v["21", ])))
  expect_error(lambda_pois(v["21", 3:1]), "must be NULL or \"Poisson.1\"")

  # Grids of length one: no K-fold test, nothing to select from
  expect_error(lambda_hat(data = data, p = 3, type = c("Poisson", "Softmax"),
                          folds = folds, Poisson_rho = 0.5,
                          Softmax_kappa = 1),
               "least two values. Grids with less values: Poisson, Softmax")
  expect_error(unif_test_kfold(data = data, p = 3, type = "Poisson",
                               folds = folds, Poisson_rho = 0.5),
               "least two values")

})

test_that("Given null_variance equals the computed one", {

  set.seed(3)
  folds <- k_fold_split(n = n, K_fold = K)
  sizes <- unique(lengths(folds))
  null_variance <- list(
    "Poisson" = null_var_Sobolev(n = sizes, p = 3, type = "Poisson",
                                 Poisson_rho = grid$Poisson),
    "Softmax" = null_var_Sobolev(n = sizes, p = 3, type = "Softmax",
                                 Softmax_kappa = grid$Softmax))
  t1 <- quiet(unif_test(samp_sph, type = c("Poisson", "Softmax"), tune = TRUE,
                        folds = folds, Poisson_rho = grid$Poisson,
                        Softmax_kappa = grid$Softmax))
  t2 <- quiet(unif_test(samp_sph, type = c("Poisson", "Softmax"), tune = TRUE,
                        folds = folds, Poisson_rho = grid$Poisson,
                        Softmax_kappa = grid$Softmax,
                        null_variance = null_variance))
  expect_equal(t1, t2)

  # A vector is used for all the folds
  null_variance_vec <- list("Poisson" = rep(1, 3))
  lambda <- lambda_hat(data = to_internal(samp_sph[, , 1]), p = 3,
                       type = "Poisson", folds = folds,
                       Poisson_rho = grid$Poisson,
                       null_variance = null_variance_vec)
  for (k in seq_len(K)) {

    stat <- as.numeric(unif_stat(samp_sph[folds[[k]], , , drop = FALSE],
                                 type = "Poisson",
                                 Poisson_rho = grid$Poisson))
    expect_equal(unname(lambda[k, 1]), grid$Poisson[which.max(stat)])

  }

})

## (B.b) Testing on the complementary samples

test_that("Fold statistics and p-values equal the fixed-parameter unif_test()
          on S \\ S_k with the selected parameters (asymp)", {

  set.seed(4)
  folds <- k_fold_split(n = n, K_fold = K)
  for (X in list(samp_cir, samp_hyp)) {

    types <- c("Poisson", "Softmax")
    test <- quiet(unif_test(X, type = types, tune = TRUE, folds = folds,
                            Poisson_rho = grid$Poisson,
                            Softmax_kappa = grid$Softmax))
    for (t in types) {
      for (k in seq_len(K)) {

        X_notk <- if (length(dim(X)) == 3) X[-folds[[k]], , , drop = FALSE] else
          X[-folds[[k]], , drop = FALSE]
        args <- list(data = X_notk, type = t, p_value = "asymp")
        args[[tune_params[[t]]]] <- test[[t]]$fold_params[k]
        test_k <- quiet(do.call(unif_test, args))
        expect_equal(test[[t]]$fold_statistics[k],
                     unname(test_k$statistic))
        expect_equal(test[[t]]$fold_p.values[k], test_k$p.value)

      }
    }

  }

})

test_that("Fold p-values equal the fixed-parameter unif_test() on S \\ S_k
          with the selected parameters (MC, sample size n - |S_k|)", {

  # Folds of two sizes. The same seeds give the same null samples, so the Monte
  # Carlo statistics simulated once for each sample size equal those simulated
  # by unif_test() on each S \ S_k
  set.seed(5)
  folds <- k_fold_split(n = n, K_fold = K)
  expect_length(unique(lengths(folds)), 2)
  M <- 200
  test <- unif_test(samp_sph, type = "Softmax", tune = TRUE, folds = folds,
                    Softmax_kappa = grid$Softmax, p_value = "MC", M = M,
                    chunks = 1, seeds = 6)
  for (k in seq_len(K)) {

    test_k <- unif_test(samp_sph[-folds[[k]], , , drop = FALSE],
                        type = "Softmax", p_value = "MC", M = M,
                        Softmax_kappa = test$fold_params[k], chunks = 1,
                        seeds = 6)
    expect_equal(test$fold_p.values[k], test_k$p.value)

  }

})

test_that("stats_MC as a list named by the sample sizes is exact for folds of
          different sizes and fixed-parameter tests", {

  set.seed(8)
  folds <- k_fold_split(n = n, K_fold = K)
  sizes_test <- sort(unique(n - lengths(folds)))
  M <- 200
  MC <- function(n_MC, type, ...) {
    unif_stat_MC(n = n_MC, type = type, p = 3, M = M, chunks = 1, seeds = 9,
                 return_stats = TRUE, stats_sorted = TRUE, ...)$stats_MC
  }
  stats_MC <- list(MC(n, "Rayleigh"),
                   MC(sizes_test[1], "Poisson", Poisson_rho = grid$Poisson),
                   MC(sizes_test[2], "Poisson", Poisson_rho = grid$Poisson))
  names(stats_MC) <- c(n, sizes_test)
  type <- c("Rayleigh", "Poisson")
  t_list <- unif_test(samp_sph, type = type, tune = TRUE, folds = folds,
                      Poisson_rho = grid$Poisson, p_value = "MC", M = M,
                      stats_MC = stats_MC)

  # Equals the internal Monte Carlo with the same seeds
  t_int <- unif_test(samp_sph, type = type, tune = TRUE, folds = folds,
                     Poisson_rho = grid$Poisson, p_value = "MC", M = M,
                     chunks = 1, seeds = 9)
  expect_equal(t_list, t_int)
  expect_equal(t_list$Rayleigh,
               unif_test(samp_sph, type = "Rayleigh", p_value = "MC", M = M,
                         stats_MC = stats_MC[[as.character(n)]]))

  # Missing sample sizes
  expect_error(unif_test(samp_sph, type = type, tune = TRUE, folds = folds,
                         Poisson_rho = grid$Poisson, p_value = "MC", M = M,
                         stats_MC = stats_MC[-2]),
               "stats_MC misses the sample sizes of the K-fold tests")
  expect_error(unif_test(samp_sph, type = type, tune = TRUE, folds = folds,
                         Poisson_rho = grid$Poisson, p_value = "MC", M = M,
                         stats_MC = stats_MC[-1]),
               "stats_MC misses the sample size of the fixed-parameter tests")

  # A data frame cannot be used for K-fold and fixed-parameter tests
  expect_error(unif_test(samp_sph, type = type, tune = TRUE, folds = folds,
                         Poisson_rho = grid$Poisson, p_value = "MC", M = M,
                         stats_MC = stats_MC[[2]]),
               "need stats_MC as a list named by the sample sizes")

  # A data frame for K-fold tests only: warning if the sample sizes differ
  expect_warning(unif_test(samp_sph, type = "Poisson", tune = TRUE,
                           folds = folds, Poisson_rho = grid$Poisson,
                           p_value = "MC", M = M, stats_MC = stats_MC[[2]]),
                 "only exact for the sample size of its simulation")

  # The same checks for a direct call to unif_test_kfold()
  expect_warning(quiet_msg(unif_test_kfold(
    data = samp_sph, p = 3, type = "Poisson", folds = folds,
    Poisson_rho = grid$Poisson, p_value = "MC", M = M,
    stats_MC = stats_MC[[2]])),
    "only exact for the sample size of its simulation")
  folds_eq <- split(seq_len(40), rep(1:4, each = 10))
  expect_message(unif_test_kfold(
    data = samp_sph[1:40, , , drop = FALSE], p = 3, type = "Poisson",
    folds = folds_eq, Poisson_rho = grid$Poisson, p_value = "MC", M = M,
    stats_MC = stats_MC[[2]]),
    "null distribution of the K-fold tests, at sample size 30")

  # A list with tune = FALSE uses the sample size n
  expect_equal(unif_test(samp_sph, type = "Rayleigh", p_value = "MC", M = M,
                         stats_MC = stats_MC),
               t_list$Rayleigh)

})

test_that("Cached stats_MC equals the internal Monte Carlo", {

  # Equal fold sizes, so that the Monte Carlo sample size is the same
  folds <- split(seq_len(40), rep(1:4, each = 10))
  X <- samp_sph[1:40, , , drop = FALSE]
  M <- 200
  set.seed(7)
  stats_MC <- unif_stat_MC(n = 30, type = c("Poisson", "Softmax"), p = 3,
                           M = M, Poisson_rho = grid$Poisson,
                           Softmax_kappa = grid$Softmax,
                           return_stats = TRUE, stats_sorted = TRUE)$stats_MC
  expect_message(t1 <- unif_test(X, type = c("Poisson", "Softmax"),
                                 tune = TRUE, folds = folds,
                                 Poisson_rho = grid$Poisson,
                                 Softmax_kappa = grid$Softmax,
                                 p_value = "MC", M = M, stats_MC = stats_MC),
                 "null distribution of the K-fold tests, at sample size 30")

  # Manual p-values from the cached statistics
  for (t in c("Poisson", "Softmax")) {
    for (k in 1:4) {

      col <- paste0(t, ".", which(grid[[t]] == t1[[t]]$fold_params[k]))
      p_k <- mean(stats_MC[[col]] >= t1[[t]]$fold_statistics[k])
      expect_equal(t1[[t]]$fold_p.values[k], p_k, tolerance = 1 / M)

    }
  }
  expect_error(suppressMessages(
    unif_test(X, type = "Poisson", tune = TRUE, folds = folds,
              Poisson_rho = grid$Poisson, p_value = "MC", M = M,
              stats_MC = stats_MC[, "Softmax.1", drop = FALSE])),
    "stats_MC misses")

})

## (C) p-value aggregation

# Survival function of the Landau distribution with location mu and scale
# sigma of Wilson (2019), whose density is
# f(x) = 1 / (pi * sigma) * int_0^Inf exp(-t * (x - mu) / sigma -
#                                         2 / pi * t * log(t)) * sin(2 * t) dt
# (see ?harmonicmeanp::pLandau). Integrating in x over (y, Inf) gives
# S(y) = 1 / pi * int_0^Inf exp(-t * (y - mu) / sigma - 2 / pi * t * log(t)) *
#                           sin(2 * t) / t dt
S_landau <- function(y, mu, sigma) {
  integrate(function(t) exp(-t * (y - mu) / sigma - 2 / pi * t * log(t)) *
              sin(2 * t) / t, 0, Inf, rel.tol = 1e-10,
            subdivisions = 1e3)$value / pi
}

test_that("p_val_hmp equals the Landau tail of the harmonic mean of K * p_k", {

  for (p in list(c(0.01, 0.2, 0.5), rep(0.04, 5), c(1e-4, 0.3),
                 c(0.3, 0.6, 0.9, 0.2))) {

    KK <- length(p)
    p_circ <- 1 / sum(1 / (KK * p))
    # 1 / p_circ ~ Landau(log K + 0.874, pi / 2) of Wilson (2019), with
    # 0.874 = 1 + digamma(1) - log(2 / pi)
    expect_equal(unname(p_val_hmp(p)),
                 S_landau(1 / p_circ, mu = log(KK) + 1 + digamma(1) -
                            log(2 / pi), sigma = pi / 2),
                 tolerance = 1e-6)

  }

})

test_that("p_val_hmp works column-wise and floors MC p-values at 1 / M", {

  p_vals <- cbind("a" = c(0.01, 0.2, 0.5), "b" = c(0, 0.1, 0.4))
  p_hmp <- p_val_hmp(p_vals, M = 100)
  expect_named(p_hmp, c("a", "b"))
  expect_equal(p_hmp[["a"]], unname(p_val_hmp(p_vals[, "a"])))
  expect_equal(p_hmp[["b"]], unname(p_val_hmp(c(0.01, 0.1, 0.4))))
  expect_true(is.finite(p_hmp[["b"]]))
  expect_equal(unname(p_val_hmp(p_vals[, "b"])), 0) # No floor if M = NULL
  # Underflowing p-values (sum(1 / p) = Inf) also give 0, not an error
  expect_equal(unname(p_val_hmp(c(1e-320, rep(1e-200, 9)))), 0)

})

test_that("unif_test() aggregates the fold p-values with p_val_hmp", {

  set.seed(8)
  test <- quiet(unif_test(samp_sph, type = c("Poisson", "Softmax"),
                          tune = TRUE, K_fold = K, Poisson_rho = grid$Poisson,
                          Softmax_kappa = grid$Softmax))
  for (t in c("Poisson", "Softmax")) {

    expect_equal(test[[t]]$p.value,
                 unname(p_val_hmp(test[[t]]$fold_p.values)))
    expect_equal(unname(test[[t]]$reject),
                 test[[t]]$p.value < c(0.10, 0.05, 0.01))

  }

})

test_that("unif_test_kfold() only supports asymptotic and MC p-values", {

  expect_error(unif_test_kfold(data = samp_sph, p = 3, type = "Poisson",
                               folds = list(1:21, 22:43),
                               Poisson_rho = grid$Poisson,
                               p_value = "crit_val"),
               "p_value must be \"asymp\" or \"MC\"")

})

## Data formats

test_that("Internal helpers accept all the data formats of unif_test()", {

  folds <- split(seq_len(n), rep(1:K, length.out = n))
  X_cart <- Theta_to_X(samp_cir)[, , 1]
  inputs <- list(samp_cir[, 1], samp_cir, X_cart,
                 array(samp_cir, dim = c(n, 1, 1)),
                 array(X_cart, dim = c(n, 2, 1)))
  lambdas <- lapply(inputs, function(X) {
    lambda_hat(data = X, p = 2, type = c("Poisson", "Softmax"),
               folds = folds, Poisson_rho = grid$Poisson,
               Softmax_kappa = grid$Softmax)
  })
  tests <- lapply(inputs, function(X) {
    test <- quiet(unif_test_kfold(data = X, p = 2, type = "Softmax",
                                  folds = folds,
                                  Softmax_kappa = grid$Softmax,
                                  p_value = "asymp"))
    test$Softmax$data.name <- NULL
    test
  })
  for (i in 2:5) {
    expect_equal(lambdas[[i]], lambdas[[1]])
    expect_equal(tests[[i]], tests[[1]], tolerance = 1e-6)
  }
  expect_error(subset_obs(data = array(0, dim = rep(2, 4)), idx = 1))

})

## Validity of the K-fold tests

test_that("Empirical size of the K-fold tests is close to the nominal level", {

  skip_on_cran()
  set.seed(15)
  M_sim <- 200
  alpha <- 0.05
  rej <- replicate(M_sim, {
    X <- r_unif_sph(n = 100, p = 3)
    test <- quiet(unif_test(X, type = c("Poisson", "Softmax"), tune = TRUE,
                            K_fold = 5, Poisson_rho = grid$Poisson,
                            Softmax_kappa = grid$Softmax, verbose = FALSE))
    c(test$Poisson$p.value, test$Softmax$p.value) < alpha
  })
  # 95% binomial band for each rejection rate. The fixed seed makes the check
  # deterministic (rates 0.040 and 0.045, inside [0.02, 0.08]); a different
  # random stream may fail it by chance, or because the null distributions
  # are only asymptotically exact (asymptotic fold p-values for
  # n - |S_k| = 80 and the HMP's Landau tail for K = 5)
  band <- qbinom(c(0.025, 0.975), size = M_sim, prob = alpha) / M_sim
  expect_true(all(rowMeans(rej) >= band[1] & rowMeans(rej) <= band[2]))

})

test_that("K-fold tests detect a von Mises-Fisher alternative", {

  set.seed(16)
  X <- r_alt(n = 200, p = 3, alt = "vMF", kappa = 0.75)
  # Imhof's method (CompQuadForm::imhof) notes "Qq + abserr is positive" for
  # some asymptotic fold p-values, as a warning
  test <- suppressWarnings(quiet(unif_test(X, type = c("Poisson", "Softmax"),
                                           tune = TRUE, K_fold = 5,
                                           Poisson_rho = grid$Poisson,
                                           Softmax_kappa = grid$Softmax)))
  expect_lt(test$Poisson$p.value, 0.05)
  expect_lt(test$Softmax$p.value, 0.05)

})
