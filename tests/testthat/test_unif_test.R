
n <- 10
set.seed(1234567)
X2 <- r_unif_sph(n = n, p = 2)
X3 <- r_unif_sph(n = n, p = 3)
X4 <- r_unif_sph(n = n, p = 4)
X5 <- r_unif_sph(n = n, p = 5)
Sobolev_vk2 <- diag(1, nrow = 2)

test_that("All test work for p = 2 and return valid class information", {

  for (type in avail_cir_tests) {
    expect_no_error(test <- unif_test(X2, type = type, p_value = "MC", M = 2))
    expect_true(is.numeric(test$statistic))
    expect_true(is.numeric(test$p.value))
    expect_false(is.null(test$method))
    expect_false(is.null(test$alternative))
  }

})

test_that("All test work for p = 3 and return valid class information", {

  for (type in avail_sph_tests) {
    expect_no_error(test <- unif_test(X3, type = type, p_value = "MC", M = 2))
    expect_true(is.numeric(test$statistic))
    expect_true(is.numeric(test$p.value))
    expect_false(is.null(test$method))
    expect_false(is.null(test$alternative))
  }

})

test_that("All test work for p = 4 and return valid class information", {

  for (type in avail_sph_tests) {
    if (type == "Pycke") {
      suppressWarnings(expect_no_error(expect_warning(
        test <- unif_test(X4, type = type, p_value = "MC", M = 2))))
    } else {
      expect_no_error(test <- unif_test(X4, type = type, p_value = "MC", M = 2))
    }
    expect_true(is.numeric(test$statistic))
    expect_true(is.numeric(test$p.value))
    expect_false(is.null(test$method))
    expect_false(is.null(test$alternative))
  }

})

test_that("All test work for p = 5 and return valid class information", {

  for (type in avail_sph_tests) {
    if (type == "Pycke") {
      suppressWarnings(expect_no_error(expect_warning(
        test <- unif_test(X5, type = type, p_value = "MC", M = 2))))
    } else {
      expect_no_error(test <- unif_test(X5, type = type, p_value = "MC", M = 2))
    }
    expect_true(is.numeric(test$statistic))
    expect_true(is.numeric(test$p.value))
    expect_false(is.null(test$method))
    expect_false(is.null(test$alternative))
  }

})

test_that("Vectorization works for Sobolev test", {

    expect_no_error(test_mc <- unif_test(X2, type = "Sobolev",
                                         p_value = "MC", M = 100,
                                         Sobolev_vk2 = Sobolev_vk2))
    expect_no_error(test_as <- unif_test(X2, type = "Sobolev",
                                         p_value = "asymp",
                                         Sobolev_vk2 = Sobolev_vk2))
    expect_equal(test_mc$p.value, test_as$p.value, tolerance = 0.1)
    expect_no_error(test_mc <- unif_test(X3, type = "Sobolev",
                                         p_value = "MC", M = 100,
                                         Sobolev_vk2 = Sobolev_vk2))
    expect_no_error(test_as <- unif_test(X3, type = "Sobolev",
                                         p_value = "asymp",
                                         Sobolev_vk2 = Sobolev_vk2))
    expect_equal(test_mc$p.value, test_as$p.value, tolerance = 0.1)

})

test_that("Vectorization works for Sobolev test with other tests", {

  expect_no_error(test_mc <- unif_test(X2, type = c("Sobolev", "Ajne"),
                                       p_value = "MC", M = 100,
                                       Sobolev_vk2 = Sobolev_vk2))
  expect_no_error(test_as <- quiet(unif_test(X2, type = c("Sobolev", "Ajne"),
                                             p_value = "asymp",
                                             Sobolev_vk2 = Sobolev_vk2)))
  expect_equal(test_mc$p.value, test_as$p.value, tolerance = 0.1)
  expect_no_error(test_mc <- unif_test(X3, type = c("Sobolev", "Ajne"),
                                       p_value = "MC", M = 100,
                                       Sobolev_vk2 = Sobolev_vk2))
  expect_no_error(test_as <- quiet(unif_test(X3, type = c("Sobolev", "Ajne"),
                                             p_value = "asymp",
                                             Sobolev_vk2 = Sobolev_vk2)))
  expect_equal(test_mc$p.value, test_as$p.value, tolerance = 0.1)

})

test_that("p_value = \"crit_val\" rejects for large statistics, as \"MC\"", {

  # Null statistics and critical values from the same simulation, so that both
  # calibrations use the same critical values
  set.seed(42)
  n_cv <- 100
  type <- c("Rayleigh", "PCvM")
  alpha <- c(0.10, 0.05, 0.01)
  null <- unif_stat_MC(n = n_cv, type = type, p = 3, M = 1e3, alpha = alpha,
                       return_stats = TRUE, stats_sorted = TRUE)
  samp_H0 <- r_unif_sph(n = n_cv, p = 3)
  samp_H1 <- r_alt(n = n_cv, p = 3, alt = "vMF", kappa = 1)
  for (X in list(samp_H0, samp_H1)) {

    test_cv <- unif_test(X, type = type, p_value = "crit_val", alpha = alpha,
                         crit_val = null$crit_val_MC)
    test_mc <- unif_test(X, type = type, p_value = "MC", alpha = alpha,
                         stats_MC = null$stats_MC)
    for (t in type) {

      expect_equal(unname(unlist(test_cv[[t]]$crit_val)),
                   unname(unlist(test_mc[[t]]$crit_val)))
      expect_equal(unname(test_cv[[t]]$reject), unname(test_mc[[t]]$reject))
      expect_equal(unname(test_cv[[t]]$reject),
                   unname(test_cv[[t]]$statistic >=
                            unlist(test_cv[[t]]$crit_val)))

    }

  }

  # A clear alternative is rejected at all the levels
  test_cv <- unif_test(samp_H1, type = type, p_value = "crit_val",
                       alpha = alpha, crit_val = null$crit_val_MC)
  for (t in type) expect_true(all(test_cv[[t]]$reject))

})

test_that("Errors in edge cases", {

  expect_error(unif_test(data = rbind(X2, c(NA, NA))))
  expect_error(unif_test(data = rbind(X3, c(0, NA, 1))))
  expect_error(unif_test(data = X3, type = "Invent"))
  expect_error(unif_test(data = X3, type = 1e3))
  expect_error(unif_test(data = X3, type = function(x) x))

})

## K-fold data-driven tuning (tune = TRUE):
## shared samples and grids in helper-kfold.R

test_that("tune = TRUE returns htest objects with the K-fold components", {

  set.seed(9)
  test <- quiet(unif_test(samp_kf_sph, type = "Poisson", tune = TRUE,
                          K_fold = K_kf, Poisson_rho = grid_kf$Poisson))
  expect_s3_class(test, "htest")
  expect_named(test, c("p.value", "alternative", "method", "data.name",
                       "reject", "crit_val", "param", "fold_statistics",
                       "fold_params", "fold_p.values", "folds"))
  expect_length(test$fold_statistics, K_kf)
  expect_length(test$fold_params, K_kf)
  expect_length(test$fold_p.values, K_kf)
  expect_true(all(test$fold_params %in% grid_kf$Poisson))
  expect_equal(test$param, list("Poisson_rho" = grid_kf$Poisson))
  expect_match(test$method, "^Poisson-kernel test of spherical uniformity")
  expect_match(test$method, paste0("(K-fold, K = ", K_kf, ")"),
               fixed = TRUE)
  expect_equal(test$data.name, "samp_kf_sph")
  expect_output(print(test), "K-fold")

})

test_that("Non-tunable tests are unchanged and the order follows type", {

  set.seed(10)
  test <- quiet(unif_test(samp_kf_sph,
                          type = c("Rayleigh", "Poisson", "PCvM"),
                          tune = TRUE, K_fold = K_kf,
                          Poisson_rho = grid_kf$Poisson))
  expect_named(test, c("Rayleigh", "Poisson", "PCvM"))
  fixed <- quiet(unif_test(samp_kf_sph, type = c("Rayleigh", "PCvM")))
  expect_equal(test$Rayleigh, fixed$Rayleigh)
  expect_equal(test$PCvM, fixed$PCvM)

  # tune = TRUE without tunable tests gives the fixed tests, with a message
  expect_message(test_fixed <- quiet_trunc(unif_test(
    samp_kf_sph, type = c("Rayleigh", "PCvM"), tune = TRUE)),
    "none of the tests is tunable")
  expect_equal(test_fixed, fixed)

  # tune = FALSE (default) is unaffected by the new arguments
  expect_equal(quiet(unif_test(samp_kf_sph, type = "Poisson", K_fold = 3,
                               folds = list(1:20, 21:43))),
               quiet(unif_test(samp_kf_sph, type = "Poisson")))

})

test_that("Several tunable tests equal the tests performed one at a time", {

  set.seed(11)
  folds <- k_fold_split(n = n_kf, K_fold = K_kf)
  test <- quiet(unif_test(samp_kf_hyp,
                          type = c("Poisson", "Softmax", "Stereo"),
                          tune = TRUE, folds = folds,
                          Poisson_rho = grid_kf$Poisson,
                          Softmax_kappa = grid_kf$Softmax,
                          Stereo_a = grid_kf$Stereo))
  for (t in c("Poisson", "Softmax", "Stereo")) {

    args <- list(data = samp_kf_hyp, type = t, tune = TRUE, folds = folds)
    args[[tune_params[[t]]]] <- grid_kf[[t]]
    test_t <- quiet(do.call(unif_test, args))
    test_t$data.name <- test[[t]]$data.name
    expect_equal(test[[t]], test_t)

  }

})

test_that("type = \"all\" tunes the available tunable tests", {

  # Fixed tests without asymptotic distribution are omitted, with a warning
  set.seed(12)
  expect_warning(
    test_cir <- quiet(unif_test(samp_kf_cir, type = "all", tune = TRUE,
                                K_fold = K_kf,
                                Poisson_rho = grid_kf$Poisson,
                                Softmax_kappa = grid_kf$Softmax)),
    "Omitting the following statistics")
  expect_named(test_cir, avail_cir_tests[avail_cir_tests %in%
                                           names(test_cir)])
  expect_true(all(c("Poisson", "Softmax") %in% names(test_cir)))
  expect_false(is.null(test_cir$Poisson$fold_params))
  expect_false(is.null(test_cir$Softmax$fold_params))
  expect_null(test_cir$Rayleigh$fold_params)

  # Stereo is omitted for p = 3 with p_value = "asymp"
  expect_warning(
    test_sph <- quiet(unif_test(samp_kf_sph, type = "all", tune = TRUE,
                                K_fold = K_kf,
                                Poisson_rho = grid_kf$Poisson,
                                Softmax_kappa = grid_kf$Softmax)),
    "Omitting the following statistics")
  expect_false("Stereo" %in% names(test_sph))
  expect_false(is.null(test_sph$Poisson$fold_params))

})

test_that("Circular data as vector, angles matrix, Cartesian matrix, and
          array give the same K-fold test", {

  folds <- split(seq_len(n_kf), rep(1:K_kf, length.out = n_kf))
  X_cart <- Theta_to_X(samp_kf_cir)[, , 1]
  inputs <- list(samp_kf_cir[, 1], samp_kf_cir, X_cart,
                 array(samp_kf_cir, dim = c(n_kf, 1, 1)),
                 array(X_cart, dim = c(n_kf, 2, 1)))
  tests <- lapply(inputs, function(X) {
    test <- quiet(unif_test(X, type = "Softmax", tune = TRUE, folds = folds,
                            Softmax_kappa = grid_kf$Softmax))
    test$data.name <- NULL
    test
  })
  for (i in 2:5) expect_equal(tests[[i]], tests[[1]], tolerance = 1e-6)

})

test_that("Errors and warnings with tune = TRUE", {

  expect_error(unif_test(samp_kf_sph, type = "Poisson", tune = TRUE,
                         p_value = "crit_val"), "not supported")
  # K is ambiguous (K_fold, K_max, K_CCF09), not silently ignored
  expect_error(unif_test(samp_kf_sph, type = "Poisson", K = 3))
  expect_error(quiet(unif_test(samp_kf_sph, type = "Poisson", tune = TRUE,
                               K_fold = 30)))
  expect_warning(suppressMessages(
    unif_test(samp_kf_sph, type = c("Poisson", "Stereo"), tune = TRUE,
              K_fold = K_kf, Poisson_rho = grid_kf$Poisson)),
    "Omitting the following statistics")

})

test_that("Stereo with p = 3 can be tuned with Monte Carlo calibration", {

  set.seed(13)
  test <- unif_test(samp_kf_sph, type = "Stereo", tune = TRUE, K_fold = K_kf,
                    Stereo_a = grid_kf$Stereo, p_value = "MC", M = 100)
  expect_s3_class(test, "htest")
  expect_true(all(test$fold_params %in% grid_kf$Stereo))
  expect_true(test$p.value >= 0 && test$p.value <= 1)

})

test_that("Default grids are used when the grids are not given", {

  set.seed(14)
  test <- quiet(unif_test(samp_kf_cir, type = c("Poisson", "Softmax"),
                          tune = TRUE, K_fold = K_kf))
  expect_equal(test$Poisson$param$Poisson_rho, tune_default_grids$Poisson)
  expect_equal(test$Softmax$param$Softmax_kappa, tune_default_grids$Softmax)
  expect_true(all(test$Poisson$fold_params %in% tune_default_grids$Poisson))

})

test_that("Grids of length one give the fixed-parameter tests and a message", {

  # Single tunable test
  expect_message(test <- quiet_trunc(unif_test(samp_kf_sph, type = "Poisson",
                                               tune = TRUE, K_fold = K_kf,
                                               Poisson_rho = 0.3)),
                 "Grid of parameters of length one for: Poisson")
  expect_equal(test, quiet(unif_test(samp_kf_sph, type = "Poisson",
                                     Poisson_rho = 0.3)))
  expect_null(test$fold_params)

  # Tuning some tests and fixing others
  set.seed(17)
  folds <- k_fold_split(n = n_kf, K_fold = K_kf)
  expect_message(test <- quiet_trunc(unif_test(
    samp_kf_sph, type = c("Rayleigh", "Poisson", "Softmax"), tune = TRUE,
    folds = folds, Poisson_rho = grid_kf$Poisson, Softmax_kappa = 1)),
    "Grid of parameters of length one for: Softmax")
  expect_named(test, c("Rayleigh", "Poisson", "Softmax"))
  expect_equal(test$Softmax, quiet(unif_test(samp_kf_sph, type = "Softmax",
                                             Softmax_kappa = 1)))
  expect_equal(test$Poisson,
               quiet(unif_test(samp_kf_sph, type = "Poisson", tune = TRUE,
                               folds = folds, Poisson_rho = grid_kf$Poisson)))

  # p_value = "crit_val" is allowed if no test is tuned
  expect_message(test <- quiet_trunc(unif_test(samp_kf_sph, type = "Softmax",
                                               tune = TRUE, Softmax_kappa = 1,
                                               p_value = "crit_val", M = 100)),
                 "Grid of parameters of length one for: Softmax")
  expect_s3_class(test, "htest")

})
