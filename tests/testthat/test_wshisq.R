
set.seed(14323)
K <- rpois(n = 1, lambda = 9) + 1
x <- seq(0, 3, l = 10)
weights <- abs(rnorm(n = K))
weights0 <- c(K:2, 0)
weights1 <- c(K:2, 1e-15)
dfs <- rpois(n = K, lambda = 4) + 1
ncps <- runif(n = K, min = 0, max = 2)^2
M <- 1e4

test_that("r_wschisq vs. r_wschisq_Cpp and definition", {

  samp1 <- r_wschisq(n = M, weights = weights, dfs = dfs, ncps = ncps)
  samp2 <- r_wschisq_Cpp(n = M, weights = weights, dfs = dfs, ncps = ncps)
  expect_gt(ks.test(samp1, samp2)$p.value, 0.10)
  samp3 <- colSums(weights * t(sapply(1:K, function(i) {
    lambda <- sqrt(ncps[i] / dfs[i])
    rowSums(matrix((rnorm(n = M * dfs[i]) + lambda)^2,
                   nrow = M, ncol = dfs[i]))
  })))
  expect_gt(ks.test(samp1, samp3)$p.value, 0.10)

})

test_that("Wrong method", {

  expect_error(d_wschisq(x = 1, weights = weights, dfs = dfs, method = "A"))
  expect_error(p_wschisq(x = 1, weights = weights, dfs = dfs, method = "A"))
  expect_error(q_wschisq(u = 0.5, weights = weights, dfs = dfs, method = "A"))

})

test_that("Single chi square", {

  expect_equal(d_wschisq(x = 1, weights = 2, dfs = 3, ncps = 1),
               drop(d_chisq(x = 1 / 2, df = 3, ncp = 1) / 2))
  expect_equal(p_wschisq(x = 1, weights = 2, dfs = 3, ncps = 1),
               drop(p_chisq(x = 1 / 2, df = 3, ncp = 1)))
  expect_equal(q_wschisq(u = 0.5, weights = 2, dfs = 3, ncps = 1),
               drop(2 * qchisq(p = 0.5, df = 3, ncp = 1)))

})

test_that("Zero weights method", {

  expect_equal(p_wschisq(x = 2:1, weights = weights0, dfs = dfs, ncps = ncps,
                         method = "HBE"),
               p_wschisq(x = 2:1, weights = weights1, dfs = dfs, ncps = ncps,
                         method = "HBE"),
               tolerance = 1e-6)
  expect_equal(q_wschisq(u = 0.5, weights = weights0, dfs = dfs, ncps = ncps,
                         method = "HBE"),
               q_wschisq(u = 0.5, weights = weights1, dfs = dfs, ncps = ncps,
                         method = "HBE"),
               tolerance = 1e-6)
  expect_equal(d_wschisq(x = 2:1, weights = weights0, dfs = dfs, ncps = ncps,
                         method = "HBE"),
               d_wschisq(x = 2:1, weights = weights1, dfs = dfs, ncps = ncps,
                         method = "HBE"))
  expect_equal({set.seed(1); r_wschisq(n = 5, weights = c(5, 0),
                                       dfs = 2:1, ncps = 2:1)},
               {set.seed(1); r_wschisq(n = 5, weights = c(5, 1e-10),
                                       dfs = 2:1, ncps = 2:1)})

})

test_that("p_wschisq methods", {

  expect_lt(max(abs(p_wschisq(x = x, weights = weights, dfs = dfs,
                              ncps = ncps, method = "HBE") -
                      p_wschisq(x = x, weights = weights, dfs = dfs,
                                ncps = ncps, method = "MC")
  )), 1e-5)
  expect_lt(max(abs(p_wschisq(x = x, weights = weights, dfs = dfs,
                              ncps = ncps, method = "MC") -
                      p_wschisq(x = x, weights = weights, dfs = dfs,
                                ncps = ncps, method = "MC", MC_sample =
                                  r_wschisq(n = 1e4, weights = weights,
                                            dfs = dfs, ncps = ncps))
  )), 1e-5)
  expect_lt(max(abs(p_wschisq(x = x, weights = weights, dfs = dfs,
                              ncps = ncps, method = "HBE") -
                      p_wschisq(x = x, weights = weights, dfs = dfs,
                                ncps = ncps, method = "SW")
  )), 1e-5)

})

test_that("Imhof's method falls back to HBE where its numerical integration
          fails", {

  # Poisson weights on S^20 (rho = 0.5): huge degrees of freedom, for which
  # CompQuadForm::imhof() returns upper tail probabilities of ~0.5 for any x
  w <- weights_dfs_Sobolev(p = 21, K_max = 1e4, thre = 0, type = "Poisson",
                           Poisson_rho = 0.5, verbose = FALSE)
  pos <- w$weights > 0
  w_21 <- w$weights[pos]
  d_21 <- w$dfs[pos]
  mu <- sum(w_21 * d_21)
  sigma <- sqrt(2 * sum(w_21^2 * d_21))
  x_21 <- mu + c(-1, 0, 1, 2, 3) * sigma
  expect_warning(prob <- p_wschisq(x = x_21, weights = w_21, dfs = d_21),
                 class = "imhof_fallback")
  prob_HBE <- p_wschisq(x = x_21, weights = w_21, dfs = d_21, method = "HBE")
  # Replaced by HBE except at the mean, where the stuck value 0.5 is kept
  # because it is close to the median (HBE gives 0.5004)
  expect_equal(prob[-2], prob_HBE[-2])
  expect_equal(prob[2], 0.5)
  expect_equal(prob[2], prob_HBE[2], tolerance = 1e-3)

  # The HBE approximation is accurate here (exact distribution by simulation)
  set.seed(42)
  samp <- r_wschisq(n = 1e5, weights = w_21, dfs = d_21)
  expect_equal(prob, ecdf(samp)(x_21), tolerance = 0.01)

  # d_wschisq() and q_wschisq() return the HBE approximation, with a single
  # warning
  expect_warning(dens <- d_wschisq(x = x_21, weights = w_21, dfs = d_21),
                 class = "imhof_fallback")
  expect_equal(dens, d_wschisq(x = x_21, weights = w_21, dfs = d_21,
                               method = "HBE"))
  expect_warning(q <- q_wschisq(u = c(0.5, 0.95), weights = w_21, dfs = d_21),
                 class = "imhof_fallback")
  expect_equal(q, q_wschisq(u = c(0.5, 0.95), weights = w_21, dfs = d_21,
                            method = "HBE"))

  # Asymptotic p-values of unif_test() equal those of method = "HBE"
  set.seed(1)
  X <- r_alt(n = 200, p = 21, alt = "vMF", kappa = 3)[, , 1]
  expect_warning(test_I <- suppressMessages(
    unif_test(X, type = "Poisson", p_value = "asymp")),
    class = "imhof_fallback")
  test_HBE <- suppressMessages(unif_test(X, type = "Poisson",
                                         p_value = "asymp", method = "HBE"))
  expect_equal(test_I$p.value, test_HBE$p.value)
  expect_false(isTRUE(all.equal(test_I$p.value, 0.5, tolerance = 1e-3)))

})

test_that("Imhof's method falls back to HBE where it fails only for some x", {

  # Softmax weights on S^20 (kappa = 25): CompQuadForm::imhof() returns ~0.5
  # within one standard deviation of the mean, but works at two
  w <- weights_dfs_Sobolev(p = 21, K_max = 1e4, thre = 0, type = "Softmax",
                           Softmax_kappa = 25, verbose = FALSE)
  pos <- w$weights > 0
  w_21 <- w$weights[pos]
  d_21 <- w$dfs[pos]
  mu <- sum(w_21 * d_21)
  sigma <- sqrt(2 * sum(w_21^2 * d_21))
  z <- c(-2, -1, -0.5, 0, 0.5, 1, 2)
  x_21 <- mu + z * sigma
  upper <- sapply(x_21, function(q) {
    suppressWarnings(CompQuadForm::imhof(q, lambda = w_21, h = d_21)$Qq)
  })
  stuck <- abs(upper - 0.5) < 1e-4
  expect_true(all(stuck[abs(z) <= 1]))
  expect_false(any(stuck[abs(z) == 2]))
  expect_warning(prob <- p_wschisq(x = x_21, weights = w_21, dfs = d_21),
                 class = "imhof_fallback")

  # All values are accurate (exact distribution by simulation), including the
  # kept 0.5 at the mean
  set.seed(42)
  samp <- r_wschisq(n = 1e5, weights = w_21, dfs = d_21)
  expect_lt(max(abs(prob - ecdf(samp)(x_21))), 0.01)

})

test_that("Imhof's method is kept where it works", {

  w <- weights_dfs_Sobolev(p = 3, K_max = 1e4, thre = 0, type = "Poisson",
                           Poisson_rho = 0.5, verbose = FALSE)
  pos <- w$weights > 0
  x_3 <- seq(0.5, 3.5, by = 0.25)
  expect_no_warning(prob <- p_wschisq(x = x_3, weights = w$weights[pos],
                                      dfs = w$dfs[pos]))
  prob_imhof <- 1 - sapply(x_3, function(q) {
    CompQuadForm::imhof(q, lambda = w$weights[pos], h = w$dfs[pos],
                        epsabs = 1e-6, epsrel = 1e-6, limit = 1e4)$Qq
  })
  expect_equal(prob, pmin(pmax(prob_imhof, 0), 1))
  expect_no_warning(d_wschisq(x = x_3, weights = w$weights[pos],
                              dfs = w$dfs[pos]))

})
