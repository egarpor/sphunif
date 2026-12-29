# Shared setup of the K-fold tests of unif_test(tune = TRUE), used in
# test_unif_test.R and test_unif_test_kfold.R. The global random seed is
# restored after simulating the samples, so other test files are unaffected

# Quiet wrapper: asymptotic p-values of the fixed tests emit truncation
# messages and Bessel precision warnings
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
quiet_warn <- function(expr) suppressWarnings(expr)
quiet_msg <- function(expr) suppressMessages(expr)

# Samples
old_seed <- if (exists(".Random.seed", envir = globalenv()))
  get(".Random.seed", envir = globalenv()) else NULL
set.seed(1234567)
n_kf <- 43 # Not divisible by K_kf, to have folds of different sizes
K_kf <- 4
samp_kf_cir <- r_unif_cir(n = n_kf)
samp_kf_sph <- r_unif_sph(n = n_kf, p = 3)
samp_kf_hyp <- r_unif_sph(n = n_kf, p = 4)
if (is.null(old_seed)) {
  rm(".Random.seed", envir = globalenv())
} else {
  assign(".Random.seed", old_seed, envir = globalenv())
}
rm(old_seed)

# Grids of parameters
grid_kf <- list("Poisson" = c(0.2, 0.5, 0.8), "Softmax" = c(0.5, 2, 5),
                "Stereo" = c(-0.5, 0, 0.5))
