# Shared setup of the K-fold tests of unif_test(tune = TRUE), used in
# test_unif_test.R and test_unif_test_kfold.R. The global random seed is
# restored after simulating the samples, so other test files are unaffected

# Quiet wrapper: asymptotic p-values emit "Series truncated" messages.
# Only messages are silenced
quiet <- function(expr) suppressMessages(expr)

# Silences only the "Series truncated" messages (from the package itself), so
# that expect_message() still catches the other messages of the expression
quiet_trunc <- function(expr) {
  withCallingHandlers(expr, message = function(m) {
    if (startsWith(conditionMessage(m), "Series truncated")) {
      invokeRestart("muffleMessage")
    }
  })
}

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
