## Power under the UAD alternative of the 10-fold tuned tests (Poisson,
## Softmax, and Stereo) and fixed-parameter competitors.
##  Table 1 of Fernández-de-Marcos, A. and García-Portugués, E. (2024).
## A stereographic test of spherical uniformity. arXiv:2405.13531.
##
## Usage (from the package root):
##   Rscript simulations/simulations-stereo.R
## Environment variables:
##  - SIM_P (ambient dimensions, comma-separated, default "3,4")
##  - SIM_M (replicates of the alternative, default 1e4)
##  - SIM_M_NULL (null replicates, default 1e5)
##  - SIM_CORES (default detectCores() - 1)
##  - SIM_RES_DIR (default simulations/res)
## Results are saved in SIM_RES_DIR.

library(sphunif)
library(parallel)

## Simulation setup

env_num <- function(x, default) as.numeric(Sys.getenv(x, default))
seed <- 12345 # Random seed
p_all <- as.numeric(strsplit(Sys.getenv("SIM_P", "3,4"), ",")[[1]])
n <- 100 # Sample size
M <- env_num("SIM_M", 1e4) # Monte Carlo samples
# Null statistics for critical values and K-fold calibration
M_null <- env_num("SIM_M_NULL", 1e5)
cores <- env_num("SIM_CORES", max(1, detectCores() - 1))
res_dir <- Sys.getenv("SIM_RES_DIR", "simulations/res")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

alpha <- 0.05 # Significance level

# Fixed-parameter tests of Table 1
stat_list <- c("Rayleigh", "Bingham", "Stereo")
Stereo_a <- c(-1, 0, 1)

# UAD simulation parameters
theta_list <- c(1, 10, 20, 45, 90, 135, 180)

msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

## K-fold tests

K <- 10 # Number of folds

# Grids of parameters:
grids_all <- sphunif:::tune_default_grids
grids_all$Poisson <- seq_len(49) / 50
grids_all$Stereo <- Stereo_a
tune_params <- sphunif:::tune_params


## Simulation for a dimension p

sim_stereo <- function(p) {

  msg("p = ", p)
  kfold_types <- if (p == 2) c("Poisson", "Softmax") else
    c("Poisson", "Softmax", "Stereo")
  grids <- grids_all[kfold_types]
  grid_args <- setNames(grids, tune_params[kfold_types])

  # Monte Carlo exact-n alpha quantiles of the fixed-parameter tests, cached
  # in res_dir
  crit_file <- file.path(res_dir, sprintf("stereo_crit_q%d_M%d.rds", p - 1,
                                          M_null))
  if (file.exists(crit_file)) {

    msg("Critical values of the fixed-parameter tests: loaded from ",
        crit_file)
    q_H0 <- readRDS(crit_file)

  } else {

    msg("Critical values of the fixed-parameter tests")
    set.seed(seed + p)
    q_H0 <- unif_stat_MC(n = n, p = p, type = stat_list, Stereo_a = Stereo_a,
                         M = M_null, alpha = alpha, cores = cores)$crit_val_MC
    saveRDS(q_H0, crit_file)

  }

  # Monte Carlo exact-n null statistics at n - n / K for the whole grids, as a
  # list named by the sample size of the tests on S \ S_k (all the folds have
  # size n / K). Seeded apart from the critical values, so they do not depend
  # on whether these were loaded
  msg("Null statistics of the K-fold tests")
  set.seed(seed + 100 + p)
  stats_MC <- do.call(unif_stat_MC,
                      c(list(n = n - n / K, type = kfold_types, p = p,
                             M = M_null, return_stats = TRUE,
                             stats_sorted = TRUE, cores = cores),
                        grid_args))$stats_MC
  stats_MC <- setNames(list(stats_MC), n - n / K)

  # Null variances on the folds S_k (Inf for Stereo with p = 3: the parameter
  # is then selected with the unstandardized statistic)
  null_variance <- lapply(kfold_types, function(t) {
    do.call(sphunif:::null_var_Sobolev,
            c(list(n = n / K, p = p, type = t), grid_args[tune_params[[t]]]))
  })
  names(null_variance) <- kfold_types

  stat_names <- colnames(q_H0)
  emp_rej_antipodal <- array(dim = c(length(theta_list), length(stat_names)),
                             dimnames = list(theta_list, stat_names))
  emp_rej_antipodal_cv <- array(dim = c(length(theta_list),
                                        length(kfold_types)),
                                dimnames = list(theta_list, kfold_types))

  for (theta_deg in theta_list) {

    # Progress
    msg("p = ", p, ", theta = ", theta_deg, "º")

    # Cap angle of the UAD about the antipodes
    kappa <- pi - theta_deg * pi / 180

    # Simulation of UAD sample
    set.seed(seed)
    samp <- r_alt(n = n, p = p, M = M, alt = "UAD", kappa = kappa)

    # New random folds for each replicate, drawn after the samples and before
    # the parallelization (so the results do not depend on the number of
    # cores)
    folds_list <- lapply(seq_len(M), function(i) {
      sphunif:::k_fold_split(n = n, K_fold = K)
    })

    # Fixed-parameter statistics computation
    stat <- unif_stat(data = samp, type = stat_list, Stereo_a = Stereo_a)

    # Power
    for (s in stat_names) {

      emp_rej_antipodal[as.character(theta_deg), s] <-
        mean(stat[, s] > q_H0[as.character(alpha), s])

    }

    # K-fold tests computation.
    cv_reject <- mclapply(seq_len(M), function(i) {

      test_args <- c(list(data = samp[, , i, drop = FALSE],
                          type = kfold_types, tune = TRUE, K_fold = K,
                          folds = folds_list[[i]],
                          p_value = "MC", M = M_null, stats_MC = stats_MC,
                          null_variance = null_variance),
                     grid_args)
      cv_test <- do.call(unif_test, test_args)
      if (length(kfold_types) == 1) cv_test <- setNames(list(cv_test),
                                                        kfold_types)
      # Rejection at level alpha from the HMP p-value
      sapply(kfold_types, function(s) cv_test[[s]]$p.value < alpha)

    }, mc.cores = cores)
    if (inherits(cv_reject[[1]], "try-error")) stop(cv_reject[[1]])
    cv_reject <- do.call(rbind, cv_reject)

    # Power
    emp_rej_antipodal_cv[as.character(theta_deg), ] <-
      colMeans(cv_reject[, kfold_types, drop = FALSE])

  }

  # Table 1 layout
  colnames(emp_rej_antipodal_cv) <- paste0(kfold_types, " (", K, "-CV)")
  cbind(emp_rej_antipodal[, c("Rayleigh", "Bingham")],
        emp_rej_antipodal_cv,
        emp_rej_antipodal[, grep("^Stereo", stat_names), drop = FALSE])

}

## Run and show results

res <- lapply(p_all, sim_stereo)
names(res) <- paste0("p = ", p_all)
saveRDS(list(power = res, p = p_all, n = n, M = M, M_null = M_null, K = K,
             grids = grids_all),
        file.path(res_dir, sprintf("stereo_uad_p%s_M%d.rds",
                                   paste(p_all, collapse = "-"), M)))

# Rejection rate in percentage
for (p_name in names(res)) {

  cat("\n", p_name, "\n")
  print(round(100 * res[[p_name]], 2))

}
