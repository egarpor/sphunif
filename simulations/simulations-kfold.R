
## Replication of the simulations of the K-fold data-driven tests in
## Fernández-de-Marcos, A. and García-Portugués, E. (2023). On new omnibus
## tests of uniformity on the hypersphere. Test, 32(4):1508--1529.
## arXiv:2304.04519.
##   - Table 4: sizes of the K-fold tests T_{n,1}^{(K)} (Softmax, kappa) and
##     T_{n,2}^{(K)} (Poisson, rho), K in {2, 4, 10, 20}, q in {1, 2, 3, 5}.
##   - Figure 1: power of the K-fold tests for K in {2, 4, 10, 20} under the
##     alternatives (a)--(f), q in {1, 2} (inferred from the figure).
##   - Figure 2: power of the 10-fold tests against Rayleigh, Bingham, PAD,
##     and Gine's Fn under the alternatives (a)--(f), q in {1, 2, 3, 5}.
##
## The K-fold tests are computed with unif_test(tune = TRUE). Their fold
## p-values are calibrated in three ways, sharing the same folds and selected
## parameters:
## - "MC": exact-n Monte Carlo, with the null statistics for the whole grids
##   simulated once for each (q, K) at the sample size n - n / K (all the folds
##   have equal size since K divides n = 100).
## - "gamma": the gamma-match of Section 6.2, fitting a gamma
##   distribution with mean psi(0) - b_0(psi) and variance Var_H0[T_{n-n/K}] to
##   the V-statistic T_{n-n/K} + psi(0) - b_0(psi).
## - "asymp" (Table 4 only): asymptotic distribution with Imhof's method
##   truncated at K_tr = 1e4, as computed by unif_stat_distr() in
##   unif_test(p_value = "asymp"). The asymptotic distribution does not depend
##   on n, so it is tabulated once for each (q, statistic, parameter) and the
##   p-values are interpolated (linearly in log scale).
##
## Usage (from the package root, with the development version of sphunif):
##   Rscript simulations/simulations-kfold.R [sizes] [power]
## where "sizes" runs Table 4 and "power" runs Figures 1-2 (both by default).
## Environment variables:
##  - SIM_CORES (default detectCores() - 1)
##  - SIM_M_ALT (replicates of the alternatives, default 1e3)
##  - SIM_M_NULL (null reps for MC calibration of K-fold tests, default 1e4)
##  - SIM_M_CRIT (null reps for critical values of competing tests, default 1e5)
##  - SIM_RES_DIR (default simulations/res).
## Results are saved in simulations/res/.

library(sphunif)
library(parallel)

## Settings

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) args <- c("sizes", "power")
if (!all(args %in% c("sizes", "power"))) {
  stop("Unknown argument(s): ", paste(setdiff(args, c("sizes", "power")),
                                      collapse = ", "),
       ". Use \"sizes\" (Table 4) and/or \"power\" (Figures 1-2).")
}
env_num <- function(x, default) as.numeric(Sys.getenv(x, default))
cores <- env_num("SIM_CORES", max(1, detectCores() - 1))
M_alt <- env_num("SIM_M_ALT", 1e3)
M_null <- env_num("SIM_M_NULL", 1e4)
M_crit <- env_num("SIM_M_CRIT", 1e5)
n <- 100
alpha <- 0.05
K_tr <- 1e4 # Truncation of the asymptotic series (asymptotic calibration)
res_dir <- Sys.getenv("SIM_RES_DIR", "simulations/res")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
RNGkind("L'Ecuyer-CMRG")
set.seed(42)

# Grids of parameters (Section 4):
# Softmax: those of unif_test(tune = TRUE),
# Poisson: goes up to rho = 0.98
grids <- sphunif:::tune_default_grids
grids$Poisson <- seq_len(49) / 50
tune_params <- sphunif:::tune_params

# Number of folds and dimensions q (p = q + 1)
K_all <- c(2, 4, 10, 20)
q_all <- c(1, 2, 3, 5)

msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

# Null variances of the statistic t for the parameters lambda
null_var <- function(n, p, t, lambda) {
  var_args <- list(n = n, p = p, type = t)
  var_args[[tune_params[[t]]]] <- lambda
  do.call(sphunif:::null_var_Sobolev, var_args)
}

## Null tables for the K-fold tests

# Null statistics (whole grids, exact-n), null variances on the folds (for the
# parameter selection), and gamma-match parameters on the complementary
# samples, for each (q, K). Cached in res_dir
null_tables <- function(q, K, types = c("Poisson", "Softmax")) {

  p <- q + 1
  file <- file.path(res_dir, sprintf("kfold_null_q%d_K%d_%s_M%d.rds", q, K,
                                     paste(types, collapse = "-"), M_null))
  if (file.exists(file)) return(readRDS(file))
  msg("Null tables for q = ", q, ", K = ", K, " (", paste(types,
                                                          collapse = ", "), ")")
  n_k <- n / K
  n_notk <- n - n_k

  # Null statistics
  stat_args <- list(n = n_notk, type = types, p = p, M = M_null,
                    return_stats = TRUE, stats_sorted = TRUE, cores = cores)
  for (t in types) stat_args[[tune_params[[t]]]] <- grids[[t]]
  stats_MC <- do.call(unif_stat_MC, stat_args)$stats_MC

  # Null variances on the folds S_k
  null_variance <- lapply(types, function(t) {
    null_var(n = n_k, p = p, t = t, lambda = grids[[t]])
  })
  names(null_variance) <- types

  # Gamma-match: T + psi(0) - b_0 ~ Gamma(shape = c^2 / v, scale = v / c),
  # with c = psi(0) - b_0 and v = Var_H0[T_{n - n / K}]
  gamma_par <- lapply(types, function(t) {
    lambda <- grids[[t]]
    b0 <- switch(t,
                 "Poisson" = (1 - lambda)^p / (1 - lambda^2),
                 "Softmax" = sapply(lambda, sphunif:::b0_Softmax, p = p))
    c0 <- 1 - b0 # psi(0) = 1 for both kernels as normalized in sphunif
    v <- null_var(n = n_notk, p = p, t = t, lambda = lambda)
    list(shift = c0, shape = c0^2 / v, scale = v / c0)
  })
  names(gamma_par) <- types

  tab <- list(stats_MC = stats_MC, null_variance = null_variance,
              gamma_par = gamma_par, n_notk = n_notk, p = p, K = K,
              types = types)
  saveRDS(tab, file)
  return(tab)

}

# K-fold tests of a sample X (n x p matrix) for a given null table. Returns a
# matrix of HMP p-values with rows the types and columns the calibrations.
# asymp: the asymptotic tables of the dimension (asymp_tables()[[q]]), or NULL
kfold_pvalues <- function(X, tab, asymp = NULL) {

  types <- tab$types
  # stats_MC as a list named by the sample size n - n / K of the tests on
  # S \ S_k (all the folds have size n / K)
  stats_MC <- list(tab$stats_MC)
  names(stats_MC) <- tab$n_notk
  test_args <- list(data = X, type = types, tune = TRUE, K_fold = tab$K,
                    p_value = "MC", M = M_null, stats_MC = stats_MC,
                    null_variance = tab$null_variance)
  for (t in types) test_args[[tune_params[[t]]]] <- grids[[t]]
  test <- do.call(unif_test, test_args)
  if (length(types) == 1) {
    test <- list(test)
    names(test) <- types
  }

  calib <- c("MC", "gamma", if (!is.null(asymp)) "asymp")
  pv <- matrix(NA, nrow = length(types), ncol = length(calib),
               dimnames = list(types, calib))
  for (t in types) {

    # Exact-n MC: the K-fold test itself
    pv[t, "MC"] <- test[[t]]$p.value

    # Gamma-match fold p-values
    idx <- match(test[[t]]$fold_params, grids[[t]])
    g <- tab$gamma_par[[t]]
    p_k <- pgamma(test[[t]]$fold_statistics + g$shift[idx],
                  shape = g$shape[idx], scale = g$scale[idx],
                  lower.tail = FALSE)
    pv[t, "gamma"] <- sphunif:::p_val_hmp(p_k)

    # Asymptotic fold p-values, interpolated from the tables
    if (!is.null(asymp)) {
      p_k <- vapply(seq_along(idx), function(k) {
        asymp_pvalue(x = test[[t]]$fold_statistics[k],
                     tbl = asymp[[t]][[idx[k]]])
      }, numeric(1))
      pv[t, "asymp"] <- sphunif:::p_val_hmp(p_k)
    }

  }
  return(pv)

}

# Tables of the asymptotic upper-tail probabilities of the K-fold statistics
# (series truncated at K_tr), for each q, statistic, and parameter of the
# grid.
# The points are quantiles of the exact-n null statistics of all the K (pooled),
# plus an extension of the upper tail
asymp_tables <- function(qs, tabs) {

  file <- file.path(res_dir, sprintf("kfold_asymp_tables_Ktr%d_M%d.rds", K_tr,
                                     M_null))
  if (file.exists(file)) return(readRDS(file))
  jobs <- expand.grid(q = qs, type = c("Poisson", "Softmax"),
                      stringsAsFactors = FALSE)
  jobs <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
    cbind(jobs[i, ], idx = seq_along(grids[[jobs$type[i]]]))
  }))
  msg("Asymptotic tables: ", nrow(jobs), " tables")
  t0 <- Sys.time()
  out <- mclapply(seq_len(nrow(jobs)), function(i) {
    j <- jobs[i, ]
    col <- paste0(j$type, ".", j$idx)
    st <- unlist(lapply(tabs[grep(paste0("^", j$q, " "), names(tabs))],
                        function(tab) tab$stats_MC[[col]]))
    x <- quantile(st, probs = c(0, 0.001, 0.005, seq(0.01, 0.99, l = 99),
                                0.995, 0.999, 1), names = FALSE)
    x <- sort(unique(c(x, max(st) + (max(st) - median(st)) *
                         c(0.25, 0.5, 1, 2))))
    distr_args <- list(x = x, type = j$type, p = j$q + 1, n = n,
                       approx = "asymp", K_max = K_tr, method = "I",
                       thre = 0, verbose = FALSE)
    distr_args[[tune_params[[j$type]]]] <- grids[[j$type]][j$idx]
    F <- suppressWarnings(suppressMessages(do.call(unif_stat_distr,
                                                   distr_args)))
    list(x = x, p = pmin(pmax(1 - F[[1]], 0), 1))
  }, mc.cores = cores, mc.preschedule = FALSE)
  tbl <- list()
  for (i in seq_len(nrow(jobs))) {
    j <- jobs[i, ]
    tbl[[as.character(j$q)]][[j$type]][[j$idx]] <- out[[i]]
  }
  msg("Asymptotic tables done in ", format(Sys.time() - t0))
  saveRDS(tbl, file)
  return(tbl)

}

# Interpolated asymptotic p-value (linear in log scale; constant outside the
# range of the table)
asymp_pvalue <- function(x, tbl) {
  exp(approx(x = tbl$x, y = log(pmax(tbl$p, 1e-300)), xout = x, rule = 2,
             ties = mean)$y)
}

# Parallel loop over tasks with reproducible streams and checkpointing
run_tasks <- function(tasks, fun, file) {

  if (file.exists(file)) {
    msg("Loading ", file)
    return(readRDS(file))
  }
  seeds <- vector("list", length(tasks))
  s <- .Random.seed
  for (i in seq_along(tasks)) {
    seeds[[i]] <- s
    s <- nextRNGStream(s)
  }
  # Each task is saved on completion, so that an interrupted run resumes with
  # the same per-task streams
  task_dir <- sub("\\.rds$", "_tasks", file)
  dir.create(task_dir, showWarnings = FALSE)
  task_file <- function(i) file.path(task_dir, sprintf("task_%04d.rds", i))
  todo <- which(!file.exists(task_file(seq_along(tasks))))
  if (length(todo) < length(tasks)) {
    msg("Resuming: ", length(tasks) - length(todo), " tasks already done")
  }
  t0 <- Sys.time()
  out <- mclapply(todo, function(i) {
    assign(".Random.seed", seeds[[i]], envir = .GlobalEnv)
    tryCatch({
      res <- fun(tasks[[i]])
      saveRDS(res, task_file(i))
      NULL
    }, error = function(e) {
      structure(conditionMessage(e), class = "task_error")
    })
  }, mc.cores = cores, mc.preschedule = FALSE)
  err <- vapply(out, inherits, logical(1), what = "task_error")
  if (any(err)) {
    stop("Failed tasks: ", paste(todo[err], collapse = ", "), ". First: ",
         out[[which(err)[1]]])
  }
  out <- do.call(rbind, lapply(seq_along(tasks), function(i) {
    readRDS(task_file(i))
  }))
  msg("Done in ", format(Sys.time() - t0), "; saving ", file)
  saveRDS(out, file)
  unlink(task_dir, recursive = TRUE)
  return(out)

}

#-------------------------------------------------------------------------------
## Table 4: sizes
#-------------------------------------------------------------------------------

if ("sizes" %in% args) {

  tabs <- list()
  for (q in q_all) for (K in K_all) {
    tabs[[paste(q, K)]] <- null_tables(q = q, K = K)
  }
  asymp_tab <- asymp_tables(qs = q_all, tabs = tabs)

  # Tasks: chunks of replicates for each q (same uniform samples for all K)
  chunk <- 25
  tasks <- expand.grid(q = q_all, chunk = seq_len(ceiling(M_alt / chunk)))
  tasks <- split(tasks, seq_len(nrow(tasks)))
  msg("Table 4: ", length(tasks), " tasks")
  table4 <- run_tasks(tasks, function(task) {
    p <- task$q + 1
    X <- r_unif_sph(n = n, p = p, M = chunk)
    do.call(rbind, lapply(seq_len(chunk), function(m) {
      do.call(rbind, lapply(K_all, function(K) {
        pv <- kfold_pvalues(X[, , m], tabs[[paste(task$q, K)]],
                            asymp = asymp_tab[[as.character(task$q)]])
        data.frame(q = task$q, K = K, test = rep(rownames(pv), ncol(pv)),
                   calib = rep(colnames(pv), each = nrow(pv)),
                   p_value = c(pv))
      }))
    }))
  }, file = file.path(res_dir, sprintf("kfold_table4_M%d.rds", M_alt)))

  size <- aggregate(p_value ~ q + K + test + calib, data = table4,
                    FUN = function(x) mean(x < alpha))
  names(size)[names(size) == "p_value"] <- "size"
  saveRDS(size, file.path(res_dir, "kfold_table4_size.rds"))
  print(xtabs(size ~ K + q + test + calib, data = size))

}

#-------------------------------------------------------------------------------
## Figures 1 and 2: power
#-------------------------------------------------------------------------------

if ("power" %in% args) {

  # Alternatives (a)--(f) with their kappa_dev grids. nu = 0.25 for the
  # small circle, as in Section 6.1
  alts <- data.frame(label = c("a", "b", "c", "d", "e", "f"),
                     alt = c("vMF", "C", "W", "SC", "MvMF", "MC"),
                     kappa_max = c(3, 3, 3, 3, 15, 15))
  kappa_grid <- function(alt) {
    if (alts$kappa_max[alts$alt == alt] == 3) seq_len(30) / 10 else
      seq_len(30) / 2
  }

  # K-fold tests: K in {2, 4, 10, 20} for q in {1, 2} (Figure 1) and K = 10
  # for q in {3, 5} (Figure 2)
  K_fig <- function(q) if (q %in% 1:2) K_all else 10
  tabs <- list()
  for (q in q_all) for (K in K_fig(q)) {
    tabs[[paste(q, K)]] <- null_tables(q = q, K = K)
  }

  # Critical values of the competing tests (exact-n, M_crit replicates)
  comp <- c("Rayleigh", "Bingham", "PAD", "Gine_Fn")
  crit <- lapply(q_all, function(q) {
    file <- file.path(res_dir, sprintf("kfold_crit_comp_q%d_M%d.rds", q,
                                       M_crit))
    if (file.exists(file)) return(readRDS(file))
    msg("Critical values of the competitors for q = ", q)
    cv <- unif_stat_MC(n = n, type = comp, p = q + 1, M = M_crit,
                       alpha = alpha, return_stats = FALSE,
                       cores = cores)$crit_val_MC
    saveRDS(cv, file)
    cv
  })
  names(crit) <- q_all

  # Tasks: one for each (alternative, q, kappa_dev)
  tasks <- do.call(rbind, lapply(alts$alt, function(a) {
    expand.grid(alt = a, q = q_all, kappa = kappa_grid(a),
                stringsAsFactors = FALSE)
  }))
  tasks <- split(tasks, seq_len(nrow(tasks)))
  msg("Figures 1-2: ", length(tasks), " tasks of ", M_alt, " replicates")
  power <- run_tasks(tasks, function(task) {

    p <- task$q + 1
    X <- r_alt(n = n, p = p, M = M_alt, alt = task$alt, kappa = task$kappa,
               nu = 0.25)

    # Competing tests
    stat <- unif_stat(data = X, type = comp)
    rej_comp <- colMeans(sweep(as.matrix(stat), 2,
                               unlist(crit[[as.character(task$q)]][1, comp]),
                               ">"))
    out_comp <- data.frame(test = comp, K = NA, calib = "MC_crit",
                           power = unname(rej_comp))

    # K-fold tests
    pv <- lapply(seq_len(M_alt), function(m) {
      lapply(K_fig(task$q), function(K) {
        kfold_pvalues(X[, , m], tabs[[paste(task$q, K)]])
      })
    })
    out_kfold <- do.call(rbind, lapply(seq_along(K_fig(task$q)), function(j) {
      rej <- Reduce(`+`, lapply(pv, function(x) x[[j]] < alpha)) / M_alt
      data.frame(test = rep(rownames(rej), ncol(rej)), K = K_fig(task$q)[j],
                 calib = rep(colnames(rej), each = nrow(rej)),
                 power = c(rej))
    }))
    cbind(alt = task$alt, q = task$q, kappa = task$kappa,
          rbind(out_kfold, out_comp))

  }, file = file.path(res_dir, sprintf("kfold_figs_power_M%d.rds", M_alt)))

  # Figures with the layout of the paper
  cols <- c("2" = "red", "4" = "green3", "10" = "blue", "20" = "magenta")
  for (calib in c("gamma", "MC")) {

    pdf(file.path(res_dir, sprintf("kfold_fig1_%s.pdf", calib)), width = 10,
        height = 14)
    par(mfrow = c(6, 4), mar = c(4, 4, 2, 1))
    for (a in alts$alt) for (test in c("Softmax", "Poisson")) for (q in 1:2) {
      d <- power[power$alt == a & power$q == q & power$test == test &
                   power$calib == calib & !is.na(power$K), ]
      plot(NA, xlim = range(kappa_grid(a)), ylim = c(0, 1),
           xlab = expression(kappa[dev]), ylab = "Rejection rate",
           main = sprintf("(%s) %s, %s, q = %d", alts$label[alts$alt == a], a,
                          ifelse(test == "Softmax", "kappa", "rho"), q))
      abline(h = c(alpha, 1), lty = 2)
      for (K in K_all) {
        dK <- d[d$K == K, ]
        lines(dK$kappa, dK$power, col = cols[as.character(K)], lty = 2)
      }
      legend("bottomright", legend = paste("K =", K_all), col = cols,
             lty = 2, cex = 0.6)
    }
    dev.off()

    pdf(file.path(res_dir, sprintf("kfold_fig2_%s.pdf", calib)), width = 10,
        height = 14)
    par(mfrow = c(6, 4), mar = c(4, 4, 2, 1))
    cols2 <- c("Softmax" = "deepskyblue", "Poisson" = "purple",
               "Rayleigh" = "orange", "Bingham" = "gold", "PAD" = "green4",
               "Gine_Fn" = "red")
    for (a in alts$alt) for (q in q_all) {
      d <- power[power$alt == a & power$q == q &
                   ((power$K %in% 10 & power$calib == calib) |
                      power$calib == "MC_crit"), ]
      plot(NA, xlim = range(kappa_grid(a)), ylim = c(0, 1),
           xlab = expression(kappa[dev]), ylab = "Rejection rate",
           main = sprintf("(%s) %s, q = %d", alts$label[alts$alt == a], a, q))
      abline(h = c(alpha, 1), lty = 2)
      for (test in names(cols2)) {
        dt <- d[d$test == test, ]
        lines(dt$kappa, dt$power, col = cols2[test], lty = 2)
      }
      legend("bottomright", legend = names(cols2), col = cols2, lty = 2,
             cex = 0.6)
    }
    dev.off()

  }

}
