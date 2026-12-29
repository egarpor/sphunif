

#' @title Circular and (hyper)spherical uniformity tests
#'
#' @description Implementation of several uniformity tests on the (hyper)sphere
#' \eqn{S^{p-1}:=\{{\bf x}\in R^p:||{\bf x}||=1\}}{
#' S^{p-1}:=\{x\in R^p:||x||=1\}}, \eqn{p\ge 2}, with calibration either in
#' terms of their asymptotic/exact distributions, if available, or Monte Carlo.
#'
#' \code{unif_test} receives a sample of directions
#' \eqn{{\bf X}_1,\ldots,{\bf X}_n\in S^{p-1}}{X_1,\ldots,X_n\in S^{p-1}} in
#' \emph{Cartesian coordinates}, except for the circular case (\eqn{p=2}) in
#' which the sample can be represented in terms of \emph{angles}
#' \eqn{\Theta_1,\ldots,\Theta_n\in [0, 2\pi)}.
#'
#' \code{unif_test} allows to perform several tests within a single call,
#' facilitating thus the exploration of a dataset by applying several tests.
#'
#' @param data sample to perform the test. A matrix of size \code{c(n, p)}
#' containing a sample of size \code{n} of directions (in Cartesian
#' coordinates) on \eqn{S^{p-1}}. Alternatively if \code{p = 2}, a matrix of
#' size \code{c(n, 1)} containing the \code{n} angles on \eqn{[0, 2\pi)} of the
#' circular sample on \eqn{S^{1}}. Other objects accepted are an array of size
#' \code{c(n, p, 1)} with directions (in Cartesian coordinates), or a vector of
#' size \code{n} or an array of size \code{c(n, 1, 1)} with angular data.
#' Must not contain \code{NA}'s.
#' @param type type of test to be applied. A character vector containing any of
#' the following types of tests, depending on the dimension \eqn{p}:
#' \itemize{
#'   \item Circular data: any of the names available at object
#'   \code{\link{avail_cir_tests}}.
#'   \item (Hyper)spherical data: any of the names available at object
#'   \code{\link{avail_sph_tests}}.
#' }
#' If \code{type = "all"} (default), then \code{type} is set as
#' \code{avail_cir_tests} or \code{avail_sph_tests}, depending on the value of
#' \eqn{p}.
#' @param p_value type of \eqn{p}-value computation. Either \code{"MC"} for
#' employing the approximation by Monte Carlo of the exact null distribution,
#' \code{"asymp"} (default) for the use of the asymptotic/exact null
#' distribution (if available), or \code{"crit_val"} for approximation by means
#' of the table of critical values \code{crit_val}. If \code{tune = TRUE} and
#' some test is tuned, only \code{"asymp"} and \code{"MC"} are supported.
#' @param alpha vector with significance levels. Defaults to
#' \code{c(0.10, 0.05, 0.01)}.
#' @param stats_MC Monte Carlo statistics under the null hypothesis, to skip
#' their computation if \code{p_value = "MC"}. Either a data frame of size
#' \code{c(M, length(type))}, with column names containing the character
#' vector \code{type}, that results from extracting \code{$stats_MC} from a
#' call to \code{\link{unif_stat_MC}} with sample size \code{n}, or a list of
#' such data frames named by their sample sizes. If \code{tune = TRUE}, the
#' \eqn{K}-fold tests need the sample sizes
#' \eqn{n-|\mathcal{S}_k|}{n - |S_k|}, with the columns of
#' \code{\link{unif_stat_MC}} for the grids of parameters (e.g.,
#' \code{"Poisson.1"}, \code{"Poisson.2"}, ...), and the fixed-parameter tests
#' need \code{n}. A data frame is then only allowed if all the tests are
#' \eqn{K}-fold tests: it is used for all the sample sizes
#' \eqn{n-|\mathcal{S}_k|}{n - |S_k|}, with a message, or with a warning if
#' they are different. Internally computed if \code{NULL} (default).
#' @inheritParams unif_stat_distr
#' @inheritParams unif_stat_MC
#' @param crit_val table with critical values for the tests, to be used if
#' \code{p_value = "crit_val"}. A data frame, with column names containing the
#' character vector \code{type} and rows corresponding to the significance
#' levels \code{alpha}, that results from extracting \code{$crit_val_MC} from
#' a call to \code{\link{unif_stat_MC}}. Internally computed if
#' \code{NULL} (default). Not supported for the tuned tests if
#' \code{tune = TRUE}.
#' @inheritParams unif_stat
#' @param tune use the \eqn{K}-fold data-driven procedure to select the
#' parameter of the tunable tests (\code{"Poisson"}, \code{"Softmax"}, and
#' \code{"Stereo"})? If \code{TRUE}, the vectors \code{Poisson_rho},
#' \code{Softmax_kappa}, and \code{Stereo_a} are the grids of candidate
#' parameters (the default grids given in the details are used if they are
#' not given), and the remaining tests in \code{type} are performed with fixed
#' parameters. A tunable test with a grid of length one is also performed with
#' that fixed parameter on the whole sample, with a message (also given if no
#' test in \code{type} is tunable). Requires
#' \code{p_value = "asymp"} or \code{p_value = "MC"} if some test is tuned.
#' Defaults to \code{FALSE}. See details.
#' @param K_fold number of folds \eqn{K} of (roughly) equal sizes in which the
#' sample is split if \code{tune = TRUE}. Must satisfy \eqn{2\le K\le n/2}.
#' Defaults to \code{10}.
#' @param folds optional list of length \eqn{K} with the indexes of the
#' observations in each fold, a partition of \code{1:n}. If given,
#' \code{K_fold} is set to \code{length(folds)}. Defaults to \code{NULL}
#' (random folds).
#' @param null_variance optional named list with the null variances of the
#' tunable statistics for their grids of parameters, to avoid their
#' computation (e.g., in simulations). Each element is either a vector, used
#' for all folds, or a matrix whose rows correspond to the fold sizes (in its
#' rownames, which must contain all of them) and whose columns correspond to
#' the grid. The (col)names of the grid, if not \code{NULL}, must be
#' \code{"Poisson.1"}, \code{"Poisson.2"}, ... (or \code{"Poisson"} for a
#' grid of length one), and analogously for the other statistics. Defaults to
#' \code{NULL} (computed internally).
#' @param ... If \code{p_value = "MC"} or \code{p_value = "crit_val"}, optional
#' performance parameters to be passed to \code{\link{unif_stat_MC}}:
#' \code{chunks}, \code{cores}, and \code{seed}. If \code{p_value = "asymp"},
#' additional parameters to \code{\link{unif_stat_distr}}.
#' @return If only a \bold{single test} is performed, a list with class
#' \code{htest} containing the following components:
#' \itemize{
#'   \item \code{statistic}: the value of the test statistic.
#'   \item \code{p.value}: the p-value of the test. If
#'   \code{p_value = "crit_val"}, an \code{NA}.
#'   \item \code{alternative}: a character string describing the alternative
#'   hypothesis.
#'   \item \code{method}: a character string indicating what type of test was
#'   performed.
#'   \item \code{data.name}: a character string giving the name of the data.
#'   \item \code{reject}: the rejection decision for the levels of significance
#'   \code{alpha}.
#'   \item \code{crit_val}: a vector with the critical values for the
#'   significance levels \code{alpha} used with \code{p_value = "MC"} or
#'   \code{p_value = "asymp"}.
#'   \item \code{param}: parameter(s) used in the test (if any).
#' }
#' If \bold{several tests} are performed, a \code{type}-named list with
#' entries for each test given by the above list.
#'
#' If \code{tune = TRUE}, the \code{htest} objects of the tuned tests contain
#' instead of \code{statistic}:
#' \itemize{
#'   \item \code{p.value}: the Harmonic Mean P-value aggregating the \eqn{K}
#'   fold p-values.
#'   \item \code{fold_statistics}: the statistics on each
#'   \eqn{\mathcal{S}\setminus\mathcal{S}_k}{S \ S_k}, a vector of length
#'   \eqn{K}.
#'   \item \code{fold_params}: the parameters selected on each fold
#'   \eqn{\mathcal{S}_k}{S_k}, a vector of length \eqn{K}.
#'   \item \code{fold_p.values}: the p-values of the tests on each
#'   \eqn{\mathcal{S}\setminus\mathcal{S}_k}{S \ S_k}, a vector of length
#'   \eqn{K}.
#'   \item \code{folds}: the folds employed.
#'   \item \code{param}: the grid of parameters.
#' }
#' @details
#' All the tests reject for large values of the test statistic, so the critical
#' values for the significance levels \code{alpha} correspond to the
#' \code{alpha}-upper quantiles of the null distribution of the test statistic.
#'
#' When \code{p_value = "asymp"}, tests that do not have an implemented or
#' known asymptotic are omitted, and a warning is generated.
#'
#' When \code{p_value = "MC"}, it is possible to have a progress bar indicating
#' the Monte Carlo simulation progress if \code{unif_test} is wrapped with
#' \code{\link[progressr:with_progress]{progressr::with_progress}} or if
#' \code{progressr::handlers(global = TRUE)} is invoked (once) by the user.
#' See the examples below. The progress bar is updated with the number of
#' finished chunks.
#'
#' All the statistics are continuous random variables except the
#' Hodges--Ajne statistic (\code{"Hodges_Ajne"}), the Cressie statistic
#' (\code{"Cressie"}), and the number of (different) uncovered spacings
#' (\code{"Num_uncover"}). These three statistics are discrete random variables.
#'
#' The Monte Carlo calibration for the CCF09 test is made conditionally
#' on the choice of \cr\code{CCF09_dirs}. That is, all the Monte
#' Carlo statistics share the same random directions.
#'
#' Except for \code{CCF09_dirs}, \code{K_CCF09}, and \code{CJ12_reg}, all the
#' test-specific parameters are vectorized.
#'
#' If \code{tune = TRUE}, the parameters of the Poisson-kernel, Softmax, and
#' Stereographic tests are selected with the \eqn{K}-fold procedure of
#' Fernández-de-Marcos and García-Portugués (2023):
#' \enumerate{
#'   \item The sample \eqn{\mathcal{S}}{S} is split into \eqn{K} disjoint
#'   subsamples \eqn{\mathcal{S}_1,\ldots,\mathcal{S}_K}{S_1, ..., S_K} of
#'   (roughly) equal sizes (or \code{folds} is used).
#'   \item For each \eqn{k}, the parameter \eqn{\hat\lambda_k} maximizing
#'   \eqn{T_{|\mathcal{S}_k|}(\lambda; \mathcal{S}_k) /
#'   \sqrt{\mathrm{Var}_{H_0}[T_{|\mathcal{S}_k|}(\lambda)]}}{
#'   T(\lambda; S_k) / sqrt(Var_H0[T(\lambda)])} on the grid is selected, and
#'   the test with parameter \eqn{\hat\lambda_k} is performed on
#'   \eqn{\mathcal{S}\setminus\mathcal{S}_k}{S \ S_k}, giving the p-value
#'   \eqn{p_k} (asymptotic, or Monte Carlo for sample size
#'   \eqn{n-|\mathcal{S}_k|}{n - |S_k|}). For the Stereographic test with
#'   \eqn{p = 3}, whose null variance is infinite, the unstandardized
#'   statistic is maximized.
#'   \item The p-values \eqn{p_1,\ldots,p_K} are aggregated with the
#'   asymptotically exact Harmonic Mean P-value of Wilson (2019).
#' }
#' If not given, the grids of parameters are
#' \eqn{\rho \in \{0.02, 0.04, \ldots, 0.98\}}{rho in \{0.02, 0.04, ...,
#' 0.98\}} for the Poisson-kernel test, \eqn{\kappa \in \{0.01, 0.1, 0.2,
#' \ldots, 5, 5.2, 5.4, \ldots, 10, 11, 12, \ldots, 20, 25, 30, \ldots,
#' 50\}}{kappa in \{0.01, 0.1, 0.2, ..., 5, 5.2, 5.4, ..., 10, 11, 12, ..., 20,
#' 25, 30, ..., 50\}} for the Softmax test, and \eqn{a \in \{-1, -0.75,
#' \ldots, 1\}}{a in \{-1, -0.75, ..., 1\}} for the Stereographic test.
#' A grid of length one leaves nothing to select, so that test is performed
#' with its fixed parameter on the whole sample (e.g., \code{type = c("Poisson",
#' "Softmax")}, \code{tune = TRUE}, and \code{Softmax_kappa = 1} tunes
#' \eqn{\rho} and performs the Softmax test with \eqn{\kappa = 1}). The folds
#' are random: use \code{\link{set.seed}} or give \code{folds} for
#' reproducibility.
#'
#' If \code{stats_MC} is not given, the Monte Carlo statistics of
#' the \eqn{K}-fold tests are simulated once for each different sample size
#' \eqn{n-|\mathcal{S}_k|}{n - |S_k|} (at most two), only for the parameters
#' selected in its folds. See \code{stats_MC} to give them for all the sample
#' sizes.
#'
#' Descriptions and references for most of the tests are available
#' in García-Portugués and Verdebout (2018).
#' @references
#' Fernández-de-Marcos, A. and García-Portugués, E. (2023) On new omnibus tests
#' of uniformity on the hypersphere. \emph{Test}, 32(4):1508--1529.
#' \doi{10.1007/s11749-023-00882-x}
#'
#' García-Portugués, E. and Verdebout, T. (2018) An overview of uniformity
#' tests on the hypersphere. \emph{arXiv:1804.00286}.
#' \doi{10.48550/arXiv.1804.00286}
#'
#' Wilson, D. J. (2019) The harmonic mean p-value for combining dependent
#' tests. \emph{Proceedings of the National Academy of Sciences},
#' 116(4):1195--1200. \doi{10.1073/pnas.1814092116}
#' @examples
#' ## Asymptotic distribution
#'
#' # Circular data
#' n <- 10
#' samp_cir <- r_unif_cir(n = n)
#'
#' # Matrix
#' unif_test(data = samp_cir, type = "Ajne", p_value = "asymp")
#'
#' # Vector
#' unif_test(data = samp_cir[, 1], type = "Ajne", p_value = "asymp")
#'
#' # Array
#' unif_test(data = array(samp_cir, dim = c(n, 1, 1)), type = "Ajne",
#'           p_value = "asymp")
#' \donttest{
#' # Several tests
#' unif_test(data = samp_cir, type = avail_cir_tests, p_value = "asymp")
#' }
#' # Spherical data
#' n <- 10
#' samp_sph <- r_unif_sph(n = n, p = 3)
#'
#' # Array
#' unif_test(data = samp_sph, type = "Bingham", p_value = "asymp")
#'
#' # Matrix
#' unif_test(data = samp_sph[, , 1], type = "Bingham", p_value = "asymp")
#' \donttest{
#' # Several tests
#' unif_test(data = samp_sph, type = avail_sph_tests, p_value = "asymp")
#'
#' ## Monte Carlo
#'
#' # Circular data
#' unif_test(data = samp_cir, type = "Ajne", p_value = "MC")
#' unif_test(data = samp_cir, type = avail_cir_tests, p_value = "MC")
#'
#' # Spherical data
#' unif_test(data = samp_sph, type = "Bingham", p_value = "MC")
#' unif_test(data = samp_sph, type = avail_sph_tests, p_value = "MC")
#'
#' # Caching stats_MC
#' stats_MC_cir <- unif_stat_MC(n = nrow(samp_cir), p = 2)$stats_MC
#' stats_MC_sph <- unif_stat_MC(n = nrow(samp_sph), p = 3)$stats_MC
#' unif_test(data = samp_cir, type = avail_cir_tests,
#'           p_value = "MC", stats_MC = stats_MC_cir)
#' unif_test(data = samp_sph, type = avail_sph_tests, p_value = "MC",
#'           stats_MC = stats_MC_sph)
#'
#' ## Critical values
#'
#' # Circular data
#' unif_test(data = samp_cir, type = avail_cir_tests, p_value = "crit_val")
#'
#' # Spherical data
#' unif_test(data = samp_sph, type = avail_sph_tests, p_value = "crit_val")
#'
#' # Caching crit_val
#' crit_val_cir <- unif_stat_MC(n = n, p = 2)$crit_val_MC
#' crit_val_sph <- unif_stat_MC(n = n, p = 3)$crit_val_MC
#' unif_test(data = samp_cir, type = avail_cir_tests,
#'           p_value = "crit_val", crit_val = crit_val_cir)
#' unif_test(data = samp_sph, type = avail_sph_tests, p_value = "crit_val",
#'           crit_val = crit_val_sph)
#'
#' ## Specific arguments
#'
#' # Rothman
#' unif_test(data = samp_cir, type = "Rothman", Rothman_t = 0.5)
#'
#' # CCF09
#' unif_test(data = samp_sph, type = "CCF09", p_value = "MC",
#'           CCF09_dirs = samp_sph[1:2, , 1])
#' unif_test(data = samp_sph, type = "CCF09", p_value = "MC",
#'           CCF09_dirs = samp_sph[3:4, , 1])
#'
#' ## K-fold data-driven tuning of parameters
#'
#' # Tunable tests are tuned, the rest use fixed parameters
#' samp_sph <- r_unif_sph(n = 50, p = 3)
#' unif_test(data = samp_sph, type = c("Rayleigh", "Poisson", "Softmax"),
#'           tune = TRUE, K_fold = 3, Poisson_rho = seq(0.1, 0.9, 0.2),
#'           Softmax_kappa = c(0.5, 1, 5, 10), verbose = FALSE)
#'
#' # Given folds and Monte Carlo calibration
#' folds <- split(sample(50), rep(1:3, length.out = 50))
#' test <- unif_test(data = samp_sph, type = "Softmax", tune = TRUE,
#'                   folds = folds, Softmax_kappa = c(0.5, 1, 5, 10),
#'                   p_value = "MC", M = 1e3)
#' test$fold_params
#' test$fold_p.values
#'
#' ## Using a progress bar when p_value = "MC"
#'
#' # Define a progress bar
#' require(progress)
#' require(progressr)
#' handlers(handler_progress(
#'   format = paste("(:spin) [:bar] :percent Iter: :current/:total Rate:",
#'                  ":tick_rate iter/sec ETA: :eta Elapsed: :elapsedfull"),
#'   clear = FALSE))
#'
#' # Call unif_test() within with_progress()
#' with_progress(
#'   unif_test(data = samp_sph, type = avail_sph_tests, p_value = "MC",
#'             chunks = 10, M = 1e3)
#' )
#'
#' # With several cores
#' with_progress(
#'   unif_test(data = samp_sph, type = avail_sph_tests, p_value = "MC",
#'             cores = 2, chunks = 10, M = 1e3)
#' )
#'
#' # Instead of using with_progress() each time, it is more practical to run
#' # handlers(global = TRUE)
#' # once to activate progress bars in your R session
#' }
#' @export
unif_test <- function(data, type = "all", p_value = "asymp",
                      alpha = c(0.10, 0.05, 0.01), M = 1e4, stats_MC = NULL,
                      crit_val = NULL, data_sorted = FALSE, K_max = 1e4,
                      method = "I", CCF09_dirs = NULL, CJ12_beta = 0,
                      CJ12_reg = 3, cov_a = 2 * pi, Cressie_t = 1 / 3,
                      K_CCF09 = 25, Poisson_rho = 0.5, Pycke_q = 0.5,
                      Rayleigh_m = 1, Riesz_s = 1, Rothman_t = 1 / 3,
                      Sobolev_vk2 = c(0, 0, 1), Softmax_kappa = 1,
                      Stein_K = 10, Stein_cf = FALSE, Stereo_a = 0,
                      tune = FALSE, K_fold = 10, folds = NULL,
                      null_variance = NULL, ...) {

  # Read data's name
  data_name <- deparse(substitute(data))

  # Stop if NA's
  if (anyNA(data)) {

    stop("NAs present in data, please remove them.")

  }

  # If data is a vector, transform it to matrix
  if (is.vector(data)) {

    data <- matrix(data, ncol = 1)

  }

  # If data is an array, transform it to matrix
  d <- dim(data)
  l <- length(d)
  if (l == 3) {

    # As matrix
    data <- matrix(data[, , 1], nrow = d[1], ncol = d[2])

    # First slice only
    if (d[3] != 1) {

      message(paste("data is an array with more than one slice,",
                    "only the first one is employed."))

    }

  } else if (l > 3) {

    stop("data must be a vector, matrix, or a 3-dimensional array.")

  }

  # Sample size and dimension
  n <- nrow(data)
  d <- ncol(data)

  # Circular or spherical data?
  if (d == 1 || d == 2) {

    avail_stats <- avail_cir_tests
    prefix_stat <- "cir_stat_"
    p <- 2

    # As polar coordinates
    if (d == 2) {

      dim(data) <- c(n, d, 1)
      data <- X_to_Theta(X = data)

    }

  } else {

    avail_stats <- avail_sph_tests
    prefix_stat <- "sph_stat_"
    p <- d
    dim(data) <- c(n, d, 1) # As an array

  }

  # Get the type of statistics
  if (is.character(type)) {

    type <- gsub("-", "_", type)
    type <- unique(type)
    if ("all" %in% type) {

      stats_type <- avail_stats

    } else {

      stats_type <- try(match.arg(arg = type, choices = avail_stats,
                                  several.ok = TRUE), silent = TRUE)
      if (inherits(stats_type, "try-error")) {

        stop(paste(strwrap(paste0(
          "Test with type = \"", type, "\" is unsupported. ",
          "Must be one of the following tests: \"",
          paste(avail_stats, collapse = "\", \""), "\"."),
          width = 80, indent = 0, exdent = 2), collapse = "\n"))

      }

    }

  } else if (is.numeric(type)) {

    type <- unique(type)
    if (type > length(avail_stats)) {

      stop("type must be a numeric vector with values between 1 and ",
           length(avail_stats), ".")

    } else {

      stats_type <- avail_stats[type]

    }

  } else {

    stop("type must be a character or a numeric vector.")

  }

  # Omit statistics that do not have asymptotic distribution
  if (p_value == "asymp") {

    # Search for p_*_stat_*
    ind_asymp <- sapply(paste0("p_", prefix_stat, stats_type),
                        exists, where = asNamespace("sphunif"))

    # Exclude Stereo if p <= 3
    if (("Stereo" %in% stats_type) && (p <= 3)) {

      ind_asymp[which(stats_type == "Stereo")] <- FALSE

    }

    # Exclude statistics and throw warning
    if (!all(ind_asymp)) {

      warning(paste0(paste0("Omitting the following statistics with not ",
                            "implemented or known asymptotic distributions ",
                            "for p = ", p, ": "),
                     paste(stats_type[!ind_asymp], collapse = ", "), "."))
      stats_type <- stats_type[ind_asymp]
      if (length(stats_type) == 0) {

        stop("No remaining statistics to use.")

      }

    }

  }

  ## Data-driven tuning of parameters (K-fold)

  ind_tune <- tune & (stats_type %in% names(tune_params))
  if (tune && !any(ind_tune)) {

    message(paste0("tune = TRUE, but none of the tests is tunable (",
                   paste(names(tune_params), collapse = ", "),
                   "). Performing the fixed-parameter tests."))

  }
  if (any(ind_tune)) {

    # Grids of parameters, the default ones if not given
    grids <- list("Poisson" = Poisson_rho, "Softmax" = Softmax_kappa,
                  "Stereo" = Stereo_a)
    ind_missing <- c(missing(Poisson_rho), missing(Softmax_kappa),
                     missing(Stereo_a))
    grids[ind_missing] <- tune_default_grids[names(grids)[ind_missing]]

    # Grids of length one leave nothing to select: fixed-parameter tests on
    # the whole sample, which are more powerful than their K-fold versions
    ind_single <- ind_tune & (lengths(grids[stats_type]) == 1)
    if (any(ind_single)) {

      message(paste0("Grid of parameters of length one for: ",
                     paste(stats_type[ind_single], collapse = ", "),
                     ". Performing the fixed-parameter test(s) on the whole ",
                     "sample, without K-fold tuning."))
      ind_tune <- ind_tune & !ind_single

    }

  }
  if (any(ind_tune)) {

    if (p_value == "crit_val") {

      stop(paste("p_value = \"crit_val\" is not supported with tune = TRUE;",
                 "use \"asymp\" or \"MC\"."))

    }

    # Folds
    if (is.null(folds)) {

      folds <- k_fold_split(n = n, K_fold = K_fold)

    } else {

      check_folds(folds = folds, n = n)

    }

    # A data frame stats_MC is the null distribution at a single sample size:
    # it cannot serve both the K-fold and the fixed-parameter tests (its use
    # for the K-fold tests is checked in unif_test_kfold())
    if (p_value == "MC" && is.data.frame(stats_MC) && any(!ind_tune)) {

      stop(paste0("With tune = TRUE, the K-fold tests (",
                  paste(stats_type[ind_tune], collapse = ", "),
                  ") and the fixed-parameter tests (",
                  paste(stats_type[!ind_tune], collapse = ", "),
                  ") need stats_MC as a list named by the sample sizes: ",
                  paste(sort(unique(n - lengths(folds))), collapse = ", "),
                  " (K-fold tests) and ", n, " (fixed-parameter tests)."))

    }

    # K-fold tests for the tunable statistics
    test_tune <- unif_test_kfold(data = data, p = p,
                                 type = stats_type[ind_tune], folds = folds,
                                 Poisson_rho = grids$Poisson,
                                 Softmax_kappa = grids$Softmax,
                                 Stereo_a = grids$Stereo, p_value = p_value,
                                 alpha = alpha, M = M, stats_MC = stats_MC,
                                 K_max = K_max, null_variance = null_variance,
                                 data_name = data_name, method = method, ...)

    # Fixed-parameter tests for the remaining statistics (the grids of the
    # tuned statistics are not used anymore)
    stats_type_all <- stats_type
    stats_type <- stats_type[!ind_tune]
    Poisson_rho <- Poisson_rho[1]
    Softmax_kappa <- Softmax_kappa[1]
    Stereo_a <- Stereo_a[1]
    if (length(stats_type) == 0) {

      if (length(test_tune) == 1) test_tune <- test_tune[[1]]
      return(test_tune)

    }

  }

  # stats_MC given for several sample sizes: the one with sample size n
  if (p_value == "MC" && is.list(stats_MC) && !is.data.frame(stats_MC)) {

    if (!(as.character(n) %in% names(stats_MC))) {

      stop(paste0("stats_MC misses the sample size of the fixed-parameter ",
                  "tests: ", n, "."))

    }
    stats_MC <- stats_MC[[as.character(n)]]

  }

  # Number of statistics
  n_stats <- length(stats_type)

  ## Statistics

  # Sample random directions for the CCF09 test
  if ("CCF09" %in% stats_type && is.null(CCF09_dirs)) {

    CCF09_dirs <- r_unif_sph(n = 50, p = p, M = 1)[, , 1]

  }

  # Compute statistics
  stat <- unif_stat(data = data, type = stats_type, data_sorted = data_sorted,
                    CCF09_dirs = CCF09_dirs, CJ12_reg = CJ12_reg,
                    cov_a = cov_a, Cressie_t = Cressie_t, K_CCF09 = K_CCF09,
                    Poisson_rho = Poisson_rho, Pycke_q = Pycke_q,
                    Rayleigh_m = Rayleigh_m, Riesz_s = Riesz_s,
                    Rothman_t = Rothman_t, Sobolev_vk2 = Sobolev_vk2,
                    Softmax_kappa = Softmax_kappa, Stein_K = Stein_K,
                    Stein_cf = Stein_cf, Stereo_a = Stereo_a)
  stats_type_vec <- names(stat) # We can have Sobolev.1, Sobolev.2, etc.

  # Update the number of statistics (to count those Sobolev.1, Sobolev.2, etc.)
  n_stats <- length(stats_type_vec)

  ## Calibration

  if (p_value == "crit_val") {

    # Get the critical values
    if (is.null(crit_val)) {

      crit_val <- unif_stat_MC(n = n, type = stats_type, p = p, M = M,
                               r_H1 = NULL, crit_val = NULL, alpha = alpha,
                               return_stats = FALSE, stats_sorted = FALSE,
                               CCF09_dirs = CCF09_dirs, CJ12_reg = CJ12_reg,
                               cov_a = cov_a, Cressie_t = Cressie_t,
                               K_CCF09 = K_CCF09, Poisson_rho = Poisson_rho,
                               Pycke_q = Pycke_q, Rayleigh_m = Rayleigh_m,
                               Riesz_s = Riesz_s, Rothman_t = Rothman_t,
                               Sobolev_vk2 = Sobolev_vk2,
                               Softmax_kappa = Softmax_kappa, Stein_K = Stein_K,
                               Stein_cf = Stein_cf, Stereo_a = Stereo_a,
                               ...)$crit_val_MC

    } else {

      # Check if there is any missing statistic in crit_val
      names_crit_val <- names(crit_val)
      missing_crit_val <- !(stats_type_vec %in% names_crit_val)
      if (any(missing_crit_val)) {

        stop(paste0("Missing statistics in crit_val: \"",
                    paste(stats_type_vec[missing_crit_val],
                          collapse = "\", \""), "\"."))

      }

      # Match columns of crit_val with stats_type_vec
      crit_val <- crit_val[, pmatch(x = stats_type_vec, table = names_crit_val),
                           drop = FALSE]

    }

    # Rejection?
    reject <- rbind(apply(crit_val, 1, function(x) x > stat))

    # p-values
    p_val <- matrix(NA, nrow = 1, ncol = n_stats)

  } else if (p_value == "MC") {

    # Get the stats_MC
    if (is.null(stats_MC)) {

      stats_MC <- unif_stat_MC(n = n, type = stats_type, p = p, M = M,
                               r_H1 = NULL, crit_val = NULL, alpha = alpha,
                               return_stats = TRUE, stats_sorted = TRUE,
                               CCF09_dirs = CCF09_dirs, CJ12_reg = CJ12_reg,
                               cov_a = cov_a, Cressie_t = Cressie_t,
                               K_CCF09 = K_CCF09, Poisson_rho = Poisson_rho,
                               Pycke_q = Pycke_q, Rayleigh_m = Rayleigh_m,
                               Riesz_s = Riesz_s, Rothman_t = Rothman_t,
                               Sobolev_vk2 = Sobolev_vk2,
                               Softmax_kappa = Softmax_kappa, Stein_K = Stein_K,
                               Stein_cf = Stein_cf, Stereo_a = Stereo_a,
                               ...)$stats_MC

    }

    # p-values
    p_val <- 1 - as.data.frame(sapply(stats_type_vec, function(distr) {
      ecdf_bin(data = stats_MC[[distr]], sorted_x = stat[[distr]],
               data_sorted = TRUE, efic = TRUE, divide_n = TRUE)
    }, simplify = FALSE))

    # Critical values
    crit_val <- apply(stats_MC, 2, quantile, probs = 1 - alpha, na.rm = TRUE)
    rownames(crit_val) <- alpha

    # Rejection?
    reject <- rbind(apply(crit_val, 1, function(x) stat >= x))

  } else if (p_value == "asymp") {

    # p-values
    p_val <- 1 - unif_stat_distr(x = stat, type = stats_type, p = p, n = n,
                                 approx = "asymp", stats_MC = NULL, M = M,
                                 K_max = K_max, method = method, thre = 0,
                                 CCF09_dirs = CCF09_dirs, CJ12_reg = CJ12_reg,
                                 CJ12_beta = CJ12_beta, cov_a = cov_a,
                                 Cressie_t = Cressie_t, K_CCF09 = K_CCF09,
                                 Poisson_rho = Poisson_rho, Pycke_q = Pycke_q,
                                 Rayleigh_m = Rayleigh_m, Riesz_s = Riesz_s,
                                 Rothman_t = Rothman_t,
                                 Sobolev_vk2 = Sobolev_vk2,
                                 Softmax_kappa = Softmax_kappa,
                                 Stein_K = Stein_K, Stein_cf = Stein_cf,
                                 Stereo_a = Stereo_a, ...)

    # Critical values
    crit_val <- as.data.frame(matrix(NA, nrow = length(alpha), ncol = n_stats))
    rownames(crit_val) <- alpha

    # Rejection?
    reject <- rbind(sapply(alpha, function(a) p_val < a))
    colnames(reject) <- alpha

  } else {

    stop(paste("Wrong choice for calibration, must be \"MC\", \"asymp\",",
               "or \"crit_val\"."))

  }

  ## Prepare return object

  # Create list of htest objects
  test <- vector(mode = "list", length = n_stats)
  names(test) <- stats_type_vec
  stats_type_rep <- gsub(x = stats_type_vec, pattern = "[.][0-9]+",
                         replacement = "")
  Sobolev_vk2 <- rbind(Sobolev_vk2)
  for (i in seq_along(stats_type_vec)) {

    # Parameter for statistics with vectorized arguments
    par_i <- as.numeric(strsplit(stats_type_vec[i], split = ".",
                                 fixed = TRUE)[[1]][2])

    # Type of test
    if (p == 2) {

      param <- switch(stats_type_rep[i],
         "Ajne" = NA,
         "Bakshaev" = NA,
         "Bingham" = NA,
         "CCF09" = CCF09_dirs,
         "Cressie" = c("Cressie_t" = ifelse(length(Cressie_t) == 1, Cressie_t,
                                            Cressie_t[par_i])),
         "FG01" = NA,
         "Gine_Fn" = NA,
         "Gine_Gn" = NA,
         "Gini" = NA,
         "Gini_squared" = NA,
         "Greenwood" = NA,
         "Hermans_Rasson" = NA,
         "Hodges_Ajne" = NA,
         "Kuiper" = NA,
         "Log_gaps" = NA,
         "Max_uncover" = c("cov_a" = ifelse(length(cov_a) == 1, cov_a,
                                            cov_a[par_i])),
         "Num_uncover" = c("cov_a" = ifelse(length(cov_a) == 1, cov_a,
                                            cov_a[par_i])),
         "PAD" = NA,
         "PCvM" = NA,
         "Poisson" = c("Poisson_rho" = ifelse(length(Poisson_rho) == 1,
                                              Poisson_rho, Poisson_rho[par_i])),
         "PRt" = c("Rothman_t" = ifelse(length(Rothman_t) == 1, Rothman_t,
                                        Rothman_t[par_i])),
         "Pycke" = NA,
         "Pycke_q" = c("Pycke_q" = ifelse(length(Pycke_q) == 1, Pycke_q,
                                          Pycke_q[par_i])),
         "Range" = NA,
         "Rao" = NA,
         "Rayleigh" = c("Rayleigh_m" = ifelse(length(Rayleigh_m) == 1,
                                              Rayleigh_m, Rayleigh_m[par_i])),
         "Riesz" = c("Riesz_s" = ifelse(length(Riesz_s) == 1, Riesz_s,
                                        Riesz_s[par_i])),
         "Rothman" = c("Rothman_t" = ifelse(length(Rothman_t) == 1, Rothman_t,
                                            Rothman_t[par_i])),
         "Sobolev" = c("Sobolev_vk2" = Sobolev_vk2[
           ifelse(nrow(Sobolev_vk2) == 1, 1, par_i), ]),
         "Softmax" = c("Softmax_kappa" = ifelse(length(Softmax_kappa) == 1,
                                                Softmax_kappa,
                                                Softmax_kappa[par_i])),
         "Stein" = c("Stein_K" = Stein_K, "Stein_cf" = Stein_cf),
         "Vacancy" = c("cov_a" = ifelse(length(cov_a) == 1, cov_a,
                                        cov_a[par_i])),
         "Watson" = NA,
         "Watson_1976" = NA
      )

      method <- switch(stats_type_rep[i],
         "Ajne" = "Ajne test of circular uniformity",
         "Bakshaev" = "Bakshaev (2010) test of circular uniformity",
         "Bingham" = "Bingham test of circular uniformity",
         "CCF09" = paste("Cuesta-Albertos et al. (2009) test of circular",
                         "uniformity with k =", nrow(param)),
         "Cressie" = paste("Cressie test of circular uniformity with t =",
                           round(param, 3)),
         "FG01" = paste("Cramer-von Mises 4-point test of Feltz and",
                        "Goldin (2001)"),
         "Gine_Fn" = "Gine's Fn test of circular uniformity",
         "Gine_Gn" = "Gine's Gn test of circular uniformity",
         "Gini" = "Gini mean difference test of circular uniformity",
         "Gini_squared" = paste("Gini squared mean difference test of",
                                "circular uniformity"),
         "Greenwood" = "Greenwood spacings test of circular uniformity",
         "Hermans_Rasson" = "Hermans-Rasson test of circular uniformity",
         "Hodges_Ajne" = "Hodges-Ajne test of circular uniformity",
         "Kuiper" = "Kuiper test of circular uniformity",
         "Log_gaps" = paste("Darling\'s log-gaps spacings test of",
                            "circular uniformity"),
         "Max_uncover" = paste("Maximum uncovered spacing test of",
                               "circular uniformity with a =", round(param, 3)),
         "Num_uncover" = paste("Number of uncovered spacings test of",
                               "circular uniformity with a =", round(param, 3)),
         "PAD" = paste("Projected Anderson-Darling test of",
                       "circular uniformity"),
         "PCvM" = paste("Projected Cramer-von Mises test of",
                        "circular uniformity"),
         "Poisson" = paste("Poisson-kernel test of circular uniformity with",
                           "rho =", round(param, 3)),
         "PRt" = paste("Projected Rothman test of circular uniformity",
                       "with t =", round(param, 3)),
         "Pycke" = "Pycke test of circular uniformity",
         "Pycke_q" = paste("Pycke \"q-test\" of spherical uniformity with q =",
                           round(param, 3)),
         "Range" = "Range test of circular uniformity",
         "Rao" = "Rao\'s spacings test of circular uniformity",
         "Rayleigh" = paste0("Rayleigh test of circular uniformity with m =",
                             round(param, 3)),
         "Riesz" = paste("Warning! This is an experimental test not meant to",
                         "be used with s =", round(param, 3)),
         "Rothman" = paste("Rothman test of circular uniformity with t =",
                           round(param, 3)),
         "Sobolev" = paste("Finite Sobolev test of circular uniformity with",
                           "vk2 =", capture.output(dput(unname(param)))),
         "Softmax" = paste("Softmax test of circular uniformity with kappa =",
                           round(param, 3)),
         "Stein" = paste0("Stein test of circular uniformity (truncated to ",
                          "K = ", param[1], " terms; ",
                          ifelse(param[2], "cf", "mgf"), "-based)"),
         "Vacancy" = paste("Vacancy test of circular uniformity with a =",
                           round(param, 3)),
         "Watson" = "Watson test of circular uniformity",
         "Watson_1976" = "Watson (1976) test of circular uniformity"
      )

      alternative <- switch(stats_type_rep[i],
         "Ajne" = "any non-axial alternative to circular uniformity",
         "Bakshaev" = "any alternative to circular uniformity",
         "Bingham" = "scatter matrix different from constant",
         "Cressie" = paste("any alternative to circular uniformity",
                           "if t is irrational (conjectured)"),
         "CCF09" = "any alternative to circular uniformity",
         "FG01" = "any alternative to circular uniformity",
         "Gine_Fn" = "any alternative to circular uniformity",
         "Gine_Gn" = "any axial alternative to circular uniformity",
         "Gini" = "any alternative to circular uniformity",
         "Gini_squared" = "any alternative to circular uniformity",
         "Greenwood" = "any alternative to circular uniformity",
         "Hermans_Rasson" = "any alternative to circular uniformity",
         "Hodges_Ajne" = "any non-axial alternative to circular uniformity",
         "Kuiper" = "any alternative to circular uniformity",
         "Log_gaps" = "any alternative to circular uniformity",
         "Max_uncover" = "any alternative to circular uniformity",
         "Num_uncover" = paste("any alternative to circular uniformity",
                               "if a \u2264 2\u03c0"),
         "PAD" = "any alternative to circular uniformity",
         "PCvM" = "any alternative to circular uniformity",
         "Poisson" = "any alternative to circular uniformity for rho > 0",
         "PRt" = paste("any alternative to circular uniformity",
                       "if t is irrational"),
         "Pycke" = "any alternative to circular uniformity",
         "Pycke_q" = "any alternative to circular uniformity",
         "Range" = "any alternative to circular uniformity",
         "Rao" = "any alternative to circular uniformity",
         "Rayleigh" = "mean direction different from zero",
         "Rothman" = paste("any alternative to circular uniformity",
                           "if t is irrational"),
         "Riesz" = "unclear, experimental test",
         "Sobolev" = paste("alternatives in the Fourier subspace",
                           "with vk2 \u2260 0"),
         "Softmax" = "any alternative to circular uniformity for kappa > 0",
         "Stein" = "any alternative to circular uniformity",
         "Vacancy" = "any alternative to circular uniformity",
         "Watson" = "any alternative to circular uniformity",
         "Watson_1976" = "unclear consistency"
      )

    } else {

      param <- switch(stats_type_rep[i],
         "Ajne" = NA,
         "Bakshaev" = NA,
         "Bingham" = NA,
         "CJ12" = NA,
         "CCF09" = CCF09_dirs,
         "Gine_Fn" = NA,
         "Gine_Gn" = NA,
         "PAD" = NA,
         "PCvM" = NA,
         "Poisson" = c("Poisson_rho" = ifelse(length(Poisson_rho) == 1,
                                              Poisson_rho, Poisson_rho[par_i])),
         "PRt" = c("Rothman_t" = ifelse(length(Rothman_t) == 1, Rothman_t,
                                        Rothman_t[par_i])),
         "Pycke" = NA,
         "Rayleigh" = NA,
         "Rayleigh_HD" = NA,
         "Riesz" = c("Riesz_s" = ifelse(length(Riesz_s) == 1, Riesz_s,
                                        Riesz_s[par_i])),
         "Sobolev" = c("Sobolev_vk2" = Sobolev_vk2[
           ifelse(nrow(Sobolev_vk2) == 1, 1, par_i), ]),
         "Softmax" = c("Softmax_kappa" = ifelse(length(Softmax_kappa) == 1,
                                                Softmax_kappa,
                                                Softmax_kappa[par_i])),
         "Stein" = c("Stein_K" = Stein_K, "Stein_cf" = Stein_cf),
         "Stereo" = c("Stereo_a" = ifelse(length(Stereo_a) == 1,
                                           Stereo_a, Stereo_a[par_i]))
      )

      method <- switch(stats_type_rep[i],
         "Ajne" = "Ajne test of spherical uniformity",
         "Bakshaev" = "Bakshaev (2010) test of spherical uniformity",
         "Bingham" = "Bingham test of spherical uniformity",
         "CJ12" = "Cai and Jiang (2012) test of spherical uniformity",
         "CCF09" = paste("Cuesta-Albertos et al. (2009) test of spherical",
                         "uniformity with k =", nrow(param)),
         "Gine_Fn" = "Gine's Fn test of spherical uniformity",
         "Gine_Gn" = "Gine's Gn test of spherical uniformity",
         "PAD" = paste("Projected Anderson-Darling test of",
                        "spherical uniformity"),
         "PCvM" = paste("Projected Cramer-von Mises test of",
                        "spherical uniformity"),
         "Poisson" = paste("Poisson-kernel test of spherical uniformity with",
                           "rho =", round(param, 3)),
         "PRt" = paste("Projected Rothman test of spherical uniformity",
                       "with t =", round(param, 3)),
         "Pycke" = "Pycke test of spherical uniformity",
         "Rayleigh" = "Rayleigh test of spherical uniformity",
         "Rayleigh_HD" = paste("HD-standardized Rayleigh test of",
                               "spherical uniformity"),
         "Riesz" = paste("Warning! This is an experimental test not meant to",
                         "be used with s =", round(param, 3)),
         "Sobolev" = paste("Finite Sobolev test of spherical uniformity with",
                           "vk2 =", capture.output(dput(unname(param)))),
         "Softmax" = paste("Softmax test of spherical uniformity with kappa =",
                           round(param, 3)),
         "Stein" = paste0("Stein test of spherical uniformity (truncated to ",
                          "K = ", param[1], " terms; ",
                          ifelse(param[2], "cf", "mgf"), "-based)"),
         "Stereo" = paste("Stereographic projection test of spherical",
                           "uniformity with a =", round(param, 3))
      )

      alternative <- switch(stats_type_rep[i],
         "Ajne" = "any non-axial alternative to spherical uniformity",
         "Bakshaev" = "any alternative to spherical uniformity",
         "Bingham" = "scatter matrix different from constant",
         "CJ12" = "unclear consistency",
         "CCF09" = "any alternative to spherical uniformity",
         "Gine_Fn" = "any alternative to spherical uniformity",
         "Gine_Gn" = "any axial alternative to spherical uniformity",
         "PAD" = "any alternative to spherical uniformity",
         "PCvM" = "any alternative to spherical uniformity",
         "Poisson" = "any alternative to spherical uniformity for rho > 0",
         "PRt" = paste("any alternative to spherical uniformity",
                       "if t is irrational"),
         "Pycke" = "any alternative to spherical uniformity",
         "Rayleigh" = "mean direction different from zero",
         "Rayleigh_HD" = "mean direction different from zero",
         "Riesz" = "unclear, experimental test",
         "Sobolev" = paste("alternatives in the spherical harmonics subspace",
                           "with vk2 \u2260 0"),
         "Softmax" = "any alternative to spherical uniformity for kappa > 0",
         "Stein" = "any alternative to spherical uniformity",
         "Stereo" = "any alternative to spherical uniformity for |a| < 1"
      )

    }

    # htest object
    test[[i]] <- list(statistic = c("statistic" = stat[1, i]),
                      p.value = p_val[1, i], alternative = alternative,
                      method = method, data.name = data_name,
                      reject = reject[i, ], crit_val = crit_val[, i],
                      param = param)
    class(test[[i]]) <- "htest"

  }

  # Add the K-fold tests, ordered as in type
  if (any(ind_tune)) {

    test <- c(test, test_tune)
    test <- test[order(match(gsub(x = names(test), pattern = "[.][0-9]+$",
                                  replacement = ""), stats_type_all))]
    n_stats <- length(test)

  }

  # If there is only one test, return htest directly
  if (n_stats == 1) {

    test <- test[[1]]

  }
  return(test)

}


#' @title Available circular and (hyper)spherical uniformity tests
#'
#' @description List of the tests implemented in the \code{\link{sphunif}}
#' package.
#'
#' @return A character vector whose elements are valid inputs for the
#' \code{type} argument in \code{\link{unif_test}}, \code{\link{unif_stat}},
#' \code{\link{unif_stat_distr}}, and \code{\link{unif_stat_MC}}.
#' \code{avail_cir_tests} provides the available circular tests and
#' \code{avail_sph_tests} the (hyper)spherical tests.
#' @examples
#' # Circular tests
#' avail_cir_tests
#'
#' # Spherical tests
#' avail_sph_tests
#' @name avail_tests


#' @rdname avail_tests
#' @export
avail_cir_tests <- c("Ajne",
                     "Bakshaev",
                     "Bingham",
                     "Cressie",
                     "CCF09",
                     # "CJ12",
                     "FG01",
                     "Gine_Fn",
                     "Gine_Gn",
                     "Gini",
                     "Gini_squared",
                     "Greenwood",
                     "Hermans_Rasson",
                     "Hodges_Ajne",
                     "Kuiper",
                     "Log_gaps",
                     "Max_uncover",
                     "Num_uncover",
                     "PAD",
                     "PCvM",
                     "Poisson",
                     "PRt",
                     "Pycke",
                     "Pycke_q",
                     "Range",
                     "Rao",
                     "Rayleigh",
                     "Riesz",
                     "Rothman",
                     "Sobolev",
                     "Softmax",
                     "Stein",
                     "Vacancy",
                     "Watson",
                     "Watson_1976")


#' @rdname avail_tests
#' @export
avail_sph_tests <- c("Ajne",
                     "Bakshaev",
                     "Bingham",
                     "CCF09",
                     "CJ12",
                     "Gine_Fn",
                     "Gine_Gn",
                     "PAD",
                     "PCvM",
                     "Poisson",
                     "PRt",
                     "Pycke",
                     "Sobolev",
                     "Softmax",
                     "Stein",
                     "Stereo",
                     "Rayleigh",
                     "Rayleigh_HD",
                     "Riesz")
