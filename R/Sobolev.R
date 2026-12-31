

#' @title Asymptotic distributions of Sobolev statistics of spherical uniformity
#'
#' @description Approximated density, distribution, and quantile functions for
#' the asymptotic null distributions of Sobolev statistics of uniformity
#' on \eqn{S^{p-1}:=\{{\bf x}\in R^p:||{\bf x}||=1\}}{S^{p-1}:=
#' \{x\in R^p:||x||=1\}}. These asymptotic distributions are infinite
#' weighted sums of (central) chi squared random variables:
#' \deqn{\sum_{k = 1}^\infty v_k^2 \chi^2_{d_{p, k}},}
#' where
#' \deqn{d_{p, k} := {{p + k - 3}\choose{p - 2}} + {{p + k - 2}\choose{p - 2}}}
#' is the dimension of the space of eigenfunctions of the Laplacian on
#' \eqn{S^{p-1}}, \eqn{p\ge 2}, associated to the \eqn{k}-th
#' eigenvalue, \eqn{k\ge 1}.
#'
#' @inheritParams r_unif
#' @param k sequence of integer indexes.
#' @param method method for approximating the density, distribution, or
#' quantile function of the weighted sum of chi squared random variables. Must
#' be \code{"I"} (Imhof), \code{"SW"} (Satterthwaite--Welch), \code{"HBE"}
#' (Hall--Buckley--Eagleson), or \code{"MC"} (Monte Carlo; only for distribution
#' or quantile functions). Defaults to \code{"I"}.
#' @param K_max integer giving the truncation of the series that compute the
#' asymptotic p-value of a Sobolev test. Defaults to \code{1e3}.
#' @param thre error threshold for the tail probability given by the
#' the first terms of the truncated series of a Sobolev test. Defaults to
#' \code{1e-3}.
#' @param type name of the Sobolev statistic, using the naming from
#' \code{\link{avail_cir_tests}} and \code{\link{avail_sph_tests}}.
#' @param log compute the logarithm of \eqn{d_{p,k}}? Defaults to
#' \code{FALSE}.
#' @param verbose output information about the truncation? Defaults to
#' \code{TRUE}.
#' @inheritParams unif_stat
#' @inheritParams wschisq
#' @inheritParams Gegenbauer
#' @inheritParams Pn
#' @param force_positive set negative weights to zero? Defaults to \code{TRUE}.
#' @param ... further parameters passed to \code{*_\link{wschisq}}.
#' @return
#' \itemize{
#'   \item \code{d_p_k}: a vector of size \code{length(k)} with the
#'   evaluation of \eqn{d_{p,k}}.
#'   \item \code{weights_dfs_Sobolev}: a list with entries \code{weights} and
#'   \code{dfs}, automatically truncated according to \code{K_max} and
#'   \code{thre} (see details).
#'   \item \code{d_Sobolev}: density function evaluated at \code{x}, a vector.
#'   \item \code{p_Sobolev}: distribution function evaluated at \code{x},
#'   a vector.
#'   \item \code{q_Sobolev}: quantile function evaluated at \code{u}, a vector.
#' }
#' @details
#' The truncation of \eqn{\sum_{k = 1}^\infty v_k^2 \chi^2_{d_{p, k}}} is
#' done to the first \code{K_max} terms and then up to the index such that
#' the first terms explain the tail probability at the \code{x_tail} with
#' an absolute error smaller than \code{thre} (see details in
#' \code{\link{cutoff_wschisq}}). This automatic truncation takes place when
#' calling \code{*_Sobolev}. Setting \code{thre = 0} truncates to \code{K_max}
#' terms exactly. If the series only contains odd or even non-zero terms, then
#' only \code{K_max / 2} addends are \emph{effectively} taken into account
#' in the first truncation.
#' @examples
#' # Circular-specific statistics
#' curve(p_Sobolev(x = x, p = 2, type = "Watson", method = "HBE"),
#'       n = 2e2, ylab = "Distribution", main = "Watson")
#' curve(p_Sobolev(x = x, p = 2, type = "Rothman", method = "HBE"),
#'       n = 2e2, ylab = "Distribution", main = "Rothman")
#' curve(p_Sobolev(x = x, p = 2, type = "Pycke_q", method = "HBE"), to = 10,
#'       n = 2e2, ylab = "Distribution", main = "Pycke_q")
#' curve(p_Sobolev(x = x, p = 2, type = "Hermans_Rasson", method = "HBE"),
#'       to = 10, n = 2e2, ylab = "Distribution", main = "Hermans_Rasson")
#'
#' # Statistics for arbitrary dimensions
#' test_statistic <- function(type, to = 1, pmax = 5, M = 1e3, ...) {
#'
#'   col <- viridisLite::viridis(pmax - 1)
#'   curve(p_Sobolev(x = x, p = 2, type = type, method = "MC", M = M,
#'                   ...), to = to, n = 2e2, col = col[pmax - 1],
#'                   ylab = "Distribution", main = type, ylim = c(0, 1))
#'   for (p in 3:pmax) {
#'     curve(p_Sobolev(x = x, p = p, type = type, method = "MC", M = M,
#'                     ...), add = TRUE, n = 2e2, col = col[pmax - p + 1])
#'   }
#'   legend("bottomright", legend = paste("p =", 2:pmax), col = rev(col),
#'          lwd = 2)
#'
#' }
#'
#' # Ajne
#' test_statistic(type = "Ajne")
#' \donttest{
#' # Gine_Gn
#' test_statistic(type = "Gine_Gn", to = 1.5)
#'
#' # Gine_Fn
#' test_statistic(type = "Gine_Fn", to = 2)
#'
#' # Bakshaev
#' test_statistic(type = "Bakshaev", to = 3)
#'
#' # Riesz
#' test_statistic(type = "Riesz", Riesz_s = 0.5, to = 3)
#'
#' # PCvM
#' test_statistic(type = "PCvM", to = 0.6)
#'
#' # PAD
#' test_statistic(type = "PAD", to = 3)
#'
#' # PRt
#' test_statistic(type = "PRt", Rothman_t = 0.5)
#'
#' # Quantiles
#' p <- c(2, 3, 4, 11)
#' t(sapply(p, function(p) q_Sobolev(u = c(0.10, 0.05, 0.01), p = p,
#'                                   type = "PCvM")))
#' t(sapply(p, function(p) q_Sobolev(u = c(0.10, 0.05, 0.01), p = p,
#'                                   type = "PAD")))
#' t(sapply(p, function(p) q_Sobolev(u = c(0.10, 0.05, 0.01), p = p,
#'                                   type = "PRt")))
#'
#' # Series truncation for thre = 1e-5
#' sapply(p, function(p) length(weights_dfs_Sobolev(p = p, type = "PCvM")$dfs))
#' sapply(p, function(p) length(weights_dfs_Sobolev(p = p, type = "PRt")$dfs))
#' sapply(p, function(p) length(weights_dfs_Sobolev(p = p, type = "PAD")$dfs))
#' }
#' @name Sobolev


#' @rdname Sobolev
#' @export
d_p_k <- function(p, k, log = FALSE) {

  # log(nu_{p, k})
  p <- p - 2
  log_dfs <- lchoose(n = p + k - 1, k = p) + log(2 + p / k)
  log_dfs[k == 0] <- 0

  # nu_{p, k}
  if (!log) {

    log_dfs <- round(exp(log_dfs))

  }
  return(log_dfs)

}


# Sobolev statistics with weights available in weights_dfs_Sobolev():
# circular-specific statistics (p = 2) and statistics for arbitrary dimension
# p. Used by weights_dfs_Sobolev() and null_var_Sobolev()
type_Sobolev_2 <- c("Watson", "Rothman", "Hermans_Rasson", "Pycke_q")
type_Sobolev_p <- c("Ajne", "Gine_Gn", "Gine_Fn", "Bakshaev", "Riesz",
                    "PCvM", "PAD", "PRt", "Poisson", "Softmax", "Stein",
                    "Stereo", "Sobolev")


#' @rdname Sobolev
#' @export
weights_dfs_Sobolev <- function(p, K_max = 1e3, thre = 1e-3, type,
                                Poisson_rho = 0.5, Pycke_q = 0.5,
                                Riesz_s = 1, Rothman_t = 1 / 3,
                                Sobolev_vk2 = c(0, 0, 1), Softmax_kappa = 1,
                                Stein_cf = FALSE, Stereo_a = 0,
                                log = FALSE, verbose = TRUE,
                                Gauss = TRUE, N = 320, tol = 1e-6,
                                force_positive = TRUE, x_tail = NULL) {

  # alpha
  alpha <- 0.5 * p - 1

  # Sobolev weights and dfs (Sobolev statistics in type_Sobolev_2 and
  # type_Sobolev_p)
  if (p == 2 && type %in% type_Sobolev_2) {

    if (type == "Watson") {

      # Sequence of indexes
      k <- 1:K_max

      # log(v_k^2)
      log_vk2 <- -2 * log(k * pi) - log(4)

      # log(d_{2, k})
      log_dk <- d_p_k(p = 2, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Rothman") {

      # Sequence of indexes
      k <- 1:K_max

      # log(v_k^2)
      log_vk2 <- log((sin(k * pi * Rothman_t) / (pi * k))^2)

      # log(d_{2, k})
      log_dk <- d_p_k(p = 2, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Hermans_Rasson") {

      # Halve K_max since we compute the odd/even coefficients separately
      K_max <- K_max %/% 2

      # Sequence of indexes
      k <- 1:K_max

      # log(v_{2 * k - 1}^2)
      log_v2km12 <- log(2 / pi) - log((2 * k - 1)^2)

      # log(v_{2 * k}^2)
      beta2 <- (pi^2 / 36) / (0.5 - 4 / pi^2)
      log_v2k2 <- log(2 * beta2 / pi) - log((2 * k)^2 - 1)

      # log(d_{p, 2 * k - 1})
      log_d2km1 <- d_p_k(p = 2, k = 2 * k - 1, log = TRUE)

      # log(d_{p, 2 * k})
      log_dk <- d_p_k(p = 2, k = 2 * k, log = TRUE)

      # Log weights and dfs
      log_weights <- c(rbind(log_v2km12, log_v2k2))
      log_dfs <- c(rbind(log_d2km1, log_dk))

    } else if (type == "Pycke_q") {

      # Sequence of indexes
      k <- 1:K_max

      # log(v_k^2)
      log_vk2 <- (k - 1) * log(Pycke_q)

      # log(d_{2, k})
      log_dk <- d_p_k(p = 2, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    }

  } else if (type %in% type_Sobolev_p) {

    if (type == "Ajne") {

      # Halve K_max since the even coefficients are zero
      K_max <- K_max %/% 2

      # Sequence of indexes
      k <- 1:K_max

      # log(v_{2 * k - 1}^2)
      log_v2km12 <- (p - 2) * log(2) + lgamma(alpha + 1) + lgamma(k + alpha) +
        lgamma(2 * k - 1) - (log(pi) + lgamma(k) + lgamma(2 * k + p - 2))
      log_v2km12 <- 2 * log_v2km12

      # Add the zero coefficients for the even terms
      log_v2km12 <- c(rbind(log_v2km12, -Inf))

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = 1:(2 * K_max), log = TRUE)

      # Log weights and dfs
      log_weights <- log_v2km12
      log_dfs <- log_dk

    } else if (type == "Gine_Gn") {

      # Halve K_max since the odd coefficients are zero
      K_max <- K_max %/% 2

      # Sequence of indexes
      k <- 1:K_max

      # log(v_{2 * k}^2)
      log_v2k2 <- log((p - 1) * (2 * k - 1) / (8 * pi * (2 * k + p - 1))) +
        2 * (lgamma(alpha + 0.5) + lgamma(k - 0.5) - lgamma(k + alpha + 0.5))

      # Add the zero coefficients for the odd terms
      log_v2k2 <- c(rbind(-Inf, log_v2k2))

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = 1:(2 * K_max), log = TRUE)

      # Log weights and dfs
      log_weights <- log_v2k2
      log_dfs <- log_dk

    } else if (type == "Gine_Fn") {

      # Halve K_max since we sum 4 * Ajne and Gine_Gn
      K_max <- K_max %/% 2

      # Sequence of indexes
      k <- 1:K_max

      # log(v_{2 * k - 1}^2)
      log_v2km12 <- (p - 2) * log(2) + lgamma(alpha + 1) + lgamma(k + alpha) +
        lgamma(2 * k - 1) - (log(pi) + lgamma(k) + lgamma(2 * k + p - 2))
      log_v2km12 <- 2 * log_v2km12

      # log(v_{2 * k}^2)
      log_v2k2 <- log((p - 1) * (2 * k - 1) / (8 * pi * (2 * k + p - 1))) +
        2 * (lgamma(alpha + 0.5) + lgamma(k - 0.5) - lgamma(k + alpha + 0.5))

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = 1:(2 * K_max), log = TRUE)

      # Log weights and dfs
      log_weights <- c(rbind(log(4) + log_v2km12, log_v2k2))
      log_dfs <- log_dk

    } else if (type == "Bakshaev") {

      # Sequence of indexes
      k <- 1:K_max

      # log(b_k)
      log_vk2 <- switch((p > 2) + 1, log(8) - log(pi) - log(4 * k^2 - 1),
                        (p - 3) * log(2) + log(2 * k + p - 2) +
                          lgamma(k - 1 / 2) + lgamma(alpha) +
                          lgamma(p / 2) - log(pi) - lgamma(k + p - 1 / 2))

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Riesz") {

      # Sequence of indexes
      k <- 1:K_max

      if (Riesz_s == 0) {

        if (p == 2) {

          log_vk2 <- -log(k)

        } else if (p == 3) {

          log_vk2 <- log(1 + 2 * k) - log(2 * k) - log(k + 1)

        } else {

          log_vk2 <- log(2 * k + p - 2) + lgamma(k) + lgamma(p - 2) -
            log(2) - lgamma(k + p - 1)

        }

      } else if (Riesz_s == 2) {

        if (p == 2) {

          log_vk2 <- ifelse(k == 1, log(2), -Inf)

        } else {

          log_vk2 <- ifelse(k == 1, log(2) - log(p - 2), -Inf)

        }

      } else {

        # tau_{s, k, p}
        if (p == 2) {

          tau <- 2^(Riesz_s + 1) / (1 + (k == 0))

        } else {

          tau <- 2^(p + Riesz_s - 3) * (p + 2 * k - 2) * gamma((p - 2) / 2)

        }

        # log(b_k)
        log_vk2 <- log(tau / sqrt(pi)) + lgamma((p - 1 + Riesz_s) / 2) +
          lgamma(-Riesz_s / 2 + k) - lgamma(p - 1 + Riesz_s / 2 + k) -
          lgamma(-Riesz_s / 2)

      }

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "PCvM") {

      # Sequence of indexes
      k <- 1:K_max

      # log(b_k)
      log_vk2 <- log(Gegen_coefs_Pn(k = k, p = p, type = "PCvM",
                                    Gauss = Gauss, N = N, tol = tol))

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "PAD") {

      # Sequence of indexes
      k <- 1:K_max

      # log(b_k)
      log_vk2 <- log(Gegen_coefs_Pn(k = k, p = p, type = "PAD",
                                    Gauss = Gauss, N = N, tol = tol))

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "PRt") {

      # Sequence of indexes
      k <- 1:K_max

      # log(b_k)
      log_vk2 <- log(Gegen_coefs_Pn(k = k, p = p, type = "PRt",
                                    Rothman_t = Rothman_t, Gauss = Gauss,
                                    N = N, tol = tol))

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Poisson") {

      # Sequence of indexes
      k <- 1:K_max

      # log(b_k)
      if (p == 2) {

        log_vk2 <- log(2 - (k == 0)) + k * log(Poisson_rho)

      } else {

        log_vk2 <- log(2 * k + p - 2) - log(p - 2) + k * log(Poisson_rho)

      }
      log_vk2 <- log_vk2 + (p - 1) * log(1 - Poisson_rho) - log(1 + Poisson_rho)

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Softmax") {

      # Sequence of indexes
      k <- 1:K_max

      # log(b_k). For large orders, besselI() underflows to zero (the weights
      # are then negligible) and warns "bessel_i(x,nu=...): precision lost"
      # for each order. Only these warnings are muffled, identified by their
      # untranslated prefix; others (e.g., out of range) are kept
      bessel_k <- withCallingHandlers(
        besselI(x = Softmax_kappa, nu = k + (p > 2) * alpha,
                expon.scaled = TRUE),
        warning = function(w) {
          if (grepl("^bessel_i\\([^)]*,nu=", conditionMessage(w))) {
            invokeRestart("muffleWarning")
          }
        })
      if (p == 2) {

        log_vk2 <- log(2 - (k == 0)) + log(bessel_k)

      } else {

        log_vk2 <- alpha * log(2 / Softmax_kappa) + lgamma(alpha) +
          log(k + alpha) + log(bessel_k)

      }

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Stein") {

      # Sequence of indexes
      k <- 1:K_max

      # Log(IJ)
      log_IJ <- switch(Stein_cf + 1,
                       log(besselI(x = 1, nu = (p - 2) / 2 + k)),
                       log(besselJ(x = 1, nu = (p - 2) / 2 + k)))

      # log(b_k)
      if (p == 2) {

        log_vk2 <- log(2) + 4 * log(k) + 2 * log_IJ

      } else {

        log_vk2 <- (p - 3) * log(2) + log((p - 2) * (k + (p - 2) / 2)) +
          2 * (lgamma((p - 2) / 2) + log(k * (k + p - 2)) + log_IJ)

      }

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = k, log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Stereo") {

      # Halve K_max since we compute the odd/even coefficients separately
      K_max <- K_max %/% 2

      # Sequence of indexes
      k <- 1:K_max

      # log(v_{2 * k - 1}^2)
      log_v2km12 <- log(2 * k - 1) + log(4 * (k - 1) + p) - log(2 * k + p - 3) +
        log(1 - Stereo_a)
      log_alpha_2km1 <- 2 * (lgamma(k - 0.5) + lgamma(alpha) -
                               lgamma(k + alpha - 0.5)) - log(2 * pi)

      # log(v_{2 * k}^2)
      log_v2k2 <- log(4 * k + p - 2) + log(1 + Stereo_a)
      log_alpha_2k <- 2 * (lgamma(k + 0.5) + lgamma(alpha) -
                             lgamma(k + 0.5 * (p - 1))) - log(2 * pi)

      # log(b_k)
      log_vk2 <- c(rbind(log_alpha_2km1 + log_v2km12, log_alpha_2k + log_v2k2))

      # Switch from bk to vk2
      log_vk2 <- bk_to_vk2(bk = log_vk2, p = p, log = TRUE)

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = 1:(2 * K_max), log = TRUE)

      # Log weights and dfs
      log_weights <- log_vk2
      log_dfs <- log_dk

    } else if (type == "Sobolev") {

      # log(d_{p, k})
      log_dk <- d_p_k(p = p, k = seq_along(Sobolev_vk2), log = TRUE)

      # Log weights and dfs
      log_weights <- log(Sobolev_vk2)
      log_dfs <- log_dk

    }

  } else {

    stop(paste0(type, " is not a valid Sobolev test name for p = ", p,
                " (", ifelse(p == 2,
                             paste(c(type_Sobolev_2, type_Sobolev_p),
                                   collapse = ", "),
                             paste(type_Sobolev_p, collapse = ", ")), ")."))

  }

  # Set NaNs (coming from negative weights) to 0?
  if (force_positive) {

    log_weights[is.nan(log_weights)] <- -Inf

  }

  # Automatic truncation based on the tail probability mean of the sum of
  # weighted chi squared
  K_max <- length(log_weights)
  cutoff <- cutoff_wschisq(thre = thre, weights = log_weights,
                           dfs = log_dfs, log = TRUE, x_tail = x_tail)$prob[1]

  # Truncate displaying optional information
  log_weights <- log_weights[1:cutoff]
  log_dfs <- log_dfs[1:cutoff]
  if (verbose) {

    message("Series truncated from ", K_max, " to ", cutoff,
            " terms (difference <= ", thre, " with the HBE tail probability;",
            " last weight = ", sprintf("%.3e", exp(log_weights[cutoff])), ").")

  }

  # Return weights and dfs?
  if (!log) {

    log_weights <- exp(log_weights)
    log_dfs <- exp(log_dfs)

  }

  return(list("weights" = log_weights, "dfs" = log_dfs))

}


#' @rdname Sobolev
#' @export
d_Sobolev <- function(x, p, type, method = c("I", "SW", "HBE")[1], K_max = 1e3,
                      thre = 1e-3, Rothman_t = 1 / 3, Pycke_q = 0.5,
                      Riesz_s = 1, Poisson_rho = 0.5, Softmax_kappa = 1,
                      Stereo_a = 0, Sobolev_vk2 = c(0, 0, 1), ncps = 0,
                      verbose = TRUE, N = 320, x_tail = NULL, ...) {

  weights_dfs <- weights_dfs_Sobolev(p = p, K_max = K_max, thre = thre,
                                     type = type, Rothman_t = Rothman_t,
                                     Pycke_q = Pycke_q, Riesz_s = Riesz_s,
                                     Poisson_rho = Poisson_rho,
                                     Softmax_kappa = Softmax_kappa,
                                     Stereo_a = Stereo_a,
                                     Sobolev_vk2 = Sobolev_vk2,
                                     verbose = verbose, Gauss = TRUE, N = N,
                                     x_tail = x_tail)
  d_wschisq(x = x, weights = weights_dfs$weights, dfs = weights_dfs$dfs,
            ncps = ncps, method = method, ...)

}


# Shift psi_tilde(0) = sum_{k = 1}^K v_k^2 d_{p, k} from the U- to the
# V-statistic form of a Sobolev statistic, computed with the same (truncated)
# weights as p_Sobolev() and d_Sobolev() (K_max, thre, and x_tail). Truncating
# the shift as the series keeps the omitted tail centred.
# ... may contain Poisson_rho, Softmax_kappa, Stereo_a, and x_tail;
# other arguments are ignored
psi_tilde_0_Sobolev <- function(p, type, K_max = 1e3, thre = 0, ...) {

  dots <- list(...)
  dots <- dots[names(dots) %in% c("Poisson_rho", "Softmax_kappa", "Stereo_a",
                                  "x_tail")]
  weights_dfs <- do.call(weights_dfs_Sobolev,
                         c(list(p = p, K_max = K_max, thre = thre, type = type,
                                verbose = FALSE), dots))
  return(sum(weights_dfs$weights * weights_dfs$dfs))

}


#' @rdname Sobolev
#' @export
p_Sobolev <- function(x, p, type, method = c("I", "SW", "HBE", "MC")[1],
                      K_max = 1e3, thre = 1e-3, Rothman_t = 1 / 3,
                      Pycke_q = 0.5, Riesz_s = 1, Poisson_rho = 0.5,
                      Softmax_kappa = 1, Stereo_a = 0, Sobolev_vk2 = c(0, 0, 1),
                      ncps = 0, verbose = TRUE, N = 320, x_tail = NULL, ...) {

  weights_dfs <- weights_dfs_Sobolev(p = p, K_max = K_max, thre = thre,
                                     type = type, Rothman_t = Rothman_t,
                                     Pycke_q = Pycke_q, Riesz_s = Riesz_s,
                                     Poisson_rho = Poisson_rho,
                                     Softmax_kappa = Softmax_kappa,
                                     Stereo_a = Stereo_a,
                                     Sobolev_vk2 = Sobolev_vk2,
                                     verbose = verbose, Gauss = TRUE, N = N,
                                     x_tail = x_tail)
  p_wschisq(x = x, weights = weights_dfs$weights, dfs = weights_dfs$dfs,
            ncps = ncps, method = method, ...)

}


#' @rdname Sobolev
#' @export
q_Sobolev <- function(u, p, type, method = c("I", "SW", "HBE", "MC")[1],
                      K_max = 1e3, thre = 1e-3, Rothman_t = 1 / 3,
                      Pycke_q = 0.5, Riesz_s = 1, Poisson_rho = 0.5,
                      Softmax_kappa = 1, Stereo_a = 0, Sobolev_vk2 = c(0, 0, 1),
                      ncps = 0, verbose = TRUE, N = 320, x_tail = NULL, ...) {

  weights_dfs <- weights_dfs_Sobolev(p = p, K_max = K_max, thre = thre,
                                     type = type, Rothman_t = Rothman_t,
                                     Pycke_q = Pycke_q, Riesz_s = Riesz_s,
                                     Poisson_rho = Poisson_rho,
                                     Softmax_kappa = Softmax_kappa,
                                     Stereo_a = Stereo_a,
                                     Sobolev_vk2 = Sobolev_vk2,
                                     verbose = verbose, Gauss = TRUE, N = N,
                                     x_tail = x_tail)
  q_wschisq(u = u, weights = weights_dfs$weights, dfs = weights_dfs$dfs,
            ncps = ncps, method = method, ...)

}


#' @title Null variance of Sobolev statistics
#'
#' @description Exact variance under uniformity of a Sobolev statistic
#' \eqn{T_n} of uniformity on \eqn{S^{p-1}}, for a sample of size \eqn{n}, as
#' computed by \code{\link{unif_stat}}. If the asymptotic null distribution of
#' \eqn{T_n} is \eqn{\sum_{k = 1}^\infty v_k^2 \chi^2_{d_{p, k}}} (see
#' \code{\link{Sobolev}}), then
#' \deqn{\mathrm{Var}_{H_0}[T_n] =
#' \frac{2(n - 1)}{n} \mathrm{Var}_{H_0}[\psi({\bf X}_1'{\bf X}_2)] =
#' \frac{2(n - 1)}{n} \sum_{k = 1}^\infty d_{p, k} v_k^4,}{
#' Var_H0[T_n] = 2 (n - 1) / n Var_H0[\psi(X_1'X_2)] =
#' 2 (n - 1) / n \sum_{k = 1}^\infty d_{p, k} v_k^4,}
#' where \eqn{\psi} is the kernel of the statistic (Proposition 4 in
#' Fernández-de-Marcos and García-Portugués (2023)). The series is truncated
#' at \code{K_max} terms.
#'
#' @param n sample size(s), a vector.
#' @param p ambient dimension of \eqn{S^{p-1}}, \eqn{p \ge 2}.
#' @param type names of the Sobolev statistics, using the naming of
#' \code{\link{avail_cir_tests}} and \code{\link{avail_sph_tests}}. Must
#' be statistics supported by \code{\link{weights_dfs_Sobolev}} for the
#' dimension \code{p}. If \code{"all"} (default), all the Sobolev statistics
#' available for \code{p} are considered.
#' @param K_max truncation of the series. Defaults to \code{1e3}. For
#' \code{type = "Stein"}, \code{Stein_K} is used instead, as in
#' \code{\link{unif_stat}}.
#' @param tol_conv relative tolerance for the convergence of the series: a
#' warning is issued if the terms from \code{K_max / 2} to \code{K_max} add
#' more than \code{tol_conv} times the sum. Defaults to \code{1e-2}.
#' @param verbose output information about the truncation? Defaults to
#' \code{FALSE}.
#' @inheritParams unif_stat
#' @details As in \code{\link{unif_stat}}, the test-specific parameters are
#' vectorized: \code{Poisson_rho}, \code{Pycke_q}, \code{Riesz_s},
#' \code{Rothman_t} (\code{"Rothman"} and \code{"PRt"}), \code{Softmax_kappa},
#' \code{Stereo_a}, and the rows of \code{Sobolev_vk2}.
#'
#' For the Softmax statistic, the closed form
#' \eqn{\mathrm{Var}_{H_0}[\psi] = b_{0, p}(\psi(\cdot; 2\kappa)) -
#' b_{0, p}^2(\psi(\cdot; \kappa))}{Var_H0[\psi] =
#' b_{0, p}(\psi(.; 2\kappa)) - b_{0, p}(\psi(.; \kappa))^2} is used.
#'
#' For \code{type = "Stereo"} and \code{p = 3} the variance is not finite and
#' \code{Inf} is returned.
#' @return A named vector with the variances if \code{length(n) == 1};
#' otherwise a matrix with rows for each \code{n}.
#' There is an entry (or column) for each \code{type} and each
#' value of its test-specific parameter, named as the columns returned by
#' \code{\link{unif_stat}}.
#' @references
#' Fernández-de-Marcos, A. and García-Portugués, E. (2023) On new omnibus tests
#' of uniformity on the hypersphere. \emph{Test}, 32(4):1508--1529.
#' \doi{10.1007/s11749-023-00882-x}
#' @keywords internal
null_var_Sobolev <- function(n, p, type = "all", K_max = 1e3,
                             Poisson_rho = 0.5,
                             Pycke_q = 0.5, Riesz_s = 1, Rothman_t = 1 / 3,
                             Sobolev_vk2 = c(0, 0, 1), Softmax_kappa = 1,
                             Stein_K = 10, Stein_cf = FALSE, Stereo_a = 0,
                             tol_conv = 1e-2, verbose = FALSE) {

  # Sobolev statistics for the dimension p (type_Sobolev_p, and
  # type_Sobolev_2 if p = 2) available in unif_stat(), in the order of
  # avail_*_tests
  if (p == 2) {

    avail <- avail_cir_tests
    type_Sobolev <- c(type_Sobolev_p, type_Sobolev_2)

  } else {

    avail <- avail_sph_tests
    type_Sobolev <- type_Sobolev_p

  }
  type_Sobolev <- avail[avail %in% type_Sobolev]

  # Check type
  if (identical(type, "all")) {

    type <- type_Sobolev

  }
  type <- unique(type)
  wrong_type <- !(type %in% type_Sobolev)
  if (any(wrong_type)) {

    stop(paste0("\"", paste(type[wrong_type], collapse = "\", \""),
                "\" not Sobolev statistic(s) for p = ", p, ". Must be in: \"",
                paste(type_Sobolev, collapse = "\", \""), "\"."))

  }

  # Variance of the kernel under H_0, Var_H0[psi] = sum_k d_{p, k} v_k^4, for
  # each statistic and value of its parameter
  var_psi <- lapply(type, function(t) {

    # Test-specific parameter over which the variance is vectorized
    param_name <- switch(t, "Poisson" = "Poisson_rho", "Pycke_q" = "Pycke_q",
                         "Riesz" = "Riesz_s", "Rothman" = "Rothman_t",
                         "PRt" = "Rothman_t", "Sobolev" = "Sobolev_vk2",
                         "Softmax" = "Softmax_kappa", "Stereo" = "Stereo_a",
                         NULL)
    if (is.null(param_name)) {

      params <- list(NULL)

    } else if (param_name == "Sobolev_vk2") {

      vk2 <- rbind(Sobolev_vk2)
      params <- lapply(seq_len(nrow(vk2)), function(i) vk2[i, ])

    } else {

      params <- as.list(get(x = param_name))

    }

    v <- vapply(params, function(lambda) {

      # Infinite variance of Stereo for p = 3
      if (t == "Stereo" && p == 3) {

        return(Inf)

      }

      # Closed form for Softmax: psi^2(.; kappa) = psi(.; 2 * kappa),
      # hence Var_H0[psi] = b_0(psi(2 * kappa)) - b_0(psi(kappa))^2
      if (t == "Softmax") {

        return(b0_Softmax(kappa = 2 * lambda, p = p) -
                 b0_Softmax(kappa = lambda, p = p)^2)

      }

      # Weights v_k^2 and dfs d_{p, k} (log scale, no truncation)
      args <- list(p = p, K_max = ifelse(t == "Stein", Stein_K, K_max),
                   thre = 0, type = t, Stein_cf = Stein_cf, log = TRUE,
                   verbose = verbose)
      if (!is.null(param_name)) {

        args[[param_name]] <- lambda

      }
      log_wd <- do.call(what = weights_dfs_Sobolev, args = args)
      terms <- exp(log_wd$dfs + 2 * log_wd$weights)
      var_sum <- sum(terms)

      # Convergence of the series (not for the finite Sobolev statistics)
      if (!(t %in% c("Sobolev", "Stein")) && var_sum > 0) {

        K <- length(terms)
        tail <- sum(terms[seq(K %/% 2 + 1, K)])
        if (tail > tol_conv * var_sum) {

          warning(paste0("The series of the null variance of \"", t,
                         "\" may not have converged with K_max = ", K_max,
                         ": the last half of the terms adds ",
                         sprintf("%.2e", tail / var_sum), " of the sum. ",
                         "Increase K_max."))

        }

      }
      return(var_sum)

    }, numeric(1))

    # Names as in unif_stat(): "t" or "t.1", "t.2", ...
    names(v) <- if (length(v) == 1) t else paste0(t, ".", seq_along(v))
    return(v)

  })
  var_psi <- unlist(var_psi)

  # Variance of T_n
  if (length(n) == 1) {

    var_Tn <- 2 * (n - 1) / n * var_psi

  } else {

    var_Tn <- outer(2 * (n - 1) / n, var_psi)
    rownames(var_Tn) <- n

  }
  return(var_Tn)

}


# Expectation under uniformity of the Softmax kernel
# psi(theta; kappa) = exp(kappa * (cos(theta) - 1)) on S^{p-1}, as in
# sph_stat_Softmax(), for a concentration kappa >= 0
b0_Softmax <- function(kappa, p) {

  if (kappa == 0) {

    return(1)

  }
  b0 <- besselI(x = kappa, nu = 0.5 * p - 1, expon.scaled = TRUE)
  if (p > 2) {

    b0 <- b0 * (2 / kappa)^(0.5 * p - 1) * gamma(0.5 * p)

  }
  return(b0)

}


#' @title Finite Sobolev statistics for testing (hyper)spherical uniformity
#'
#' @description Computes the finite Sobolev statistic \deqn{
#' S_{n, p}(\{b_{k, p}\}_{k=1}^K) = \sum_{i, j = 1}^n
#' \sum_{k = 1}^K b_{k, p}C_k^(p / 2 - 1)(\cos^{-1}({\bf X}_i'{\bf X}_j)),}
#' for a sequence  \eqn{\{b_{k, p}\}_{k = 1}^K} of non-negative weights. For
#' \eqn{p = 2}, the Gegenbauer polynomials are replaced by Chebyshev ones.
#' @inheritParams sph_stat
#' @inheritParams cir_stat
#' @param vk2 weights for the finite Sobolev test. A non-negative vector or
#' matrix. Defaults to \code{c(0, 0, 1)}.
#' @return A matrix of size \code{c(M, ncol(vk2))} containing the statistics for
#' each of the \code{M} samples.
#' @export
sph_stat_Sobolev <- function(X, Psi_in_X = FALSE, p = 0, vk2 = c(0, 0, 1)) {

  # Compute Psi matrix with angles between pairs?
  if (Psi_in_X) {

    n <- n_from_dist_vector(nrow(X))
    if (p == 0) {

      stop("p >= 2 must be specified if Psi_in_X = TRUE.")

    }
    X <- X[, , 1, drop = FALSE]
    dim(X) <- dim(X)[1:2]
    M <- ncol(X)

  } else {

    n <- nrow(X)
    p <- ncol(X)
    M <- dim(X)[3]
    X <- Psi_mat(data = X)

  }

  # Statistics for k with vk2 != 0
  vk2 <- rbind(vk2)
  nonzero_vk2 <- which(apply(vk2 != 0, 2, any))
  Tnk <- matrix(0, nrow = M, ncol = ncol(vk2))
  for (j in seq_len(M)) {

    Tnk[j, nonzero_vk2] <- rowSums(Gegen_polyn(theta = X[, j],
                                               k = nonzero_vk2, p = p))

  }

  # Get Gegenbauer coefficients
  bk <- vk2_to_bk(vk2 = vk2, p = p)

  # Construct statistic, a matrix of size c(M, length(bk))
  Tn <- (2 / n) * (Tnk %*% t(bk))

  # Add diagonal bias
  bias <- drop(bk[, nonzero_vk2] %*% Gegen_polyn(theta = 0, k = nonzero_vk2,
                                                 p = p))
  Tn <- t(t(Tn) + bias)
  return(unname(Tn))

}


#' @rdname sph_stat_Sobolev
#' @export
cir_stat_Sobolev <- function(Theta, Psi_in_Theta = FALSE, vk2 = c(0, 0, 1)) {

  if (Psi_in_Theta) {

    if (length(dim(Theta)) < 3) {

      dim(Theta) <- c(dim(Theta), 1)

    }
    return(sph_stat_Sobolev(X = Theta, Psi_in_X = TRUE, p = 2, vk2 = vk2))

  } else {

    return(sph_stat_Sobolev(X = Theta_to_X(Theta), Psi_in_X = FALSE, vk2 = vk2))

  }

}


#' @title Transformation between different coefficients in Sobolev statistics
#'
#' @description Given a Sobolev statistic
#' \deqn{S_{n, p} = \sum_{i, j = 1}^n \psi(\cos^{-1}({\bf X}_i'{\bf X}_j)),}{
#' S_{n, p} = \sum_{i, j = 1}^n \psi(\cos^{-1}(X_i'X_j)),}
#' for a sample \eqn{{\bf X}_1, \ldots, {\bf X}_n \in S^{p - 1} := \{{\bf x}
#' \in R^p : ||{\bf x}|| = 1\}}{X_1, \ldots, X_n \in S^{p - 1} :=
#' \{x \in R^p : ||x|| = 1\}}, \eqn{p\ge 2}, three important sequences
#' are related to \eqn{S_{n, p}}.
#' \itemize{
#' \item \link[=Gegen_coefs]{Gegenbauer coefficients} \eqn{\{b_{k, p}\}} of
#' \eqn{\psi_p} (see, e.g., the \link[=Pn]{projected-ecdf statistics}), given
#' by
#' \deqn{b_{k, p} := \frac{1}{c_{k, p}}\int_0^\pi \psi_p(\theta)
#' C_k^{p / 2 - 1}(\cos\theta)\,\mathrm{d}\theta.}{
#' b_{k, p} := \frac{1}{c_{k, p}} \int_0^\pi \psi_p(\theta)
#' C_k^(p / 2 - 1)(\cos\theta) d\theta.}
#' \item Weights \eqn{\{v_{k, p}^2\}} of the
#' \link[=Sobolev]{asymptotic distribution} of the Sobolev statistic,
#' \eqn{\sum_{k = 1}^\infty v_k^2 \chi^2_{d_{p, k}}}, given by
#' \deqn{v_{k, p}^2 = \left(1 + \frac{2k}{p - 2}\right)^{-1} b_{k, p},
#' \quad p \ge 3.}{v_{k, p}^2 = (1 + 2k / (p - 2))^{-1} b_{k, p}, p \ge 3.}
#' \item Gegenbauer coefficients \eqn{\{u_{k, p}\}} of the
#' \link[=locdev]{local projected alternative} associated to \eqn{S_{n, p}},
#' given by
#' \deqn{u_{k, p} = \left(1 + \frac{2k}{p - 2}\right) v_{k, p},
#' \quad p \ge 3.}{u_{k, p} = (1 + 2k / (p - 2)) b_{k, p}, p \ge 3.}
#' }
#' For \eqn{p = 2}, the factor \eqn{(1 + 2k / (p - 2))} is replaced by \eqn{2}.
#'
#' @param bk coefficients \eqn{b_{k, p}} associated to the indexes
#' \code{1:length(bk)}, a vector.
#' @param vk2 \bold{squared} coefficients \eqn{v_{k, p}^2} associated to the
#' indexes \code{1:length(vk2)}, a vector.
#' @param uk coefficients \eqn{u_{k, p}} associated to the indexes
#' \code{1:length(uk)}, a vector.
#' @inheritParams r_unif_sph
#' @param signs signs of the coefficients \eqn{u_{k, p}}, a vector of the
#' same size as \code{vk2} or \code{bk}, or a scalar. Defaults to \code{1}.
#' @param log do operations in log scale (log-in, log-out)? Defaults to
#' \code{FALSE}.
#' @return The corresponding vectors of coefficients \code{vk2}, \code{bk}, or
#' \code{uk}, depending on the call.
#' @details
#' See more details in Prentice (1978) and García-Portugués et al. (2023). The
#' appropriate signs of \code{uk} for the \code{"PRt"} \link[=Pn]{Rothman test}
#' can be retrieved with \code{\link{akx}} and \code{sqr = TRUE}, see the
#' examples.
#' @references
#' García-Portugués, E., Navarro-Esteban, P., Cuesta-Albertos, J. A. (2023)
#' On a projection-based class of uniformity tests on the hypersphere.
#' \emph{Bernoulli}, 29(1):181--204. \doi{10.3150/21-BEJ1454}
#'
#' Prentice, M. J. (1978). On invariant tests of uniformity for directions and
#' orientations. \emph{The Annals of Statistics}, 6(1):169--176.
#' \doi{10.1214/aos/1176344075}
#' @examples
#' # bk, vk2, and uk for the PCvM test in p = 3
#' (bk <- Gegen_coefs_Pn(k = 1:5, type = "PCvM", p = 3))
#' (vk2 <- bk_to_vk2(bk = bk, p = 3))
#' (uk <- bk_to_uk(bk = bk, p = 3))
#'
#' # vk2 is the same as
#' weights_dfs_Sobolev(K_max = 10, thre = 0, p = 3, type = "PCvM")$weights
#'
#' # bk and uk for the Rothman test in p = 3, with adequate signs
#' t <- 1 / 3
#' (bk <- Gegen_coefs_Pn(k = 1:5, type = "PRt", p = 3, Rothman_t = t))
#' (ak <- akx(x = drop(q_proj_unif(t, p = 3)), p = 3, k = 1:5, sqr = TRUE))
#' (uk <- bk_to_uk(bk = bk, p = 3, signs = ak))
#' @name Sobolev_coefs


#' @rdname Sobolev_coefs
#' @export
bk_to_vk2 <- function(bk, p, log = FALSE) {

  # Check dimension
  p <- as.integer(p)
  stopifnot(p >= 2)

  # Compute k
  if (is.matrix(bk)) {

    k <- matrix(seq_len(ncol(bk)), nrow = nrow(bk), ncol = ncol(bk),
                byrow = TRUE)

  } else {

    k <- seq_along(bk)

  }

  # Add factor
  if (log) {

    if (p == 2) {

      return(bk - log(2))

    } else {

      return(bk - log(1 + 2 * k / (p - 2)))

    }

  } else {

    if (p == 2) {

      return(bk / 2)

    } else {

      return(bk / (1 + 2 * k / (p - 2)))

    }

  }

}


#' @rdname Sobolev_coefs
#' @export
bk_to_uk <- function(bk, p, signs = 1) {

  # Check dimension
  p <- as.integer(p)
  stopifnot(p >= 2)

  # Check signs
  stopifnot(length(signs) %in% c(1, length(bk)))

  # Compute k
  if (is.matrix(bk)) {

    k <- matrix(seq_len(ncol(bk)), nrow = nrow(bk), ncol = ncol(bk),
                byrow = TRUE)

  } else {

    k <- seq_along(bk)

  }

  # Add factor
  if (p == 2) {

    return(sign(signs) * sqrt(2 * bk))

  } else {

    return(sign(signs) * sqrt((1 + 2 * k / (p - 2)) * bk))

  }

}


#' @rdname Sobolev_coefs
#' @export
vk2_to_bk <- function(vk2, p, log = FALSE) {

  # Check dimension
  p <- as.integer(p)
  stopifnot(p >= 2)

  # Compute k
  if (is.matrix(vk2)) {

    k <- matrix(seq_len(ncol(vk2)), nrow = nrow(vk2), ncol = ncol(vk2),
                byrow = TRUE)

  } else {

    k <- seq_along(vk2)

  }

  # Add factor
  if (log) {

    if (p == 2) {

      return(vk2 + log(2))

    } else {

      return(vk2 + log(1 + 2 * k / (p - 2)))

    }

  } else {

    if (p == 2) {

      return(2 * vk2)

    } else {

      return((1 + 2 * k / (p - 2)) * vk2)

    }

  }

}


#' @rdname Sobolev_coefs
#' @export
vk2_to_uk <- function(vk2, p, signs = 1) {

  # Check dimension
  p <- as.integer(p)
  stopifnot(p >= 2)

  # Check signs
  stopifnot(length(signs) %in% c(1, length(vk2)))

  # Compute k
  if (is.matrix(vk2)) {

    k <- matrix(seq_len(ncol(vk2)), nrow = nrow(vk2), ncol = ncol(vk2),
                byrow = TRUE)

  } else {

    k <- seq_along(vk2)

  }

  # Add factor
  if (p == 2) {

    return(2 * sign(signs) * sqrt(vk2))

  } else {

    return((1 + 2 * k / (p - 2)) * sign(signs) * sqrt(vk2))

  }

}


#' @rdname Sobolev_coefs
#' @export
uk_to_vk2 <- function(uk, p) {

  # Check dimension
  p <- as.integer(p)
  stopifnot(p >= 2)

  # Compute k
  if (is.matrix(uk)) {

    k <- matrix(seq_len(ncol(uk)), nrow = nrow(uk), ncol = ncol(uk),
                byrow = TRUE)

  } else {

    k <- seq_along(uk)

  }

  # Add factor
  if (p == 2) {

    return((uk / 2)^2)

  } else {

    return((uk / (1 + 2 * k / (p - 2)))^2)

  }

}


#' @rdname Sobolev_coefs
#' @export
uk_to_bk <- function(uk, p) {

  # Check dimension
  p <- as.integer(p)
  stopifnot(p >= 2)

  # Compute k
  if (is.matrix(uk)) {

    k <- matrix(seq_len(ncol(uk)), nrow = nrow(uk), ncol = ncol(uk),
                byrow = TRUE)

  } else {

    k <- seq_along(uk)

  }

  # Add factor
  if (p == 2) {

    return(uk^2 / 2)

  } else {

    return(uk^2 / (1 + 2 * k / (p - 2)))

  }

}
