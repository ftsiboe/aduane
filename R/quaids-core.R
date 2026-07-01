# quaids-core.R
# Core QUAIDS/AIDS demand-system toolkit for the aduane package:
#   * model writer      : quaids_build_model() (+ internal .quaids_params)
#   * estimation bridge : quaids_from_stata(), quaids_fit_expendo()
#   * elasticities      : quaids_elasticities() (+ internal .quaids_delta/.quaids_nlcom)
#   * welfare/tidy      : quaids_tidy_coefs(), quaids_compensating_variation()
# Consolidated from the former quaids-model/estimate/elasticities/welfare.R files.

# ==== Model writer ==========================================================

#' Build symbolic QUAIDS/AIDS parameter labels
#'
#' Internal helper that constructs the symbolic coefficient labels used to write
#' the (Quadratic) Almost Ideal Demand System. Adding-up is imposed by writing
#' the k-th equation's parameters as (minus) the sum of the first k-1.
#'
#' @param k Integer. Number of goods (equations).
#' @param z Character vector of demographic variable names, or `NULL`.
#' @param qua Logical. If `TRUE`, include the quadratic (`lambda`) terms.
#' @param ray Logical. If `TRUE`, use Ray (1983) demographic scaling (adjusts the
#'   last `eta` column and enables `rho`).
#' @param gamma_order One of `"ji"` or `"ij"`. Controls how the price-coefficient
#'   labels are ordered. `qaiToolsWriter` historically used `"ji"`; the
#'   compensating-variation code used `"ij"`. Kept configurable so both callers
#'   reproduce their original labels exactly.
#'
#' @return A list with symbolic character elements `alpha`, `beta`, `lambda`
#'   (when `qua`), `gamma`, `eta` (when `z` supplied) and `rho` (when `ray`).
#' @keywords internal
#' @noRd
.quaids_params <- function(k, z = NULL, qua = FALSE, ray = FALSE,
                           gamma_order = c("ji", "ij")) {
  gamma_order <- match.arg(gamma_order)

  # alpha (adding-up on the k-th)
  alpha <- paste0("alpha_", seq_len(k))
  alpha[k] <- paste0("(1-", paste(alpha[-k], collapse = "-"), ")")

  # beta (adding-up on the k-th)
  beta <- paste0("beta_", seq_len(k))
  beta[k] <- paste0("(-", paste(beta[-k], collapse = "-"), ")")

  # lambda (quadratic term, adding-up on the k-th)
  lambda <- NULL
  if (isTRUE(qua)) {
    lambda <- paste0("lambda_", seq_len(k))
    lambda[k] <- paste0("(-", paste(lambda[-k], collapse = "-"), ")")
  }

  # gamma (symmetric price coefficients, homogeneity on last row/col)
  gamma <- matrix(NA_character_, k, k)
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      gamma[i, j] <- if (gamma_order == "ji") {
        paste0("gamma_", j, "_", i)
      } else {
        paste0("gamma_", i, "_", j)
      }
    }
  }
  gamma[lower.tri(gamma)] <- t(gamma)[lower.tri(gamma)]
  for (i in seq_len(k)) gamma[i, k] <- paste0("(-", paste(gamma[i, -k], collapse = "-"), ")")
  for (i in seq_len(k)) gamma[k, i] <- paste0("(-", paste(gamma[-k, i], collapse = "-"), ")")

  # eta (demographic coefficients)
  eta <- NULL
  if (!is.null(z)) {
    eta <- matrix(NA_character_, length(z), k)
    for (i in seq_along(z)) {
      for (j in seq_len(k)) {
        eta[i, j] <- paste0("eta_", z[i], "_", j)
      }
    }
    if (isTRUE(ray)) {
      for (i in seq_along(z)) {
        eta[i, k] <- paste0("- (", paste(eta[i, -k], collapse = " + "), ")")
      }
    }
  }

  # rho (Ray demographic scaling)
  rho <- if (isTRUE(ray)) paste0("rho_", z) else NULL

  list(alpha = alpha, beta = beta, lambda = lambda,
       gamma = gamma, eta = eta, rho = rho)
}

#' Write a QUAIDS/AIDS demand system as a list of formulas
#'
#' Assembles the system of budget-share equations - and, optionally, the
#' post-estimation elasticity equations - for the (Quadratic) Almost Ideal
#' Demand System as a list of `stats::formula()` objects suitable for
#' non-linear seemingly unrelated regression (e.g. `nlsur::nlsur`).
#'
#' The writer supports AIDS and QUAIDS specifications, Ray (1983) demographic
#' scaling, the Blundell & Robin (1999) expenditure-endogeneity correction, and
#' the Tauchmann (2010) demographic correction.
#'
#' @param w Character vector of budget-share variable names (length k).
#' @param p Character vector of price variable names (length k).
#' @param total_exp Character scalar: total-expenditure variable name.
#' @param alpha0 Numeric translog intercept (default 10).
#' @param log_price,log_exp Logical. If `TRUE`, `p` / `total_exp` are already in
#'   logs; otherwise they are wrapped in `log()`.
#' @param qua Logical. If `TRUE`, estimate QUAIDS (adds quadratic terms);
#'   otherwise AIDS.
#' @param ray Logical. If `TRUE`, apply Ray (1983) demographic scaling.
#'   Requires demographic variables in `zS`/`zF`.
#' @param zS,zF Character vectors of demographic variables: `zS` holds scaler
#'   (continuous) covariates such as age; `zF` holds factor (categorical)
#'   covariates such as gender or region. Both are pooled into `z`; the split
#'   governs the covariate-responsiveness (`eid`) form - a level change for `zS`
#'   and a percentage change for `zF`.
#' @param tauchmann Character vector of variables for the Tauchmann (2010)
#'   correction, or `NULL`.
#' @param expendo Character scalar for the Blundell & Robin (1999) expenditure
#'   endogeneity residual, or `NULL`.
#' @param post_est Character vector selecting post-estimation equations to return
#'   instead of the share equations. Any of `"what"` (predicted shares),
#'   `"mu"` (expenditure elasticities), `"ue"` (uncompensated price
#'   elasticities), `"cue"` (compensated price elasticities) and `"eid"`
#'   (covariate responsiveness, Ray only). If `NULL`, the (k-1) share equations
#'   are returned.
#' @param gamma_order One of `"ji"` (default) or `"ij"`, giving the ordering of
#'   the symmetric price-coefficient labels (`gamma_j_i` vs `gamma_i_j`). Use
#'   `"ij"` to match coefficients estimated by the Stata `quaidstools` command
#'   (which posts `gamma_i_j` with `i <= j`).
#'
#' @return A list of `stats::formula()` objects.
#' @references
#' Ray, R. (1983). Measuring the costs of children. *Journal of Public
#'   Economics*, 22(1), 89-102.
#' Blundell, R. & Robin, J. M. (1999). Estimation in large and disaggregated
#'   demand systems. *Journal of Applied Econometrics*, 14(3), 209-232.
#' Tauchmann, H. (2010). Consistency of Heckman-type two-step estimators for the
#'   multivariate sample-selection model. *Applied Economics*, 42(30).
#' @export
quaids_build_model <- function(w, p, total_exp, alpha0 = 10, log_price = FALSE, log_exp = FALSE,
                               qua = FALSE, ray = FALSE, zS = NULL, zF = NULL,
                               tauchmann = NULL, expendo = NULL, post_est = NULL,
                               gamma_order = c("ji", "ij")) {

  gamma_order <- match.arg(gamma_order)
  z <- c(zS, zF)
  if (is.null(z) && isTRUE(ray)) {
    stop("Ray (ray = TRUE) scaling selected, but no demographic variables specified.")
  }

  k <- length(w)

  # price / expenditure in logs
  log_price <- if (!isTRUE(log_price)) paste0("log(", p, ")") else p
  log_exp   <- if (!isTRUE(log_exp))   paste0("log(", total_exp, ")") else total_exp

  # symbolic parameter labels
  pars   <- .quaids_params(k, z = z, qua = qua, ray = ray, gamma_order = gamma_order)
  alpha  <- pars$alpha
  beta   <- pars$beta
  lambda <- pars$lambda
  gamma  <- pars$gamma
  eta    <- pars$eta
  rho    <- pars$rho

  # Expenditure endogeneity (Blundell & Robin 1999)
  if (!is.null(expendo)) {
    expendoPar <- paste0("expendo_", seq_len(k))
    expendoPar[k] <- paste0("(-", paste(expendoPar[-k], collapse = "-"), ")")
  }

  # Tauchmann (2010) correction
  if (!is.null(tauchmann)) {
    TauchPar <- matrix(NA_character_, length(tauchmann), k)
    for (i in seq_along(tauchmann)) {
      for (j in seq_len(k)) {
        TauchPar[i, j] <- paste0("Tauch_", tauchmann[i], "_", j)
      }
    }
    for (i in seq_along(tauchmann)) {
      TauchPar[i, k] <- paste0("- (", paste(TauchPar[i, -k], collapse = " + "), ")")
    }
    TauchParz <- matrix(NA_character_, length(tauchmann), k)
    for (i in seq_len(k)) {
      TauchParz[, i] <- paste0(TauchPar[, i], "*", tauchmann)
    }
  }

  # translog price index  ln{a(p)}
  lnpindex <- matrix(NA_character_, k, k)
  for (i in seq_len(k)) lnpindex[i, ] <- paste0(gamma[i, ], "*", paste0(log_price[i], "*", log_price))
  lnpindex <- paste("(", alpha0, "+", paste(paste(alpha, "*", log_price), collapse = " + "), "+ 0.5 * (",
                    paste0(lnpindex, collapse = " + "), ")", ")")

  # Cobb-Douglas price aggregator  b(p)
  bofp <- paste("(", paste(paste("exp(", log_price, "*", beta, ")"), collapse = " * "), ")")

  # lambda(p) term
  if (isTRUE(qua)) {
    lofp <- paste(paste(lambda, "*", log_price), collapse = " + ")
  }

  # Ray expenditure scaling  m0(z)
  if (isTRUE(ray)) {
    m0z <- paste("( 1 + ", paste(rho, "*", z, collapse = " + "), ")")
  }

  # eta(z)
  if (!is.null(z)) {
    etaz <- matrix(NA_character_, length(z), k)
    for (i in seq_len(k)) etaz[, i] <- paste0(eta[, i], "*", z)
  }

  # cost function  c(p,z)
  if (isTRUE(ray)) {
    cpz <- paste("(", paste(paste("exp(", log_price, "*", t(etaz), ")"), collapse = " * "), ")")
  }

  # (beta_i + eta_i * z)
  if (isTRUE(ray)) {
    beta_eta <- rep(NA_character_, k)
    for (j in seq_len(k)) {
      beta_eta[j] <- paste(beta[j], " + ", paste(etaz[, j], collapse = " + "), collapse = "+")
      beta_eta[j] <- paste("(", beta_eta[j], ")")
    }
  }

  # ------------------------------------------------------------------
  # Budget-share equations
  # ------------------------------------------------------------------
  eqs.share <- NULL

  # share equations without z
  if (!isTRUE(ray)) {
    for (i in seq_len(k)) {
      eqs.share[i] <- paste(w[i], "~", alpha[i], "+",
                            paste(paste0(gamma[i, ], "*", log_price), collapse = " + "), "+",
                            beta[i], "*", "(", log_exp, "-", lnpindex, ")")
      if (isTRUE(qua)) {
        eqs.share[i] <- paste(eqs.share[i], "+", lambda[i], "* ((", log_exp, "-", lnpindex, ")^2 /", bofp, ")")
      }
    }
  }

  if (!is.null(z)) {

    # share equations with z (not via Ray)
    if (isFALSE(ray)) {
      for (i in seq_len(k)) {
        eqs.share[i] <- paste(w[i], "~", alpha[i], "+",
                              paste(paste0(gamma[i, ], "*", log_price), collapse = " + "), "+",
                              beta[i], "*", "(", log_exp, "-", lnpindex, ")")
        if (isTRUE(qua)) {
          eqs.share[i] <- paste(eqs.share[i], "+", lambda[i], "* ((", log_exp, "-", lnpindex, ")^2 /", bofp, ")")
        }
        eqs.share[i] <- paste(eqs.share[i], "+", paste(etaz[, i], collapse = " + "))
      }
    }

    # share equations with z (via Ray)
    if (isTRUE(ray)) {
      for (i in seq_len(k)) {
        eqs.share[i] <- paste(w[i], "~", alpha[i], "+",
                              paste(paste0(gamma[i, ], "*", log_price), collapse = " + "), "+",
                              beta_eta[i], "*", "(", log_exp, "-", "(log(", m0z, ")+", lnpindex, ")", ")")
        if (isTRUE(qua)) {
          eqs.share[i] <- paste(eqs.share[i], "+", lambda[i], "* (((", log_exp, "-", "(log(", m0z, ")+", lnpindex, ")", ")^2) /(", bofp, "*", cpz, ")", " )")
        }
      }
    }
  }

  # Blundell & Robin (1999) expenditure endogeneity
  if (!is.null(expendo)) {
    for (i in seq_len(k)) {
      eqs.share[i] <- paste(eqs.share[i], "+", expendoPar[i], "*", expendo)
    }
  }

  # Tauchmann (2010) correction
  if (!is.null(tauchmann)) {
    for (i in seq_len(k)) {
      eqs.share[i] <- paste(eqs.share[i], "+", paste(TauchParz[, i], collapse = " + "))
    }
  }

  # ------------------------------------------------------------------
  # Predicted budget shares
  # ------------------------------------------------------------------
  eqs.what <- NULL
  for (i in seq_along(eqs.share)) {
    eqs.what[i] <- paste(paste0("what_", i), "~", strsplit(eqs.share[i], "~")[[1]][2])
  }

  # ------------------------------------------------------------------
  # Expenditure elasticities
  # ------------------------------------------------------------------
  eqs.mu <- NULL
  for (i in seq_len(k)) {
    if (!qua && !ray) eqs.mu[length(eqs.mu) + 1] <- paste(paste0("mu_", i), "~", 1, "+ 1 /", w[i], "*", "(", beta[i], ")")
    if (qua && !ray)  eqs.mu[length(eqs.mu) + 1] <- paste(paste0("mu_", i), "~", 1, "+ 1 /", w[i], "*", "(", beta[i], " + 2 *", lambda[i], "* ((", log_exp, "-", lnpindex, ") /", "(", bofp, ")", " ))")
    if (!qua && ray)  eqs.mu[length(eqs.mu) + 1] <- paste(paste0("mu_", i), "~", 1, "+ 1 /", w[i], "*", "(", beta_eta[i], ")")
    if (qua && ray)   eqs.mu[length(eqs.mu) + 1] <- paste(paste0("mu_", i), "~", 1, "+ 1 /", w[i], "*", "(", beta_eta[i], " +  2 *", lambda[i], "* ((", log_exp, "-", m0z, "-", lnpindex, ") /", "(", bofp, "*", cpz, ")", " ))")
  }

  # ------------------------------------------------------------------
  # Price elasticities (uncompensated + compensated)
  # ------------------------------------------------------------------
  eqs.ue <- eqs.cue <- NULL
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      glogp <- paste(paste0(gamma[j, ], "*", log_price), collapse = " + ")

      if (!qua && !ray) eqs.ue[length(eqs.ue) + 1] <- paste(paste0("ue_", i, "_", j), "~ -", as.numeric(i == j), "+ 1 /", w[i], "* (", gamma[i, j], "-", beta[i], "* (", alpha[j], "+", glogp, "))")

      if (!qua && ray)  eqs.ue[length(eqs.ue) + 1] <- paste(paste0("ue_", i, "_", j), "~ -", as.numeric(i == j), "+ 1 /", w[i], "* (", gamma[i, j], "-", beta_eta[i], "* (", alpha[j], "+", glogp, "))")

      if (qua && !ray) eqs.ue[length(eqs.ue) + 1] <- paste(paste0("ue_", i, "_", j), "~ - ", as.numeric(i == j),
                                                           "+ 1 /", w[i], "* (", gamma[i, j], "- (",
                                                           beta[i], "+ 2 *", lambda[i], "* ((",
                                                           log_exp, "-", lnpindex, ") /",
                                                           "(", bofp, ")", " ))",
                                                           "* (", alpha[j], "+", glogp, ")",
                                                           "- (", beta[j], "* ", lambda[i],
                                                           "* ((", log_exp, "-", lnpindex, ")^2 /",
                                                           "(", bofp, ")", " )))")

      if (qua && ray) eqs.ue[length(eqs.ue) + 1] <- paste(paste0("ue_", i, "_", j), "~ -", as.numeric(i == j),
                                                          "+ 1 /", w[i], "* (", gamma[i, j], "- (",
                                                          beta_eta[i], "+ 2 *", lambda[i], "* ((",
                                                          log_exp, "-", m0z, "-", lnpindex, ") /",
                                                          "(", bofp, "*", cpz, ")", " ))",
                                                          "* (", alpha[j], "+", glogp, ")",
                                                          "- (", beta_eta[j], "* ", lambda[i],
                                                          "* ((", log_exp, "-", m0z, "-", lnpindex, ")^2 /",
                                                          "(", bofp, "*", cpz, ")", " )))")

      # compensated (Slutsky)
      eqs.cue[length(eqs.ue)] <- paste(paste0("cue_", i, "_", j), "~(", strsplit(eqs.ue[length(eqs.ue)], "~")[[1]][2], ")+(",
                                       strsplit(eqs.mu[i], "~")[[1]][2], ")*", w[j])
    }
  }

  # ------------------------------------------------------------------
  # Covariate responsiveness (Ray only)
  # ------------------------------------------------------------------
  if (isTRUE(ray)) {
    T1  <- paste0("(", log_exp, "-", m0z, "-", lnpindex, ")")
    Vpm <- paste0("exp(1/(", bofp, "/(", log_exp, "-", lnpindex, ")+", lofp, "))") # indirect utility
    eqs.eid <- NULL
    for (i in seq_len(k)) {
      j <- 0
      for (d in z) {
        j <- j + 1
        if (qua && ray) {
          T2    <- paste0("(", lambda[i], "/(", bofp, "*", cpz, "))")
          T3    <- paste(paste0(eta[j, ], "*", log_price), collapse = " + ")
          dm0dz <- paste0("(rho_", d, "/", m0z, ")")
          dwdz  <- paste0("(", T1, "*(", eta[j, i], " - ", T2, "*(2*", dm0dz, "+", T1, "*", T3, ") ) - ", beta_eta[i], ")")
          if (d %in% zS) eqs.eid[length(eqs.eid) + 1] <- paste0("eid_", i, "_", d, "~(", d, "/", w[i], ")*(", dwdz, "+(", dm0dz, "+", cpz, "*", T3, "*", bofp, "*", Vpm, ")*", w[i], ")")
          if (d %in% zF) eqs.eid[length(eqs.eid) + 1] <- paste0("eid_", i, "_", d, "~(exp((", d, "/", w[i], ")*(", dwdz, "+(", dm0dz, "+", cpz, "*", T3, "*", bofp, "*", Vpm, ")*", w[i], "))-1)*100")
        }
      }
    }
  }

  # ------------------------------------------------------------------
  # Finalize
  # ------------------------------------------------------------------
  model <- list()

  if (is.null(post_est)) {
    eqs <- unlist(eqs.share)
    for (i in seq_len(k - 1)) model[[i]] <- stats::as.formula(eqs[i]) # drop one equation
  } else {
    eqs <- NULL
    if ("what" %in% post_est) eqs <- c(eqs, unlist(eqs.what))
    if ("mu"   %in% post_est) eqs <- c(eqs, unlist(eqs.mu))
    if ("ue"   %in% post_est) eqs <- c(eqs, unlist(eqs.ue))
    if ("cue"  %in% post_est) eqs <- c(eqs, unlist(eqs.cue))
    if ("eid"  %in% post_est && isTRUE(ray)) eqs <- c(eqs, unlist(eqs.eid))
    for (i in seq_along(eqs)) model[[i]] <- stats::as.formula(eqs[i])
  }

  model
}

# ==== Estimation bridge =====================================================

#' Rebuild a QUAIDS object from Stata estimation output
#'
#' Reconstructs an `nlsur`-like object from coefficients and a variance-covariance
#' matrix exported by Stata, so that downstream tools (e.g.
#' `quaids_elasticities()`) can operate on Stata-estimated demand systems.
#'
#' @param object A data frame of Stata output. The first column (`Row`) holds
#'   parameter names, the second column holds coefficients, and the remaining
#'   columns hold the variance-covariance matrix.
#' @param data Data frame containing the shares, prices, expenditure and
#'   demographic variables referenced by the model.
#' @param log_price,log_exp Logical flags passed to `quaids_build_model()`
#'   indicating whether prices / expenditure are already in logs.
#' @param w,p Character vectors of budget-share and price variable names.
#' @param total_exp Character scalar: total-expenditure variable name. The
#'   translog intercept `alpha0` is set to `0.90 * min(log(total_exp))`.
#' @param zS,zF Character vectors of demographic variables: `zS` holds scaler
#'   (continuous) covariates such as age; `zF` holds factor (categorical)
#'   covariates such as gender or region.
#'
#' @return A list with the reconstructed coefficients, covariance matrix, model
#'   formulas and metadata attributes consumed by `quaids_elasticities()`.
#' @note The presence of `rho_*` / `lambda_*` parameters is used to auto-detect
#'   whether the model used Ray scaling (`ray`) and the quadratic term (`qua`).
#' @export
quaids_from_stata <- function(object, data, log_price = FALSE, log_exp = FALSE,
                              w, p, total_exp, zS = NULL, zF = NULL) {

  # extract parameter names, coefficients and vcov
  ParNames <- object$Row
  coefs <- object[, 2]
  names(coefs) <- ParNames
  vcMat <- object[, 3:ncol(object)]
  rownames(vcMat) <- ParNames

  alpha0 <- min(log(data[[total_exp]]), na.rm = TRUE) * 0.90
  ray <- max(as.numeric(grepl("rho_", names(object)))) == 1
  qua <- max(as.numeric(grepl("lambda_", names(object)))) == 1

  z <- c(zS, zF)

  lambda <- NULL
  rho <- NULL
  eta <- NULL

  alpha <- coefs[names(coefs)[grepl("alpha_", names(coefs))]]
  beta  <- coefs[names(coefs)[grepl("beta_",  names(coefs))]]

  if (isTRUE(qua)) lambda <- coefs[names(coefs)[grepl("lambda_", names(coefs))]]

  k <- length(alpha)
  gamma <- matrix(nrow = k, ncol = k, data = NA)
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      if (i <= j) gamma[i, j] <- coefs[names(coefs)[grepl(paste0("^gamma_", i, "_", j, "$"), names(coefs))]]
      if (i >  j) gamma[j, i] <- gamma[i, j]
    }
  }

  if (isTRUE(ray)) {
    rho <- coefs[paste0("rho_", z)]
    eta <- matrix(NA, length(z), k)
    for (i in seq_along(z)) {
      for (j in seq_len(k)) {
        eta[i, j] <- coefs[paste0("eta_", z[i], "_", j)]
      }
    }
    rownames(eta) <- z
  }

  res <- list(
    coefficients = coefs,
    residuals = NULL,
    eqnames = NULL,
    sigma = NULL,
    n = nrow(data),
    deviance = NULL,
    cov = vcMat,
    message = NULL,
    nlsur = NULL,
    k = length(log_price),
    df.residual = NULL,
    LL = NULL,
    model = quaids_build_model(w = w, p = p, total_exp = total_exp, alpha0 = alpha0,
                               log_price = log_price, log_exp = log_exp, qua = qua, ray = ray,
                               zS = zS, zF = zF, gamma_order = "ij"),
    const = ParNames[grepl("alpha_", ParNames)],
    data = data[, c(w, p, total_exp, z)],
    call = NULL,
    start = coefs,
    nlsonly = TRUE,
    fitted = NULL,
    matlist = list(alpha0 = alpha0, alpha = alpha, beta = beta, lambda = lambda,
                   gamma = gamma, eta = eta, rho = rho)
  )

  attr(res, "w")         <- w
  attr(res, "p")         <- p
  attr(res, "total_exp") <- total_exp
  attr(res, "zS")        <- zS
  attr(res, "zF")        <- zF
  attr(res, "alpha0")    <- alpha0
  attr(res, "log_price") <- log_price
  attr(res, "log_exp")   <- log_exp
  attr(res, "ray")       <- ray
  attr(res, "qua")       <- qua
  attr(res, "gamma_order") <- "ij"
  res
}

#' First-stage regression for expenditure endogeneity
#'
#' Fits the reduced-form (auxiliary) regression of log total expenditure on the
#' instrument(s) and covariates, following the Blundell & Robin (1999) control
#' function approach. The returned residuals are added to the demand system via
#' the `expendo` argument of `quaids_build_model()`.
#'
#' @param p Character vector of price variable names.
#' @param total_exp Character scalar: total-expenditure variable name.
#' @param expendo Character vector of instrument(s) for expenditure.
#' @param log_price,log_exp Logical. If `TRUE`, `p` / `total_exp` are already in
#'   logs.
#' @param qua Logical. Present for interface symmetry; not used in the auxiliary
#'   regression.
#' @param zS,zF Character vectors of demographic variables to include as
#'   controls: `zS` holds scaler (continuous) covariates such as age; `zF` holds
#'   factor (categorical) covariates such as gender or region.
#' @param data Data frame containing all referenced variables.
#'
#' @return A list with `coefficients` (a tidy data frame including R-squared,
#'   log-likelihood and the F-statistic) and `res` (the first-stage residuals).
#' @note The original implementation included the `zS` controls twice and
#'   omitted `zF`; this version includes both `zS` and `zF` once each.
#' @references Blundell, R. & Robin, J. M. (1999). Estimation in large and
#'   disaggregated demand systems. *Journal of Applied Econometrics*, 14(3).
#' @export
quaids_fit_expendo <- function(p, total_exp, expendo, log_price = FALSE, log_exp = FALSE,
                               qua = FALSE, zS = NULL, zF = NULL, data) {

  log_exp   <- if (!isTRUE(log_exp))   paste0("log(", total_exp, ")") else total_exp
  log_price <- if (!isTRUE(log_price)) paste0("log(", p, ")") else p

  fit_expendo <- stats::lm(
    stats::as.formula(paste0(log_exp, "~", paste0(c(expendo, log_price, zS, zF), collapse = "+"))),
    data = data
  )

  smry <- summary(fit_expendo)
  coefficients <- as.data.frame(smry$coefficients)
  names(coefficients) <- c("Estimate", "StdError", "Tvalue", "Pvalue")
  coefficients$variable <- rownames(coefficients)

  fstat <- smry$fstatistic
  coefficients <- rbind(
    coefficients,
    data.frame(variable = "R-squared",   Estimate = smry$r.squared, StdError = NA, Tvalue = NA, Pvalue = NA),
    data.frame(variable = "logLik",      Estimate = as.numeric(stats::logLik(fit_expendo)), StdError = NA, Tvalue = NA, Pvalue = NA),
    data.frame(variable = "F-statistic", Estimate = fstat[1], StdError = NA, Tvalue = NA,
               Pvalue = stats::pf(fstat[1], fstat[2], fstat[3], lower.tail = FALSE))
  )

  list(coefficients = coefficients, res = stats::residuals(fit_expendo))
}

# ==== Elasticities ==========================================================

#' Delta-method standard error for a non-linear combination of coefficients
#'
#' @param object A fitted object exposing `coef()` and a `cov` element.
#' @param form Character. Right-hand side expression in the coefficients.
#' @param level Numeric confidence level.
#' @return A data frame with the estimate, standard error and confidence bounds.
#' @keywords internal
#' @noRd
.quaids_delta <- function(object, form, level = 0.05) {
  df   <- as.data.frame(t(stats::coef(object)))
  nams <- names(df)
  fml  <- parse(text = form)
  cvs  <- seq_along(df)

  est <- eval(fml, envir = df)
  der <- sapply(cvs, FUN = function(x) eval(stats::D(fml, nams[x]), envir = df))

  se <- as.vector(sqrt(t(der) %*% as.matrix(object$cov) %*% der))

  p <- (1 - level) / 2
  z <- -stats::qnorm(p)

  data.frame(est = est, se = se, lwr = est - z * se, upr = est + z * se)
}

#' Estimate a non-linear combination of nlsur estimates
#'
#' Wrapper around `.quaids_delta()` that resolves references to previously
#' computed `nlcom` estimates and returns a classed result.
#'
#' @param object Fitted object exposing `coef()`, `cov`, `n` and `k`.
#' @param form Character right-hand side expression.
#' @param alpha Numeric significance level.
#' @param rname Optional row name for the result.
#' @param envir Environment in which to resolve nested `nlcom` estimates.
#' @return An object of class `nlcom`.
#' @keywords internal
#' @noRd
.quaids_nlcom <- function(object, form, alpha = 0.05, rname, envir) {
  oform <- form

  # variables in form not in coef(object) may be earlier nlcom estimates
  vars <- all.vars(stats::formula(paste(form, "~ 0")))
  vars <- vars[!(vars %in% names(stats::coef(object)))]

  if (missing(envir)) envir <- environment()

  if (!identical(vars, character(0))) {
    for (i in vars) {
      tmp <- get0(x = i, envir = envir)
      if (inherits(tmp, "nlcom")) {
        fname <- paste("(", attr(tmp, "form"), ")")
        form <- gsub(pattern = i, replacement = fname, x = form, fixed = TRUE)
      }
    }
  }

  alevel <- 1 - alpha
  z <- .quaids_delta(object, form, level = alevel)

  cinterv <- z[c("lwr", "upr")]
  z <- z[c("est", "se")]

  tval <- z$est / z$se
  nE <- sum(object$n)
  kE <- sum(object$k)
  prob <- 2 * (1 - stats::pt(abs(tval), (nE * kE)))

  z <- cbind(z, tval, prob)
  colnames(z) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")

  attr(z, "rname")   <- if (missing(rname)) oform else rname
  attr(z, "form")    <- form
  attr(z, "oform")   <- oform
  attr(z, "Confint") <- cinterv
  class(z) <- "nlcom"
  z
}

#' Compute QUAIDS/AIDS elasticities
#'
#' Evaluates the post-estimation equations produced by `quaids_build_model()` -
#' expenditure elasticities, uncompensated and compensated price elasticities,
#' predicted shares and (Ray) covariate responsiveness - either at each
#' observation or at sample means, with optional delta-method standard errors.
#'
#' @param object A fitted demand system, e.g. from `quaids_from_stata()`, with
#'   the metadata attributes (`w`, `p`, `total_exp`, `zS`, `zF`, `ray`, `qua`,
#'   ...) set by that function.
#' @param post_est Character vector of quantities to compute: any of `"mu"`,
#'   `"ue"`, `"what"`, `"cue"`, `"eid"`.
#' @param usemean Logical. If `TRUE`, evaluate at sample (geometric for prices /
#'   expenditure) means; if `FALSE`, evaluate at every observation.
#' @param std_error Logical. If `TRUE` (and `usemean = TRUE`), attach
#'   delta-method standard errors.
#'
#' @return A data frame of elasticity estimates (with standard errors when
#'   requested).
#' @export
quaids_elasticities <- function(object, post_est = c("mu", "ue", "what", "cue", "eid"),
                                usemean = TRUE, std_error = TRUE) {

  # metadata
  data      <- object$data
  w         <- attr(object, "w")
  p         <- attr(object, "p")
  total_exp <- attr(object, "total_exp")
  zS        <- attr(object, "zS")
  zF        <- attr(object, "zF")
  alpha0    <- attr(object, "alpha0")
  log_price <- FALSE
  log_exp   <- attr(object, "log_exp")
  ray       <- attr(object, "ray")
  qua       <- attr(object, "qua")
  gamma_order <- attr(object, "gamma_order")
  if (is.null(gamma_order)) gamma_order <- "ji"

  if (!is.null(zS)) z <- zS
  if (!is.null(zF)) z <- zF
  if (!is.null(zS) && !is.null(zF)) z <- c(zS, zF)
  if (is.null(zS) && is.null(zF)) z <- NULL

  eqs <- quaids_build_model(w = w, p = p, total_exp = total_exp, alpha0 = alpha0,
                            log_price = log_price, log_exp = log_exp, qua = qua, ray = ray,
                            zS = zS, zF = zF, post_est = post_est, gamma_order = gamma_order)

  logmean <- function(x) exp(mean(log(x)))

  # ------------------------------------------------------------------
  # evaluate at every observation
  # ------------------------------------------------------------------
  if (!usemean) {
    eqns_lhs <- lapply(eqs, function(x) x[[2L]])
    eqns_rhs <- lapply(eqs, function(x) x[[3L]])
    vnam     <- sapply(eqns_lhs, as.character)

    data2 <- data.frame(data, as.list(stats::coef(object)))
    fit <- lapply(eqns_rhs, FUN = eval, envir = data2)
    fit <- lapply(fit, function(x) replace(x, is.infinite(x), NA))
    fit <- data.frame(fit)
    names(fit) <- vnam
    return(fit)
  }

  # ------------------------------------------------------------------
  # evaluate at means (no standard errors)
  # ------------------------------------------------------------------
  if (usemean && !isTRUE(std_error)) {
    eqns_lhs <- lapply(eqs, function(x) x[[2L]])
    eqns_rhs <- lapply(eqs, function(x) x[[3L]])
    vnam     <- sapply(eqns_lhs, as.character)

    wm <- sapply(w, function(x) mean(data[[x]], use.na = FALSE))
    pm <- sapply(p, function(x) mean(data[[x]], use.na = FALSE))
    xm <- sapply(total_exp, function(x) mean(data[[x]], use.na = FALSE))
    if (!log_price) pm <- sapply(p, function(x) logmean(data[[x]]))
    if (!log_exp)   xm <- sapply(total_exp, function(x) logmean(data[[x]]))

    ms <- data.frame(t(c(wm, pm, xm)), as.list(stats::coef(object)))
    if (!is.null(z)) {
      zm <- sapply(z, function(x) mean(data[[x]], use.na = FALSE))
      ms <- data.frame(t(c(wm, pm, xm, zm)), as.list(stats::coef(object)))
    }

    fit <- lapply(eqns_rhs, FUN = eval, envir = ms)
    fit <- lapply(fit, function(x) replace(x, is.infinite(x), NA))
    fit <- data.frame(fit)
    names(fit) <- vnam
    fit <- data.frame(Coef = names(fit), Estimate = t(fit), SE = NA, tvalue = NA, pvalue = NA)
    return(fit)
  }

  # ------------------------------------------------------------------
  # evaluate at means with delta-method standard errors
  # ------------------------------------------------------------------
  fit <- NULL

  wm <- sapply(w, function(x) mean(data[[x]], use.na = FALSE))
  pm <- sapply(p, function(x) mean(data[[x]], use.na = FALSE))
  xm <- sapply(total_exp, function(x) mean(data[[x]], use.na = FALSE))
  if (!log_price) pm <- sapply(p, function(x) logmean(data[[x]]))
  if (!log_exp)   xm <- sapply(total_exp, function(x) logmean(data[[x]]))

  ms <- data.frame(t(c(wm, pm, xm)))
  if (!is.null(z)) {
    zm <- sapply(z, function(x) mean(data[[x]], use.na = FALSE))
    ms <- data.frame(t(c(wm, pm, xm, zm)))
  }

  for (eq in eqs) {
    vars <- all.vars(eq[[3]])
    vars <- vars[!(vars %in% names(stats::coef(object)))]

    # substitute mean values for data variables (leave coefficients intact)
    for (i in vars) {
      eq <- gsub(pattern = paste0("(?<!_)", i, "(?!_)"),
                 replacement = ms[names(ms) == i],
                 x = eq, perl = TRUE)
    }

    fits <- .quaids_nlcom(object = object, form = eq[3], rname = eq[2])
    fit  <- rbind(fit, fits)
  }

  rownames(fit) <- sapply(eqs, function(x) x[[2]])
  fit <- as.data.frame(fit)
  names(fit) <- c("Estimate", "SE", "tvalue", "pvalue")
  fit$Coef <- rownames(fit)
  fit
}

# ==== Welfare / tidy ========================================================

#' Tidy QUAIDS coefficient table
#'
#' Assembles a data frame of estimated coefficients with standard errors,
#' t-values and two-sided p-values from a fitted demand-system object.
#'
#' @param object A fitted object with `coefficients`, a `cov` matrix and `data`.
#' @return A data frame with columns `Estimate`, `SE`, `Coef`, `tvalue`,
#'   `pvalue`.
#' @export
quaids_tidy_coefs <- function(object) {
  out <- data.frame(
    Estimate = object$coefficients,
    SE = sqrt(diag(as.matrix(object$cov))),
    Coef = names(object$coefficients)
  )
  out$tvalue <- abs(out$Estimate / out$SE)
  out$pvalue <- 2 * stats::pt(out$tvalue,
                              nrow(object$data) - length(object$coefficients) - 1,
                              lower.tail = FALSE)
  out
}

#' Compensating variation objective for a QUAIDS price/expenditure change
#'
#' Returns the squared difference between the indirect utility attained in a
#' baseline scenario (`P0`, `E0`) and a counterfactual scenario (`P1`, `E1`) when
#' the household budget is adjusted by `startv`. Intended to be passed to a
#' root-finder / optimiser (e.g. `nleqslv`, `optim`) that solves for the
#' compensating variation `startv` such that the objective is zero.
#'
#' @param startv Numeric budget adjustment (the quantity being solved for).
#' @param coef Named numeric vector of estimated QUAIDS coefficients
#'   (must include the `rho_*` demographic-scaling parameters).
#' @param data One-row data frame of the demographic variables referenced by the
#'   `rho_*` coefficients.
#' @param P0,P1 Numeric price vectors for the baseline and counterfactual.
#' @param E0,E1 Numeric price-index (or scenario) scalars for baseline and
#'   counterfactual.
#' @param M0 Numeric baseline household budget / expenditure.
#'
#' @return Numeric vector of squared utility differences (the objective to be
#'   minimised).
#' @note This routine assumes a QUAIDS specification with Ray (1983) demographic
#'   scaling and the quadratic term (i.e. `rho_*`, `lambda_*` and `eta_*`
#'   coefficients are present). Price-coefficient labels follow the `"ij"`
#'   ordering used historically by this welfare code.
#' @export
quaids_compensating_variation <- function(startv, coef, data,
                                          P0, P1, E0, E1, M0) {

  k <- length(P1)
  z <- gsub("rho_", "", names(coef)[grepl("rho_", names(coef))])

  pars   <- .quaids_params(k, z = z, qua = TRUE, ray = TRUE, gamma_order = "ij")
  beta   <- pars$beta
  lambda <- pars$lambda
  eta    <- pars$eta
  rho    <- pars$rho

  # Indirect utility for a given price/index/budget
  Fxn.utility <- function(data, coef, P, E, M) {
    log_price <- log(P)
    bofp <- paste("(", paste(paste("exp(", log_price, "*", beta, ")"), collapse = " * "), ")")
    m0z  <- paste("( 1 + ", paste(rho, "*", z, collapse = " + "), ")")
    etaz <- matrix(NA_character_, length(z), k)
    for (i in seq_len(k)) etaz[, i] <- paste0(eta[, i], "*", z)
    cpz  <- paste("(", paste(paste("exp(", log_price, "*", t(etaz), ")"), collapse = " * "), ")")
    utility <- stats::as.formula(paste("~(log(M) - log(", m0z, ") - log(", E, "))/((", bofp, ")*((", cpz, ")-1))"))
    utility <- lapply(X = utility, FUN = eval, envir = data.frame(data, as.list(coef), M = M))
    data.frame(utility = utility[[2]])
  }

  utility0 <- Fxn.utility(data = data, coef = coef, P = P0, E = E0, M = M0)
  utility1 <- Fxn.utility(data = data, coef = coef, P = P1, E = E1, M = M0 + startv)

  # first-order condition: squared utility gap
  c(t((utility0[] - utility1[])^2))
}
