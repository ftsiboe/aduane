# easi-core.R
# Exact Affine Stone Index (EASI) demand system for the aduane package.
# Assimilated from the `easi` package (jpmam1/easi, https://github.com/jpmam1/easi),
# which is licensed GPL; this port preserves that algorithm (iterated linear 3SLS
# via {systemfit}) and adds roxygen docs, snake_case names, and a quiet default.
#   * estimator   : easi_fit()            (was ft_easi)
#   * internal    : .easi_blocs()         (was intermediate.blocs)
#   * elasticities: easi_elasticities()   (was elastic)

#' Fit an Exact Affine Stone Index (EASI) demand system
#'
#' Estimates the EASI demand system (Lewbel & Pendakur 2009) by iterated linear
#' three-stage least squares via \code{systemfit}, with optional price-by-y,
#' demographic-by-y and price-by-demographic interactions.
#'
#' @param shares Numeric matrix of budget shares (n x k).
#' @param log_price Numeric matrix of log prices (n x k).
#' @param var_soc Optional numeric matrix of demographic variables, or `NULL`.
#' @param log_exp Numeric vector of log total expenditure.
#' @param y_power Integer; highest power of implicit utility y (default 1).
#' @param labels_share,labels_soc Optional labels for shares / demographics.
#' @param py_inter,zy_inter,pz_inter Logical; enable price-y, demographic-y and
#'   price-demographic interactions respectively.
#' @param interpz Integer vector selecting which demographic variables are
#'   interacted with prices.
#' @param solvetol Numeric solve tolerance passed to \code{systemfit}.
#' @param verbose Logical; if `TRUE`, print iteration progress (default `FALSE`).
#' @return An object of class \code{c("easi", "systemfit")}.
#' @references Lewbel, A. & Pendakur, K. (2009). Tricks with Hicks: The EASI
#'   demand system. \emph{American Economic Review}, 99(3), 827-863.
#' @seealso Adapted from the \code{easi} package (jpmam1/easi, GPL).
#' @importFrom stats predict reformulate formula
#' @export
easi_fit <- function(shares, log_price, var_soc = NULL, log_exp, y_power = 1,
                     labels_share = FALSE, labels_soc = FALSE,
                     py_inter = TRUE, zy_inter = TRUE, pz_inter = TRUE,
                     interpz = c(), solvetol = 1.11273e-36, verbose = FALSE) {
  
  if (!y_power) {
    ny <- 3
  } else ny <- y_power
  neq <- ncol(shares) - 1
  
  # Number of observations
  n <- length(log_exp)
  
  # Matrix of socio-demographic variables
  LABELS.Z <- c()
  
  if (is.null(var_soc)) {
    nsoc <- 0
    z <- NULL
  } else {
    nsoc <- ncol(var_soc)
    z <- matrix(0, n, nsoc)
    for (i in 1:nsoc) z[, i] <- var_soc[, i]
    for (i in 1:nsoc) LABELS.Z <- c(LABELS.Z, paste0("z", i))
    colnames(z) <- LABELS.Z
  }
  
  # Labels or names of the budget shares: s1 - sneq
  LABELS.W <- c()
  for (i in 1:(neq + 1)) LABELS.W <- c(LABELS.W, paste0("s", i))
  
  LABELS.P <- c()
  for (i in 1:(neq + 1)) LABELS.P <- c(LABELS.P, paste0("p", i))
  
  # Matrix of budget shares, 's', and the matrix of log_prices, 'p'
  s <- matrix(0, n, neq + 1)
  p <- matrix(0, n, neq + 1)
  for (i in 1:(neq + 1)) {
    s[, i] <- shares[, i]
    p[, i] <- log_price[, i]
  }
  colnames(s) <- LABELS.W
  colnames(p) <- LABELS.P
  
  # labels_share
  if (length(labels_share) == 1) {
    labels_share <- LABELS.W
  }
  
  # labels_price
  labels_price <- rep(0, neq + 1)
  for (i in 1:(neq + 1)) {
    labels_price[i] <- paste0("p", labels_share[i])
  }
  
  # labels_soc
  if (length(labels_soc) == 1) {
    labels_soc <- LABELS.Z
  }
  
  # interpz
  if (pz_inter) {
    #interpz <- ifelse(length(interpz), interpz, c(1:nsoc))
  }
  
  # Convergence criteria for iterated method. If model includes interactive
  # terms, we also define the the convergence variable (implicit utility or
  # parameter)
  interact <- ((zy_inter) || (py_inter) || (pz_inter))
  if (interact) {
    conv_param <- 1
    conv_y <- 0
    conv_crit <- 1e-06
  } else conv_crit <- 1e-06
  
  # Price normalisation: 'np[,i]-np[,neq]'
  np <- matrix(0, n, neq)
  for (i in 1:neq) np[, i] <- p[, i] - p[, neq + 1]
  
  LABELS.np <- c()
  for (i in 1:neq) {
    LABELS.np <- c(LABELS.np, paste0("np", i))
  }
  colnames(np) <- LABELS.np
  
  # Backup of price matrix 'np_backup' for future reference
  np_backup <- matrix(0, n, neq)
  for (i in 1:neq) np_backup[, i] <- np[, i]
  tempo <- c()
  for (i in 1:neq) tempo <- c(tempo, paste0("np", i, "_backup"))
  colnames(np_backup) <- tempo
  
  # Initialization of matrix Ap to 0
  Ap <- matrix(0, 1, neq + 1)
  for (i in 1:(neq + 1)) Ap[i] <- 0
  
  # Initialization of matrix Bp and vector pBp to 0
  if (interact) {
    Bp <- matrix(0, 1, neq + 1)
    for (i in 1:(neq + 1)) Bp[i] <- 0
    pBp <- 0
  }
  
  # Initialization of matrix pAp to 0
  pAp <- 0
  
  
  # Creation of interaction variables 'np[,i]*z[,j]'
  # Not all variables need to be interacted. Those we wish to interact with
  # prices will be specified by interpz=c(). For example, writing
  # interpz=c(1,2) means that we wish to interact the first two demographic
  # variables with the prices.
  
  if (pz_inter) {
    npz <- matrix(0, n, neq * length(interpz))
    for (i in 1:neq) {
      for (j in interpz) {
        npz[, match(j, interpz) + (i - 1) * length(interpz)] <- np[, i] *
          z[, j]
      }
    }
    
    # Creation of the names of the interaction variables 'np[,i]*z[,j]'
    tempo <- c()
    for (i in 1:neq) {
      for (j in interpz) {
        tempo <- c(tempo, paste0("np", i, "z", j))
      }
    }
    
    LABELS.npz <- tempo
    colnames(npz) <- tempo
    
    tempo <- c()
    for (j in interpz) {
      for (i in 1:neq) {
        tempo <- c(tempo, paste0("np", i, "z", j))
      }
    }
    LABELS.npz2 <- tempo
  } else npz <- LABELS.npz <- LABELS.npz2 <- c()
  
  
  # Computation of y_stone=x-p'w, and of the instrument, y_tilda=x-p'w^bar
  y_stone <- log_exp
  y_tilda <- log_exp
  
  mean_s <- matrix(0, n, neq + 1)
  for (i in 1:(neq + 1)) mean_s[, i] <- mean(s[, i])
  
  for (i in 1:(neq + 1)) {
    y_tilda <- y_tilda - mean_s[, i] * p[, i]
    y_stone <- y_stone - s[, i] * p[, i]
  }
  
  # Creation of y^i et y_inst^i
  y <- y_stone
  y_inst <- y_tilda
  
  YY <- matrix(0, n, ny)
  Yinst <- matrix(0, n, ny)
  for (i in 1:ny) {
    YY[, i] <- y^i
    Yinst[, i] <- y_inst^i
  }
  
  LABELS.YY <- c()
  LABELS.Yinst <- c()
  for (i in 1:ny) {
    LABELS.YY <- c(LABELS.YY, paste0("y", i))
    LABELS.Yinst <- c(LABELS.Yinst, paste0("y_inst", i))
  }
  
  colnames(YY) <- LABELS.YY
  colnames(Yinst) <- LABELS.Yinst
  
  # Creation of y*z and z*y_inst only if required.
  if (zy_inter) {
    yz <- matrix(0, n, nsoc)
    yzinst <- matrix(0, n, nsoc)
    for (i in 1:nsoc) {
      yz[, i] <- y * z[, i]
      yzinst[, i] <- y_inst * z[, i]
    }
    
    tempo <- c()
    tempo2 <- c()
    for (i in 1:nsoc) {
      tempo <- c(tempo, paste0("yz", i))
      tempo2 <- c(tempo2, paste0("yzinst", i))
    }
    
    colnames(yz) <- tempo
    colnames(yzinst) <- tempo2
  } else yz <- yzinst <- c()
  
  # Creation of y*p and y_inst*p only if required
  if (py_inter) {
    ynp <- matrix(0, n, neq)
    for (i in 1:neq) ynp[, i] <- y * np[, i]
    
    tempo <- c()
    for (i in 1:neq) tempo <- c(tempo, paste0("ynp", i))
    
    LABELS.ynp <- tempo
    colnames(ynp) <- tempo
    
    ynpinst <- matrix(0, n, neq)
    for (i in 1:neq) ynpinst[, i] <- y_inst * np[, i]
    
    tempo <- c()
    for (i in 1:neq) tempo <- c(tempo, paste0("ynpinst", i))
    
    colnames(ynpinst) <- tempo
  } else ynp <- ynpinst <- c()
  
  # List of covariates for each equation (labels_share)
  form5 <- c("cste")
  for (i in 1:ny) form5 <- c(form5, colnames(YY)[i])
  form6 <- form5
  for (i in 1:nsoc) form6 <- c(form6, colnames(z)[i])
  form7 <- form6
  if (zy_inter) {
    for (i in 1:nsoc) form7 <- c(form7, colnames(yz)[i])
  }
  form8 <- form7
  for (i in 1:neq) form8 <- c(form8, colnames(np)[i])
  form9 <- form8
  if (py_inter) {
    for (i in 1:neq) form9 <- c(form9, colnames(ynp)[i])
  }
  form10 <- form9
  if (pz_inter) {
    for (i in 1:(neq * length(interpz))) form10 <- c(form10, LABELS.npz2[i])
  }
  
  varlist <- form10
  
  # Number of variables per equation
  dim_varlist <- length(varlist)
  
  # Constraints of symmetry on price coefficients
  TT <- matrix(0, 2, neq * (neq - 1)/2)
  k <- 0
  for (i in 1:(neq - 1)) {
    for (j in ((i + 1):neq)) {
      k <- k + 1
      aa <- paste0("eq", i, "_np", j, "-", "eq", j, "_np", i, "=0")
      TT[1, k] <- aa
    }
  }
  TT <- t(TT)
  TT <- TT[, 1]
  
  # Constraints of symmetry on y*p coefficients only if required
  if (py_inter) {
    TT2 <- matrix(0, 2, neq * (neq - 1)/2)
    k <- 0
    for (i in 1:(neq - 1)) {
      for (j in ((i + 1):neq)) {
        k <- k + 1
        aa <- paste0("eq", i, "_ynp", j, "-", "eq", j, "_ynp", i, "=0")
        TT2[1, k] <- aa
      }
    }
    TT2 <- t(TT2)
    TT2 <- TT2[, 1]
  } else TT2 <- c()
  
  # Constraints of symmetry on p*z coefficients only if required
  if (pz_inter) {
    TT3 <- matrix(0, 2, neq * (length(interpz) * (neq - 1))/2)
    k <- 0
    
    for (t in interpz) {
      for (i in 1:(neq - 1)) {
        for (j in ((i + 1):neq)) {
          k <- k + 1
          aa <- paste0("eq", i, "_np", j, "z", t, "-", "eq", j, "_np", i,
                       "z", t, "=0")
          TT3[1, k] <- aa
        }
      }
    }
    TT3 <- t(TT3)
    TT3 <- TT3[, 1]
  } else TT3 <- c()
  
  # full list of constraints
  Rmat <- c(TT, TT2, TT3)
  
  # Creation of system of equations
  form1 <- c()
  for (i in 1:ny) form1 <- paste(form1, "+", colnames(YY)[i])
  form2 <- form1
  for (i in 1:nsoc) form2 <- paste(form2, "+", colnames(z)[i])
  form3 <- form2
  if (zy_inter) {
    for (i in 1:nsoc) form3 <- paste(form3, "+", colnames(yz)[i])
  }
  form4 <- form3
  for (i in 1:neq) form4 <- paste(form4, "+", colnames(np)[i])
  form5 <- form4
  if (py_inter) {
    for (i in 1:neq) form5 <- paste(form5, "+", colnames(ynp)[i])
  }
  form6 <- form5
  if (pz_inter) {
    for (i in 1:(neq * length(interpz))) {
      form6 <- paste(form6, "+", LABELS.npz2[i])
    }
  }
  
  
  system <- list()
  for (i in 1:neq) {
    system <- c(system, list(reformulate(termlabels = form6, response = as.character(paste("s",i,sep="")))))
  }
  
  # Creation of the list of instruments for the 3SLS estimation
  if (nsoc > 0) {
    tempo <- c()
    for (i in 1:nsoc) tempo <- c(tempo, paste0("z", i))
    colnames(z) <- tempo
  }
  
  form11 <- c()
  for (i in 1:nsoc) form11 <- paste(form11, "+", colnames(z)[i])
  form22 <- form11
  for (i in 1:neq) form22 <- paste(form22, "+", colnames(np)[i])
  form33 <- form22
  if (pz_inter) {
    for (i in 1:(neq * length(interpz))) {
      form33 <- paste(form33, "+", LABELS.npz2[i])
    }
  }
  form44 <- form33
  for (i in 1:ny) form44 <- paste(form44, "+", colnames(Yinst)[i])
  form55 <- form44
  if (zy_inter) {
    for (i in 1:nsoc) form55 <- paste(form55, "+", colnames(yzinst)[i])
  }
  form66 <- form55
  if (py_inter) {
    for (i in 1:neq) form66 <- paste(form66, "+", colnames(ynpinst)[i])
  }
  
  zlist <- form66
  zlist <- paste("~", zlist)
  
  
  # Creation of the internal database to estimate the complete system
  new.data <- new.data_dep <- data.frame(cbind(s, YY, z, yz, np, ynp, npz,
                                               Yinst, yzinst, ynpinst, np_backup))
  
  # Initialization of vectors and criteria before creating the instruments
  y <- y_stone
  y_backup <- y_stone
  y_old <- y_stone
  y_change <- 0
  crit_test <- 1
  iter <- 0
  conv_y <- 1
  ## TSIBOE
  # Creation of instruments (iterative linear 3sls)
  if (verbose) cat("\n", "*** Please wait during the creation of final instruments... *** ",
      "\n")
  while (crit_test > conv_crit) {
    
    iter <- iter + 1
    fit3sls <- systemfit::systemfit(system, "3SLS", inst = formula(zlist),
                                    data = new.data, restrict.matrix = Rmat,
                                    tol = 1e-3,
                                    methodResidCov = "geomean",
                                    centerResiduals = FALSE,
                                    residCovRestricted = TRUE,
                                    residCovWeighted = FALSE,
                                    method3sls = "GMM",
                                    singleEqSigma = NULL,
                                    useMatrix = TRUE,
                                    solvetol = solvetol,
                                    model = TRUE,
                                    x = FALSE,
                                    y = FALSE,
                                    z = FALSE )
    
    if (interact) {
      if (iter > 1)
        params_old <- params
    }
    
    params = fit3sls$coefficients
    
    pAp <- 0
    pBp <- 0
    y_old <- y
    
    
    if (!interact) {
      # ********* Predicted Values ********
      pred <- predict(fit3sls, new.data)
      shat <- matrix(0, n, neq)
      for (i in 1:neq) shat[, i] <- pred[, i]
      
      for (i in 1:neq) {
        new.data[, paste0("np", i)] <- 0
      }
      # ********* Predicted Values with p=0 and no interactions ********
      pred <- predict(fit3sls, new.data)
      shat_p0 <- matrix(0, n, neq)
      for (i in 1:neq) shat_p0[, i] <- pred[, i]
    }
    
    
    if (interact) {
      # ******** y^i = 1 *********
      for (j in 1:ny) new.data[, paste0("y", j)] <- 1
    }
    
    if (py_inter) {
      # ********* y*p = p ********
      for (j in 1:neq) new.data[, paste0("ynp", j)] <- new.data[,
                                                                paste0("np", j)]
    }
    
    if (zy_inter) {
      # ********* y*z = z ********
      for (j in 1:nsoc) new.data[, paste0("yz", j)] <- new.data[,
                                                                paste0("z", j)]
    }
    
    # ********* Predicted Values with y=1 and interactions ********
    pred <- predict(fit3sls, new.data)
    shat_y1 <- matrix(0, n, neq)
    for (i in 1:neq) shat_y1[, i] <- pred[, i]
    
    # ********* all p variables (p, p*z, p*y) are set to 0 ********
    for (i in 1:neq) {
      new.data[, paste0("np", i)] <- 0
      if (py_inter)
        new.data[, paste0("ynp", i)] <- 0
    }
    
    if (pz_inter) {
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- 0
        }
      }
    }
    
    # ********* Predicted Values with y=1 and p variables are set to 0 and
    # interactions********
    pred <- predict(fit3sls, new.data)
    shat_y1_p0 <- matrix(0, n, neq)
    for (i in 1:neq) shat_y1_p0[, i] <- pred[, i]
    
    # ******** p and p*z are restored ******** p=p_backup & p*z=p_backup*z *****
    for (i in 1:neq) {
      new.data[, paste0("np", i)] <- new.data[, paste0("np",
                                                       i, "_backup")]
    }
    
    if (pz_inter) {
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- new.data[, paste0("np",
                                                                   i, "_backup")] * new.data[, paste0("z", j)]
        }
      }
    }
    
    # ******** y variables and its interactions are set to 0 *********
    # y^i=y*p=y*z=0
    # ****
    if (interact) {
      for (i in 1:ny) new.data[, paste0("y", i)] <- 0
      
      if (py_inter) {
        for (i in 1:neq) new.data[, paste0("ynp", i)] <- 0
      }
      
      if (zy_inter) {
        for (i in 1:nsoc) new.data[, paste0("yz", i)] <- 0
      }
      
      
      # ******** Predicted Values with y=0 and its interactions ********
      pred <- predict(fit3sls, new.data)
      shat_y0 <- matrix(0, n, neq)
      for (i in 1:neq) shat_y0[, i] <- pred[, i]
      
      # *********** p variables are set to 0 *************
      for (i in 1:neq) {
        new.data[, paste0("np", i)] <- 0
        new.data[, paste0("ynp", i)] <- 0
      }
      
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- 0
        }
      }
      
      # ******** Predicted Values with p=0 and its interactions ****
      pred <- predict(fit3sls, new.data)
      shat_y0_p0 <- matrix(0, n, neq)
      for (i in 1:neq) shat_y0_p0[, i] <- pred[, i]
    }
    
    # *********** p variables are restored : p=p_backup
    for (i in 1:neq) {
      new.data[, paste0("np", i)] <- new.data[, paste0("np",
                                                       i, "_backup")]
    }
    
    # ********** Ap, pAp, Bp, pBp ******
    if (!interact) {
      shat_y0 <- shat
      shat_y0_p0 <- shat_p0
    }
    Ap <- matrix(0, n, neq)
    for (i in 1:neq) Ap[, i] <- shat_y0[, i] - shat_y0_p0[, i]
    
    pAp <- 0
    # ********** pAp=pAp+p*Ap ******
    for (i in 1:neq) pAp <- pAp + new.data[, paste0("np", i)] * Ap[,
                                                                   i]
    
    if (interact) {
      Bp <- matrix(0, n, neq)
      for (i in 1:neq) Bp[, i] <- shat_y1[, i] - shat_y1_p0[, i] - (shat_y0[,
                                                                            i] - shat_y0_p0[, i])
      
      pBp <- 0
      # ********** pBp=pBp+p*Bp ******
      for (i in 1:neq) pBp <- pBp + new.data[, paste0("np", i)] *
        Bp[, i]
    } else Bp <- pBp <- 0
    
    
    pAp <- round(1e+06 * pAp + 0.5)/1e+06
    pBp <- round(1e+06 * pBp + 0.5)/1e+06
    
    # ********* Update of y *****
    y <- (y_stone + 0.5 * pAp)/(1 - 0.5 * pBp)
    
    # ********* Update of y^i *****
    for (i in 1:ny) new.data[, paste0("y", i)] <- y^i
    
    if (zy_inter) {
      # ********* Update of y*z *****
      for (i in 1:nsoc) new.data[, paste0("yz", i)] <- y * new.data[,
                                                                    paste0("z", i)]
    }
    
    if (py_inter) {
      # ********* y*p=y*p_backup ***********
      for (i in 1:neq) new.data[, paste0("ynp", i)] <- y * new.data[,
                                                                    paste0("np", i, "_backup")]
    }
    
    if (pz_inter) {
      # ********* z*p=z*p_backup ***********
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- new.data[, paste0("np",
                                                                   i, "_backup")] * new.data[, paste0("z", j)]
        }
      }
    }
    
    if (interact) {
      # ********* Update of crit_test if conv_param=1 *******
      if ((iter > 1) & (conv_param == 1)) {
        params_change <- (params - params_old)
        crit_test <- sum(params_change^2)
      }
    }
    
    # ********* Update of y_change ********
    y_change <- abs(y - y_old)
    
    # ********* Update of crit_test if conv_y=1 *******
    if (conv_y == 1)
      crit_test <- max(y_change)
    
    # ********* Update of crit_test if conv_y=1 (no interactions) *******
    if (!interact)
      crit_test <- max(y_change)
    
    # ********* After the first iteration, conv_param replace conv_y *******
    conv_y <- 0
    
    # ********* Interface => convergence *******
    if (verbose) cat("iteration = ", iter, "\n")
    if (verbose) cat("crit_test = ", crit_test, "\n")
    
    # ********* Creation of instruments yinst yinst*p and yinst*z *****
    y_inst <- (y_tilda + 0.5 * pAp)/(1 - 0.5 * pBp)
    Yinst <- matrix(0, n, ny)
    for (i in 1:ny) {
      Yinst[, i] <- y_inst^i
    }
    
    if (py_inter) {
      # ********* ypinst = y_inst*p **********
      for (i in 1:neq) new.data[, paste0("ynpinst", i)] <- y_inst *
          new.data[, paste0("np", i)]
    }
    
    if (zy_inter) {
      # ********* yzinst = y_inst*z **********
      for (i in 1:nsoc) new.data[, paste0("yzinst", i)] <- y_inst *
          new.data[, paste0("z", i)]
    }
    
  }
  
  # Final estimate with previous instruments
  new.data <- new.data_dep
  
  # *** Initialization of vectors, parameters and criteria *****
  if (interact) {
    y_old <- y
  } else y_old <- y_stone
  y_change <- 0
  iter <- 0
  crit_test <- 1
  
  if (verbose) cat("\n", "*** Creation of final instruments successfully completed... ***",
      "\n")
  if (verbose) cat("\n", "*** Please wait during the estimation... ***", "\n")
  while (crit_test > conv_crit) {
    iter <- iter + 1
    fit3sls <- systemfit::systemfit(system, "3SLS", inst = formula(zlist),
                                    data = new.data, restrict.matrix = Rmat,
                                    tol = 1e-3,
                                    methodResidCov = "geomean",
                                    centerResiduals = FALSE,
                                    residCovRestricted = TRUE,
                                    residCovWeighted = FALSE,
                                    method3sls = "GMM",
                                    singleEqSigma = NULL,
                                    useMatrix = TRUE,
                                    solvetol = solvetol,
                                    model = TRUE,
                                    x = FALSE,
                                    y = FALSE,
                                    z = FALSE)
    
    if (interact) {
      if (iter > 1)
        params_old <- params
    }
    
    params = fit3sls$coefficients
    
    pAp <- 0
    pBp <- 0
    y_old <- y
    
    if (!interact) {
      # ********* Predicted Values ********
      pred <- predict(fit3sls, new.data)
      shat <- matrix(0, n, neq)
      for (i in 1:neq) shat[, i] <- pred[, i]
      
      for (i in 1:neq) {
        new.data[, paste0("np", i)] <- 0
      }
      
      # ********* Predicted Values with p=0 and no interactions ********
      pred <- predict(fit3sls, new.data)
      shat_p0 <- matrix(0, n, neq)
      for (i in 1:neq) shat_p0[, i] <- pred[, i]
    }
    
    if (interact) {
      # ******** y^i = 1 *********
      for (j in 1:ny) new.data[, paste0("y", j)] <- 1
    }
    
    if (py_inter) {
      # ********* y*p = p ********
      for (j in 1:neq) new.data[, paste0("ynp", j)] <- new.data[,
                                                                paste0("np", j)]
    }
    
    if (zy_inter) {
      # ********* y*z = z ********
      for (j in 1:nsoc) new.data[, paste0("yz", j)] <- new.data[,
                                                                paste0("z", j)]
    }
    
    # ********* Predicted Values with y=1 and interactions ********
    pred <- predict(fit3sls, new.data)
    shat_y1 <- matrix(0, n, neq)
    for (i in 1:neq) shat_y1[, i] <- pred[, i]
    
    # ********* all p variables (p, p*z, p*y) are set to 0 ********
    for (i in 1:neq) {
      new.data[, paste0("np", i)] <- 0
      if (py_inter)
        new.data[, paste0("ynp", i)] <- 0
    }
    
    if (pz_inter) {
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- 0
        }
      }
    }
    
    # ********* Predicted Values with y=1 and p variables are set to 0 and
    # interactions********
    pred <- predict(fit3sls, new.data)
    shat_y1_p0 <- matrix(0, n, neq)
    for (i in 1:neq) shat_y1_p0[, i] <- pred[, i]
    
    # ******** p and p*z are restored ******** p=p_backup & p*z=p_backup*z *****
    for (i in 1:neq) {
      new.data[, paste0("np", i)] <- new.data[, paste0("np",
                                                       i, "_backup")]
    }
    
    if (pz_inter) {
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- new.data[, paste0("np",
                                                                   i, "_backup")] * new.data[, paste0("z", j)]
        }
      }
    }
    
    # ******** y variables and its interactions are set to 0 *********
    # y^i=y*p=y*z=0
    # ****
    if (interact) {
      for (i in 1:ny) new.data[, paste0("y", i)] <- 0
      
      if (py_inter) {
        for (i in 1:neq) new.data[, paste0("ynp", i)] <- 0
      }
      
      if (zy_inter) {
        for (i in 1:nsoc) new.data[, paste0("yz", i)] <- 0
      }
      
      # ******** Predicted Values with y=0 and its interactions ********
      pred <- predict(fit3sls, new.data)
      shat_y0 <- matrix(0, n, neq)
      for (i in 1:neq) shat_y0[, i] <- pred[, i]
      
      # *********** p variables are set to 0 *************
      for (i in 1:neq) {
        new.data[, paste0("np", i)] <- 0
        new.data[, paste0("ynp", i)] <- 0
      }
      
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- 0
        }
      }
      
      # ******** Predicted Values with p=0 and its interactions ****
      pred <- predict(fit3sls, new.data)
      shat_y0_p0 <- matrix(0, n, neq)
      for (i in 1:neq) shat_y0_p0[, i] <- pred[, i]
    }
    
    # *********** p variables are restored : p=p_backup
    for (i in 1:neq) {
      new.data[, paste0("np", i)] <- new.data[, paste0("np",
                                                       i, "_backup")]
    }
    
    # ********** Ap, pAp, Bp, pBp ******
    if (!interact) {
      shat_y0 <- shat
      shat_y0_p0 <- shat_p0
    }
    Ap <- matrix(0, n, neq)
    for (i in 1:neq) Ap[, i] <- shat_y0[, i] - shat_y0_p0[, i]
    
    pAp <- 0
    # ********** pAp=pAp+p*Ap ******
    for (i in 1:neq) pAp <- pAp + new.data[, paste0("np", i)] * Ap[,
                                                                   i]
    
    if (interact) {
      Bp <- matrix(0, n, neq)
      for (i in 1:neq) Bp[, i] <- shat_y1[, i] - shat_y1_p0[, i] - (shat_y0[,
                                                                            i] - shat_y0_p0[, i])
      
      pBp <- 0
      # ********** pBp=pBp+p*Bp ******
      for (i in 1:neq) pBp <- pBp + new.data[, paste0("np", i)] *
        Bp[, i]
    } else Bp <- pBp <- 0
    
    
    pAp <- round(1e+06 * pAp + 0.5)/1e+06
    pBp <- round(1e+06 * pBp + 0.5)/1e+06
    
    # ********* Update of y *****
    y <- (y_stone + 0.5 * pAp)/(1 - 0.5 * pBp)
    
    # ********* Update of y^i *****
    for (i in 1:ny) new.data[, paste0("y", i)] <- y^i
    
    if (zy_inter) {
      # ********* Update of y*z *****
      for (i in 1:nsoc) new.data[, paste0("yz", i)] <- y * new.data[,
                                                                    paste0("z", i)]
    }
    
    if (py_inter) {
      # ********* y*p=y*p_backup ***********
      for (i in 1:neq) new.data[, paste0("ynp", i)] <- y * new.data[,
                                                                    paste0("np", i, "_backup")]
    }
    
    if (pz_inter) {
      # ********* z*p=z*p_backup ***********
      for (i in 1:neq) {
        for (j in interpz) {
          new.data[, paste0("np", i, "z", j)] <- new.data[, paste0("np",
                                                                   i, "_backup")] * new.data[, paste0("z", j)]
        }
      }
    }
    
    if (interact) {
      # ********* Update of crit_test if conv_param=1 *******
      if ((iter > 1) & (conv_param == 1)) {
        params_change <- (params - params_old)
        crit_test <- sum(params_change^2)
      }
    }
    
    # ********* Update of y_change ********
    y_change <- abs(y - y_old)
    
    # ********* Update of crit_test if conv_y=1 *******
    if (conv_y == 1)
      crit_test <- max(y_change)
    
    # ********* Update of crit_test if conv_y=1 (no interactions) *******
    if (!interact)
      crit_test <- max(y_change)
    
    # ********* After the first iteration, conv_param replace conv_y *******
    conv_y <- 0
    
    # ********* Interface => convergence *******
    if (verbose) cat("iteration = ", iter, "\n")
    if (verbose) cat("crit_test = ", crit_test, "\n")
    
  }
  if (verbose) cat("\n", "*** Estimation successfully completed ***", "\n")
  # ********* final estimate ****************
  fit3sls <- systemfit::systemfit(system, "3SLS", inst = formula(zlist),
                                  data = new.data, restrict.matrix = Rmat,
                                  tol = 1e-3,
                                  methodResidCov = "geomean",
                                  centerResiduals = FALSE,
                                  residCovRestricted = TRUE,
                                  residCovWeighted = FALSE,
                                  method3sls = "GMM",
                                  singleEqSigma = NULL,
                                  useMatrix = TRUE,
                                  solvetol = solvetol,
                                  model = TRUE,
                                  x = FALSE,
                                  y = FALSE,
                                  z = FALSE) 
  
  # Calculation of w_j
  W = matrix(0, n, neq)
  for (i in 1:neq) W[, i] <- predict(fit3sls)[, i]
  
  colnames(W) <- labels_share[1:neq]
  
  
  # Preparation of the display of results
  VARS = c("Constante")
  for (i in 1:ny) VARS <- c(VARS, paste0("y^", i))
  for (i in 1:nsoc) VARS <- c(VARS, labels_soc[i])
  if (zy_inter)
    for (i in 1:nsoc) VARS <- c(VARS, paste0("y*", labels_soc[i]))
  for (i in 1:neq) VARS <- c(VARS, labels_price[i])
  if (py_inter) {
    for (i in 1:neq) VARS <- c(VARS, paste0("y*", labels_price[i]))
  }
  if (pz_inter) {
    for (i in interpz) {
      for (j in 1:neq) {
        VARS <- c(VARS, paste0(labels_soc[i], "*", labels_price[j]))
      }
    }
  }
  
  VARS2 <- c("~")
  for (i in 1:length(VARS)) VARS2 <- paste(VARS2, "+", VARS[i])
  
  if (nsoc > 0) {
    tempo <- c()
    for (i in 1:nsoc) tempo <- c(tempo, paste0("z", i))
    colnames(z) <- tempo
  }
  
  form11 <- c()
  for (i in 1:nsoc) form11 <- c(form11, labels_soc[i])
  form22 <- form11
  for (i in 1:neq) form22 <- c(form22, labels_price[i])
  form33 <- form22
  if (pz_inter) {
    for (i in interpz) {
      for (j in 1:neq) {
        form33 <- c(form33, paste0(labels_soc[i], "*", labels_price[j]))
      }
    }
  }
  form44 <- form33
  for (i in 1:ny) form44 <- c(form44, paste0("inst_y^", i))
  form55 <- form44
  if (zy_inter) {
    for (i in 1:nsoc) {
      form55 <- c(form55, paste0("inst_y*", labels_soc[i]))
    }
  }
  form66 <- form55
  if (py_inter) {
    for (i in 1:neq) form66 <- c(form66, paste0("y*", labels_price[i]))
  }
  
  VARINST <- form66
  
  VARINST2 <- c("~")
  for (i in 1:length(VARINST)) VARINST2 <- paste(VARINST2, "+", VARINST[i])
  
  a = summary(fit3sls)
  for (i in 1:neq) {
    a$eq[[i]][1] <- labels_share[i]
    rownames(a$eq[[i]][8][[1]]) <- VARS
    a$eq[[i]][3] <- VARS2
    a$eq[[i]][4] <- VARINST2
  }
  
  Residuals = summary(fit3sls)$residuals
  colnames(Residuals) <- labels_share[1:neq]
  
  
  
  # The EASI function returns 'Result', an object of class 'easi', namely a list
  # of results that includes:
  # - Residuals
  # - The covariance matrix of estimated parameters
  # - The matrix of the fitted budget shares
  # - a summary of the result (a)
  # - the implicit utility (y)
  # - the list of all variables
  # - others objects used in the estimation : var_soc (demographic variables),
  # shares (matrix of budget shares), log_price (matrix of prices), neq (number
  # of equations without the last equation), y_power (hightest # power of y),
  # nsoc (number of demographic variables), interact (a dummy equal to one if
  # there are interaction), py_inter (a dummy equal to one if there are
  # interactions between Prices and y, pz_inter (a dummy equal to one if there
  # are interactions between Prices and demographic variables, zy_inter (a dummy
  # equal to one if there are interactions # between demographics and y, interpz
  # (that allows to choose the variables Z to crossed with the price), fit3sls
  # (object of class systemfit), log_exp (the logaritm of total expenditure),
  # labels_price (the names of prices), labels_soc (the names of demographic
  # variables), labels (the names of budget shares), dim_varlist (nombre de
  # variables)
  
  result <- list(
    Residuals = Residuals,
    CoefCov = summary(fit3sls)$coefCov,
    fitted.w = W,
    summary = a,
    y = y,
    varlist = varlist,
    var_soc = var_soc,
    shares = shares,
    log_price = log_price,
    neq = neq,
    y_power = ny,
    nsoc = nsoc,
    interact = interact,
    py_inter = py_inter,
    zy_inter = zy_inter,
    pz_inter = pz_inter,
    interpz = interpz,
    fit3sls = fit3sls,
    log_exp = log_exp,
    labels_price = labels_price,
    labels_soc = labels_soc,
    labels_share = labels_share,
    dim_varlist = dim_varlist,
    VARS = VARS)
  class(result) <- c("easi", "systemfit")
  return(result)
}


#' Recover EASI coefficient blocks and implicit utility
#'
#' Internal helper that reconstructs the price / demographic / expenditure
#' coefficient blocks and the implicit utility `y` from a fitted EASI object.
#' @keywords internal
#' @noRd
.easi_blocs <- function(object, log_price = NULL, var_soc = NULL, log_exp = NULL) {

  shares <- object$shares
  fit3sls <- object$fit3sls
  neq <- object$neq
  y_power <- object$y_power
  nsoc <- object$nsoc
  interact <- object$interact
  py_inter <- object$py_inter
  zy_inter <- object$zy_inter
  pz_inter <- object$pz_inter
  interpz <- object$interpz
  
  # Use values from object by default
  if (is.null(log_price)) log_price <- object$log_price
  if (is.null(var_soc)) var_soc <- object$var_soc
  if (is.null(log_exp)) log_exp <- object$log_exp
  
  n <- length(log_exp)
  
  # ** Recovery of the estimated coefficients***
  Estimates <- summary(fit3sls)$coefficients
  
  coef = Estimates[, 1]
  n <- length(log_exp)
  
  
  # Labels or names of the equations:
  noms <- c()
  for (i in 1:neq) noms <- c(noms, paste0("eq", i))
  
  # ***** new price Matrix *******
  P = log_price
  
  
  # **** new sociodemographic matrix *****
  Z = cbind(rep(1, n), var_soc)
  
  # **** Budget shares matrix *******
  w = matrix(0, n, neq + 1)
  for (i in 1:(neq + 1)) w[, i] <- shares[, i]
  
  
  # Recovery of coefficients for the variables p and p * z
  # Note: the first element of Z is a constant to capture the direct price
  # effects
  
  my.array <- array(0, dim = c(nsoc + 1, (neq + 1), (neq + 1)))
  
  # Step 1: Recovery of coefficients of p variables
  a0 <- matrix(0, neq, neq)
  for (i in 1:neq) {
    for (j in 1:neq) {
      a0[i, j] <- coef[paste0("eq", i, "_np", j)]
      my.array[1, j, i] <- a0[i, j]
    }
  }
  my.array[1, 1:neq, neq + 1] <- 0 - apply(a0, 2, sum)
  
  for (i in 1:neq) {
    my.array[1, neq + 1, i] <- my.array[1, i, neq + 1]
  }
  my.array[1, neq + 1, neq + 1] <- 0 - sum(my.array[1, 1:neq, neq + 1])
  
  # Step 2: Recovery of coefficients of p*z variables only if required
  if (pz_inter) {
    for (i in 1:neq) {
      for (j in interpz) {
        for (k in 1:neq) {
          my.array[j + 1, k, i] <- coef[paste0("eq", i, "_np", k, "z",
                                               j)]
        }
      }
    }
  }
  
  for (t in interpz) {
    for (i in 1:neq) {
      for (j in 1:neq) {
        my.array[t + 1, i, neq + 1] <- my.array[t + 1, i, neq + 1] -
          my.array[t + 1, i, j]
      }
    }
  }
  
  for (t in interpz) {
    for (i in 1:neq) {
      my.array[t + 1, neq + 1, i] <- my.array[t + 1, i, neq + 1]
    }
  }
  
  for (t in interpz) {
    for (i in 1:neq) {
      my.array[t + 1, neq + 1, neq + 1] <- my.array[t + 1, neq + 1, neq + 1]
      - my.array[t + 1, neq + 1, i]
    }
  }
  
  # construction of the sum 'sum_j sum_k sum_t a_jkt z_t p_j p_k'
  # (calculation of y)
  # 'EASI made EASIER' (PENDAKUR 2008 - page 11 formula 22)
  a <- my.array
  tot = 0
  for (j in 1:neq) {
    for (k in 1:neq) {
      for (t in c(1:(nsoc + 1))) {
        tempo <- a[t, k, j] * P[, k] * P[, j] * Z[, t]
        tot <- tot + tempo
      }
    }
  }
  
  # Recovery of coefficients of p*y variables only if required
  bjk = matrix(0, neq + 1, neq + 1)
  tot2 = 0
  if (py_inter) {
    for (i in 1:neq) {
      for (j in 1:neq) {
        bjk[j, i] <- coef[paste0("eq", i, "_ynp", j)]
      }
    }
    
    for (j in 1:neq) {
      bjk[j, neq + 1] <- 0 - sum(bjk[j, 1:neq])
    }
    
    for (j in 1:neq) {
      bjk[neq + 1, j] <- bjk[j, neq + 1]
    }
    
    bjk[neq + 1, neq + 1] <- 0 - sum(bjk[neq + 1, 1:neq])
    
    colnames(bjk) <- c(noms, "Others")
    
    # construction of the sum 'sum_j sum_k b_jk p_j p_k' (calculation of y)
    # 'EASI made EASIER' (PENDAKUR 2008 - page 11 formula 22)
    for (j in 1:neq) {
      for (k in 1:neq) {
        tempo <- bjk[j, k] * P[, j] * P[, k]
        tot2 <- tot2 + tempo
      }
    }
  }
  
  # construction of the sum 'sum_j w_j p_j' (calculation of y)
  # 'EASI made EASIER' (PENDAKUR 2008 - page 11 formula 22)
  tot0 = 0
  for (j in 1:neq) {
    tempo <- w[, j] * P[, j]
    tot0 <- tot0 + tempo
  }
  
  # Recovery of coefficients of y^r variables (calculation of w_j)
  bjr = matrix(0, y_power, neq + 1)
  for (i in 1:neq) {
    for (j in 1:y_power) {
      bjr[j, i] <- coef[paste0("eq", i, "_y", j)]
    }
  }
  
  for (j in 1:y_power) {
    bjr[j, neq + 1] <- 0 - sum(bjr[j, 1:neq])
  }
  
  colnames(bjr) <- c(noms, "others")
  
  # Recovery of coefficients of z variables (calculation of w_j)
  gjt = matrix(0, nsoc, neq + 1)
  if (nsoc) {
    for (i in 1:neq) {
      for (j in 1:nsoc) {
        gjt[j, i] <- coef[paste0("eq", i, "_z", j)]
      }
    }
    
    for (j in 1:nsoc) {
      gjt[j, neq + 1] <- 0 - sum(gjt[j, 1:neq])
    }
  }
  
  colnames(gjt) <- c(noms, "others")
  
  # Calculation of y 'EASI made EASIER' (PENDAKUR 2008 - page 11 formula 22)
  y <- (log_exp - tot0 + 1/2 * tot)
  if (interact) {
    y <- y/(1 - 1/2 * tot2)
  }
  
  # Recovery of coefficients of y*z variables (calculation of w_j) only if
  # required
  hjt = matrix(0, nsoc, neq + 1)
  if (zy_inter) {
    for (i in 1:neq) {
      for (j in 1:nsoc) {
        hjt[j, i] <- coef[paste0("eq", i, "_yz", j)]
      }
    }
    
    for (j in 1:nsoc) {
      hjt[j, neq + 1] <- 0 - sum(hjt[j, 1:neq])
    }
  }
  colnames(hjt) <- c(noms, "others")
  
  # Recovery of the constants (calculation of w_j)
  cc = c()
  for (i in 1:neq) {
    cc = cbind(cc, coef[paste0("eq", i, "_(Intercept)")])
  }
  
  cc = cbind(cc, 1 - sum(cc))
  
  colnames(cc) <- c(noms, "others")
  
  result <- list(
    bjk = bjk,
    bjr = bjr,
    cc = cc,
    gjt = gjt,
    hjt = hjt,
    noms = noms,
    my.array = my.array,
    P = P,
    tot = tot,
    tot0 = tot0,
    tot2 = tot2,
    w = w,
    y = y,
    Z = Z
  )
  
  return(result)
}


#' EASI elasticities (price, income and demographics)
#'
#' Computes price, income and/or demographic elasticities (with optional
#' delta-method standard errors) from a fitted \code{easi_fit()} object.
#'
#' @param object An EASI fit returned by \code{easi_fit()}.
#' @param type Character vector; any of `"price"`, `"income"`, `"demographics"`.
#' @param std_error Logical; if `TRUE`, also return delta-method standard errors.
#' @return A named list of elasticity matrices (and standard errors when
#'   requested).
#' @importFrom stats median quantile predict
#' @export
easi_elasticities <- function(object, type = c("price", "income", "demographics"),
                              std_error = FALSE) {
  # Calculate elasticities from an EASI result
  #
  # Args:
  #   object: an EASI results object, returned by easi()
  #   type: a vector including any of the values "price", "income" and/or
  #         "demographics". The corresponding elasticities are computed and
  #         returned.
  #   sd: if TRUE (default: FALSE), the standard deviations of the
  #       quantities are also returned.
  #
  # Returns:
  #   A list with some or all of the following names:
  #
  #   Price
  #
  #   EP: semi-elasticities of budget shares in respect to log_prices.
  #   EP_SE: standard deviations of semi-elasticities of budget shares in
  #          respect to log_prices.
  #   EPS: matrix of compensated quantity derivatives with respect to unlogged
  #        log_prices.
  #   EPQ: compensated (good-specific) expenditures with respect to log_prices.
  #   ELASTPRICE: elasticities of quantities in respect to log_prices.
  #   ELASTPRICE_SE: standard deviations of elasticities of quantities in
  #                  respect to log_prices.
  #
  #   Income
  #
  #   ELASTINCOME: elasticities of quantities in respect to income, mean across
  #                all observations.
  #   ELASTINCOME_SE: standard deviations of elasticities of quantities in
  #                   respect to income.
  #   qty.income: elasticities of quantities in respect to income, all
  #               observations.
  #   qty.income.pctile: median of qty.income within each percentile of log
  #                      total expenditure.
  #   ER: semi-elasticities of budget shares in respect to real expenditures,
  #       mean across all observations.
  #   share.income: semi-elasticities of budget shares in respect to real
  #                 expenditures, all observations.
  #   share.income.pctile: median of share.income within each percentile of log
  #                        total expenditure.
  #
  #   Demographics
  #
  #   ER_SE: standard deviations of semi-elasticities of budget shares in
  #          respect to real expenditures.
  #   EZ: semi-elasticities of budget shares in respect to demographics.
  #   EZ_SE: standard deviations of semi-elasticities of budget shares in
  #          respect to demographics.
  # Keep.List<-c("Keep.List",ls());rm(list= ls()[!(ls() %in% c(Keep.List))]);type="income";sd=TRUE;library(rio);library(easi)
  type <- type[type %in% c("price", "income", "demographics")]
  
  if (length(type) == 0) {
    return(list())
  }
  
  result <- list()
  
  fit3sls <- object$fit3sls
  varlist <- object$varlist
  var_soc <- object$var_soc
  shares <- object$shares
  log_price <- object$log_price
  neq <- object$neq
  y_power <- object$y_power
  nsoc <- object$nsoc
  interact <- object$interact
  py_inter <- object$py_inter
  zy_inter <- object$zy_inter
  pz_inter <- object$pz_inter
  interpz <- object$interpz
  log_exp <- object$log_exp
  labels_price <- object$labels_price
  labels_soc <- object$labels_soc
  labels_share <- object$labels_share
  
  n <- length(log_exp)
  
  temp <- .easi_blocs(object)
  my.array <- temp$my.array
  tot <- temp$tot
  tot2 <- temp$tot2
  tot0 <- temp$tot0
  bjk <- temp$bjk
  P <- temp$P
  w <- temp$w
  Z <- temp$Z
  bjr <- temp$bjr
  gjt <- temp$gjt
  hjt <- temp$hjt
  cc <- temp$cc
  noms <- object$noms
  lnx <- object$log_exp
  y <- object$y
  
  if ("price" %in% type) {
    # Calculation of log_price elasticities
    # *** semi-elasticities with respect to log_prices
    # page 13 formula 23 EASI made EASIER (Pendakur 2008)
    EP <- matrix(0, neq + 1, neq + 1)
    a <- my.array
    for (i in 1:(neq + 1)) {
      for (k in 1:(neq + 1)) {
        tot10 <- 0
        for (t in (1:(nsoc + 1))) {
          tempo <- a[t, k, i] * Z[, t]
          tot10 <- tot10 + tempo
        }
        tot10 <- tot10 + bjk[k, i] * y
        EP[k, i] <- mean(tot10)
      }
    }
    
    colnames(EP) <- rownames(EP) <- c(labels_price[1:neq], "pothers")
    result$EP <- EP
    
    # Calculation of standard deviations of log_price elasticities (Delta
    # method) if EPDELTA=TRUE
    if (std_error) {
      ttt <- colnames(summary(fit3sls)$coefCov)
      EP_SE <- matrix(0, neq + 1, neq + 1)
      ELASTPRICE_SE <- matrix(0, neq + 1, neq + 1)
      for (i in 1:neq) {
        for (j in 1:neq) {
          tt <- paste0("eq", i, "_np", j)
          
          if (pz_inter) {
            for (t in interpz) {
              tt <- c(tt, paste0("eq", i, "_np", j, "z", t))
            }
          }
          
          if (py_inter) {
            tt <- c(tt, paste0("eq", i, "_ynp", j))
          }
          
          tnum <- match(tt, ttt)
          
          DD <- summary(fit3sls)$coefCov[tnum, tnum]
          
          MAT <- Z[, 1]
          if (pz_inter)
            MAT <- cbind(MAT, Z[, interpz + 1])
          if (py_inter)
            MAT <- cbind(MAT, y)
          
          # TODO apply the same optimization as in engel.R
          EP_SE[i, j] <- median(sqrt(diag(as.matrix(MAT) %*% as.matrix(DD) %*%
                                            t(as.matrix(MAT)))))
          ELASTPRICE_SE[i, j] <- EP_SE[i, j]/mean(shares[, j])
          rm(DD)
        }
      }
      
      EP_SE[neq + 1, 1:neq] <- sqrt(apply(EP_SE[1:neq, 1:neq]^2, 1, sum))
      EP_SE[, neq + 1] <- EP_SE[neq + 1, ]
      EP_SE[neq + 1, neq + 1] <- sqrt(sum(EP_SE[neq + 1, 1:neq]))
      
      for (i in (1:(neq + 1))) {
        ELASTPRICE_SE[i, neq + 1] <- EP_SE[i, neq + 1]/mean(shares[, neq +
                                                                     1])
      }
      
      ELASTPRICE_SE[neq + 1, 1:neq] <- ELASTPRICE_SE[1:neq, neq + 1]
      ELASTPRICE_SE[neq + 1, neq + 1] <- sqrt(sum(ELASTPRICE_SE[1:neq, neq +
                                                                  1]))
      
      
      colnames(ELASTPRICE_SE) <- rownames(ELASTPRICE_SE) <- colnames(EP_SE) <-
        rownames(EP_SE) <- c(labels_price[1:neq], "pothers")
      
      result$EP_SE <- EP_SE
      result$ELASTPRICE_SE <- ELASTPRICE_SE
    }
    
    # Normalised Slutsky matrix
    # matrix of compensated quantity derivatives with respect to unlogged
    # log_prices)
    # own-log_price Slutsky terms in Pendakur page 849 'Tricks with Hicks : The
    # EASI demand system' (Lewbel & Pendakur 2008)
    EPS <- EP + apply(shares[, 1:(neq + 1)], 2, mean) %*%
      t(apply(shares[, 1:(neq + 1)], 2, mean)) -
      matrix(diag(apply(shares[, 1:(neq + 1)], 2, mean)),
             neq + 1, neq + 1)
    colnames(EPS) <- rownames(EPS) <- c(labels_price[1:neq], "pothers")
    result$EPS <- EPS
    
    # Compensated (good-specific) expenditures elasticities with respect to
    # log_prices
    # own-log_price Quant elast in Pendakur page 849 'Tricks with Hicks
    # : The EASI demand system' (Lewbel & Pendakur 2008)
    # TODO apply the same optimization as in engel.R
    EPQ <- solve(diag(apply(shares[, 1:(neq + 1)], 2, mean))) %*%
      (EP + apply(shares[, 1:(neq + 1)], 2, mean) %*%
         t(apply(shares[, 1:(neq + 1)], 2, mean)))
    colnames(EPQ) <- rownames(EPQ) <- c(labels_price[1:neq], "pothers")
    result$EPQ <- EPQ
    
    # calculation of elasticity of good j with respect to the log_price of good
    # i
    # calculation of elasticity of good j with respect to income
    ajk <- my.array
    ELASTPRICE <- matrix(0, neq + 1, neq + 1)
    for (i in 1:(neq + 1)) {
      for (q in 1:(neq + 1)) {
        
        C <- 0
        for (j in 1:y_power) {
          tempo <- j * bjr[j, i] * y^{
            j - 1
          }
          C <- C + tempo
        }
        
        D <- 0
        if (zy_inter) {
          for (j in 1:nsoc) {
            tempo <- hjt[j, i] * Z[, j + 1]
            D <- D + tempo
          }
        }
        
        E <- 0
        for (t in (1:(nsoc + 1))) {
          tempo <- ajk[t, q, i] * Z[, t]
          E <- E + tempo
        }
        
        G <- 0
        if (py_inter) {
          for (k in 1:(neq + 1)) {
            tempo <- bjk[k, i] * P[, k]
            G <- G + tempo
          }
          
          F <- bjk[q, i] * y
        }
        
        U <- 0
        for (d in 1:(neq + 1)) {
          for (t in (1:(nsoc + 1))) {
            tempo <- ajk[t, d, i] * Z[, t] * P[, d]
            U <- U + tempo
          }
        }
        
        B <- -mean(shares[, q] + U)/mean(1 - 1/2 * tot2) - mean(y)/mean(1 -
                                                                          1/2 * tot2) * mean(G)
        
        H <- B * (C + D + G) + E + F
        
        ELASTPRICE[q, i] <- mean(H)/mean(shares[, i]) - as.numeric((i ==
                                                                      q))
        
      }
    }
    
    colnames(ELASTPRICE) <- rownames(ELASTPRICE) <- c(labels_price[1:neq],
                                                      "pothers")
    
    result$ELASTPRICE <- ELASTPRICE
  }
  
  if ("income" %in% type) {
    # calculation of elasticity of good j with respect to income
    ajk <- my.array
    ei.full <- matrix(0, n, neq + 1)
    ELASTINCOME <- matrix(0, 1, neq + 1)
    for (i in 1:(neq + 1)) {
      for (q in 1:(neq + 1)) {
        C <- rowSums(sapply(1:y_power, function(j) j * bjr[j, i] * y ^ (j - 1)))
        
        D <- G <- F <- 0
        if (zy_inter) {
          D <- rowSums(sapply(1:nsoc, function(j) hjt[j, i] * Z[, j + 1]))
        }
        
        E <- rowSums(sapply(1:(nsoc + 1), function(t) ajk[t, q, i] * Z[, t]))
        
        if (py_inter) {
          G <- rowSums(sapply(1:(neq + 1), function(k) bjk[k, i] * P[, k]))
          F <- bjk[q, i] * y
        }
        
        U <- 0
        for (d in 1:(neq + 1)) {
          U <- U + rowSums(sapply(1:(nsoc + 1),
                                  function(t) ajk[t, d, i] * Z[, t] * P[, d]))
        }
        
        B <- -mean(shares[, q] + U) / mean(1 - 1/2 * tot2) - mean(y) /
          mean(1 - 1/2 * tot2) * mean(G)
        
        H <- B * (C + D + G) + E + F
        
        
        ELASTINCOME[1, i] <- 1 + (mean(C + D + G)) / mean(shares[, i])
        ei.full[, i] <- 1 + (C + D + G) / shares[, i]
      }
    }
    
    # Similar to code for Engel curves
    qtile <- cut(lnx, breaks = quantile(lnx, seq(0, 1, 0.01)),
                 include.lowest = TRUE, labels = 1:100)
    
    # Compute percentile median
    ei.pctile <- matrix(0, 100, neq + 1)
    for (i in 1:100) {
      for (j in 1:(neq + 1)) {
        ei.pctile[i, j] <- median(ei.full[qtile == i, j])
      }
    }
    
    colnames(ELASTINCOME) <- colnames(ei.full) <- colnames(ei.pctile) <-
      labels_share
    result$ELASTINCOME <- ELASTINCOME
    result$qty.income <- ei.full
    result$qty.income.pctile <- ei.pctile
    
    # Calculation of income elasticities of budget shares
    # page 13 formula 23 'EASI made EASIER' (Pendakur 2008)
    ER.full <- matrix(NA, n, neq + 1)
    ER <- matrix(NA, 1, neq + 1)
    for (i in 1:(neq + 1)) {
      tempo1 <- tempo3 <- 0
      
      tempo2 <- rowSums(sapply(1:y_power,
                               function(t) bjr[t, i] * t * y ^ (t - 1)))
      
      if (zy_inter) {
        tempo3 <- rowSums(sapply(1:nsoc, function(t) hjt[t, i] * Z[, t + 1]))
      }
      
      if (py_inter) {
        tempo1 <- rowSums(sapply(1:(neq + 1), function(k) bjk[k, i] * P[, k]))
      }
      
      ER.full[, i] <- tempo1 + tempo2 + tempo3
      ER[i] <- mean(ER.full[, i])
    }
    
    # Compute percentile means
    ER.quantile <- matrix(0, 100, neq + 1)
    for (i in 1:100) {
      for (j in 1:(neq + 1)) {
        ER.quantile[i, j] <- median(ER.full[qtile == i, j])
      }
    }
    
    colnames(ER) <- colnames(ER.full) <- colnames(ER.quantile) <- labels_share
    
    result$ER <- ER
    result$share.income <- ER.full
    result$share.income.pctile <- ER.quantile
    
    # Calculation of standard deviations of income elasticities (delta method)
    if (std_error) {
      ttt <- colnames(summary(fit3sls)$coefCov)
      ER_SE <- matrix(0, 1, neq + 1)
      ELASTINCOME_SE <- matrix(0, 1, neq + 1)
      for (i in (1:neq)) {
        tt <- c()
        for (j in (1:y_power)) {
          tt <- c(tt, paste0("eq", i, "_y", j))
        }
        
        if (zy_inter) {
          for (t in (1:nsoc)) {
            tt <- c(tt, paste0("eq", i, "_yz", t))
          }
        }
        if (py_inter) {
          for (j in 1:neq) {
            tt <- c(tt, paste0("eq", i, "_ynp", j))
          }
        }
        
        tnum <- match(tt, ttt)
        
        DD <- summary(fit3sls)$coefCov[c(tnum), c(tnum)]
        
        MAT <- c()
        for (r in 1:y_power) {
          MAT <- cbind(MAT, r * y^{
            r - 1
          })
        }
        if (zy_inter)
          MAT <- cbind(MAT, Z[, -1])
        if (py_inter)
          MAT <- cbind(MAT, P[, (1:neq)])
        
        # TODO apply the same optimization as in engel.R
        ER_SE[1, i] <- median(sqrt(diag(as.matrix(MAT) %*% as.matrix(DD) %*%
                                          t(as.matrix(MAT)))))
        ELASTINCOME_SE[1, i] <- ER_SE[1, i]/mean(shares[, i])
      }
      
      ER_SE[1, neq + 1] <- -sqrt(sum(ER_SE[1, 1:neq]^2))
      ELASTINCOME_SE[1, neq + 1] <- ER_SE[1, neq + 1]/mean(shares[, neq + 1])
      
      ER_SE <- as.matrix(ER_SE)
      ELASTINCOME_SE <- as.matrix(ELASTINCOME_SE)
      
      colnames(ER_SE) <- colnames(ELASTINCOME_SE) <- c(labels_share[1:neq],
                                                       "others")
      
      result$ER_SE <- ER_SE
      result$ELASTINCOME_SE <- ELASTINCOME_SE
    }
  }
  
  if ("demographics" %in% type) {
    # Calculation of sociodemographic elasticities of budget shares
    # page 13 formula 23 'EASI made EASIER' (Pendakur 2008)
    EZ <- matrix(0, nsoc, (neq + 1))
    if (nsoc) {
      a <- my.array
      for (i in 1:(neq + 1)) {
        tempo4 <- tempoo <- 0
        for (t in 1:nsoc) {
          if (interact) {
            for (k in 1:(neq + 1)) {
              if (t %in% interpz) {
                tempoo <- a[t, k, i] * P[, k]
                tempo4 <- tempo4 + tempoo
              }
            }
          }
          
          if (nsoc) {
            tot12 <- gjt[t, i] + hjt[t, i] * y
          } else {
            tot12 <- 0
          }
          
          tot12 <- tot12 + tempo4
          EZ[t, i] <- mean(tot12)
        }
      }
      
      rownames(EZ) <- labels_soc
    }
    colnames(EZ) <- c(labels_share[1:neq], "others")
    result$EZ <- EZ
    
    # Calculation of standard deviations of sociodemographic elasticities (delta
    # method) if 'EZDELTA=TRUE'
    if (std_error) {
      ttt <- colnames(summary(fit3sls)$coefCov)
      EZ_SE <- matrix(0, nsoc, neq + 1)
      for (i in 1:neq) {
        for (j in 1:nsoc) {
          tt <- c()
          tt <- c(tt, paste0("eq", i, "_z", j))
          
          if (zy_inter) {
            tt <- c(tt, paste0("eq", i, "_yz", j))
          }
          
          if (pz_inter & j %in% interpz) {
            for (t in 1:neq) {
              tt <- c(tt, paste0("eq", i, "_np", t, "z", j))
            }
          }
          
          tnum <- match(tt, ttt)
          
          DD <- summary(fit3sls)$coefCov[tnum, tnum]
          
          MAT <- Z[, 1]
          
          if (zy_inter) MAT <- cbind(MAT, y)
          
          if (pz_inter & j %in% interpz) {
            MAT <- cbind(MAT, P[, (1:neq)])
          }
          
          # TODO apply the same optimization as in engel.R
          EZ_SE[j, i] <- median(sqrt(diag(as.matrix(MAT) %*% as.matrix(DD) %*%
                                            t(as.matrix(MAT)))))
        }
      }
      for (j in 1:nsoc) EZ_SE[j, neq + 1] <- sqrt(sum(EZ_SE[j, 1:neq]^2))
      
      colnames(EZ_SE) <- c(labels_share[1:neq], "others")
      rownames(EZ_SE) <- labels_soc
      result$EZ_SE <- EZ_SE
    }
  }
  
  return(result)
}
