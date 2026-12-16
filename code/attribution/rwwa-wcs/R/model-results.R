# SUMMARISE MODEL RESULTS
#
#' Get best estimates of parameters from fitted model
#'
#' @param mdl List of attributes & parameters defining a nonstationary model, as returned by 'fit_ns'
#' @param cov_f Data.frame with one row containing named covariates defining the factual climate
#' @param cov_cf Data.frame with one or more rows containing named covariates defining the counterfactual climate
#' @param ev (Optional) scalar: magnitude of the event of interest. If not provided, event value is picked up from the fitted model
#' @param rp (Optional) scalar: fixed return period of interest
#'
#' @return Vector containing estimates of all model parameters and quantities of interest
#'
#' @export
#'
mdl_ests <- function(mdl, cov_f, cov_cf, ev, rp = NA) {
  if (nrow(cov_f) > 1) {
    print("cov_f has more than one row: only first row will be used as factual covariates")
    cov_f <- cov_f[1, , drop = F]
  }

  if (!all(c(sapply(mdl$covnm, function(cnm) cnm %in% colnames(cov_f)), sapply(mdl$covnm, function(cnm) cnm %in% colnames(cov_cf))))) {
    print("Not all model covariates appear in factual/counterfactual covariates: missing covariates will be assumed to be zero throughout")
  }

  pars <- mdl$par
  current_pars <- ns_pars(mdl, fixed_cov = cov_f)
  disp <- current_pars$scale / current_pars$loc

  if (is.na(rp)) {
    # if no fixed RP is given, estimate it from the event value
    if (missing(ev)) ev <- mdl$ev
    rp <- return_period(mdl, ev, fixed_cov = cov_f)
  } else {
    # if fixed RP given, use it to bootstrap the expected magnitude of the event value
    ev <- eff_return_level(mdl, rp, fixed_cov = cov_f)
  }

  # loop over counterfactual covariates (if necessary) & get PRs and intensity changes
  if (nrow(cov_cf) == 1) {
    changes <- c(
      "rp_cf" = tryCatch(return_period(mdl, ev, fixed_cov = cov_cf), error = function(cond) {
        return(NA)
      }),
      "PR" = prob_ratio(mdl, ev, cov_f, cov_cf),
      "dI_abs" = tryCatch(int_change(mdl, rp, cov_f, cov_cf, relative = F), error = function(cond) {
        return(NA)
      }),
      "dI_rel" = tryCatch(int_change(mdl, rp, cov_f, cov_cf, relative = T), error = function(cond) {
        return(NA)
      })
    )
  } else {
    changes <- unlist(lapply(rownames(cov_cf), function(rnm) {
      rp_cf <- tryCatch(return_period(mdl, ev, fixed_cov = cov_cf[rnm, , drop = F]), error = function(cond) {
        return(NA)
      })
      pr <- prob_ratio(mdl, ev, cov_f, cov_cf[rnm, , drop = F])
      di_abs <- tryCatch(int_change(mdl, rp, cov_f, cov_cf[rnm, , drop = F], relative = F), error = function(cond) {
        return(NA)
      })
      di_rel <- tryCatch(int_change(mdl, rp, cov_f, cov_cf[rnm, , drop = F], relative = T), error = function(cond) {
        return(NA)
      })
      setNames(c(rp_cf, pr, di_abs, di_rel), paste0(c("rp_cf", "PR", "dI_abs", "dI_rel"), "_", rnm))
    }))
  }

  if (mdl$dist %in% c("norm_logt")) {
    ev <- exp(ev)
    # could also reverse transformation on model parameters here, if preferred
  }

  return(c(mdl$par, "disp" = disp, "event_magnitude" = ev, "return_period" = rp, changes, "aic" = aic(mdl)))
}


################################################################################################################################
#' Bootstrapped confidence intervals of parameter estimates for a fitted model
#'
#' @param mdl List of attributes & parameters defining a nonstationary model, as returned by 'fit_ns'
#' @param cov_f Data.frame with one row containing named covariates defining the factual climate
#' @param cov_cf Data.frame with one or more rows containing named covariates defining the counterfactual climate
#' @param ev (Optional) scalar: magnitude of the event of interest. If not provided, event value is picked up from the fitted model
#' @param rp (Optional) scalar: fixed return period of interest
#' @param seed Scalar: seed to be used to initialise random sample for bootstrapped confidence intervals (if using)
#' @param nsamp Scalar: number of bootstrap samples to be used to estimate confidence intervals for location parameter. Set to NA if no confidence intervals are required. Default is 500.
#' @param ci Scalar from 0 to 1 defining width of confidence interval. Default is 0.95
#' @param return_sample Boolean: return confidence interval (F) or full bootstrap sample (T)? Default is to return the interval (F).
#'
#' @return Data.frame containing estimates of all model parameters and quantities of interest, along with limits of central confidence interval; or matrix of bootstrapped values of each quantity (can be useful if 95% interval is unstable). The last row of the summary dataframe contains the number of observations, the number of bootstrap replicates, and the number of failed bootstrap samples.
#'
#' @export
#'
boot_ci <- function(mdl, cov_f, cov_cf, ev, rp = NA, seed = 42, nsamp = 500, ci = 0.95, return_sample = F) {
  alpha <- 1 - ci

  if (missing(ev)) ev <- mdl$ev

  cov_f <- cov_f[, mdl$covnm, drop = F]
  cov_cf <- cov_cf[, mdl$covnm, drop = F]

  if (nrow(cov_f) > 1) {
    print("cov_f has more than one row: only first row will be used as factual covariates")
    cov_f <- cov_f[1, , drop = F]
  }

  for (cnm in mdl$covnm) {
    if (!cnm %in% colnames(cov_f)) {
      cat(cnm, "missing from factual covariates: assumed to be zero\n\n")
      cols_f <- colnames(cov_f)
      cov_f <- cbind(cov_f, 0)
      colnames(cov_f) <- c(cols_f, cnm)
    }
    if (!cnm %in% colnames(cov_cf)) {
      cat(cnm, "missing from counterfactual covariates: assumed to be zero\n\n")
      cols_cf <- colnames(cov_cf)
      cov_cf <- cbind(cov_cf, 0)
      colnames(cov_cf) <- c(cols_cf, cnm)
    }
  }

  obs_res <- mdl_ests(mdl, cov_f, cov_cf, ev, rp = rp)

  set.seed(seed)
  boot_res <- list()
  i <- 1
  f <- 0
  while (length(boot_res) < nsamp) {
    boot_df <- mdl$data[sample(1:nrow(mdl$data), replace = T), ]
    tryCatch(
      {
        boot_mdl <- refit(mdl, new_data = boot_df)
        boot_res[[i]] <- mdl_ests(boot_mdl, cov_f, cov_cf, ev = ev, rp = rp)
        i <- i + 1
      },
      error = function(cond) {
        f <<- f + 1 # <<- so the outer counter actually updates
        return(NULL)
      }
    )
  }
  boot_res <- do.call("cbind", boot_res)

  # one row per bootstrap fit, one column per estimated quantity
  boot_samples <- t(boot_res)
  rownames(boot_samples) <- paste0("boot_", seq_len(nrow(boot_samples)))

  if (return_sample) {
    return(boot_res) # unchanged legacy behaviour
  }

  boot_qq <- rbind(
    t(rbind(
      "est" = obs_res,
      apply(boot_res, 1, quantile, c(alpha / 2, 1 - (alpha / 2)), na.rm = T)
    )),
    "n" = c(nrow(mdl$data), nsamp, f)
  )


  return(list(
    est_ci = boot_qq,
    samples = boot_samples
  ))
}


################################################################################################################################
#' Bootstrapped confidence intervals of parameter estimates for a fitted model, tailored to WWA requirements for evaluation, attribution and projection of results from climate models
#'
#' @param mdl List of attributes & parameters defining a nonstationary model, as returned by 'fit_ns'
#' @param rp Scalar: fixed return period of interest
#' @param cov_f Data.frame with one row containing named covariates defining the factual climate
#' @param cov_hist Data.frame with one or more rows containing named covariates defining the historic counterfactual climate
#' @param cov_fut (optional) Data.frame with one or more rows containing named covariates defining the future counterfactual climate
#' @param y_start Integer: first year for which observations are available, used to determine the start of the evaluation period. Default is 1979.
#' @param y_now Integer: last year for which observations are available, used to determine the start of the evaluation/attribution period. Default is to use the current year.
#' @param y_fut Integer: last year to be used in the projection model. Default is 2050.
#' @param seed Scalar: seed to be used to initialise random sample for bootstrapped confidence intervals (if using)
#' @param nsamp Scalar: number of bootstrap samples to be used to estimate confidence intervals for location parameter. Set to NA if no confidence intervals are required. Default is 500.
#' @param ci Scalar from 0 to 1 defining width of confidence interval. Default is 0.95
#' @param return_sample Boolean: return confidence interval (F) or full bootstrap sample (T)? Default is to return the interval (F).
#'
#' @return Data.frame containing estimates of all model parameters and quantities of interest, along with limits of central confidence interval; or matrix of bootstrapped values of each quantity (can be useful if 95% interval is unstable)
#'
#' @export
#'
cmodel_results <- function(mdl, rp = 10, cov_f, cov_hist, cov_fut,
                           y_start = 1979, y_now = as.integer(substr(Sys.Date(), 1, 4)), y_fut = 2050,
                           nsamp = 5, seed = 42, ci = 0.95, return_sample = F) {
  alpha <- 1 - ci
  set.seed(seed)

  # fill in missing parameters
  # if(is.na(di_relative)) di_relative <- mdl$type == "fixeddisp"

  # remove any extraneous variables from covariate tables
  cov_f <- cov_f[, mdl$covnm, drop = F]
  cov_hist <- cov_hist[, mdl$covnm, drop = F]

  # trim factual covariates if necessary
  if (nrow(cov_f) > 1) {
    print("cov_f has more than one row: only first row will be used as factual covariates")
    cov_f <- cov_f[1, , drop = F]
  }

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # update model for evaluation & attribution

  df <- mdl$data

  # fit models to subsets of the data
  mdl_eval <- refit(mdl, new_data = df[df$year >= y_start & df$year <= y_now, ])
  mdl_attr <- refit(mdl, new_data = df[df$year <= y_now, ])

  # get return level to use for analysis
  event_rl <- eff_return_level(mdl_attr, rp = rp, fixed_cov = cov_f)

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ## Bootstrap each set of model results

  if (mdl$type == "fixeddisp") {
    key_par <- "disp"
  } else {
    key_par <- "sigma0"
  }
  if (mdl$dist == "gev") {
    key_par <- c(key_par, "shape")
  }
  # if(di_relative) { di_cnm <- "dI_rel" } else { di_cnm <- "dI_abs" }

  # get bootstrapped intervals, select only the elements of interest
  ci_eval <- boot_ci(mdl_eval, cov_f = cov_f, cov_cf = cov_hist, ev = event_rl, rp = rp, nsamp = nsamp, ci = ci)[key_par, , drop = F]
  ci_attr <- boot_ci(mdl_attr, cov_f = cov_f, cov_cf = cov_hist, ev = event_rl, rp = rp, nsamp = nsamp, ci = ci)
  n_attr <- setNames(ci_attr["n", ], paste0("attr_", c("nobs", "nsamp", "nfailed")))
  ci_attr <- ci_attr[grepl("PR|dI_abs|dI_rel", rownames(ci_attr)), ]

  # flatten & rename
  ci_eval <- unlist(lapply(rownames(ci_eval), function(cnm) setNames(ci_eval[cnm, ], paste("eval", gsub("_", "-", cnm), c("est", "lower", "upper"), sep = "_"))))
  ci_attr <- unlist(lapply(rownames(ci_attr), function(cnm) setNames(ci_attr[cnm, ], paste("attr", gsub("_", "-", cnm), c("est", "lower", "upper"), sep = "_"))))

  # compile results so far
  res <- c(ci_eval, "rp_value" = event_rl, ci_attr)
  c_aic <- c("aic_eval" = aic(mdl_eval), "aic_attr" = aic(mdl_attr))

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # bootstrap model results (if future covariates given)
  if (!missing(cov_fut)) {
    # drop any extraneous covariates
    cov_fut <- cov_fut[, mdl$covnm, drop = F]

    # refit the model
    mdl_proj <- refit(mdl, new_data = df[df$year <= y_fut, ])

    # bootstrap results
    ci_proj <- boot_ci(mdl_proj, cov_f = cov_f, cov_cf = cov_fut, ev = event_rl, rp = rp, nsamp = nsamp, ci = ci)
    n_proj <- setNames(ci_proj["n", ], paste0("proj_", c("nobs", "nsamp", "nfailed")))
    ci_proj <- ci_proj[grepl("PR|dI_abs|dI_rel", rownames(ci_proj)), ]

    # invert future projections
    ci_proj[grepl("PR", rownames(ci_proj)), ] <- 1 / ci_proj[grepl("PR", rownames(ci_proj)), c(1, 3, 2)]
    ci_proj[grepl("dI_", rownames(ci_proj)), ] <- -ci_proj[grepl("dI_", rownames(ci_proj)), c(1, 3, 2)]
    ci_proj <- unlist(lapply(rownames(ci_proj), function(cnm) setNames(ci_proj[cnm, ], paste("proj", gsub("_", "-", cnm), c("est", "lower", "upper"), sep = "_"))))

    res <- c(res, ci_proj)
    n_attr <- c(n_attr, n_proj)
    c_aic <- c(c_aic, "aic_proj" = aic(mdl_proj))
  }

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  # add AIC for each model
  res <- c(res, c_aic, n_attr)

  # reshape & relabel results
  res <- t(data.frame(res))
  rownames(res) <- paste0(mdl$varnm, " ~ ", paste(mdl$covnm, collapse = " + "), " (rp", rp, ")")
  return(res)
}


################################################################################################################################
#' Bootstrapped confidence intervals of climate model results incorporating Carbon Major entity attribution (PABO, PAON, Pe, PRe, IABO, IAON, dI_abs, dI_rel)
#'
#' @param mdl List of attributes & parameters defining a nonstationary model, as returned by 'fit_ns'
#' @param rp Scalar: fixed return period of interest (default 10)
#' @param gmst_factual Scalar: factual GMST value (e.g. 1.25)
#' @param gmst_pi Scalar: pre-industrial GMST baseline (default 0.0)
#' @param delta_gmst Named numeric vector of warming contributions by emitter (°C)
#' @param cov_f (Optional) Data.frame with one row containing named covariates defining the factual climate
#' @param cov_hist (Optional) Data.frame with one or more rows containing named covariates defining historic counterfactual climate
#' @param cov_fut (Optional) Data.frame with one or more rows containing named covariates defining future counterfactual climate
#' @param y_start Integer: first year for evaluation period. Default is 1979.
#' @param y_now Integer: last year for evaluation/attribution period. Default is current year.
#' @param y_fut Integer: last year to be used in projection model. Default is 2050.
#' @param nsamp Scalar: number of bootstrap samples (default 500)
#' @param seed Scalar: seed for bootstrap sampling (default 42)
#' @param ci Scalar: width of confidence interval (default 0.95)
#' @param return_sample Boolean: return raw sample matrix (TRUE) or summary dataframe (FALSE)
#'
#' @return Data.frame containing estimates of evaluation parameters and emitter attribution quantities with confidence intervals
#' @export
#'
cmodel_results_emitters <- function(mdl, rp = 10, gmst_factual, gmst_pi = 0.0, delta_gmst,
                                    cov_f = NULL, cov_hist = NULL, cov_fut = NULL,
                                    y_start = 1979, y_now = as.integer(substr(Sys.Date(), 1, 4)), y_fut = 2050,
                                    nsamp = 500, seed = 42, ci = 0.95, return_sample = FALSE) {
  alpha <- 1 - ci
  set.seed(seed)

  # Prepare factual covariates data frame
  if (!is.null(cov_f)) {
    cov_f <- cov_f[, mdl$covnm, drop = FALSE]
    if (nrow(cov_f) > 1) {
      print("cov_f has more than one row: only first row will be used as factual covariates")
      cov_f <- cov_f[1, , drop = FALSE]
    }
  } else {
    cov_f <- data.frame(gmst = gmst_factual)
    colnames(cov_f) <- mdl$covnm[1]
  }

  df <- mdl$data

  # Fit models to subsets of data
  mdl_eval <- refit(mdl, new_data = df[df$year >= y_start & df$year <= y_now, ])
  mdl_attr <- refit(mdl, new_data = df[df$year <= y_now, ])

  # Get effective return level for event analysis
  event_rl <- eff_return_level(mdl_attr, rp = rp, fixed_cov = cov_f)

  # Evaluation model parameter bootstrap
  if (mdl$type == "fixeddisp") {
    key_par <- "disp"
  } else {
    key_par <- "sigma0"
  }
  if (mdl$dist == "gev") {
    key_par <- c(key_par, "shape")
  }

  ci_eval <- boot_ci(mdl_eval,
    cov_f = cov_f, cov_cf = if (!is.null(cov_hist)) cov_hist else cov_f,
    ev = event_rl, rp = rp, nsamp = nsamp, ci = ci
  )$est_ci[key_par, , drop = FALSE]

  # Bootstrapped emitter attribution on attribution model
  res_emitter_ci <- boot_ci_emitters(mdl_attr,
    ev = event_rl, rp = rp, gmst_factual = gmst_factual,
    gmst_pi = gmst_pi, delta_gmst = delta_gmst,
    seed = seed, nsamp = nsamp, ci = ci, return_sample = return_sample
  )

  if (return_sample) {
    return(res_emitter_ci)
  }

  ci_emitter_qq <- res_emitter_ci$est_ci
  n_attr <- setNames(ci_emitter_qq["n", ], paste0("attr_", c("nobs", "nsamp", "nfailed")))

  ci_emitter_clean <- ci_emitter_qq[rownames(ci_emitter_qq) != "n", , drop = FALSE]

  # Flatten & format labels
  ci_eval_flat <- unlist(lapply(rownames(ci_eval), function(cnm) {
    setNames(ci_eval[cnm, ], paste("eval", gsub("_", "-", cnm), c("est", "lower", "upper"), sep = "_"))
  }))

  ci_emitter_flat <- unlist(lapply(rownames(ci_emitter_clean), function(cnm) {
    setNames(ci_emitter_clean[cnm, ], paste("attr", gsub("_", "-", cnm), c("est", "lower", "upper"), sep = "_"))
  }))

  res <- c(ci_eval_flat, "rp_value" = event_rl, ci_emitter_flat)
  c_aic <- c("aic_eval" = aic(mdl_eval), "aic_attr" = aic(mdl_attr))

  # Bootstrap model projections if future covariates provided
  if (!is.null(cov_fut)) {
    cov_fut <- cov_fut[, mdl$covnm, drop = FALSE]
    mdl_proj <- refit(mdl, new_data = df[df$year <= y_fut, ])

    res_proj_emitter <- boot_ci_emitters(mdl_proj,
      ev = event_rl, rp = rp, gmst_factual = gmst_factual,
      gmst_pi = gmst_pi, delta_gmst = delta_gmst,
      seed = seed, nsamp = nsamp, ci = ci
    )
    ci_proj_qq <- res_proj_emitter$est_ci
    n_proj <- setNames(ci_proj_qq["n", ], paste0("proj_", c("nobs", "nsamp", "nfailed")))
    ci_proj_clean <- ci_proj_qq[rownames(ci_proj_qq) != "n", , drop = FALSE]

    ci_proj_flat <- unlist(lapply(rownames(ci_proj_clean), function(cnm) {
      setNames(ci_proj_clean[cnm, ], paste("proj", gsub("_", "-", cnm), c("est", "lower", "upper"), sep = "_"))
    }))

    res <- c(res, ci_proj_flat)
    n_attr <- c(n_attr, n_proj)
    c_aic <- c(c_aic, "aic_proj" = aic(mdl_proj))
  }

  # Combine results into structured data.frame
  res <- c(res, c_aic, n_attr)
  res <- t(data.frame(res))
  rownames(res) <- paste0(mdl$varnm, " ~ ", paste(mdl$covnm, collapse = " + "), " (rp", rp, ")")
  return(res)
}


################################################################################################################################
#' Single-fit emitter attribution estimator for Probability (PABO, PAON, Pe, PRe) and Intensity (IABO, IAON, dI_abs, dI_rel)
#'
#' Returns model parameters, event diagnostics, overall factual-vs-PI climate signal, and per-emitter attribution.
#'
#' @param mdl List of attributes & parameters defining a nonstationary model, as returned by 'fit_ns'
#' @param ev (Optional) scalar: magnitude of event of interest. Defaults to mdl$ev
#' @param rp (Optional) scalar: fixed return period of interest
#' @param gmst_factual Scalar: factual GMST value (e.g. 1.25)
#' @param gmst_pi Scalar: pre-industrial GMST baseline (default 0.0)
#' @param delta_gmst Named numeric vector of warming contributions by emitter (°C)
#'
#' @return Named numeric vector containing:
#'   model parameters (mu0, sigma0, alpha_*, shape, disp),
#'   event diagnostics (event_magnitude, return_period_factual, rp_cf),
#'   overall PI attribution (P_factual, P_pi, PR_PI, I_factual, I_pi, dI_abs_PI, dI_rel_PI),
#'   and per-emitter metrics (PABO, PAON, Pe, PRe, IABO, IAON, dI_abs, dI_rel per emitter).
#' @export
#'
emitter_ests <- function(mdl, ev, rp = NA, gmst_factual, gmst_pi = 0.0, delta_gmst) {
  if (missing(ev) && is.na(rp)) ev <- mdl$ev

  cov_f <- data.frame(gmst = gmst_factual)
  cov_pi <- data.frame(gmst = gmst_pi)

  colnames(cov_f) <- mdl$covnm[1]
  colnames(cov_pi) <- mdl$covnm[1]


  # Resolve event magnitude and return period consistency
  if (is.na(rp)) {
    rp <- return_period(mdl, ev, fixed_cov = cov_f)
  } else if (missing(ev)) {
    ev <- eff_return_level(mdl, rp, fixed_cov = cov_f)
  }

  # -----------------------------------------------------------------------
  # MODEL PARAMETERS
  # -----------------------------------------------------------------------
  current_pars <- ns_pars(mdl, fixed_cov = cov_f)

  par_out <- c("mu0" = unname(mdl$par["mu0"]), "sigma0" = unname(mdl$par["sigma0"]))

  # Trend coefficient(s) for each covariate
  alpha_nms <- names(mdl$par)[grepl("^alpha_", names(mdl$par))]
  if (length(alpha_nms) > 0) par_out <- c(par_out, mdl$par[alpha_nms])

  # Shape parameter (GEV / Gumbel only)
  if (mdl$dist %in% c("gev", "gumbel") && "shape" %in% names(mdl$par)) {
    par_out <- c(par_out, "shape" = unname(mdl$par["shape"]))
  }

  # Dispersion = scale / loc evaluated at factual GMST
  par_out <- c(par_out, "disp" = unname(current_pars$scale / current_pars$loc))

  # -----------------------------------------------------------------------
  # ANCHOR BASELINE PROBABILITIES & RETURN LEVELS
  # -----------------------------------------------------------------------
  p_factual <- map_to_u(mdl, ev, fixed_cov = cov_f)
  p_pi <- map_to_u(mdl, ev, fixed_cov = cov_pi)

  i_factual <- eff_return_level(mdl, rp, fixed_cov = cov_f)
  i_pi <- eff_return_level(mdl, rp, fixed_cov = cov_pi)

  if (mdl$dist %in% c("norm_logt")) {
    i_factual <- exp(i_factual)
    i_pi <- exp(i_pi)
  }

  # -----------------------------------------------------------------------
  # EVENT DIAGNOSTICS & OVERALL PI ATTRIBUTION
  # -----------------------------------------------------------------------
  ev_out <- if (mdl$dist %in% c("norm_logt")) exp(ev) else ev

  PR_PI <- p_factual / p_pi # overall probability ratio: factual vs pre-industrial
  dI_abs_PI <- i_factual - i_pi # absolute intensity change factual vs pre-industrial
  dI_rel_PI <- (dI_abs_PI / i_pi) * 100 # relative intensity change (%)

  res <- c(
    par_out,
    "event_magnitude"       = unname(ev_out),
    "return_period_factual" = unname(1 / p_factual),
    "rp_cf"                 = unname(1 / p_pi),
    "P_factual"             = unname(p_factual),
    "P_pi"                  = unname(p_pi),
    "PR_PI"                 = unname(PR_PI),
    "I_factual"             = unname(i_factual),
    "I_pi"                  = unname(i_pi),
    "dI_abs_PI"             = unname(dI_abs_PI),
    "dI_rel_PI"             = unname(dI_rel_PI)
  )

  for (emitter in names(delta_gmst)) {
    dT_e <- delta_gmst[[emitter]]

    # --- Covariate Data Frames ---
    cov_abo <- data.frame(gmst = gmst_factual - dT_e)
    cov_aon <- data.frame(gmst = gmst_pi + dT_e)
    colnames(cov_abo) <- mdl$covnm[1]
    colnames(cov_aon) <- mdl$covnm[1]

    # --- PROBABILITY METRICS ---
    # 1. PABO: P(event | GMST_f) - P(event | GMST_f - dT_e)
    p_abo <- map_to_u(mdl, ev, fixed_cov = cov_abo)
    pabo <- p_factual - p_abo

    # 2. PAON: P(event | GMST_pi + dT_e) - P(event | GMST_pi)
    p_aon <- map_to_u(mdl, ev, fixed_cov = cov_aon)
    paon <- p_aon - p_pi

    # 3. Average Attributable Probability P_e = (PABO + PAON) / 2
    p_e <- (pabo + paon) / 2

    # 4. Emitter Probability Ratio PR_e = 1 + (P_e / P_pi)
    pr_e <- 1 + (p_e / p_pi)

    # --- INTENSITY METRICS ---
    # 1. IABO: I(RP | GMST_f) - I(RP | GMST_f - dT_e)
    i_abo <- eff_return_level(mdl, rp, fixed_cov = cov_abo)

    # 2. IAON: I(RP | GMST_pi + dT_e) - I(RP | GMST_pi)
    i_aon <- eff_return_level(mdl, rp, fixed_cov = cov_aon)

    if (mdl$dist %in% c("norm_logt")) {
      i_abo <- exp(i_abo)
      i_aon <- exp(i_aon)
    }

    iabo <- i_factual - i_abo
    iaon <- i_aon - i_pi
    di_abs_e <- (iabo + iaon) / 2
    di_rel_e <- (di_abs_e / i_pi) * 100

    vec <- setNames(
      c(pabo, paon, p_e, pr_e, iabo, iaon, di_abs_e, di_rel_e),
      paste0(c("PABO", "PAON", "Pe", "PRe", "IABO", "IAON", "dI_abs", "dI_rel"), "_", emitter)
    )
    res <- c(res, vec)
  }

  return(res)
}


################################################################################################################################
#' Bootstrapped confidence intervals for emitter attribution metrics (Probability & Intensity)
#'
#' @param mdl List of attributes & parameters defining a nonstationary model, as returned by 'fit_ns'
#' @param ev (Optional) scalar: magnitude of event of interest. Defaults to mdl$ev
#' @param rp (Optional) scalar: fixed return period of interest
#' @param gmst_factual Scalar: factual GMST value (e.g. 1.25)
#' @param gmst_pi Scalar: pre-industrial GMST baseline (default 0.0)
#' @param delta_gmst Named numeric vector of warming contributions by emitter (°C)
#' @param seed Scalar: random seed (default 42)
#' @param nsamp Scalar: number of bootstrap samples (default 500)
#' @param ci Scalar: width of confidence interval (default 0.95)
#' @param return_sample Boolean: return raw sample matrix (TRUE) or summary list with CIs (FALSE)
#'
#' @return List containing 'est_ci' (dataframe with point estimates and CI bounds) and 'samples' (matrix of bootstrap replicates); or raw sample matrix if return_sample=TRUE.
#' @export
#'
boot_ci_emitters <- function(mdl, ev, rp = NA, gmst_factual, gmst_pi = 0.0, delta_gmst,
                             seed = 42, nsamp = 500, ci = 0.95, return_sample = FALSE) {
  alpha <- 1 - ci

  if (missing(ev) && is.na(rp)) ev <- mdl$ev

  # Point estimates on observed fitted model
  obs_res <- emitter_ests(
    mdl = mdl, ev = ev, rp = rp, gmst_factual = gmst_factual,
    gmst_pi = gmst_pi, delta_gmst = delta_gmst
  )

  set.seed(seed)
  boot_res <- list()
  i <- 1
  f <- 0

  while (length(boot_res) < nsamp) {
    boot_df <- mdl$data[sample(1:nrow(mdl$data), replace = TRUE), ]
    tryCatch(
      {
        boot_mdl <- refit(mdl, new_data = boot_df)
        boot_res[[i]] <- emitter_ests(
          mdl = boot_mdl, ev = ev, rp = rp, gmst_factual = gmst_factual,
          gmst_pi = gmst_pi, delta_gmst = delta_gmst
        )
        i <- i + 1
      },
      error = function(cond) {
        f <<- f + 1 # Super-assignment updates outer failure counter
        return(NULL)
      }
    )
  }

  boot_res <- do.call("cbind", boot_res)

  # Matrix: rows = bootstrap iterations, columns = estimated quantities
  boot_samples <- t(boot_res)
  rownames(boot_samples) <- paste0("boot_", seq_len(nrow(boot_samples)))

  if (return_sample) {
    return(boot_res)
  }

  # Summary table with quantiles across bootstrap iterations
  boot_qq <- rbind(
    t(rbind(
      "est" = obs_res,
      apply(boot_res, 1, quantile, c(alpha / 2, 1 - (alpha / 2)), na.rm = TRUE)
    )),
    "n" = c(nrow(mdl$data), nsamp, f)
  )

  return(list(
    est_ci  = boot_qq,
    samples = boot_samples
  ))
}
