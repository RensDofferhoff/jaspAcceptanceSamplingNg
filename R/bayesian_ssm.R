# Bayesian State-Space Sampling (`BayesianSSMforAS`, NEO R NG)
# Uses precompiled Stan models (`simple.stan` & `complex.stan`) via `rstan::sampling()`
# with `cores = 1L, refresh = 0L`, strict CAS external-pointer stripping, exact
# Classic diagnostics & validation, D11 token hygiene, and theme-free VL6 plots.

# ── Option Schema ─────────────────────────────────────────────────────────────

BayesianSSMforASOptions <- jaspNg::jasp_options(
  # Variable assignments
  defect_count                       = jaspNg::opt_var(default = NULL),
  sample_size                        = jaspNg::opt_var(default = NULL),
  lot_size                           = jaspNg::opt_var(default = NULL),
  lot_number                         = jaspNg::opt_var(default = NULL),
  covariates                         = jaspNg::opt_vars(default = character(0)),
  # Quality levels & decision rule
  settings_acceptable_quality_level  = jaspNg::opt_number(default = 0.05),
  settings_rejectable_quality_level  = jaspNg::opt_number(default = 0.10),
  settings_acceptance_threshold      = jaspNg::opt_number(default = 0.10),
  settings_rejection_threshold       = jaspNg::opt_number(default = 0.05),
  # Plots
  plot_state_time_series             = jaspNg::opt_bool(default = TRUE),
  plot_posterior_predictive          = jaspNg::opt_bool(default = TRUE),
  plot_latest_defect_rate            = jaspNg::opt_bool(default = FALSE),
  plot_predictor_coefficient         = jaspNg::opt_bool(default = FALSE),
  # Model priors
  model_initial_baseline_alpha       = jaspNg::opt_number(default = 1.0),
  model_initial_baseline_beta        = jaspNg::opt_number(default = 1.0),
  model_innovation_prior_scale       = jaspNg::opt_number(default = 1.0),
  model_predictor_cauchy_scale       = jaspNg::opt_number(default = 0.707),
  # MCMC Diagnostics
  mcmc_diagnostic_report             = jaspNg::opt_bool(default = FALSE),
  mcmc_diagnostic_overview_table     = jaspNg::opt_bool(default = FALSE),
  mcmc_diagnostic_overview_theta     = jaspNg::opt_bool(default = FALSE),
  mcmc_diagnostic_overview_sigma     = jaspNg::opt_bool(default = FALSE),
  mcmc_diagnostic_overview_prediction = jaspNg::opt_bool(default = FALSE),
  mcmc_diagnostic_overview_beta      = jaspNg::opt_bool(default = FALSE),
  # Advanced MCMC
  advanced_mcmc_burnin               = jaspNg::opt_int(default = 2000L, min = 1L),
  advanced_mcmc_samples              = jaspNg::opt_int(default = 5000L, min = 1L),
  advanced_mcmc_chains               = jaspNg::opt_int(default = 3L, min = 1L),
  advanced_mcmc_thinning             = jaspNg::opt_int(default = 1L, min = 1L),
  advanced_mcmc_seed                 = jaspNg::opt_int(default = 1L, min = 1L),
  advanced_mcmc_adapt_delta          = jaspNg::opt_number(default = 0.97),
  advanced_mcmc_max_tree_depth       = jaspNg::opt_int(default = 15L, min = 1L)
)

# ── Mixture Initialization & Diagnostics Helpers (Classic Parity) ─────────────

.as_ssm_mixture_init <- function(dat, chains, predictor = FALSE) {
  rate <- (dat$y + 0.5) / (dat$n + 1)
  first_lots <- seq_len(min(dat$T, 3L))
  first_rate <- (sum(dat$y[first_lots]) + 1) / (sum(dat$n[first_lots]) + 2)

  lapply(seq_len(chains), function(chain) {
    i <- (chain - 1L) %% 4L + 1L
    sigma <- c(0.08, 0.2, 0.5, 1)[i]
    theta1 <- min(0.99, max(0.001, first_rate * c(0.8, 1, 1.2, 1)[i]))
    mu <- stats::qlogis(theta1) + c(0, 0.35, 0.7, 1)[i] * (stats::qlogis(rate) - stats::qlogis(rate[1L]))
    eta <- diff(mu)

    regular <- log(0.95) + stats::pnorm(abs(eta) / sigma, lower.tail = FALSE, log.p = TRUE)
    broad <- log(0.05) + stats::pnorm(abs(eta) / sqrt(sigma^2 + 1.5^2), lower.tail = FALSE, log.p = TRUE)
    log_tail <- pmax(regular, broad) + log1p(exp(pmin(regular, broad) - pmax(regular, broad)))
    z_std <- sign(eta) * stats::qnorm(log_tail, lower.tail = FALSE, log.p = TRUE)

    init <- list(
      mu1       = stats::qlogis(theta1),
      sigma_eta = sigma,
      z_raw     = array(as.numeric(z_std), dim = length(z_std))
    )
    if (isTRUE(predictor)) {
      init$beta_predictor <- array(rep(0, dat$K), dim = dat$K)
    }
    init
  })
}

.as_ssm_compute_diagnostics <- function(draws, sampler_params, max_treedepth,
                                        thin = 1L, expected_chains = dim(draws)[2L]) {
  if (length(dim(draws)) != 3L) {
    stop("Expected iterations by chains by parameters.", call. = FALSE)
  }
  n <- dim(draws)[1L]
  chains <- dim(draws)[2L]
  pnames <- dimnames(draws)[[3L]]
  sampled <- grep("^(mu1|sigma_eta|beta_predictor(\\[[0-9]+\\])?|z_raw\\[[0-9]+\\])$", pnames)
  if (!length(sampled)) stop("No sampled parameters found for diagnostics.", call. = FALSE)

  parameters <- data.frame(
    parameter       = as.character(pnames[sampled]),
    rhat            = rep(NA_real_, length(sampled)),
    ess_bulk        = rep(NA_real_, length(sampled)),
    ess_tail        = rep(NA_real_, length(sampled)),
    constant_chain  = rep(FALSE, length(sampled)),
    nonfinite_draws = rep(FALSE, length(sampled)),
    stringsAsFactors = FALSE
  )
  for (i in seq_along(sampled)) {
    x <- matrix(as.numeric(draws[, , sampled[i]]), nrow = n, ncol = chains)
    parameters$nonfinite_draws[i] <- any(!is.finite(x))
    if (n < 6L || parameters$nonfinite_draws[i]) next
    parameters$constant_chain[i] <- any(vapply(seq_len(chains), function(j) {
      all(x[, j] == x[1L, j])
    }, logical(1L)))
    if (parameters$constant_chain[i]) next
    if (chains > 1L) parameters$rhat[i] <- as.numeric(rstan::Rhat(x))
    parameters$ess_bulk[i] <- as.numeric(rstan::ess_bulk(x))
    parameters$ess_tail[i] <- as.numeric(rstan::ess_tail(x))
  }

  sampler <- data.frame(
    chain          = seq_len(chains),
    draws          = rep(NA_integer_, chains),
    divergences    = rep(NA_integer_, chains),
    treedepth_hits = rep(NA_integer_, chains),
    bfmi           = rep(NA_real_, chains),
    stringsAsFactors = FALSE
  )
  for (j in seq_len(chains)) {
    if (j > length(sampler_params)) next
    x <- sampler_params[[j]]
    if (!is.matrix(x) || nrow(x) != n || n == 0L) next
    sampler$draws[j] <- as.integer(nrow(x))
    if ("divergent__" %in% colnames(x) && all(is.finite(x[, "divergent__"]))) {
      sampler$divergences[j] <- as.integer(sum(x[, "divergent__"] != 0))
    }
    if ("treedepth__" %in% colnames(x) && all(is.finite(x[, "treedepth__"]))) {
      sampler$treedepth_hits[j] <- as.integer(sum(x[, "treedepth__"] >= max_treedepth))
    }
    if (thin == 1L && n >= 6L && "energy__" %in% colnames(x)) {
      energy <- as.numeric(x[, "energy__"])
      if (all(is.finite(energy)) && stats::var(energy) > 0) {
        sampler$bfmi[j] <- mean(diff(energy)^2) / stats::var(energy)
      }
    }
  }

  list(
    error           = NULL,
    chains          = as.integer(chains),
    expected_chains = as.integer(expected_chains),
    draws_per_chain = as.integer(n),
    thin            = as.integer(thin),
    max_treedepth   = as.integer(max_treedepth),
    parameters      = parameters,
    sampler         = sampler
  )
}

.as_ssm_extract_diagnostics <- function(stan_fit, lots, predictor, max_treedepth, thin, expected_chains) {
  pars <- c("mu1", "sigma_eta", if (lots > 1L) "z_raw", if (predictor) "beta_predictor")
  sampler_params <- rstan::get_sampler_params(stan_fit, inc_warmup = FALSE)
  tryCatch({
    draws <- rstan::extract(stan_fit, pars = pars, permuted = FALSE, inc_warmup = FALSE)
    .as_ssm_compute_diagnostics(draws, sampler_params, max_treedepth, thin, expected_chains)
  }, error = function(e) list(error = conditionMessage(e)))
}

.as_ssm_diagnostic_messages <- function(diagnostics) {
  if (is.null(diagnostics)) {
    return("Computational diagnostics are unavailable for this cached fit. Refit the analysis before relying on its decisions.")
  }
  if (!is.null(diagnostics$error)) {
    return("Computational diagnostics could not be calculated. The posterior draws are retained, but computational reliability has not been assessed. Refit the analysis and inspect the sampler output.")
  }

  d <- diagnostics
  p <- d$parameters
  s <- d$sampler
  msgs <- character(0)

  if (d$chains != d$expected_chains) {
    msgs <- c(msgs, sprintf("Only %d of %d requested chains are available. Inspect the sampler output for failed chains and refit before relying on the results.", d$chains, d$expected_chains))
  }
  if (d$thin > 1L) {
    msgs <- c(msgs, "Thinning is enabled. Divergence and treedepth counts cover only retained transitions, so other events may be missed; E-BFMI is unavailable. Rerun with Thinning = 1 for complete sampler checks.")
  }
  if (anyNA(s$divergences) || anyNA(s$treedepth_hits)) {
    msgs <- c(msgs, "Sampler diagnostics are unavailable for one or more chains. Missing checks are not evidence of successful sampling; refit and inspect the sampler output.")
  }
  if (any(s$divergences > 0, na.rm = TRUE)) {
    msgs <- c(msgs, sprintf("Detected %d divergent transitions in the available retained post-warmup records. Estimates may be biased. Review the model, priors and sampler settings before relying on the results; increasing Adapt delta may help. No divergent draws were removed.", sum(s$divergences, na.rm = TRUE)))
  }
  if (any(s$treedepth_hits > 0, na.rm = TRUE)) {
    msgs <- c(msgs, sprintf("The maximum treedepth was reached in %d retained post-warmup iterations. This can reduce sampling efficiency. Inspect mixing and the model before considering a higher treedepth limit.", sum(s$treedepth_hits, na.rm = TRUE)))
  }
  if (d$chains < 2L) {
    msgs <- c(msgs, "Only one chain was run, so between-chain mixing cannot be assessed and automatic R-hat is unavailable. Run multiple chains, preferably at least four.")
  }
  if (d$draws_per_chain < 6L) {
    msgs <- c(msgs, "Fewer than six post-warmup draws per chain are available. R-hat, effective sample sizes and E-BFMI cannot be assessed reliably. Increase the number of retained samples.")
  }
  if (any(p$constant_chain)) {
    msgs <- c(msgs, sprintf("At least one chain is constant for %d sampled parameter(s), including %s. Mixing and effective sample sizes are unavailable for these parameters. Inspect the chains and refit before relying on the results.", sum(p$constant_chain), p$parameter[which(p$constant_chain)[1L]]))
  }
  if (any(p$nonfinite_draws)) {
    msgs <- c(msgs, "Non-finite draws occur in sampled parameters. Their mixing and effective sample sizes are unavailable; investigate the model and sampler output before using the results.")
  }
  if (d$chains > 1L && d$draws_per_chain >= 6L) {
    if (any(p$rhat >= 1.01, na.rm = TRUE)) {
      i <- which.max(p$rhat)
      msgs <- c(msgs, sprintf("The maximum rank-normalized split R-hat is %.3f (%s), at or above 1.01. The chains may not have mixed. Inspect their traces, run longer chains, and review the model if the problem persists.", p$rhat[i], p$parameter[i]))
    }
    if (any(!is.finite(p$rhat)) && !any(p$constant_chain | p$nonfinite_draws)) {
      msgs <- c(msgs, "R-hat is unavailable for one or more sampled parameters. Inspect the chains and refit; this is not a successful mixing check.")
    }
  }
  if (d$draws_per_chain >= 6L) {
    thr <- 100L * d$chains
    if (any(p$ess_bulk < thr | p$ess_tail < thr, na.rm = TRUE)) {
      msgs <- c(msgs, sprintf("Bulk or tail effective sample size is below %d (100 times the number of chains) for one or more sampled parameters. Monte Carlo estimates may be imprecise. If the chains mix well, increase the number of retained samples; otherwise investigate mixing first.", thr))
    }
    if (any(!is.finite(p$ess_bulk) | !is.finite(p$ess_tail)) && !any(p$constant_chain | p$nonfinite_draws)) {
      msgs <- c(msgs, "Bulk or tail effective sample size is unavailable for one or more sampled parameters. Inspect the chains and obtain more usable draws before relying on the results.")
    }
  }
  if (d$thin == 1L && d$draws_per_chain >= 6L) {
    if (any(s$bfmi < 0.3, na.rm = TRUE)) {
      msgs <- c(msgs, sprintf("E-BFMI is below 0.3 in chain(s) %s, indicating poor exploration of the energy distribution. Review the model and priors and consider longer warmup before relying on the results.", paste(s$chain[which(s$bfmi < 0.3)], collapse = ", ")))
    }
    if (any(!is.finite(s$bfmi))) {
      msgs <- c(msgs, "E-BFMI is unavailable for one or more chains because their energy diagnostics are missing, non-finite or constant. Refit with usable energy diagnostics; missing values are not a successful check.")
    }
  }
  msgs
}

.as_ssm_diagnostic_markdown <- function(diagnostics, details = TRUE) {
  msgs <- .as_ssm_diagnostic_messages(diagnostics)
  txt <- if (length(msgs) > 0L) {
    paste0("**Sampling requires attention.**\n\n", paste0("- ", msgs, collapse = "\n"))
  } else {
    "No diagnostic thresholds were exceeded. These checks do not prove convergence."
  }
  if (!isTRUE(details) || is.null(diagnostics) || !is.null(diagnostics$error)) return(txt)

  d <- diagnostics
  p <- d$parameters
  s <- d$sampler
  fmt_num <- function(x, digits = 3L) {
    if (length(x) != 1L || !is.finite(x)) return("Unavailable")
    formatC(x, digits = digits, format = "f")
  }
  extreme <- function(x, fun) {
    if (length(x) == 0L || any(!is.finite(x))) return(NA_real_)
    fun(x)
  }
  counts <- function(x) if (anyNA(x)) "Unavailable" else as.character(sum(x))
  bfmi <- vapply(seq_len(nrow(s)), function(i) sprintf("chain %d: %s", s$chain[i], fmt_num(s$bfmi[i])), character(1L))

  paste(
    txt,
    sprintf("Retained post-warmup draws: %d per chain across %d chain(s). All retained draws are used, including those associated with divergences.", d$draws_per_chain, d$chains),
    sprintf("Divergences: %s; maximum treedepth hits: %s (limit %d).", counts(s$divergences), counts(s$treedepth_hits), d$max_treedepth),
    sprintf("Across all sampled parameters: maximum rank-normalized split R-hat = %s; minimum bulk ESS = %s; minimum tail ESS = %s.",
            fmt_num(extreme(p$rhat, max)), fmt_num(extreme(p$ess_bulk, min), 0L), fmt_num(extreme(p$ess_tail, min), 0L)),
    sprintf("E-BFMI (%s).", paste(bfmi, collapse = "; ")),
    sep = "\n\n"
  )
}

# ── Data Validation & Predictive PMF Helpers ──────────────────────────────────

.as_ssm_count_limit <- function(proportion, lot_size) {
  limit <- proportion * lot_size
  int_lim <- round(limit)
  tol <- 2 * .Machine$double.eps * abs(limit)
  if (abs(limit - int_lim) <= tol) int_lim else limit
}

.as_ssm_validate_pmf <- function(pmf) {
  if (!is.data.frame(pmf) || !all(c("defects", "prob") %in% names(pmf)) || nrow(pmf) == 0L ||
      !is.numeric(pmf$defects) || is.complex(pmf$defects) ||
      !is.numeric(pmf$prob) || is.complex(pmf$prob) ||
      any(!is.finite(pmf$defects)) || any(!is.finite(pmf$prob)) ||
      any(pmf$defects < 0 | pmf$defects != floor(pmf$defects)) || anyDuplicated(pmf$defects) ||
      any(pmf$prob < 0) || abs(sum(pmf$prob) - 1) > 1e-8) {
    stop("The posterior predictive probabilities are invalid or do not sum to one. Inspect the model output and refit. An acceptance decision cannot be calculated.", call. = FALSE)
  }
  invisible(NULL)
}

.as_ssm_compute_predictive_pmf <- function(draws, sT, nT, yT) {
  valid_cnt <- function(x) is.numeric(x) && !is.complex(x) && length(x) == 1L && is.finite(x) && x >= 0 && x == floor(x)
  if (!valid_cnt(sT) || !valid_cnt(nT) || !valid_cnt(yT) ||
      yT > nT || nT > sT || sT >= .Machine$integer.max) {
    stop("Invalid lot counts for the predictive distribution. Check the lot size, inspected count and observed defects. An acceptance decision cannot be calculated.", call. = FALSE)
  }
  if (length(draws) == 0L) {
    stop("No posterior predictive draws are available. Check the sampler output and MCMC settings, then refit. An acceptance decision cannot be calculated.", call. = FALSE)
  }
  if (!is.numeric(draws) || is.complex(draws) || any(!is.finite(draws))) {
    stop("Posterior predictive draws contain non-numeric, missing or non-finite values. Inspect the sampler output and refit. An acceptance decision cannot be calculated.", call. = FALSE)
  }
  if (any(draws != floor(draws))) {
    stop("Posterior predictive defect counts must be whole numbers. Inspect the model output and refit. An acceptance decision cannot be calculated.", call. = FALSE)
  }
  if (any(draws < yT | draws > yT + (sT - nT))) {
    stop("Posterior predictive defect counts fall outside the possible total given the inspected items. Inspect the model output and refit. An acceptance decision cannot be calculated.", call. = FALSE)
  }
  ints <- as.integer(draws)
  support <- sort(unique(ints))
  probs <- tabulate(match(ints, support), nbins = length(support))
  probs <- probs / sum(probs)
  pmf <- data.frame(defects = support, prob = probs)
  .as_ssm_validate_pmf(pmf)
  pmf
}

.as_ssm_pmf_median <- function(pmf) {
  .as_ssm_validate_pmf(pmf)
  idx <- which(cumsum(pmf$prob) >= 0.5)[1L]
  if (is.na(idx)) return(NA_integer_)
  as.integer(pmf$defects[idx])
}

.as_ssm_beta_labels <- function(parameters, cov_labels) {
  labels <- as.character(parameters)
  beta_idx <- grep("^beta_predictor\\[[0-9]+\\]$", labels)
  if (length(beta_idx) > 0L) {
    idx <- as.integer(sub("^beta_predictor\\[([0-9]+)\\]$", "\\1", labels[beta_idx]))
    labels[beta_idx] <- paste0(labels[beta_idx], " (", cov_labels[idx], ")")
  }
  labels
}

.as_ssm_extract_and_validate <- function(sub_view, defect_col, sample_col, lot_size_col, lot_num_col, cov_cols) {
  df <- sub_view$to_data_frame()
  if (nrow(df) == 0L) return(list(error = "The dataset is empty."))

  check_num <- function(raw, label, must_whole = FALSE, must_nonneg = FALSE, allow_ordinal_labels = FALSE) {
    x <- raw
    if (allow_ordinal_labels && (is.factor(x) || is.character(x))) {
      ch <- as.character(x)
      parsed <- suppressWarnings(as.numeric(ch))
      if (any(is.na(ch) != is.na(parsed))) {
        return(list(error = sprintf("%s must contain numeric values.", label)))
      }
      x <- parsed
    } else if (is.factor(x) || is.character(x) || is.logical(x)) {
      return(list(error = sprintf("%s must contain numeric values.", label)))
    }
    if (!is.numeric(x) || is.complex(x)) {
      return(list(error = sprintf("%s must contain numeric values.", label)))
    }
    if (any(!is.finite(x))) {
      return(list(error = sprintf("%s cannot contain missing or non-finite values.", label)))
    }
    if (isTRUE(must_whole) && any(x != floor(x))) {
      return(list(error = sprintf("%s must contain whole numbers only.", label)))
    }
    if (isTRUE(must_nonneg) && any(x < 0)) {
      return(list(error = sprintf("%s cannot contain negative values.", label)))
    }
    if (isTRUE(must_whole) && any(x >= .Machine$integer.max)) {
      return(list(error = sprintf("%s must be smaller than %d for this analysis.", label, .Machine$integer.max)))
    }
    list(error = NULL, value = as.numeric(x))
  }

  y_chk <- check_num(df[[defect_col]], "Defect Count", must_whole = TRUE, must_nonneg = TRUE, allow_ordinal_labels = TRUE)
  if (!is.null(y_chk$error)) return(list(error = y_chk$error))
  n_chk <- check_num(df[[sample_col]], "Sample Size", must_whole = TRUE, must_nonneg = TRUE, allow_ordinal_labels = TRUE)
  if (!is.null(n_chk$error)) return(list(error = n_chk$error))
  s_chk <- check_num(df[[lot_size_col]], "Lot Size", must_whole = TRUE, must_nonneg = TRUE, allow_ordinal_labels = TRUE)
  if (!is.null(s_chk$error)) return(list(error = s_chk$error))
  t_chk <- check_num(df[[lot_num_col]], "Lot Number", allow_ordinal_labels = TRUE)
  if (!is.null(t_chk$error)) return(list(error = t_chk$error))

  if (anyDuplicated(t_chk$value)) {
    return(list(error = "Each lot number must occur only once. When inspecting more items from an existing lot, update that lot's sample size and defect count instead of adding another row."))
  }

  ord <- order(t_chk$value)
  y_s <- as.integer(y_chk$value[ord])
  n_s <- as.integer(n_chk$value[ord])
  s_s <- as.integer(s_chk$value[ord])
  t_s <- as.numeric(t_chk$value[ord])

  cov_cols <- cov_cols[nzchar(cov_cols)]
  cov_labels <- vapply(cov_cols, function(c) sub_view$display_name(c), character(1L), USE.NAMES = FALSE)
  X_mat <- matrix(numeric(0), nrow = length(y_s), ncol = 0L)

  if (length(cov_cols) > 0L) {
    if (anyDuplicated(cov_cols)) {
      return(list(error = "Assign each covariate only once."))
    }
    if (length(y_s) < 2L) {
      return(list(error = "At least two lots with varying predictor values are required when using the predictor model."))
    }
    raw_list <- vector("list", length(cov_cols))
    for (i in seq_along(cov_cols)) {
      lbl <- cov_labels[i]
      chk <- check_num(df[[cov_cols[i]]], sprintf("Covariate %s", lbl))
      if (!is.null(chk$error)) return(list(error = chk$error))
      v <- chk$value[ord]
      if (length(unique(v)) < 2L) {
        return(list(error = sprintf("Covariate %s must vary across lots.", lbl)))
      }
      sd_v <- stats::sd(v)
      if (!is.finite(sd_v) || sd_v <= 0) {
        return(list(error = sprintf("Covariate %s cannot be standardized numerically. Rescale its values and try again.", lbl)))
      }
      raw_list[[i]] <- (v - mean(v)) / sd_v
    }
    X_mat <- do.call(cbind, raw_list)
    dimnames(X_mat) <- NULL
    if (any(!is.finite(X_mat))) {
      return(list(error = "The covariates cannot be standardized numerically. Rescale their values and try again."))
    }
    if (qr(cbind(1, X_mat), tol = 1e-10)$rank < length(cov_cols) + 1L) {
      return(list(error = "The covariates are linearly dependent (for example, one is a rescaled or shifted copy of another), or there are too few lots to distinguish their effects. Remove redundant covariates or add lots with distinct covariate values."))
    }
  }

  if (any(y_s > n_s)) {
    return(list(error = "Observed defects cannot exceed the sample size for any lot."))
  }
  if (any(n_s > s_s)) {
    return(list(error = "Sample size cannot exceed the lot size for any lot."))
  }

  list(
    error      = NULL,
    y          = y_s,
    n          = n_s,
    s          = s_s,
    t          = t_s,
    X          = X_mat,
    cov_labels = cov_labels
  )
}

# ── Cached Stan MCMC Step (Pointer-Free Output for BLAKE3 CAS) ────────────────

step_ssm_fit <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    y_int, n_int, s_int, X_mat,
    prior_a, prior_b, prior_sigma_sd, prior_beta_scale,
    burnin, samples, chains, thinning, seed, adapt_delta, max_treedepth) {
  jaspNg::jasp_check_cancelled()
  .as_with_null_device({
    old_cores <- getOption("mc.cores")
    options(mc.cores = 1L)
    on.exit(options(mc.cores = old_cores), add = TRUE)

    T_len <- length(y_int)
    K_dim <- if (is.matrix(X_mat)) ncol(X_mat) else 0L
    use_pred <- K_dim > 0L

    stan_data <- list(
      T              = as.integer(T_len),
      n              = array(as.integer(n_int), dim = T_len),
      s              = array(as.integer(s_int), dim = T_len),
      y              = array(as.integer(y_int), dim = T_len),
      prior_theta1_a = as.numeric(prior_a),
      prior_theta1_b = as.numeric(prior_b),
      prior_sigma_sd = as.numeric(prior_sigma_sd)
    )
    if (use_pred) {
      stan_data$K <- as.integer(K_dim)
      stan_data$X <- unname(matrix(as.numeric(X_mat), nrow = T_len, ncol = K_dim))
      stan_data$prior_beta_scale <- as.numeric(prior_beta_scale)
    }

    ctrl <- list()
    if (is.numeric(adapt_delta) && length(adapt_delta) == 1L &&
        is.finite(adapt_delta) && adapt_delta > 0 && adapt_delta < 1) {
      ctrl$adapt_delta <- as.numeric(adapt_delta)
    }
    if (is.numeric(max_treedepth) && length(max_treedepth) == 1L &&
        is.finite(max_treedepth) && max_treedepth > 0) {
      ctrl$max_treedepth <- as.integer(max_treedepth)
    }

    model_name <- if (use_pred) "complex" else "simple"
    model <- .as_get_stan_model(model_name)

    stan_fit <- suppressWarnings(rstan::sampling(
      object  = model,
      data    = stan_data,
      init    = .as_ssm_mixture_init(stan_data, as.integer(chains), predictor = use_pred),
      chains  = as.integer(chains),
      iter    = as.integer(burnin) + as.integer(samples),
      warmup  = as.integer(burnin),
      thin    = as.integer(thinning),
      cores   = 1L,
      refresh = 0L,
      seed    = as.integer(seed),
      control = ctrl
    ))

    jaspNg::jasp_check_cancelled()

    ext <- rstan::extract(stan_fit)
    y_pred <- as.numeric(ext$y_pred)
    if (length(y_pred) == 0L) {
      stop("Sampling produced no posterior predictive draws. Check the sampler output and MCMC settings, then refit. An acceptance decision cannot be calculated.", call. = FALSE)
    }
    theta <- unname(matrix(as.numeric(ext$theta), ncol = T_len))
    beta_draws <- if (use_pred) {
      b <- ext$beta_predictor
      if (is.null(dim(b))) matrix(as.numeric(b), ncol = 1L) else unname(matrix(as.numeric(b), ncol = K_dim))
    } else {
      NULL
    }

    sm_raw <- suppressWarnings(rstan::summary(stan_fit)$summary)
    sm_mat <- matrix(
      as.numeric(sm_raw),
      nrow = nrow(sm_raw),
      ncol = ncol(sm_raw),
      dimnames = list(as.character(rownames(sm_raw)), as.character(colnames(sm_raw)))
    )

    eff_td <- if (is.null(ctrl$max_treedepth)) 10L else ctrl$max_treedepth
    diag_res <- tryCatch(
      .as_ssm_extract_diagnostics(stan_fit, T_len, use_pred, eff_td, as.integer(thinning), as.integer(chains)),
      error = function(e) list(error = conditionMessage(e))
    )

    # Return strictly plain R objects (zero Stan S4 / externalptr objects in CAS!)
    list(
      theta       = theta,
      y_pred      = y_pred,
      beta_draws  = beta_draws,
      summary     = sm_mat,
      diagnostics = diag_res
    )
  })
}

# ── Exported Analysis ─────────────────────────────────────────────────────────

#' Bayesian State-Space Acceptance Sampling (NEO R NG)
#' @export
BayesianSSMforAS <- jaspNg::jasp_analysis(
  "BayesianSSMforAS",
  options    = BayesianSSMforASOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .as_first_dataset(datasets)

  summary_cols <- list(
    jaspNg::jasp_col("t", "Lot Nr.", "string"),
    jaspNg::jasp_col("y", "Obs. Defects", "int"),
    jaspNg::jasp_col("pred", "Median Pred. Defects", "int"),
    jaspNg::jasp_col("massAQL", "Mass < AQL", "number"),
    jaspNg::jasp_col("massRQL", "Mass > RQL", "number"),
    jaspNg::jasp_col("decision", "Decision", "string")
  )

  ready <- !.as_null_or_empty(opts$defect_count) &&
    !.as_null_or_empty(opts$sample_size) &&
    !.as_null_or_empty(opts$lot_size) &&
    !.as_null_or_empty(opts$lot_number)

  if (!ready || is.null(data)) {
    report$table("summaryTable", "Posterior Summary (Current Lot)", columns = summary_cols, rows = list())
    return(report)
  }

  cov_cols <- opts$covariates
  cov_cols <- cov_cols[nzchar(cov_cols)]
  req_cols <- unique(c(opts$defect_count, opts$sample_size, opts$lot_size, opts$lot_number, cov_cols))
  missing_cols <- setdiff(req_cols, data$columns)
  if (length(missing_cols) > 0L) {
    lbls <- vapply(missing_cols, function(c) jaspNg::jasp_decode(c), character(1L), USE.NAMES = FALSE)
    report$callout(
      "analysisError",
      sprintf("The following assigned variables are missing from the dataset: %s.", paste(lbls, collapse = ", ")),
      level = "error",
      title = "Analysis Error"
    )
    return(report)
  }

  sub_view <- data$select(req_cols)
  prep <- .as_ssm_extract_and_validate(
    sub_view,
    opts$defect_count,
    opts$sample_size,
    opts$lot_size,
    opts$lot_number,
    cov_cols
  )
  if (!is.null(prep$error)) {
    report$callout("analysisError", prep$error, level = "error", title = "Analysis Error")
    return(report)
  }

  prior_a <- opts$model_initial_baseline_alpha
  prior_b <- opts$model_initial_baseline_beta
  prior_sigma <- opts$model_innovation_prior_scale
  prior_beta <- opts$model_predictor_cauchy_scale

  if (!is.finite(prior_a) || prior_a <= 0 || !is.finite(prior_b) || prior_b <= 0) {
    report$callout("analysisError", "Initial Beta prior shapes must be finite and strictly positive.", level = "error", title = "Analysis Error")
    return(report)
  }
  if (!is.finite(prior_sigma) || prior_sigma <= 0) {
    report$callout("analysisError", "Baseline innovation half-normal prior scale must be finite and strictly positive.", level = "error", title = "Analysis Error")
    return(report)
  }
  if (ncol(prep$X) > 0L && (!is.finite(prior_beta) || prior_beta <= 0)) {
    report$callout("analysisError", "Predictor Cauchy prior scale must be finite and strictly positive.", level = "error", title = "Analysis Error")
    return(report)
  }

  fit <- tryCatch(
    step_ssm_fit(
      y_int            = prep$y,
      n_int            = prep$n,
      s_int            = prep$s,
      X_mat            = prep$X,
      prior_a          = prior_a,
      prior_b          = prior_b,
      prior_sigma_sd   = prior_sigma,
      prior_beta_scale = prior_beta,
      burnin           = opts$advanced_mcmc_burnin,
      samples          = opts$advanced_mcmc_samples,
      chains           = opts$advanced_mcmc_chains,
      thinning         = opts$advanced_mcmc_thinning,
      seed             = opts$advanced_mcmc_seed,
      adapt_delta      = opts$advanced_mcmc_adapt_delta,
      max_treedepth    = opts$advanced_mcmc_max_tree_depth
    ),
    error = function(e) list(error = sprintf("Estimation failed: %s", conditionMessage(e)))
  )
  if (!is.null(fit$error)) {
    report$callout("analysisError", fit$error, level = "error", title = "Analysis Error")
    return(report)
  }

  T_len <- length(prep$y)
  tT <- prep$t[T_len]
  sT <- prep$s[T_len]
  nT <- prep$n[T_len]
  yT <- prep$y[T_len]
  y_pred <- fit$y_pred

  pmf <- tryCatch(
    .as_ssm_compute_predictive_pmf(y_pred, sT, nT, yT),
    error = function(e) list(error = conditionMessage(e))
  )
  if (is.list(pmf) && !is.data.frame(pmf) && !is.null(pmf$error)) {
    report$callout("analysisError", pmf$error, level = "error", title = "Analysis Error")
    return(report)
  }

  # Diagnostics warnings upfront when full report is off
  diag_msgs <- .as_ssm_diagnostic_messages(fit$diagnostics)
  if (!isTRUE(opts$mcmc_diagnostic_report) && length(diag_msgs) > 0L) {
    report$callout(
      "samplerDiagnostics",
      .as_ssm_diagnostic_markdown(fit$diagnostics, details = FALSE),
      level = "warning",
      title = "Sampling Warnings"
    )
  }

  # 1. Posterior Summary (Current Lot)
  aql_lim <- .as_ssm_count_limit(opts$settings_acceptable_quality_level, sT)
  rql_lim <- .as_ssm_count_limit(opts$settings_rejectable_quality_level, sT)
  mass_aql <- sum(y_pred < aql_lim) / length(y_pred)
  mass_rql <- sum(y_pred > rql_lim) / length(y_pred)

  acc_thr <- opts$settings_acceptance_threshold
  rej_thr <- opts$settings_rejection_threshold
  acc_pct <- format(100 * acc_thr, trim = TRUE, scientific = FALSE, digits = 10L)
  rej_pct <- format(100 * rej_thr, trim = TRUE, scientific = FALSE, digits = 10L)

  if (is.finite(mass_rql) && mass_rql < acc_thr) {
    decision <- "Consider to Accept"
    dec_note <- sprintf(
      "Acceptance is suggested because the posterior predictive probability that the lot's defect proportion exceeds the RQL is below the acceptance threshold of %s%%.",
      acc_pct
    )
  } else if (is.finite(mass_rql) && is.finite(mass_aql) && mass_rql > acc_thr && mass_aql < rej_thr) {
    decision <- "Consider to Reject"
    dec_note <- sprintf(
      "Rejection is suggested because the posterior predictive probability of exceeding the RQL is greater than %s%%, while the probability of falling below the AQL is less than %s%%.",
      acc_pct, rej_pct
    )
  } else {
    decision <- "Consider to Continue"
    dec_note <- sprintf(
      "Further sampling is suggested because neither decision criterion is met at the selected thresholds: %s%% for acceptance and %s%% for rejection.",
      acc_pct, rej_pct
    )
  }

  report$table(
    "summaryTable",
    "Posterior Summary (Current Lot)",
    columns = summary_cols,
    rows = list(list(
      t        = format(tT, trim = TRUE, scientific = FALSE, digits = 15L),
      y        = as.integer(yT),
      pred     = .as_ssm_pmf_median(pmf),
      massAQL  = as.numeric(mass_aql),
      massRQL  = as.numeric(mass_rql),
      decision = decision
    )),
    footnotes = c(dec_note)
  )

  # 2. Predictor Coefficients Table (shown automatically when covariates assigned)
  K_dim <- length(prep$cov_labels)
  if (K_dim > 0L) {
    beta <- fit$beta_draws
    if (!is.matrix(beta) || nrow(beta) == 0L || ncol(beta) != K_dim || any(!is.finite(beta))) {
      report$callout(
        "predictorSummaryError",
        "Finite posterior draws for every predictor are required to summarize the coefficients. Inspect the sampling diagnostics.",
        level = "warning",
        title = "Predictor Coefficients"
      )
    } else {
      pred_rows <- lapply(seq_len(K_dim), function(i) {
        col_v <- beta[, i]
        qs <- stats::quantile(col_v, probs = c(0.025, 0.5, 0.975), names = FALSE)
        list(
          predictor = prep$cov_labels[i],
          mean      = mean(col_v),
          median    = qs[2L],
          lower     = qs[1L],
          upper     = qs[3L]
        )
      })
      report$table(
        "predictorSummary",
        "Predictor Coefficients",
        columns = list(
          jaspNg::jasp_col("predictor", "Predictor", "string"),
          jaspNg::jasp_col("mean", "Mean", "number"),
          jaspNg::jasp_col("median", "Median", "number"),
          jaspNg::jasp_col("lower", "Lower", "number", overtitle = "95% Credible Interval"),
          jaspNg::jasp_col("upper", "Upper", "number", overtitle = "95% Credible Interval")
        ),
        rows = pred_rows,
        footnotes = c(
          "Coefficients describe the change in log-odds of a defect per one SD increase in the covariate, holding the latent baseline and other covariates fixed. Intervals are equal-tailed."
        )
      )
    }
  }

  # 3. Plots
  theta_pct <- fit$theta * 100
  if (isTRUE(opts$plot_state_time_series)) {
    th_mean <- colMeans(theta_pct)
    th_lo   <- apply(theta_pct, 2L, stats::quantile, probs = 0.025, names = FALSE)
    th_hi   <- apply(theta_pct, 2L, stats::quantile, probs = 0.975, names = FALSE)
    report$plot(
      "ssm_statePlot",
      "Latent State Trajectory",
      .as_plot_ssm_state(prep$t, th_mean, th_lo, th_hi),
      width = 600L, height = 380L
    )
  }

  if (isTRUE(opts$plot_posterior_predictive)) {
    report$plot(
      "predPlot",
      "Posterior Predictive",
      .as_plot_ssm_prediction(y_pred, pmf, aql_lim, rql_lim),
      width = 520L, height = 380L
    )
  }

  if (isTRUE(opts$plot_latest_defect_rate)) {
    th_last <- as.numeric(theta_pct[, ncol(theta_pct)])
    if (length(th_last) < 2L || any(!is.finite(th_last))) {
      report$callout(
        "postDistError",
        "Finite posterior draws are required to plot the defect-rate density. Inspect the sampling diagnostics.",
        level = "warning",
        title = "Posterior Defect Rate"
      )
    } else if (all(th_last == th_last[1L])) {
      report$callout(
        "postDistError",
        "The posterior defect-rate draws have no variation, so a density cannot be estimated. Inspect the sampling diagnostics.",
        level = "warning",
        title = "Posterior Defect Rate"
      )
    } else {
      report$plot(
        "postDist",
        "Posterior Defect Rate",
        .as_plot_ssm_latest_defect_rate(th_last),
        width = 500L, height = 380L
      )
    }
  }

  if (K_dim > 0L && isTRUE(opts$plot_predictor_coefficient)) {
    beta <- fit$beta_draws
    if (!is.matrix(beta) || nrow(beta) < 2L || ncol(beta) != K_dim || any(!is.finite(beta))) {
      report$callout(
        "betaPlotError",
        "Finite posterior draws for every predictor are required to plot the coefficients. Inspect the sampling diagnostics.",
        level = "warning",
        title = "Predictor Coefficients"
      )
    } else if (any(vapply(seq_len(K_dim), function(i) all(beta[, i] == beta[1L, i]), logical(1L)))) {
      report$callout(
        "betaPlotError",
        "The posterior draws for one or more predictor coefficients have no variation, so their densities cannot be estimated. Inspect the sampling diagnostics.",
        level = "warning",
        title = "Predictor Coefficients"
      )
    } else {
      report$plot(
        "betaPlot",
        "Predictor Coefficients",
        .as_plot_ssm_beta_coefficients(beta, prep$cov_labels),
        width = 500L, height = as.integer(280L * K_dim)
      )
    }
  }

  # 4. Full Computational Diagnostics Report (when checked)
  if (isTRUE(opts$mcmc_diagnostic_report)) {
    report$callout(
      "samplerDiagnostics",
      .as_ssm_diagnostic_markdown(fit$diagnostics, details = TRUE),
      level = if (length(diag_msgs) > 0L) "warning" else "info",
      title = "Computational Diagnostics"
    )
  }

  # 5. MCMC Diagnostics Overview Table
  if (isTRUE(opts$mcmc_diagnostic_overview_table)) {
    sm <- fit$summary
    all_names <- rownames(sm)
    pars <- character(0)
    if (isTRUE(opts$mcmc_diagnostic_overview_theta)) {
      pars <- c(pars, grep("^theta\\[", all_names, value = TRUE))
    }
    if (isTRUE(opts$mcmc_diagnostic_overview_sigma) && "sigma_eta" %in% all_names) {
      pars <- c(pars, "sigma_eta")
    }
    if (isTRUE(opts$mcmc_diagnostic_overview_prediction) && "y_pred" %in% all_names) {
      pars <- c(pars, "y_pred")
    }
    if (K_dim > 0L && isTRUE(opts$mcmc_diagnostic_overview_beta)) {
      pars <- c(pars, grep("^beta_predictor\\[[0-9]+\\]$", all_names, value = TRUE))
    }

    if (length(pars) == 0L) {
      report$callout(
        "mcmcSummaryError",
        "No parameters selected for the MCMC diagnostics table.",
        level = "warning",
        title = "MCMC Diagnostics"
      )
    } else {
      sm_sel <- sm[pars, , drop = FALSE]
      par_lbls <- .as_ssm_beta_labels(rownames(sm_sel), prep$cov_labels)
      m_rows <- lapply(seq_len(nrow(sm_sel)), function(i) {
        list(
          parameter = par_lbls[i],
          mean      = as.numeric(sm_sel[i, "mean"]),
          sd        = as.numeric(sm_sel[i, "sd"]),
          n_eff     = as.numeric(sm_sel[i, "n_eff"]),
          Rhat      = as.numeric(sm_sel[i, "Rhat"])
        )
      })
      report$table(
        "mcmcSummary",
        "MCMC Diagnostics",
        columns = list(
          jaspNg::jasp_col("parameter", "Parameter", "string"),
          jaspNg::jasp_col("mean", "Mean", "number"),
          jaspNg::jasp_col("sd", "SD", "number"),
          jaspNg::jasp_col("n_eff", "ESS", "number"),
          jaspNg::jasp_col("Rhat", "R-hat", "number")
        ),
        rows = m_rows,
        footnotes = c(
          "ESS and R-hat are RStan's traditional raw-draw ESS and split R-hat summaries. The automatic computational checks use rank-normalized split R-hat and bulk/tail ESS for all sampled parameters. Diagnostics can be undefined for constant generated quantities, such as predicted defects after complete inspection."
        )
      )
    }
  }

  report
}
