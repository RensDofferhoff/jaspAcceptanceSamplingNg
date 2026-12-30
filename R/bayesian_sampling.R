# Bayesian Acceptance Sampling (`BayesianSampling`, NEO R NG)
# Exact log-scale Beta-tail math, impartial 2-region & 3-region prior solvers,
# adjacent-count ratio Beta-Binomial PPD, and theme-free Vega-Lite v6 plots.

# ── Option Schema ─────────────────────────────────────────────────────────────

BayesianSamplingOptions <- jaspNg::jasp_options(
  # 1. Planning
  planning_acceptable_quality_level           = jaspNg::opt_number(default = 0.05),
  planning_rejectable_quality_level           = jaspNg::opt_number(default = 0.15),
  planning_prior_distribution                 = jaspNg::opt_enum(
    c("impartial", "impartialThreeRegion", "uniform", "custom"),
    default = "impartial"
  ),
  planning_prior_impartial_shape              = jaspNg::opt_enum(c("unimodal", "uShaped"), default = "unimodal"),
  planning_prior_impartial_custom_location    = jaspNg::opt_bool(default = FALSE),
  planning_prior_impartial_location           = jaspNg::opt_number(default = 0.05),
  planning_prior_three_region_shape_constraint = jaspNg::opt_enum(
    c("none", "nonUShaped", "bothAtLeastOne"),
    default = "none"
  ),
  planning_prior_alpha                        = jaspNg::opt_number(default = 1.0),
  planning_prior_beta                         = jaspNg::opt_number(default = 1.0),
  planning_maximum_sample_size                = jaspNg::opt_int(default = 40L, min = 1L),
  planning_minimum_bayes_factor               = jaspNg::opt_number(default = 30.0),
  planning_plan_table                         = jaspNg::opt_bool(default = FALSE),
  planning_prior_plot                         = jaspNg::opt_bool(default = FALSE),
  planning_three_hypothesis_bayes_factor_table = jaspNg::opt_bool(default = FALSE),
  # 2. Inference
  inference_posterior                         = jaspNg::opt_bool(default = FALSE),
  inference_sample_size                       = jaspNg::opt_int(default = 30L, min = 1L),
  inference_observed_defectives               = jaspNg::opt_int(default = 0L, min = 0L),
  inference_lot_size                          = jaspNg::opt_int(default = 100L, min = 1L),
  inference_decision_table                    = jaspNg::opt_bool(default = FALSE),
  inference_posterior_plot                    = jaspNg::opt_bool(default = FALSE),
  inference_posterior_predictive_plot         = jaspNg::opt_bool(default = FALSE)
)

# ── High-Precision Log-Beta & Prior Calibration Helpers ───────────────────────

.bs_raise_num_error <- function() {
  stop(
    "The Bayes factor could not be calculated reliably for these inputs. Please adjust the quality limits or prior parameters.",
    call. = FALSE
  )
}

.bs_log_beta_tail_cf <- function(q, alpha, beta) {
  tiny <- 1e-300
  guard <- function(val) {
    if (!is.finite(val)) .bs_raise_num_error()
    if (abs(val) < tiny) if (val < 0) -tiny else tiny else val
  }
  total <- alpha + beta
  alpha_plus <- alpha + 1
  alpha_minus <- alpha - 1
  c_val <- 1
  d_val <- 1 / guard(1 - total * q / alpha_plus)
  frac <- d_val
  converged <- FALSE
  for (m in seq_len(10000L)) {
    two_m <- 2 * m
    term <- m * (beta - m) * q / ((alpha_minus + two_m) * (alpha + two_m))
    d_val <- 1 / guard(1 + term * d_val)
    c_val <- guard(1 + term / c_val)
    frac <- frac * d_val * c_val

    term <- -(alpha + m) * (total + m) * q / ((alpha + two_m) * (alpha_plus + two_m))
    d_val <- 1 / guard(1 + term * d_val)
    c_val <- guard(1 + term / c_val)
    chg <- d_val * c_val
    frac <- frac * chg
    if (abs(chg - 1) <= 8 * .Machine$double.eps) {
      converged <- TRUE
      break
    }
  }
  if (!converged || !is.finite(frac) || frac <= 0) .bs_raise_num_error()
  res <- alpha * log(q) + beta * log1p(-q) - lbeta(alpha, beta) + log(frac) - log(alpha)
  if (!is.finite(res) || res > 0) .bs_raise_num_error()
  res
}

.bs_log_beta_tails <- function(q, alpha, beta) {
  sz <- max(length(q), length(alpha), length(beta))
  q <- rep_len(as.numeric(q), sz)
  alpha <- rep_len(as.numeric(alpha), sz)
  beta <- rep_len(as.numeric(beta), sz)
  if (any(!is.finite(q) | q <= 0 | q >= 1 | !is.finite(alpha) | alpha <= 0 | !is.finite(beta) | beta <= 0)) {
    .bs_raise_num_error()
  }
  lower <- suppressWarnings(stats::pbeta(q, alpha, beta, log.p = TRUE))
  upper <- suppressWarnings(stats::pbeta(q, alpha, beta, lower.tail = FALSE, log.p = TRUE))

  repair <- which(!is.finite(lower) | !is.finite(upper) | lower > 0 | upper > 0 | pmin(lower, upper) < -700)
  for (i in repair) {
    lower_is_small <- if (is.na(lower[i]) || is.na(upper[i])) {
      q[i] < (alpha[i] + 1) / (alpha[i] + beta[i] + 2)
    } else {
      lower[i] < upper[i]
    }
    small <- if (lower_is_small) {
      .bs_log_beta_tail_cf(q[i], alpha[i], beta[i])
    } else {
      .bs_log_beta_tail_cf(1 - q[i], beta[i], alpha[i])
    }
    large <- if (small < -log(2)) log1p(-exp(small)) else log(-expm1(small))
    lower[i] <- if (lower_is_small) small else large
    upper[i] <- if (lower_is_small) large else small
  }
  if (any(!is.finite(lower) | !is.finite(upper) | lower > 0 | upper > 0)) .bs_raise_num_error()
  list(lower = lower, upper = upper)
}

.bs_log_beta_interval <- function(lower, upper, alpha, beta, lower_tails, upper_tails) {
  gaps <- c(upper_tails$lower - lower_tails$lower, lower_tails$upper - upper_tails$upper)
  side <- which.max(gaps)
  if (length(side) && gaps[side] > 1e-4) {
    large <- if (side == 1L) upper_tails$lower else lower_tails$upper
    return(large + log(-expm1(-gaps[side])))
  }
  width <- upper - lower
  peak_pts <- c(lower, upper)
  if (alpha > 1 && beta > 1) {
    mode_pt <- (alpha - 1) / (alpha + beta - 2)
    if (mode_pt > lower && mode_pt < upper) peak_pts <- c(peak_pts, mode_pt)
  }
  log_peak <- max(stats::dbeta(peak_pts, alpha, beta, log = TRUE))
  integ <- tryCatch(
    stats::integrate(
      function(t) exp(stats::dbeta(lower + width * t, alpha, beta, log = TRUE) - log_peak),
      0, 1, rel.tol = 1e-10, abs.tol = 1e-12, subdivisions = 1000L, stop.on.error = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(integ) || integ$message != "OK" || !is.finite(integ$value) || integ$value <= 0) {
    .bs_raise_num_error()
  }
  res <- log(width) + log_peak + log(integ$value)
  if (!is.finite(res) || res > 0) .bs_raise_num_error()
  res
}

.bs_log_three_region_probs <- function(aql, rql, alpha, beta) {
  at_aql <- .bs_log_beta_tails(aql, alpha, beta)
  at_rql <- .bs_log_beta_tails(rql, alpha, beta)
  c(
    good   = at_aql$lower,
    middle = .bs_log_beta_interval(aql, rql, alpha, beta, at_aql, at_rql),
    bad    = at_rql$upper
  )
}

.bs_log_bf <- function(rql, n, c_vals, alpha, beta, prior_log_tails = NULL) {
  prior <- if (is.null(prior_log_tails)) .bs_log_beta_tails(rql, alpha, beta) else prior_log_tails
  post <- .bs_log_beta_tails(rql, alpha + c_vals, beta + n - c_vals)
  log_bf <- (post$lower - post$upper) - (prior$lower - prior$upper)
  tol <- 16 * .Machine$double.eps * pmax(
    1, abs(post$lower) + abs(post$upper) + abs(prior$lower) + abs(prior$upper)
  )
  if (any(!is.finite(log_bf) | !is.finite(tol))) .bs_raise_num_error()
  list(log_bf = log_bf, tolerance = tol)
}

.bs_meets_log_bf <- function(log_bf, log_target, tolerance = 0) {
  log_bf >= (log_target - tolerance)
}

.bs_format_bf <- function(log_bf, digits = 2L) {
  vapply(log_bf, function(value) {
    if (!is.finite(value)) .bs_raise_num_error()
    if (value >= log(0.5 * 10^(-digits)) && value < log(1e6)) {
      disp <- sprintf(paste0("%.", digits, "f"), exp(value))
      if (as.numeric(disp) > 0) return(disp)
    }
    exponent <- floor(value / log(10))
    mantissa <- exp(value - exponent * log(10))
    if (round(mantissa, digits) >= 10) {
      mantissa <- 1
      exponent <- exponent + 1
    }
    paste0(
      sprintf(paste0("%.", digits, "f"), mantissa),
      "e",
      if (exponent >= 0) "+" else "-",
      sprintf("%.0f", abs(exponent))
    )
  }, character(1L), USE.NAMES = FALSE)
}

.bs_beta_binomial_pmf <- function(x, trials, alpha, beta) {
  if (trials == 0L) {
    out <- numeric(length(x))
    out[is.na(x)] <- NA_real_
    out[!is.na(x) & x == 0] <- 1.0
    return(out)
  }
  k <- seq_len(trials)
  log_ratio <- log(trials - k + 1) - log(k) + log(alpha + (k - 1)) - log(beta + (trials - k))
  log_w <- c(0, cumsum(log_ratio))
  w <- exp(log_w - max(log_w))
  probs <- w / sum(w)

  out <- numeric(length(x))
  valid <- is.finite(x) & x >= 0 & x <= trials & x == floor(x)
  out[valid] <- probs[x[valid] + 1L]
  out[is.na(x)] <- NA_real_
  out
}

.bs_count_limit <- function(proportion, lot_size) {
  limit <- proportion * lot_size
  int_lim <- round(limit)
  tol <- 2 * .Machine$double.eps * abs(limit)
  if (abs(limit - int_lim) <= tol) limit <- int_lim
  as.integer(floor(limit))
}

.bs_acceptance_number <- function(n, rql, min_bf, alpha, beta) {
  if (!is.finite(n) || !is.finite(rql) || !is.finite(min_bf) ||
      !is.finite(alpha) || !is.finite(beta) || n < 0 || min_bf <= 0) {
    return(NA_integer_)
  }
  counts <- seq.int(0L, as.integer(floor(n)))
  ev <- .bs_log_bf(rql, n, counts, alpha, beta)
  acc <- counts[.bs_meets_log_bf(ev$log_bf, log(min_bf), ev$tolerance)]
  if (length(acc) > 0L) as.integer(max(acc)) else NA_integer_
}

.bs_find_increasing_log_root <- function(f, failure, start = 0) {
  lo_lim <- log(.Machine$double.xmin) + log(.Machine$double.eps)
  hi_lim <- log(.Machine$double.xmax)
  start <- min(hi_lim, max(lo_lim, start))
  at_start <- f(start)
  if (!is.finite(at_start)) failure()
  if (at_start == 0) return(start)
  dir <- if (at_start < 0) 1 else -1
  step <- 1
  repeat {
    bound <- min(hi_lim, max(lo_lim, start + dir * step))
    at_bound <- f(bound)
    if (!is.finite(at_bound)) failure()
    if (at_bound == 0) return(bound)
    if (sign(at_start) != sign(at_bound)) break
    if (bound == lo_lim || bound == hi_lim) failure()
    step <- 2 * step
  }
  if (dir > 0) {
    stats::uniroot(f, c(start, bound), f.lower = at_start, f.upper = at_bound,
                   tol = .Machine$double.eps, maxiter = 1000L, check.conv = TRUE)$root
  } else {
    stats::uniroot(f, c(bound, start), f.lower = at_bound, f.upper = at_start,
                   tol = .Machine$double.eps, maxiter = 1000L, check.conv = TRUE)$root
  }
}

.bs_solve_three_region <- function(c1, c2, pi_vec = c(1/3, 1/3, 1/3),
                                   constraint = c("none", "nonUShaped", "bothAtLeastOne")) {
  constraint <- match.arg(constraint)
  if (length(c1) != 1L || !is.numeric(c1) || !is.finite(c1) ||
      length(c2) != 1L || !is.numeric(c2) || !is.finite(c2) ||
      c1 <= 0 || c1 >= c2 || c2 >= 1) {
    stop("Please ensure 0 < AQL < RQL < 1.", call. = FALSE)
  }

  failure <- function() {
    stop(sprintf(
      "Could not reliably calibrate a three-region Beta prior for AQL %s and RQL %s. Change the quality limits or choose a Custom prior.",
      .as_format_quality(c1), .as_format_quality(c2)
    ), call. = FALSE)
  }
  allowed <- function(p) {
    switch(constraint, none = TRUE, nonUShaped = any(p >= 1), bothAtLeastOne = all(p >= 1))
  }
  calibrated <- function(p) {
    if (any(!is.finite(p) | p <= 0)) return(FALSE)
    probs <- exp(.bs_log_three_region_probs(c1, c2, p[1L], p[2L]))
    all(is.finite(probs)) && all(abs(probs - pi_vec) <= 1e-8)
  }
  p1 <- pi_vec[1L]
  p2 <- sum(pi_vec[1:2])

  params <- tryCatch({
    beta_for_alpha <- function(log_a) {
      a <- exp(log_a)
      if (!is.finite(a) || a <= 0) failure()
      obj <- function(log_b) {
        b <- exp(log_b)
        if (!is.finite(b) || b <= 0) failure()
        v <- suppressWarnings(tryCatch(stats::pbeta(c1, a, b), error = function(e) NA_real_))
        if (!is.finite(v)) failure()
        v - p1
      }
      .bs_find_increasing_log_root(obj, failure = failure, start = log_a + log1p(-c1) - log(c1))
    }
    obj_outer <- function(log_a) {
      log_b <- beta_for_alpha(log_a)
      v <- suppressWarnings(tryCatch(stats::pbeta(c2, exp(log_a), exp(log_b)), error = function(e) NA_real_))
      if (!is.finite(v)) failure()
      v - p2
    }
    log_a <- .bs_find_increasing_log_root(obj_outer, failure = failure)
    log_b <- beta_for_alpha(log_a)
    p <- c(alpha = exp(log_a), beta = exp(log_b))
    if (!calibrated(p)) failure()
    p
  }, error = function(e) failure())

  if (!allowed(params)) {
    cands <- list(
      c(alpha = 1, beta = log1p(-p1) / log1p(-c1)),
      c(alpha = log(p1) / log(c1), beta = 1),
      c(alpha = 1, beta = 1)
    )
    valid <- tryCatch(vapply(cands, function(p) allowed(p) && calibrated(p), logical(1L)), error = function(e) failure())
    if (any(valid)) {
      cands <- cands[valid]
      dists <- vapply(cands, function(p) sum((log(p) - log(params))^2), numeric(1L))
      params <- cands[[which.min(dists)]]
    } else {
      msg <- if (constraint == "nonUShaped") {
        "The calibrated three-region Beta prior is U-shaped, which the selected shape constraint excludes. Change AQL/RQL, allow a U-shaped prior, or choose a Custom prior."
      } else {
        "The calibrated three-region Beta prior does not have both shape parameters at least 1, as required by the selected shape constraint. Change AQL/RQL, choose a different shape constraint, or choose a Custom prior."
      }
      stop(msg, call. = FALSE)
    }
  }
  list(alpha = unname(params[1L]), beta = unname(params[2L]))
}

.bs_solve_impartial <- function(location, rql, shape = "unimodal") {
  if (length(shape) != 1L || is.na(shape) || !shape %in% c("unimodal", "uShaped")) {
    stop("Please select a valid shape for the impartial prior.", call. = FALSE)
  }
  if (length(location) != 1L || !is.numeric(location) || !is.finite(location) ||
      location <= 0 || location >= 1 || length(rql) != 1L || !is.numeric(rql) ||
      !is.finite(rql) || rql <= 0 || rql >= 1) {
    stop("The prior location and RQL must both be strictly between 0 and 1.", call. = FALSE)
  }
  if (location == 0.5 && rql == 0.5) {
    stop("A location and RQL of 0.5 do not determine a unique Beta prior of the selected shape. Choose a Custom prior to specify its parameters.", call. = FALSE)
  }

  feasible <- if (shape == "unimodal") {
    (location < rql && rql < 0.5) || (0.5 < rql && rql < location)
  } else {
    (location < 0.5 && rql > 0.5) || (location > 0.5 && rql < 0.5)
  }
  if (!feasible) {
    msg <- if (shape == "unimodal") {
      sprintf(
        "A unimodal Beta prior cannot have mode %s and 50%% probability below RQL %s. The RQL must lie strictly between the mode and 0.5. Change the location, shape or RQL, or choose a Custom prior.",
        .as_format_quality(location), .as_format_quality(rql)
      )
    } else {
      sprintf(
        "A U-shaped Beta prior cannot have minimum %s and 50%% probability below RQL %s. The minimum and RQL must lie on opposite sides of 0.5. Change the location, shape or RQL, or choose a Custom prior.",
        .as_format_quality(location), .as_format_quality(rql)
      )
    }
    stop(msg, call. = FALSE)
  }

  params_fn <- if (shape == "unimodal") {
    function(t) {
      k <- expm1(t)
      c(alpha = 1 + k * location, beta = 1 + k * (1 - location))
    }
  } else {
    function(t) {
      smallest <- exp(-t)
      m <- min(location, 1 - location)
      ratio <- m / (1 - m)
      other <- if (t <= log(2)) 1 - ratio * (-expm1(-t)) else (1 - 2 * m) / (1 - m) + ratio * smallest
      if (location < 0.5) c(alpha = other, beta = smallest) else c(alpha = smallest, beta = other)
    }
  }

  failure <- function() {
    stop(sprintf(
      "Could not reliably calibrate the selected prior for location %s and RQL %s. Change the location or RQL, or choose a Custom prior.",
      .as_format_quality(location), .as_format_quality(rql)
    ), call. = FALSE)
  }

  tryCatch({
    obj <- function(t) {
      p <- params_fn(t)
      if (any(!is.finite(p) | p <= 0)) failure()
      .bs_log_beta_tails(rql, p[1L], p[2L])$lower + log(2)
    }
    at_zero <- log(rql) + log(2)
    upper <- 1
    at_upper <- obj(upper)
    while (sign(at_zero) == sign(at_upper)) {
      upper <- 2 * upper
      at_upper <- obj(upper)
    }
    res <- stats::uniroot(obj, c(0, upper), f.lower = at_zero, f.upper = at_upper,
                          tol = .Machine$double.eps, maxiter = 1000L, check.conv = TRUE)
    p <- params_fn(res$root)
    valid_shape <- if (shape == "unimodal") all(p > 1) else all(p > 0 & p < 1)
    diffs <- if (shape == "unimodal") p - 1 else 1 - p
    actual_loc <- diffs[1L] / sum(diffs)
    prob <- exp(.bs_log_beta_tails(rql, p[1L], p[2L])$lower)
    if (!valid_shape || !is.finite(actual_loc) || abs(actual_loc - location) > 1e-8 || abs(prob - 0.5) > 1e-8) {
      failure()
    }
    list(alpha = unname(p[1L]), beta = unname(p[2L]))
  }, error = function(e) failure())
}

.bs_three_hyp_log_bf <- function(aql, rql, n, d, alpha, beta) {
  pr <- .bs_log_three_region_probs(aql, rql, alpha, beta)
  po <- .bs_log_three_region_probs(aql, rql, alpha + d, beta + n - d)
  c(
    logBF_GB = unname((po["good"] - po["bad"]) - (pr["good"] - pr["bad"])),
    logBF_GM = unname((po["good"] - po["middle"]) - (pr["good"] - pr["middle"])),
    logBF_MB = unname((po["middle"] - po["bad"]) - (pr["middle"] - pr["bad"]))
  )
}

.bs_bf_evidence_text <- function(log_bf, tolerance = 0) {
  if (.bs_meets_log_bf(log_bf, log(10), tolerance)) {
    "Strong evidence that the proportion defective is below the RQL."
  } else if (.bs_meets_log_bf(log_bf, log(3), tolerance)) {
    "Moderate evidence that the proportion defective is below the RQL."
  } else if (.bs_meets_log_bf(log_bf, log(1/3), tolerance)) {
    "Inconclusive evidence about whether the proportion defective is below the RQL."
  } else if (.bs_meets_log_bf(log_bf, log(1/10), tolerance)) {
    "Moderate evidence that the proportion defective is at or above the RQL."
  } else {
    "Strong evidence that the proportion defective is at or above the RQL."
  }
}

.bs_bf_target_text <- function(log_bf, min_bf, tolerance = 0) {
  target <- format(min_bf, digits = 15L, scientific = FALSE, trim = TRUE)
  txt <- if (.bs_meets_log_bf(log_bf, log(min_bf), tolerance)) {
    sprintf("The selected Bayes-factor target of %s has been reached.", target)
  } else {
    sprintf("The selected Bayes-factor target of %s has not been reached.", target)
  }
  txt <- paste(txt, "Evidence labels and the target comparison use the unrounded Bayes factor.")
  if (min_bf <= 1) {
    txt <- paste(txt, "A target at or below 1 does not require evidence favoring a proportion defective below the RQL.")
  }
  txt
}

# ── Cached Compute Steps ──────────────────────────────────────────────────────

step_bs_calibrate_prior <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    prior, aql, rql, custom_alpha, custom_beta,
    impartial_custom_location, impartial_location,
    three_region_constraint, impartial_shape) {
  if (!is.finite(aql) || !is.finite(rql) || aql <= 0 || rql <= 0 || aql >= rql || rql >= 1) {
    return(list(error = "Please ensure 0 < AQL < RQL < 1."))
  }

  res <- tryCatch({
    if (prior == "impartial") {
      loc <- if (isTRUE(impartial_custom_location) && !is.null(impartial_location)) impartial_location else aql
      .bs_solve_impartial(loc, rql, shape = impartial_shape)
    } else if (prior == "impartialThreeRegion") {
      .bs_solve_three_region(aql, rql, pi_vec = c(1/3, 1/3, 1/3), constraint = three_region_constraint)
    } else if (prior == "uniform") {
      list(alpha = 1.0, beta = 1.0)
    } else {
      list(alpha = as.numeric(custom_alpha), beta = as.numeric(custom_beta))
    }
  }, error = function(e) list(error = conditionMessage(e)))

  if (!is.null(res$error)) return(list(error = res$error))
  if (!is.finite(res$alpha) || !is.finite(res$beta) || res$alpha <= 0 || res$beta <= 0) {
    return(list(error = "The selected prior results in invalid Beta parameters. Please adjust AQL/RQL or choose a different prior."))
  }
  list(error = NULL, alpha = as.numeric(res$alpha), beta = as.numeric(res$beta))
}

step_bs_generate_plans <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    aql, rql, max_n, min_bf, alpha, beta, three_hyp) {
  tryCatch({
    prior <- .bs_log_beta_tails(rql, alpha, beta)
    ns <- integer(0)
    cs <- integer(0)
    lbfs <- numeric(0)
    tols <- numeric(0)

    for (n in seq_len(as.integer(max_n))) {
      counts <- seq.int(0L, n)
      ev <- .bs_log_bf(rql, n, counts, alpha, beta, prior)
      acc <- which(.bs_meets_log_bf(ev$log_bf, log(min_bf), ev$tolerance))
      if (length(acc) > 0L) {
        idx <- max(acc)
        ns <- c(ns, n)
        cs <- c(cs, counts[idx])
        lbfs <- c(lbfs, ev$log_bf[idx])
        tols <- c(tols, ev$tolerance[idx])
      }
    }

    if (length(ns) == 0L) {
      max_ev <- .bs_log_bf(rql, as.integer(max_n), 0L, alpha, beta)
      return(list(
        error    = NULL,
        empty    = TRUE,
        max_bf_s = .bs_format_bf(max_ev$log_bf)
      ))
    }

    plans <- data.frame(n = ns, c = cs, log_bf = lbfs, log_bf_tol = tols)
    plans <- plans[order(plans$c, plans$n), , drop = FALSE]
    plans <- plans[!duplicated(plans$c), , drop = FALSE]

    plans$prior_p <- exp(prior$lower)
    plans$post_p  <- exp(.bs_log_beta_tails(rql, alpha + plans$c, beta + plans$n - plans$c)$lower)

    three <- NULL
    if (isTRUE(three_hyp)) {
      pr_reg <- exp(.bs_log_three_region_probs(aql, rql, alpha, beta))
      po_mat <- t(mapply(
        function(pa, pb) exp(.bs_log_three_region_probs(aql, rql, pa, pb)),
        pa = alpha + plans$c,
        pb = beta + plans$n - plans$c
      ))
      lbf_mat <- t(mapply(
        function(nv, cv) .bs_three_hyp_log_bf(aql, rql, nv, cv, alpha, beta),
        nv = plans$n,
        cv = plans$c
      ))
      three <- list(
        prior_good   = rep(unname(pr_reg["good"]), nrow(plans)),
        prior_middle = rep(unname(pr_reg["middle"]), nrow(plans)),
        prior_bad    = rep(unname(pr_reg["bad"]), nrow(plans)),
        post_good    = unname(as.numeric(po_mat[, "good"])),
        post_middle  = unname(as.numeric(po_mat[, "middle"])),
        post_bad     = unname(as.numeric(po_mat[, "bad"])),
        logBF_GB     = unname(as.numeric(lbf_mat[, "logBF_GB"])),
        logBF_GM     = unname(as.numeric(lbf_mat[, "logBF_GM"])),
        logBF_MB     = unname(as.numeric(lbf_mat[, "logBF_MB"]))
      )
    }

    list(
      error = NULL,
      empty = FALSE,
      plans = plans,
      three = three
    )
  }, error = function(e) list(error = conditionMessage(e)))
}

step_bs_inference <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    n, d, lot_size, aql, rql, min_bf, alpha, beta) {
  tryCatch({
    post_a <- alpha + d
    post_b <- beta + n - d
    rem <- as.integer(lot_size - n)
    rem_counts <- seq.int(0L, rem)
    pmf <- .bs_beta_binomial_pmf(rem_counts, rem, post_a, post_b)
    d_tot <- as.integer(d) + rem_counts

    aql_lim <- .bs_count_limit(aql, lot_size)
    rql_lim <- .bs_count_limit(rql, lot_size)

    ppd_good   <- sum(pmf[d_tot <= aql_lim])
    ppd_middle <- sum(pmf[d_tot > aql_lim & d_tot <= rql_lim])
    ppd_bad    <- sum(pmf[d_tot > rql_lim])

    ev <- .bs_log_bf(rql, n, d, alpha, beta)
    acc_c <- .bs_acceptance_number(n, rql, min_bf, alpha, beta)

    list(
      error      = NULL,
      post_alpha = as.numeric(post_a),
      post_beta  = as.numeric(post_b),
      log_bf     = as.numeric(ev$log_bf),
      tolerance  = as.numeric(ev$tolerance),
      acc_c      = acc_c,
      aql_limit  = aql_lim,
      rql_limit  = rql_lim,
      ppd_good   = as.numeric(ppd_good),
      ppd_middle = as.numeric(ppd_middle),
      ppd_bad    = as.numeric(ppd_bad),
      d_tot      = as.integer(d_tot),
      pmf        = as.numeric(pmf)
    )
  }, error = function(e) list(error = conditionMessage(e)))
}

.bs_bf_col_and_vals <- function(key, label, log_bfs) {
  vals <- exp(log_bfs)
  if (all(is.finite(vals) & vals >= .Machine$double.xmin)) {
    list(col = jaspNg::jasp_col(key, label, "number"), vals = as.list(as.numeric(vals)))
  } else {
    list(col = jaspNg::jasp_col(key, label, "string"), vals = as.list(.bs_format_bf(log_bfs, digits = 3L)))
  }
}

# ── Exported Analysis ─────────────────────────────────────────────────────────

#' Bayesian Acceptance Sampling (NEO R NG)
#' @export
BayesianSampling <- jaspNg::jasp_analysis(
  "BayesianSampling",
  options    = BayesianSamplingOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  aql <- opts$planning_acceptable_quality_level
  rql <- opts$planning_rejectable_quality_level
  aql_pct <- .as_format_quality(aql * 100)
  rql_pct <- .as_format_quality(rql * 100)

  # 0. Procedure introduction (always shown)
  proc_rep <- jaspNg::jasp_report()
  proc_md <- paste0(
    sprintf("The **main objective** of this Bayesian sampling procedure is to evaluate the quality of a lot by determining if the proportion defective is lower than the **Rejectable Quality Level (RQL)**, which is currently set at **%s%%**.\n\n", rql_pct),
    "Two primary statistical hypotheses are formulated about the lot proportion defective (\u03B8):\n",
    sprintf("- The (null) hypothesis of intolerable quality H\u208A: \u03B8 \u2265 %s%%\n", rql_pct),
    sprintf("- The (alternative) hypothesis of tolerable quality H\u208B: \u03B8 < %s%%\n\n", rql_pct),
    sprintf("Additionally, you can perform a **Three-Hypothesis Test**, partitioning quality into 'Good' (\u03B8 \u2264 AQL), 'Middle' (AQL < \u03B8 \u2264 RQL), and 'Bad' (\u03B8 > RQL) regions (with **Acceptable Quality Level (AQL)** = **%s%%**).\n\n", aql_pct),
    "**Stages:**\n",
    "1. **Planning:** Determine a minimum sample size such that the sample provides sufficient evidence (a target Bayes factor) to achieve the specified sampling objectives.\n",
    "2. **Inference:** Evaluate observed data (*n* inspected items, *d* observed defectives, lot size *N*) to update the prior belief into a posterior distribution and predict lot defectives."
  )
  proc_rep$text("intro", proc_md)
  report$section("procedureContainer", "Procedure", proc_rep$to_document()$nodes)

  want_planning <- isTRUE(opts$planning_plan_table) ||
    isTRUE(opts$planning_prior_plot) ||
    isTRUE(opts$planning_three_hypothesis_bayes_factor_table)
  want_inference <- isTRUE(opts$inference_posterior)

  prior_res <- NULL
  if (want_planning || want_inference) {
    prior_res <- step_bs_calibrate_prior(
      prior                     = opts$planning_prior_distribution,
      aql                       = aql,
      rql                       = rql,
      custom_alpha              = opts$planning_prior_alpha,
      custom_beta               = opts$planning_prior_beta,
      impartial_custom_location = isTRUE(opts$planning_prior_impartial_custom_location),
      impartial_location        = opts$planning_prior_impartial_location,
      three_region_constraint   = opts$planning_prior_three_region_shape_constraint,
      impartial_shape           = opts$planning_prior_impartial_shape
    )
  }

  # 1. Planning Section
  if (want_planning) {
    p_rep <- jaspNg::jasp_report()
    if (!is.null(prior_res$error)) {
      p_rep$callout("priorError", prior_res$error, level = "error", title = "Prior Distribution")
    } else {
      alpha <- prior_res$alpha
      beta  <- prior_res$beta

      if (isTRUE(opts$planning_prior_plot)) {
        p_rep$plot(
          "distPlotPrior",
          "Prior Distribution",
          .as_plot_beta_distribution(aql, rql, alpha, beta, kind = "Prior"),
          width = 500L, height = 380L
        )
      }

      if (isTRUE(opts$planning_plan_table) || isTRUE(opts$planning_three_hypothesis_bayes_factor_table)) {
        max_n <- opts$planning_maximum_sample_size
        min_bf <- opts$planning_minimum_bayes_factor
        if (!is.finite(max_n) || max_n <= 0L) {
          p_rep$callout("planInputError", "Please provide a valid maximum sample size (> 0).", level = "error", title = "Sampling Plans")
        } else if (!is.finite(min_bf) || min_bf <= 0) {
          p_rep$callout("planInputError", "Please provide a valid minimum Bayes factor (> 0).", level = "error", title = "Sampling Plans")
        } else {
          plans_res <- step_bs_generate_plans(
            aql       = aql,
            rql       = rql,
            max_n     = as.integer(max_n),
            min_bf    = as.numeric(min_bf),
            alpha     = alpha,
            beta      = beta,
            three_hyp = isTRUE(opts$planning_three_hypothesis_bayes_factor_table)
          )
          if (!is.null(plans_res$error)) {
            p_rep$callout("planNumError", plans_res$error, level = "error", title = "Sampling Plans")
          } else if (isTRUE(plans_res$empty)) {
            msg <- sprintf(
              "No sampling plan found. With the current prior (Beta(%.2f, %.2f)) and maximum sample size (n = %d), the maximum attainable Bayes factor is %s. Consider increasing the maximum sample size, lowering the required Bayes factor, or adjusting the prior.",
              alpha, beta, as.integer(max_n), plans_res$max_bf_s
            )
            p_rep$callout("planEmptyError", msg, level = "error", title = "Sampling Plans")
          } else {
            plans <- plans_res$plans
            if (isTRUE(opts$planning_plan_table)) {
              bf_spec <- .bs_bf_col_and_vals("bf_odds", "Bayes Factor", plans$log_bf)
              rows <- lapply(seq_len(nrow(plans)), function(i) {
                list(
                  c       = as.integer(plans$c[i]),
                  n       = as.integer(plans$n[i]),
                  prior_p = as.numeric(plans$prior_p[i]),
                  post_p  = as.numeric(plans$post_p[i]),
                  bf_odds = bf_spec$vals[[i]]
                )
              })
              p_rep$table(
                "planTable",
                "Sampling Plans",
                columns = list(
                  jaspNg::jasp_col("c", "Acceptance Number (c)", "int"),
                  jaspNg::jasp_col("n", "Lowest Sample Size (n)", "int"),
                  jaspNg::jasp_col("prior_p", "Prior P(\u03B8 < RQL)", "number"),
                  jaspNg::jasp_col("post_p", "Posterior P(\u03B8 < RQL)", "number"),
                  bf_spec$col
                ),
                rows = rows,
                footnotes = c(
                  sprintf("Prior distribution: Beta(%.3f, %.3f).", alpha, beta),
                  "Bayes factors are calculated from log probabilities; displayed probabilities may round to 0 or 1."
                )
              )
            }

            if (isTRUE(opts$planning_three_hypothesis_bayes_factor_table) && !is.null(plans_res$three)) {
              th <- plans_res$three
              gb_spec <- .bs_bf_col_and_vals("BF_GB", "BF (Good vs Bad)", th$logBF_GB)
              gm_spec <- .bs_bf_col_and_vals("BF_GM", "BF (Good vs Middle)", th$logBF_GM)
              mb_spec <- .bs_bf_col_and_vals("BF_MB", "BF (Middle vs Bad)", th$logBF_MB)
              rows3 <- lapply(seq_len(nrow(plans)), function(i) {
                list(
                  c            = as.integer(plans$c[i]),
                  n            = as.integer(plans$n[i]),
                  prior_good   = th$prior_good[i],
                  post_good    = th$post_good[i],
                  prior_middle = th$prior_middle[i],
                  post_middle  = th$post_middle[i],
                  prior_bad    = th$prior_bad[i],
                  post_bad     = th$post_bad[i],
                  BF_GB        = gb_spec$vals[[i]],
                  BF_GM        = gm_spec$vals[[i]],
                  BF_MB        = mb_spec$vals[[i]]
                )
              })
              p_rep$table(
                "threeBFTable",
                "Three-Hypothesis Bayes Factors (at d = c)",
                columns = list(
                  jaspNg::jasp_col("c", "Acceptance Number (c)", "int"),
                  jaspNg::jasp_col("n", "Lowest Sample Size (n)", "int"),
                  jaspNg::jasp_col("prior_good", "Prior P(Good)", "number"),
                  jaspNg::jasp_col("post_good", "Post P(Good)", "number"),
                  jaspNg::jasp_col("prior_middle", "Prior P(Middle)", "number"),
                  jaspNg::jasp_col("post_middle", "Post P(Middle)", "number"),
                  jaspNg::jasp_col("prior_bad", "Prior P(Bad)", "number"),
                  jaspNg::jasp_col("post_bad", "Post P(Bad)", "number"),
                  gb_spec$col,
                  gm_spec$col,
                  mb_spec$col
                ),
                rows = rows3,
                footnotes = c("Bayes factors are calculated from log probabilities; displayed probabilities may round to 0 or 1.")
              )
            }
          }
        }
      }
    }
    report$section("planContainer", "Planning", p_rep$to_document()$nodes)
  }

  # 2. Inference Section
  if (want_inference) {
    i_rep <- jaspNg::jasp_report()
    if (!is.null(prior_res$error)) {
      i_rep$callout("priorError", prior_res$error, level = "error", title = "Prior Distribution")
    } else {
      alpha <- prior_res$alpha
      beta  <- prior_res$beta
      n <- opts$inference_sample_size
      d <- opts$inference_observed_defectives
      N <- opts$inference_lot_size
      min_bf <- opts$planning_minimum_bayes_factor

      inf_err <- NULL
      if (!is.finite(n) || !is.finite(d) || n < 0L || d < 0L) {
        inf_err <- "Please ensure the data are valid: n >= 0 and 0 <= d <= n."
      } else if (d > n) {
        inf_err <- "The observed number of defectives (d) cannot exceed the sample size (n). Check the defect count and sample size."
      } else if (!is.finite(min_bf) || min_bf <= 0) {
        inf_err <- "Please provide a valid minimum Bayes factor (> 0)."
      } else if (!is.finite(N) || N < n) {
        inf_err <- "Lot size (N) must be at least as large as the sample size (n)."
      }

      if (!is.null(inf_err)) {
        i_rep$callout("inputError", inf_err, level = "error", title = "Inference")
      } else {
        inf_res <- step_bs_inference(
          n        = as.integer(n),
          d        = as.integer(d),
          lot_size = as.integer(N),
          aql      = aql,
          rql      = rql,
          min_bf   = as.numeric(min_bf),
          alpha    = alpha,
          beta     = beta
        )
        if (!is.null(inf_res$error)) {
          i_rep$callout("numericalError", inf_res$error, level = "error", title = "Bayes Factor")
        } else {
          bf_ev_txt <- .bs_bf_evidence_text(inf_res$log_bf, inf_res$tolerance)
          bf_tg_txt <- .bs_bf_target_text(inf_res$log_bf, min_bf, inf_res$tolerance)

          if (isTRUE(opts$inference_decision_table)) {
            rows_inf <- list(
              list(metric = "Sample Size (n)", value = as.character(as.integer(n))),
              list(metric = "Defectives (d)", value = as.character(as.integer(d))),
              list(metric = "Acceptance Number (c)", value = if (is.na(inf_res$acc_c)) "Not available" else as.character(inf_res$acc_c)),
              list(metric = "AQL", value = .as_format_quality(aql)),
              list(metric = "RQL", value = .as_format_quality(rql)),
              list(metric = "Bayes Factor", value = .bs_format_bf(inf_res$log_bf, digits = 3L)),
              list(metric = sprintf("PPD Good (\u2264 %d defectives in lot)", inf_res$aql_limit), value = sprintf("%.3f", inf_res$ppd_good)),
              list(metric = sprintf("PPD Middle (> %d & \u2264 %d defectives)", inf_res$aql_limit, inf_res$rql_limit), value = sprintf("%.3f", inf_res$ppd_middle)),
              list(metric = sprintf("PPD Bad (> %d defectives in lot)", inf_res$rql_limit), value = sprintf("%.3f", inf_res$ppd_bad))
            )
            i_rep$table(
              "inferenceDecisionTable",
              "Inference Decision Table",
              columns = list(
                jaspNg::jasp_col("metric", "", "string"),
                jaspNg::jasp_col("value", "Value", "string")
              ),
              rows = rows_inf,
              footnotes = c(
                "Bayes factor interpretation: H\u2212 denotes a proportion defective below the RQL; H+ denotes a proportion defective at or above the RQL. BF \u2265 10 (strong evidence for H\u2212), 3 \u2264 BF < 10 (moderate evidence for H\u2212), 1/3 \u2264 BF < 3 (inconclusive), 0.10 \u2264 BF < 1/3 (moderate evidence for H+), BF < 0.10 (strong evidence for H+). Evidence labels use the unrounded Bayes factor and are separate from whether the selected planning target is reached."
              )
            )
            ppd_gm <- inf_res$ppd_good + inf_res$ppd_middle
            i_rep$text(
              "decisionSummaryText",
              sprintf(
                "The **Bayes factor** in favor of the lot proportion defective being below the RQL of **%s** is approximately **%s**. %s %s\n\nBased on the observed sample, there is a **%.1f%%** predicted probability that the current lot of %d items contains at most %d total defectives.",
                .as_format_quality(rql), .bs_format_bf(inf_res$log_bf), bf_ev_txt, bf_tg_txt,
                ppd_gm * 100, as.integer(N), inf_res$rql_limit
              )
            )
          }

          if (isTRUE(opts$inference_posterior_plot)) {
            i_rep$plot(
              "distPlotPosterior",
              "Posterior Distribution",
              .as_plot_beta_distribution(
                aql, rql, inf_res$post_alpha, inf_res$post_beta,
                kind = "Posterior", prior_alpha = alpha, prior_beta = beta
              ),
              width = 500L, height = 380L
            )
            i_rep$text(
              "bfText",
              sprintf(
                "Bayes factor in favor of proportion defective < **%s** is approximately **%s**. %s %s",
                .as_format_quality(rql), .bs_format_bf(inf_res$log_bf), bf_ev_txt, bf_tg_txt
              )
            )
          }

          if (isTRUE(opts$inference_posterior_predictive_plot)) {
            i_rep$plot(
              "ppdPlot",
              "Posterior Predictive Distribution",
              .as_plot_bayesian_ppd(inf_res$d_tot, inf_res$pmf, inf_res$aql_limit, inf_res$rql_limit),
              width = 500L, height = 380L
            )
          }
        }
      }
    }
    report$section("infContainer", "Inference", i_rep$to_document()$nodes)
  }

  report
}
