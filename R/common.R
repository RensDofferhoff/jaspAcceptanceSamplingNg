# Shared helpers, validation, and classical acceptance-sampling calculation
# utilities for `jaspAcceptanceSamplingNg` (NEO R NG SDK).

`%||%` <- function(a, b) if (is.null(a)) b else a

# Run an expression under a null PDF device so zero `Rplots.pdf` files leak.
.as_with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

.as_null_or_empty <- function(x) {
  is.null(x) || length(x) == 0L || (is.character(x) && all(is.na(x) | !nzchar(trimws(x))))
}

# For hybrid `input_mode = "multi"` analyses: returns first dataset or NULL when 0-input.
.as_first_dataset <- function(datasets) {
  if (inherits(datasets, "jasp_dataset")) return(datasets)
  if (is.list(datasets) && length(datasets) > 0L) {
    ds <- datasets[[1L]]
    if (inherits(ds, "jasp_dataset")) return(ds)
  }
  NULL
}

.as_is_zero <- function(x, tol = .Machine$double.eps^0.5) {
  is.finite(x) && abs(x) < tol
}

.as_is_whole_number <- function(x, tol = .Machine$double.eps^0.5) {
  is.finite(x) & (abs(x - round(x)) < tol)
}

.as_format_quality <- function(value) {
  format(value, digits = 6L, scientific = FALSE, trim = TRUE)
}

.as_sampling_dist_type <- function(distribution) {
  switch(
    as.character(distribution)[1L],
    binomial       = "binom",
    hypergeometric = "hypergeom",
    poisson        = "poisson",
    stop("Unknown sampling distribution: ", distribution, call. = FALSE)
  )
}

# Validate proportion non-conforming grid (from, to, step). Returns NULL or error string.
.as_check_pd_errors <- function(pd_from, pd_to, pd_step) {
  if (!is.finite(pd_from) || !is.finite(pd_to) || !is.finite(pd_step)) {
    return("Proportion non-conforming limits and step size must be finite numbers.")
  }
  if (pd_from < 0 || pd_to > 1 || pd_step < 0) {
    return("Proportion non-conforming values must lie in [0, 1] with a non-negative step size.")
  }
  if (pd_from > pd_to) {
    return("Lower limit for proportion non-conforming items needs to be smaller than the upper limit.")
  }
  if (pd_step > (pd_to - pd_from) + .Machine$double.eps^0.5) {
    return("Step size for proportion non-conforming items needs to be smaller than the difference between the upper and lower limits.")
  }
  if (.as_is_zero(pd_step) && (pd_to != pd_from)) {
    return("Step size of 0 is allowed only if the lower and upper limits of proportion non-conforming items are identical.")
  }
  NULL
}

.as_make_pd_grid <- function(pd_from, pd_to, pd_step) {
  if (.as_is_zero(pd_step) || pd_from == pd_to) {
    return(as.numeric(pd_from))
  }
  seq(pd_from, pd_to, by = pd_step)
}

.as_check_hypergeom <- function(pd_from, pd_to, pd_step, distribution, lot_size,
                                aql = NULL, rql = NULL) {
  err <- .as_check_pd_errors(pd_from, pd_to, pd_step)
  if (!is.null(err)) return(err)
  if (identical(.as_sampling_dist_type(distribution), "hypergeom")) {
    pd <- .as_make_pd_grid(pd_from, pd_to, pd_step)
    if (!is.null(aql) && !is.null(rql)) {
      pd <- c(pd, aql, rql)
    }
    D <- lot_size * pd
    if (!all(.as_is_whole_number(lot_size)) || !all(.as_is_whole_number(D))) {
      return(paste0(
        "For hypergeometric distribution, N * proportion non-conforming should all be integer values.\n\n",
        "Check the values of N and proportion non-conforming."
      ))
    }
  }
  NULL
}

.as_check_errors_single_plan <- function(N, n, c_num, r_num) {
  if (!is.finite(N) || !is.finite(n) || !is.finite(c_num) || !is.finite(r_num)) {
    return("Plan parameters (N, n, c, r) must be finite integers.")
  }
  if (n > N) {
    return("Sample size (n) cannot be larger than the lot size (N).")
  }
  if (c_num > n) {
    return("Acceptance number (c) cannot be larger than the sample size (n).")
  }
  if (r_num > n) {
    return("Rejection number (r) cannot be larger than the sample size (n).")
  }
  if (r_num <= c_num) {
    return("Rejection number (r) has to be larger than the acceptance number (c).")
  }
  NULL
}

.as_check_errors_multiple_plan <- function(N, n, c_num, r_num) {
  stage_count <- length(n)
  if (stage_count < 2L) {
    return("Multiple sampling plan requires at least 2 stages.")
  }
  if (any(!is.finite(n)) || any(!is.finite(c_num)) || any(!is.finite(r_num)) || !is.finite(N)) {
    return("Multiple sampling plan parameters must be finite integers.")
  }
  total_n <- sum(n)
  cum_n <- cumsum(n)
  if (total_n > N) {
    return("Cumulative sample size (n1+n2+...) cannot be larger than the lot size (N).")
  }
  if (r_num[stage_count] != c_num[stage_count] + 1) {
    return("Final rejection number (r) needs to be 1 more than the final acceptance number (c).")
  }
  if (any(c_num > cum_n)) {
    return("Acceptance number (c) cannot be larger than the sample size (n).")
  }
  if (any(r_num > cum_n)) {
    return("Rejection number (r) cannot be larger than the sample size (n).")
  }
  if (any(r_num <= c_num)) {
    return("Rejection number (r) for every stage has to be larger than the corresponding acceptance number (c).")
  }
  if (any(c_num[seq_len(stage_count - 1L)] > r_num[seq_len(stage_count - 1L)] - 2)) {
    return("For all stages except the last stage, rejection numbers (r) have to be at least 2 greater than the acceptance numbers (c). Else, subsequent stages become redundant.")
  }
  if (any(c_num != sort(c_num))) {
    return("Acceptance numbers (c) are cumulative, so they need to be in a non-decreasing sequence.")
  }
  if (any(r_num != sort(r_num))) {
    return("Rejection numbers (r) are cumulative, so they need to be in a non-decreasing sequence.")
  }
  NULL
}

# Stagewise acceptance and rejection probabilities for multi-stage attribute plans.
# Matches Classic `getStageProbabilityHelper()` / `AcceptanceSampling` exact formulas.
.as_stage_prob_single_pd <- function(pd_val, n, c_num, r_num, dist, N = 10000) {
  D <- pd_val * N
  stage_count <- length(n)
  acc_probs <- numeric(stage_count)
  rej_probs <- numeric(stage_count)

  get_acc_prob <- function(x, n_vec, p_val, dist_type, N_lot) {
    k <- length(x)
    k1 <- k - 2L
    if (dist_type == "binom") {
      prod(stats::dbinom(x[seq_len(k1)], n_vec[seq_len(k1)], p_val)) *
        stats::pbinom(x[k - 1L], n_vec[k - 1L], p_val)
    } else if (dist_type == "poisson") {
      prod(stats::dpois(x[seq_len(k1)], n_vec[seq_len(k1)] * p_val)) *
        stats::ppois(x[k - 1L], n_vec[k - 1L] * p_val)
    } else {
      cum_def <- cumsum(x[seq_len(k - 1L)])
      cum_n <- cumsum(n_vec)
      rem_N <- N_lot - c(0, cum_n[seq_len(k - 1L)])
      rem_D <- D - c(0, cum_def[seq_len(k - 1L)])
      prod(stats::dhyper(
        x = x[seq_len(k1)],
        m = pmax(rem_D[seq_len(k1)], 0),
        n = pmax(rem_N[seq_len(k1)] - pmax(rem_D[seq_len(k1)], 0), 0),
        k = n_vec[seq_len(k1)]
      )) *
        stats::phyper(
          q = x[k - 1L],
          m = pmax(rem_D[k - 1L], 0),
          n = pmax(rem_N[k - 1L] - pmax(rem_D[k - 1L], 0), 0),
          k = n_vec[k - 1L]
        )
    }
  }

  get_rej_prob <- function(x, n_vec, p_val, dist_type, N_lot) {
    k <- length(x)
    k1 <- k - 2L
    if (dist_type == "binom") {
      prod(stats::dbinom(x[seq_len(k1)], n_vec[seq_len(k1)], p_val)) *
        stats::pbinom(x[k], n_vec[k - 1L], p_val, lower.tail = FALSE)
    } else if (dist_type == "poisson") {
      prod(stats::dpois(x[seq_len(k1)], n_vec[seq_len(k1)] * p_val)) *
        stats::ppois(x[k], n_vec[k - 1L] * p_val, lower.tail = FALSE)
    } else {
      cum_def <- cumsum(x[c(seq_len(k - 2L), k)])
      cum_n <- cumsum(n_vec)
      rem_N <- N_lot - c(0, cum_n[seq_len(k - 2L)])
      rem_D <- D - c(0, cum_def[seq_len(k - 2L)])
      prod(stats::dhyper(
        x = x[seq_len(k1)],
        m = pmax(rem_D[seq_len(k1)], 0),
        n = pmax(rem_N[seq_len(k1)] - pmax(rem_D[seq_len(k1)], 0), 0),
        k = n_vec[seq_len(k1)]
      )) *
        stats::phyper(
          q = x[k],
          m = pmax(rem_D[k - 1L], 0),
          n = pmax(rem_N[k - 1L] - pmax(rem_D[k - 1L], 0), 0),
          k = n_vec[k - 1L],
          lower.tail = FALSE
        )
    }
  }

  cont_lo <- c_num + 1L
  cont_hi <- r_num - 1L

  for (k in seq_len(stage_count)) {
    if (k == 1L) {
      acc_probs[1L] <- if (dist == "binom") {
        stats::pbinom(q = c_num[1L], size = n[1L], prob = pd_val)
      } else if (dist == "poisson") {
        stats::ppois(q = c_num[1L], lambda = n[1L] * pd_val)
      } else {
        stats::phyper(q = c_num[1L], m = D, n = N - D, k = n[1L])
      }
      rej_probs[1L] <- if (dist == "binom") {
        stats::pbinom(q = r_num[1L] - 1L, size = n[1L], prob = pd_val, lower.tail = FALSE)
      } else if (dist == "poisson") {
        stats::ppois(q = r_num[1L] - 1L, lambda = n[1L] * pd_val, lower.tail = FALSE)
      } else {
        stats::phyper(q = r_num[1L] - 1L, m = D, n = N - D, k = n[1L], lower.tail = FALSE)
      }
    } else if (k == 2L) {
      s1 <- seq.int(cont_lo[1L], cont_hi[1L])
      mat <- cbind(X1 = s1, acc_rem = c_num[2L] - s1, rej_rem = r_num[2L] - 1L - s1)
      acc_probs[2L] <- sum(apply(mat, 1L, get_acc_prob, n_vec = n, p_val = pd_val, dist_type = dist, N_lot = N))
      rej_probs[2L] <- sum(apply(mat, 1L, get_rej_prob, n_vec = n, p_val = pd_val, dist_type = dist, N_lot = N))
    } else {
      ranges <- lapply(rev(seq_len(k - 1L)), function(idx) seq.int(cont_lo[idx], cont_hi[idx]))
      grid <- as.matrix(do.call(expand.grid, ranges))
      grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
      if (ncol(grid) >= 2L) {
        for (col_i in seq.int(ncol(grid), 2L)) {
          grid[, col_i] <- grid[, col_i] - grid[, col_i - 1L]
        }
      }
      rs <- rowSums(grid[, seq_len(k - 1L), drop = FALSE])
      mat <- cbind(grid, acc_rem = c_num[k] - rs, rej_rem = r_num[k] - 1L - rs)
      acc_probs[k] <- sum(apply(mat, 1L, get_acc_prob, n_vec = n, p_val = pd_val, dist_type = dist, N_lot = N))
      rej_probs[k] <- sum(apply(mat, 1L, get_rej_prob, n_vec = n, p_val = pd_val, dist_type = dist, N_lot = N))
    }
  }

  list(acc = acc_probs, rej = rej_probs)
}

.as_get_stage_probability <- function(pd, n, c_num, r_num, dist, N = 10000) {
  per_pd <- lapply(pd, function(p_val) .as_stage_prob_single_pd(p_val, n, c_num, r_num, dist, N))
  acc <- do.call(cbind, lapply(per_pd, `[[`, "acc"))
  rej <- do.call(cbind, lapply(per_pd, `[[`, "rej"))
  if (is.null(dim(acc))) acc <- matrix(acc, nrow = length(n), ncol = length(pd))
  if (is.null(dim(rej))) rej <- matrix(rej, nrow = length(n), ncol = length(pd))
  list(acc = acc, rej = rej)
}

# Compute AOQ, ATI, and ASN vectors for single-stage or multi-stage plans.
.as_compute_rectification_curves <- function(pd, pa, N, n, c_num = NULL, r_num = NULL,
                                             dist = NULL, is_multiple = FALSE) {
  if (!isTRUE(is_multiple)) {
    aoq <- pa * pd * (N - n[1L]) / N
    ati <- pa * n[1L] + (1 - pa) * N
    return(list(aoq = aoq, ati = ati, asn = NULL))
  }

  sp <- .as_get_stage_probability(pd, n, c_num, r_num, dist, N)
  acc <- sp$acc
  rej <- sp$rej
  cum_n <- cumsum(n)
  stages <- length(n)

  aoq <- numeric(length(pd))
  ati <- numeric(length(pd))
  asn <- numeric(length(pd))
  dec <- acc + rej

  for (i in seq_len(stages)) {
    aoq <- aoq + acc[i, ] * (N - cum_n[i])
    ati <- ati + acc[i, ] * cum_n[i]
    asn <- asn + dec[i, ] * cum_n[i]
  }
  aoq <- aoq * pd / N
  ati <- ati + N * colSums(rej)

  list(aoq = aoq, ati = ati, asn = asn)
}

# Shared report emission helpers for classical plan summary table, assessment, and curves.
.as_emit_assessment <- function(report, id_prefix, assess_res) {
  if (!is.null(assess_res$error)) {
    report$callout(
      paste0(id_prefix, "assess_error"),
      assess_res$error,
      level = "error",
      title = "Plan Assessment"
    )
    return(invisible(FALSE))
  }

  title_str <- sprintf(
    "Current plan CAN %smeet the specified risk point(s).",
    if (isTRUE(assess_res$ok)) "" else "NOT "
  )
  report$table(
    paste0(id_prefix, "riskTable"),
    title_str,
    columns = list(
      jaspNg::jasp_col("label", "", "string"),
      jaspNg::jasp_col("pd", "Proportion Non-conforming", "number"),
      jaspNg::jasp_col("req_pa", "Required P(accept)", "number"),
      jaspNg::jasp_col("act_pa", "Actual P(accept)", "number")
    ),
    rows = list(
      list(
        label  = "AQL",
        pd     = assess_res$aql,
        req_pa = assess_res$prp_req,
        act_pa = assess_res$prp_act
      ),
      list(
        label  = "RQL",
        pd     = assess_res$rql,
        req_pa = assess_res$crp_req,
        act_pa = assess_res$crp_act
      )
    )
  )

  if (!isTRUE(assess_res$ok) && !is.null(assess_res$explanation)) {
    report$text(
      paste0(id_prefix, "explanation"),
      assess_res$explanation
    )
  }
  invisible(TRUE)
}

.as_emit_summary_table <- function(report, id_prefix, pd, pa) {
  rows <- lapply(seq_along(pd), function(i) {
    list(pd = round(pd[i], 6L), pa = round(pa[i], 6L))
  })
  report$table(
    paste0(id_prefix, "summaryTable"),
    "Acceptance Probabilities",
    columns = list(
      jaspNg::jasp_col("pd", "Prop. Non-conforming", "number"),
      jaspNg::jasp_col("pa", "P(accept)", "number")
    ),
    rows = rows
  )
}
