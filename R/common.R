# Shared helpers, validation, and classical acceptance-sampling calculation
# utilities for `jaspAcceptanceSamplingNg` (NEO R NG SDK).

`%||%` <- function(a, b) if (is.null(a)) b else a

.as_has_var <- function(x) !is.null(jaspNg::jasp_cell_str(x))

.as_is_zero <- function(x, tol = .Machine$double.eps^0.5) {
  is.finite(x) && abs(x) < tol
}

.as_is_whole_number <- function(x, tol = .Machine$double.eps^0.5) {
  is.finite(x) & (abs(x - round(x)) < tol)
}

.as_format_quality <- function(value) {
  format(value, digits = 6L, scientific = FALSE, trim = TRUE)
}

.as_count_limit <- function(proportion, lot_size, floor_int = FALSE) {
  limit <- proportion * lot_size
  int_lim <- round(limit)
  if (abs(limit - int_lim) <= 2 * .Machine$double.eps * abs(limit)) limit <- int_lim
  if (isTRUE(floor_int)) as.integer(floor(limit)) else limit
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

.as_check_risk_points <- function(aql, rql, producer_risk, consumer_risk) {
  if (!is.finite(aql) || !is.finite(rql) || aql >= rql) {
    return("AQL (Acceptable Quality Level) value should be lower than RQL (Rejectable Quality Level) value.")
  }
  prp_pa <- 1 - producer_risk
  if (!is.finite(prp_pa) || !is.finite(consumer_risk) || prp_pa <= consumer_risk) {
    return("1 - \u03B1 (producer's risk) has to be greater than \u03B2 (consumer's risk).")
  }
  NULL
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
  if (.as_is_zero(pd_step) || pd_from == pd_to) as.numeric(pd_from) else seq(pd_from, pd_to, by = pd_step)
}

.as_check_hypergeom <- function(pd_from, pd_to, pd_step, distribution, lot_size,
                                aql = NULL, rql = NULL) {
  err <- .as_check_pd_errors(pd_from, pd_to, pd_step)
  if (!is.null(err)) return(err)
  if (identical(.as_sampling_dist_type(distribution), "hypergeom")) {
    pd <- .as_make_pd_grid(pd_from, pd_to, pd_step)
    if (!is.null(aql) && !is.null(rql)) pd <- c(pd, aql, rql)
    if (!all(.as_is_whole_number(lot_size)) || !all(.as_is_whole_number(lot_size * pd))) {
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
  if (n > N) return("Sample size (n) cannot be larger than the lot size (N).")
  if (c_num > n) return("Acceptance number (c) cannot be larger than the sample size (n).")
  if (r_num > n) return("Rejection number (r) cannot be larger than the sample size (n).")
  if (r_num <= c_num) return("Rejection number (r) has to be larger than the acceptance number (c).")
  NULL
}

.as_check_errors_multiple_plan <- function(N, n, c_num, r_num) {
  stage_count <- length(n)
  if (stage_count < 2L) return("Multiple sampling plan requires at least 2 stages.")
  if (any(!is.finite(n)) || any(!is.finite(c_num)) || any(!is.finite(r_num)) || !is.finite(N)) {
    return("Multiple sampling plan parameters must be finite integers.")
  }
  cum_n <- cumsum(n)
  if (sum(n) > N) return("Cumulative sample size (n1+n2+...) cannot be larger than the lot size (N).")
  if (r_num[stage_count] != c_num[stage_count] + 1) {
    return("Final rejection number (r) needs to be 1 more than the final acceptance number (c).")
  }
  if (any(c_num > cum_n)) return("Acceptance number (c) cannot be larger than the sample size (n).")
  if (any(r_num > cum_n)) return("Rejection number (r) cannot be larger than the sample size (n).")
  if (any(r_num <= c_num)) {
    return("Rejection number (r) for every stage has to be larger than the corresponding acceptance number (c).")
  }
  if (any(c_num[seq_len(stage_count - 1L)] > r_num[seq_len(stage_count - 1L)] - 2)) {
    return("For all stages except the last stage, rejection numbers (r) have to be at least 2 greater than the acceptance numbers (c). Else, subsequent stages become redundant.")
  }
  if (any(c_num != sort(c_num))) return("Acceptance numbers (c) are cumulative, so they need to be in a non-decreasing sequence.")
  if (any(r_num != sort(r_num))) return("Rejection numbers (r) are cumulative, so they need to be in a non-decreasing sequence.")
  NULL
}

.as_eval_oc2c <- function(dist, lot_size, n, c_num, r_num, pd) {
  tryCatch({
    if (dist == "hypergeom") {
      AcceptanceSampling::OC2c(N = lot_size, n = n, c = c_num, r = r_num, type = dist, pd = pd)
    } else {
      AcceptanceSampling::OC2c(n = n, c = c_num, r = r_num, type = dist, pd = pd)
    }
  }, error = function(e) list(error = conditionMessage(e)))
}

.as_assess_plan <- function(oc, aql, rql, producer_risk, consumer_risk) {
  err <- .as_check_risk_points(aql, rql, producer_risk, consumer_risk)
  if (!is.null(err)) return(list(error = err))
  prp_req <- 1 - producer_risk
  crp_req <- consumer_risk
  a_out <- suppressWarnings(AcceptanceSampling::assess(
    oc, PRP = c(aql, prp_req), CRP = c(rql, crp_req), print = FALSE
  ))
  prp_act <- as.numeric(a_out$PRP[3L])
  crp_act <- as.numeric(a_out$CRP[3L])
  expl <- NULL
  if (!isTRUE(a_out$OK)) {
    if (prp_act < prp_req) {
      expl <- sprintf(
        "Probability of acceptance (%.3f) at AQL (%.3f) is **lower** than the required probability of acceptance (%.3f) at AQL.",
        prp_act, aql, prp_req
      )
    } else if (crp_act > crp_req) {
      expl <- sprintf(
        "Probability of acceptance (%.3f) at RQL (%.3f) is **higher** than the required probability of acceptance (%.3f) at RQL.",
        crp_act, rql, crp_req
      )
    }
  }
  list(
    error = NULL, ok = isTRUE(a_out$OK), aql = aql, rql = rql,
    prp_req = prp_req, prp_act = prp_act, crp_req = crp_req, crp_act = crp_act,
    explanation = expl
  )
}

# Stagewise acceptance and rejection probabilities for multi-stage attribute plans.
# Matches Classic `getStageProbabilityHelper()` / `AcceptanceSampling` exact formulas.
.as_stage_prob_single_pd <- function(pd_val, n, c_num, r_num, dist, N = 10000) {
  D <- pd_val * N
  stage_count <- length(n)
  cum_n <- cumsum(n)
  acc_probs <- numeric(stage_count)
  rej_probs <- numeric(stage_count)

  tail_cdf <- function(q, nk, rem_D, rem_N, lower_tail) {
    if (dist == "binom") {
      stats::pbinom(q = q, size = nk, prob = pd_val, lower.tail = lower_tail)
    } else if (dist == "poisson") {
      stats::ppois(q = q, lambda = nk * pd_val, lower.tail = lower_tail)
    } else {
      m <- pmax(rem_D, 0)
      stats::phyper(q = q, m = m, n = pmax(rem_N - m, 0), k = nk, lower.tail = lower_tail)
    }
  }

  eval_row <- function(x, is_rej) {
    k <- length(x)
    k1 <- k - 2L
    i1 <- seq_len(k1)
    q_end <- if (is_rej) x[k] else x[k - 1L]
    if (dist == "binom") {
      prefix <- prod(stats::dbinom(x[i1], n[i1], pd_val))
      rem_D <- D; rem_N <- N
    } else if (dist == "poisson") {
      prefix <- prod(stats::dpois(x[i1], n[i1] * pd_val))
      rem_D <- D; rem_N <- N
    } else {
      rem_N_all <- N - c(0, cum_n[i1])
      rem_D_all <- D - c(0, cumsum(x[i1]))
      m1 <- pmax(rem_D_all[i1], 0)
      prefix <- prod(stats::dhyper(x[i1], m = m1, n = pmax(rem_N_all[i1] - m1, 0), k = n[i1]))
      rem_D <- rem_D_all[k - 1L]
      rem_N <- rem_N_all[k - 1L]
    }
    prefix * tail_cdf(q_end, n[k - 1L], rem_D, rem_N, lower_tail = !is_rej)
  }

  cont_lo <- c_num + 1L
  cont_hi <- r_num - 1L

  for (k in seq_len(stage_count)) {
    if (k == 1L) {
      acc_probs[1L] <- tail_cdf(c_num[1L], n[1L], D, N, lower_tail = TRUE)
      rej_probs[1L] <- tail_cdf(r_num[1L] - 1L, n[1L], D, N, lower_tail = FALSE)
    } else {
      if (k == 2L) {
        s1 <- seq.int(cont_lo[1L], cont_hi[1L])
        mat <- cbind(X1 = s1, acc_rem = c_num[2L] - s1, rej_rem = r_num[2L] - 1L - s1)
      } else {
        ranges <- lapply(rev(seq_len(k - 1L)), function(idx) seq.int(cont_lo[idx], cont_hi[idx]))
        grid <- as.matrix(do.call(expand.grid, ranges))[, rev(seq_len(k - 1L)), drop = FALSE]
        if (ncol(grid) >= 2L) {
          for (col_i in seq.int(ncol(grid), 2L)) grid[, col_i] <- grid[, col_i] - grid[, col_i - 1L]
        }
        rs <- rowSums(grid)
        mat <- cbind(grid, acc_rem = c_num[k] - rs, rej_rem = r_num[k] - 1L - rs)
      }
      acc_probs[k] <- sum(apply(mat, 1L, eval_row, is_rej = FALSE))
      rej_probs[k] <- sum(apply(mat, 1L, eval_row, is_rej = TRUE))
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
    return(list(aoq = pa * pd * (N - n[1L]) / N, ati = pa * n[1L] + (1 - pa) * N, asn = NULL))
  }
  sp <- .as_get_stage_probability(pd, n, c_num, r_num, dist, N)
  cum_n <- cumsum(n)
  dec <- sp$acc + sp$rej
  aoq <- as.numeric(crossprod(N - cum_n, sp$acc)) * pd / N
  ati <- as.numeric(crossprod(cum_n, sp$acc)) + N * colSums(sp$rej)
  asn <- as.numeric(crossprod(cum_n, dec))
  list(aoq = aoq, ati = ati, asn = asn)
}

# Shared report emission helpers for classical plan summary table, assessment, and curves.
.as_emit_assessment <- function(report, id_prefix, assess_res) {
  if (!is.null(assess_res$error)) {
    report$callout(paste0(id_prefix, "assess_error"), assess_res$error, level = "error", title = "Plan Assessment")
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
      list(label = "AQL", pd = assess_res$aql, req_pa = assess_res$prp_req, act_pa = assess_res$prp_act),
      list(label = "RQL", pd = assess_res$rql, req_pa = assess_res$crp_req, act_pa = assess_res$crp_act)
    )
  )

  if (!isTRUE(assess_res$ok) && !is.null(assess_res$explanation)) {
    report$text(paste0(id_prefix, "explanation"), assess_res$explanation)
  }
  invisible(TRUE)
}

.as_emit_summary_table <- function(report, id_prefix, pd, pa) {
  report$table(
    paste0(id_prefix, "summaryTable"),
    "Acceptance Probabilities",
    columns = list(
      jaspNg::jasp_col("pd", "Prop. Non-conforming", "number"),
      jaspNg::jasp_col("pa", "P(accept)", "number")
    ),
    rows = jaspNg::jasp_df_to_rows(data.frame(pd = round(pd, 6L), pa = round(pa, 6L)))
  )
}

.as_emit_plan_outputs <- function(report, id_prefix, res, show_summary, show_oc, show_aoq,
                                  show_ati, show_asn = FALSE) {
  if (isTRUE(show_summary)) .as_emit_summary_table(report, id_prefix, res$pd, res$pa)
  if (isTRUE(show_oc)) {
    report$plot(
      paste0(id_prefix, "ocCurve"),
      "OC (Operating Characteristics) Curve",
      .as_plot_plan_curve(res$pd, res$pa,
                          x_title = "Proportion Non-conforming",
                          y_title = "Probability of Acceptance")
    )
  }
  if (isTRUE(show_aoq)) {
    aoql <- max(res$aoq, na.rm = TRUE)
    report$plot(
      paste0(id_prefix, "aoqCurve"),
      "AOQ (Average Outgoing Quality) Curve",
      .as_plot_plan_curve(res$pd, res$aoq,
                          x_title = "(Incoming) Proportion Non-conforming",
                          y_title = "Average Outgoing Quality",
                          hline_y = aoql, hline_label = sprintf("AOQL: %.3g", aoql),
                          y_zero = TRUE, y_domain = c(0, max(1e-9, aoql * 1.2)))
    )
  }
  if (isTRUE(show_ati)) {
    report$plot(
      paste0(id_prefix, "atiCurve"),
      "ATI (Average Total Inspection) Curve",
      .as_plot_plan_curve(round(res$pd, 3L), round(res$ati, 3L),
                          x_title = "Proportion Non-conforming",
                          y_title = "Average Total Inspection")
    )
  }
  if (isTRUE(show_asn) && !is.null(res$asn)) {
    report$plot(
      paste0(id_prefix, "asnCurve"),
      "ASN (Average Sample Number) Curve",
      .as_plot_plan_curve(round(res$pd, 3L), round(res$asn, 3L),
                          x_title = "Proportion Non-conforming",
                          y_title = "Average Sample Number")
    )
  }
}
