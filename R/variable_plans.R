# Variable Sampling analyses: `CreateVariablePlan`, `AnalyzeVariablePlan`,
# and `DecideVariableLots`.

# ── Option Schemas ────────────────────────────────────────────────────────────

CreateVariablePlanOptions <- jaspNg::jasp_options(
  lot_size                         = jaspNg::opt_int(default = 1000L, min = 1L),
  acceptable_quality_level         = jaspNg::opt_number(default = 0.05),
  rejectable_quality_level         = jaspNg::opt_number(default = 0.15),
  producer_risk                    = jaspNg::opt_number(default = 0.05),
  consumer_risk                    = jaspNg::opt_number(default = 0.10),
  historical_sd_known              = jaspNg::opt_bool(default = TRUE),
  proportion_nonconforming_from    = jaspNg::opt_number(default = 0.0),
  proportion_nonconforming_to      = jaspNg::opt_number(default = 0.15),
  proportion_nonconforming_step    = jaspNg::opt_number(default = 0.01),
  summary_table                    = jaspNg::opt_bool(default = FALSE),
  operating_characteristic_curve   = jaspNg::opt_bool(default = FALSE),
  average_outgoing_quality_curve   = jaspNg::opt_bool(default = FALSE),
  average_total_inspection_curve   = jaspNg::opt_bool(default = FALSE),
  average_sample_number_curve      = jaspNg::opt_bool(default = FALSE)
)

AnalyzeVariablePlanOptions <- jaspNg::jasp_options(
  lot_size                                   = jaspNg::opt_int(default = 1000L, min = 1L),
  sample_size                                = jaspNg::opt_int(default = 24L, min = 1L),
  k_value                                    = jaspNg::opt_number(default = 1.309),
  historical_sd_known                        = jaspNg::opt_bool(default = TRUE),
  plan_assessment                            = jaspNg::opt_bool(default = FALSE),
  plan_assessment_acceptable_quality_level   = jaspNg::opt_number(default = 0.05),
  plan_assessment_rejectable_quality_level   = jaspNg::opt_number(default = 0.15),
  plan_assessment_producer_risk              = jaspNg::opt_number(default = 0.05),
  plan_assessment_consumer_risk              = jaspNg::opt_number(default = 0.10),
  proportion_nonconforming_from              = jaspNg::opt_number(default = 0.0),
  proportion_nonconforming_to                = jaspNg::opt_number(default = 0.15),
  proportion_nonconforming_step              = jaspNg::opt_number(default = 0.01),
  summary_table                              = jaspNg::opt_bool(default = FALSE),
  operating_characteristic_curve             = jaspNg::opt_bool(default = FALSE),
  average_outgoing_quality_curve             = jaspNg::opt_bool(default = FALSE),
  average_total_inspection_curve             = jaspNg::opt_bool(default = FALSE),
  average_sample_number_curve                = jaspNg::opt_bool(default = FALSE)
)

DecideVariableLotsOptions <- jaspNg::jasp_options(
  measurement                      = jaspNg::opt_var(default = NULL),
  sample_statistics                = jaspNg::opt_bool(default = NULL),
  sample_size                      = jaspNg::opt_int(default = 24L, min = 1L),
  sample_mean                      = jaspNg::opt_number(default = 1.5),
  sample_sd                        = jaspNg::opt_number(default = 1.0),
  k_value                          = jaspNg::opt_number(default = 1.309),
  lower_specification_limit        = jaspNg::opt_bool(default = FALSE),
  lower_specification_limit_value  = jaspNg::opt_number(default = 0.0),
  upper_specification_limit        = jaspNg::opt_bool(default = FALSE),
  upper_specification_limit_value  = jaspNg::opt_number(default = 1.0),
  historical_sd_known              = jaspNg::opt_bool(default = FALSE),
  historical_sd                    = jaspNg::opt_number(default = 1.0),
  acceptable_quality_level         = jaspNg::opt_number(default = 0.05),
  rejectable_quality_level         = jaspNg::opt_number(default = 0.15)
)

# ── Cached Compute Steps ──────────────────────────────────────────────────────

step_create_variable_plan <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    lot_size, aql, rql, producer_risk, consumer_risk, historical_sd_known,
    pd_from, pd_to, pd_step) {
  .as_with_null_device({
    if (!is.finite(aql) || !is.finite(rql) || aql >= rql) {
      return(list(error = "AQL (Acceptable Quality Level) value should be lower than RQL (Rejectable Quality Level) value."))
    }
    prp_pa <- 1 - producer_risk
    crp_pa <- consumer_risk
    if (!is.finite(prp_pa) || !is.finite(crp_pa) || prp_pa <= crp_pa) {
      return(list(error = "1 - \u03B1 (producer's risk) has to be greater than \u03B2 (consumer's risk)."))
    }

    err <- .as_check_pd_errors(pd_from, pd_to, pd_step)
    if (!is.null(err)) return(list(error = err))

    pd <- sort(unique(c(.as_make_pd_grid(pd_from, pd_to, pd_step), aql, rql)))
    sd_type <- if (isTRUE(historical_sd_known)) "known" else "unknown"

    vp <- tryCatch(
      suppressWarnings(AcceptanceSampling::find.plan(
        PRP    = c(aql, prp_pa),
        CRP    = c(rql, crp_pa),
        type   = "normal",
        s.type = sd_type
      )),
      error = function(e) NULL
    )
    if (is.null(vp)) {
      return(list(error = "Variable plan generated for the current quality constraints is invalid. Modify the quality constraints."))
    }

    n <- vp$n
    k <- vp$k
    if (is.null(n) || is.na(n) || !is.finite(n) || n <= 0 || (!isTRUE(historical_sd_known) && n <= 1)) {
      return(list(error = "Variable plan generated for the current quality constraints has an invalid sample size (n). Modify the quality constraints."))
    }
    if (is.null(k) || is.na(k) || !is.finite(k) || k <= 0) {
      return(list(error = "Variable plan generated for the current quality constraints has an invalid k value. Modify the quality constraints."))
    }
    if (lot_size < n) {
      return(list(error = sprintf(
        "Lot size (N = %.0f) cannot be smaller than the sample size (n = %.0f) of the generated variable plan.",
        lot_size, n
      )))
    }

    oc <- suppressWarnings(AcceptanceSampling::OCvar(n = n, k = k, type = "normal", s.type = sd_type, pd = pd))
    df_plan <- stats::na.omit(data.frame(PD = as.numeric(pd), PA = as.numeric(oc@paccept)))
    if (nrow(df_plan) == 0L) {
      return(list(error = "No valid values found in the plan. Check the inputs."))
    }

    curves <- .as_compute_rectification_curves(
      pd = df_plan$PD, pa = df_plan$PA, N = lot_size, n = n, is_multiple = FALSE
    )

    list(
      error   = NULL,
      sd_type = sd_type,
      n       = as.integer(n),
      k       = as.numeric(k),
      pd      = as.numeric(df_plan$PD),
      pa      = as.numeric(df_plan$PA),
      aoq     = as.numeric(curves$aoq),
      ati     = as.numeric(curves$ati)
    )
  })
}

step_analyze_variable_plan <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    lot_size, sample_size, k_value, historical_sd_known,
    pd_from, pd_to, pd_step,
    do_assess, aql, rql, producer_risk, consumer_risk) {
  .as_with_null_device({
    sd_type <- if (isTRUE(historical_sd_known)) "known" else "unknown"

    if (!isTRUE(historical_sd_known) && sample_size <= 1L) {
      return(list(error = "If historical standard deviation is unknown, sample size has to be > 1."))
    }
    if (lot_size < sample_size) {
      return(list(error = sprintf(
        "Lot size (N = %.0f) cannot be smaller than the sample size (n = %.0f) of the generated variable plan.",
        lot_size, sample_size
      )))
    }
    if (!is.finite(k_value) || k_value <= 0) {
      return(list(error = "Critical distance (k) must be strictly positive."))
    }

    err <- .as_check_pd_errors(pd_from, pd_to, pd_step)
    if (!is.null(err)) return(list(error = err))

    pd <- .as_make_pd_grid(pd_from, pd_to, pd_step)
    if (isTRUE(do_assess)) {
      pd <- sort(unique(c(pd, aql, rql)))
    }
    if (length(pd) <= 1L) {
      pd <- sort(unique(c(pd, 0, 1)))
    }

    oc <- tryCatch(
      suppressWarnings(AcceptanceSampling::OCvar(n = sample_size, k = k_value, type = "normal", s.type = sd_type, pd = pd)),
      error = function(e) list(error = conditionMessage(e))
    )
    if (is.list(oc) && !is.null(oc$error)) return(list(error = oc$error))

    df_plan <- stats::na.omit(data.frame(PD = as.numeric(oc@pd), PA = as.numeric(oc@paccept)))
    if (nrow(df_plan) == 0L) {
      return(list(error = "No valid values found in the plan. Check the inputs."))
    }

    assess_res <- NULL
    if (isTRUE(do_assess)) {
      prp_req <- 1 - producer_risk
      crp_req <- consumer_risk
      if (!is.finite(aql) || !is.finite(rql) || aql >= rql) {
        assess_res <- list(error = "AQL (Acceptable Quality Level) value should be lower than RQL (Rejectable Quality Level) value.")
      } else if (!is.finite(prp_req) || !is.finite(crp_req) || prp_req <= crp_req) {
        assess_res <- list(error = "1 - \u03B1 (producer's risk) has to be greater than \u03B2 (consumer's risk).")
      } else {
        a_out <- suppressWarnings(AcceptanceSampling::assess(oc, PRP = c(aql, prp_req), CRP = c(rql, crp_req), print = FALSE))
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
        assess_res <- list(
          error       = NULL,
          ok          = isTRUE(a_out$OK),
          aql         = aql,
          rql         = rql,
          prp_req     = prp_req,
          prp_act     = prp_act,
          crp_req     = crp_req,
          crp_act     = crp_act,
          explanation = expl
        )
      }
    }

    curves <- .as_compute_rectification_curves(
      pd = df_plan$PD, pa = df_plan$PA, N = lot_size, n = sample_size, is_multiple = FALSE
    )

    list(
      error   = NULL,
      sd_type = sd_type,
      n       = as.integer(sample_size),
      k       = as.numeric(k_value),
      pd      = as.numeric(df_plan$PD),
      pa      = as.numeric(df_plan$PA),
      aoq     = as.numeric(curves$aoq),
      ati     = as.numeric(curves$ati),
      assess  = assess_res
    )
  })
}

step_decide_variable_stats_from_view <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col) {
  df <- view$to_data_frame()
  raw <- jaspNg::jasp_to_numeric(df[[col]])
  if (any(is.na(raw))) {
    return(list(error = "The selected measurement variable contains missing values."))
  }
  if (any(is.infinite(raw))) {
    return(list(error = "The selected measurement variable contains infinite values."))
  }
  n <- length(raw)
  if (n < 1L) {
    return(list(error = "The selected measurement variable has no observations."))
  }
  ms <- jaspStatsNg::js_safe_mean_and_std(raw)
  list(
    error       = NULL,
    n           = as.integer(n),
    sample_mean = as.numeric(ms$mean),
    sample_sd   = as.numeric(ms$sd)
  )
}

step_decide_variable_lot <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    n, sample_mean, sample_sd, k_value,
    has_lsl, lsl_val, has_usl, usl_val,
    historical_sd_known, historical_sd, aql, rql) {
  if (is.null(sample_sd) || !is.finite(sample_sd) || sample_sd <= 0) {
    return(list(error = "Sample standard deviation has to be greater than 0."))
  }
  if (is.null(sample_mean) || !is.finite(sample_mean)) {
    return(list(error = "Sample mean is invalid."))
  }
  if (isTRUE(historical_sd_known) && (!is.finite(historical_sd) || historical_sd <= 0)) {
    return(list(error = "Historical standard deviation has to be greater than 0."))
  }
  if (!is.finite(k_value) || k_value <= 0) {
    return(list(error = "Critical distance (k) must be strictly positive."))
  }

  comp_sd <- if (isTRUE(historical_sd_known)) historical_sd else sample_sd
  z_lsl <- NULL
  z_usl <- NULL
  decision <- NULL

  if (isTRUE(has_lsl)) {
    z_lsl <- (sample_mean - lsl_val) / comp_sd
    if (!isTRUE(has_usl)) {
      decision <- z_lsl >= k_value
    }
  }
  if (isTRUE(has_usl)) {
    z_usl <- (usl_val - sample_mean) / comp_sd
    if (!isTRUE(has_lsl)) {
      decision <- z_usl >= k_value
    }
  }
  if (isTRUE(has_lsl) && isTRUE(has_usl)) {
    if (isTRUE(historical_sd_known)) {
      if (!is.finite(aql) || !is.finite(rql) || aql >= rql) {
        return(list(error = "AQL (Acceptable Quality Level) value should be lower than RQL (Rejectable Quality Level) value."))
      }
      half_z <- (lsl_val - usl_val) / (2 * historical_sd)
      p <- stats::pnorm(half_z)
      if (2 * p >= rql) {
        decision <- FALSE
      } else if (2 * p <= aql) {
        decision <- (z_lsl >= k_value) && (z_usl >= k_value)
      } else {
        if (n <= 1L) {
          return(list(error = "Can not accept or reject lot: sample size has to be greater than 1."))
        }
        scale_f <- sqrt(n / (n - 1))
        p_lo <- stats::pnorm(z_lsl * scale_f, lower.tail = FALSE)
        p_hi <- stats::pnorm(z_usl * scale_f, lower.tail = FALSE)
        m <- stats::pnorm(k_value * scale_f, lower.tail = FALSE)
        decision <- (p_lo + p_hi) <= m
      }
    } else {
      if (n <= 1L) {
        return(list(error = "Sample size has to be > 1 if both LSL and USL are provided, and historical standard deviation is unknown."))
      }
      a <- (n - 2) / 2
      b <- (n - 2) / 2
      factor_n <- sqrt(n) / (n - 1)
      q_lo <- max(0, 0.5 - 0.5 * z_lsl * factor_n)
      q_hi <- max(0, 0.5 - 0.5 * z_usl * factor_n)
      p_lo <- stats::pbeta(q_lo, a, b)
      p_hi <- stats::pbeta(q_hi, a, b)
      m <- stats::pbeta(0.5 * (1 - k_value * factor_n), a, b)
      decision <- (p_lo + p_hi) <= m
    }
  }

  list(
    error    = NULL,
    n        = as.integer(n),
    mean     = as.numeric(sample_mean),
    sd       = as.numeric(sample_sd),
    comp_sd  = as.numeric(comp_sd),
    z_lsl    = z_lsl,
    z_usl    = z_usl,
    k        = as.numeric(k_value),
    decision = decision
  )
}

# ── Exported Analyses ─────────────────────────────────────────────────────────

#' Create Variable Sampling Plan (NEO R NG)
#' @export
CreateVariablePlan <- jaspNg::jasp_analysis(
  "CreateVariablePlan",
  options    = CreateVariablePlanOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  sd_label <- if (isTRUE(opts$historical_sd_known)) "historical standard deviation" else "sample standard deviation"
  report$text(
    "decision_info",
    sprintf("Z.LSL = (mean - LSL) / %s\n\nAccept lot if Z.LSL \u2265 k, otherwise reject.", sd_label)
  )

  res <- step_create_variable_plan(
    lot_size            = opts$lot_size,
    aql                 = opts$acceptable_quality_level,
    rql                 = opts$rejectable_quality_level,
    producer_risk       = opts$producer_risk,
    consumer_risk       = opts$consumer_risk,
    historical_sd_known = isTRUE(opts$historical_sd_known),
    pd_from             = opts$proportion_nonconforming_from,
    pd_to               = opts$proportion_nonconforming_to,
    pd_step             = opts$proportion_nonconforming_step
  )

  if (!is.null(res$error)) {
    report$callout("var_plan_error", res$error, level = "error", title = "Create Variable Plan")
    return(report)
  }

  report$table(
    "plan_table",
    sprintf("Variable Sampling Plan (Standard deviation assumed to be %s)", res$sd_type),
    columns = list(
      jaspNg::jasp_col("metric", "", "string"),
      jaspNg::jasp_col("value", "Value", "number")
    ),
    rows = list(
      list(metric = "Sample Size", value = res$n),
      list(metric = "Critical Distance (k)", value = res$k)
    )
  )

  if (isTRUE(opts$summary_table)) {
    .as_emit_summary_table(report, "", res$pd, res$pa)
  }

  if (isTRUE(opts$operating_characteristic_curve)) {
    report$plot(
      "ocCurve",
      "OC (Operating Characteristics) Curve",
      .as_plot_plan_curve(res$pd, res$pa,
                          x_title = "Proportion Non-conforming",
                          y_title = "Probability of Acceptance")
    )
  }

  if (isTRUE(opts$average_outgoing_quality_curve)) {
    aoql <- max(res$aoq, na.rm = TRUE)
    report$plot(
      "aoqCurve",
      "AOQ (Average Outgoing Quality) Curve",
      .as_plot_plan_curve(res$pd, res$aoq,
                          x_title = "(Incoming) Proportion Non-conforming",
                          y_title = "Average Outgoing Quality",
                          hline_y = aoql, hline_label = sprintf("AOQL: %.3g", aoql),
                          y_zero = TRUE, y_domain = c(0, max(1e-9, aoql * 1.2)))
    )
  }

  if (isTRUE(opts$average_total_inspection_curve)) {
    report$plot(
      "atiCurve",
      "ATI (Average Total Inspection) Curve",
      .as_plot_plan_curve(round(res$pd, 3L), round(res$ati, 3L),
                          x_title = "Proportion Non-conforming",
                          y_title = "Average Total Inspection")
    )
  }

  report
}

#' Analyze Variable Sampling Plan (NEO R NG)
#' @export
AnalyzeVariablePlan <- jaspNg::jasp_analysis(
  "AnalyzeVariablePlan",
  options    = AnalyzeVariablePlanOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  res <- step_analyze_variable_plan(
    lot_size            = opts$lot_size,
    sample_size         = opts$sample_size,
    k_value             = opts$k_value,
    historical_sd_known = isTRUE(opts$historical_sd_known),
    pd_from             = opts$proportion_nonconforming_from,
    pd_to               = opts$proportion_nonconforming_to,
    pd_step             = opts$proportion_nonconforming_step,
    do_assess           = isTRUE(opts$plan_assessment),
    aql                 = opts$plan_assessment_acceptable_quality_level,
    rql                 = opts$plan_assessment_rejectable_quality_level,
    producer_risk       = opts$plan_assessment_producer_risk,
    consumer_risk       = opts$plan_assessment_consumer_risk
  )

  if (!is.null(res$error)) {
    report$callout("analyze_var_error", res$error, level = "error", title = "Analyze Variable Plan")
    return(report)
  }

  report$table(
    "plan_table",
    sprintf("Variable Sampling Plan (Standard deviation assumed to be %s)", res$sd_type),
    columns = list(
      jaspNg::jasp_col("metric", "", "string"),
      jaspNg::jasp_col("value", "Value", "number")
    ),
    rows = list(
      list(metric = "Sample Size", value = res$n),
      list(metric = "Critical Distance (k)", value = res$k)
    )
  )

  assess_ok <- TRUE
  if (isTRUE(opts$plan_assessment) && !is.null(res$assess)) {
    assess_ok <- .as_emit_assessment(report, "", res$assess)
  }

  if (assess_ok) {
    if (isTRUE(opts$summary_table)) {
      .as_emit_summary_table(report, "", res$pd, res$pa)
    }
    if (isTRUE(opts$operating_characteristic_curve)) {
      report$plot(
        "ocCurve",
        "OC (Operating Characteristics) Curve",
        .as_plot_plan_curve(res$pd, res$pa,
                            x_title = "Proportion Non-conforming",
                            y_title = "Probability of Acceptance")
      )
    }
    if (isTRUE(opts$average_outgoing_quality_curve)) {
      aoql <- max(res$aoq, na.rm = TRUE)
      report$plot(
        "aoqCurve",
        "AOQ (Average Outgoing Quality) Curve",
        .as_plot_plan_curve(res$pd, res$aoq,
                            x_title = "(Incoming) Proportion Non-conforming",
                            y_title = "Average Outgoing Quality",
                            hline_y = aoql, hline_label = sprintf("AOQL: %.3g", aoql),
                            y_zero = TRUE, y_domain = c(0, max(1e-9, aoql * 1.2)))
      )
    }
    if (isTRUE(opts$average_total_inspection_curve)) {
      report$plot(
        "atiCurve",
        "ATI (Average Total Inspection) Curve",
        .as_plot_plan_curve(round(res$pd, 3L), round(res$ati, 3L),
                            x_title = "Proportion Non-conforming",
                            y_title = "Average Total Inspection")
      )
    }
  }

  report
}

#' Decide Variable Lots (k-method, NEO R NG; supports both dataset & manual statistics)
#' @export
DecideVariableLots <- jaspNg::jasp_analysis(
  "DecideVariableLots",
  options    = DecideVariableLotsOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .as_first_dataset(datasets)

  meas_col <- opts$measurement
  has_var <- !.as_null_or_empty(meas_col)
  use_stats <- isTRUE(opts$sample_statistics) || (is.null(opts$sample_statistics) && !has_var)

  var_label <- NULL
  if (use_stats) {
    n <- opts$sample_size
    sample_mean <- opts$sample_mean
    sample_sd <- opts$sample_sd
  } else {
    if (!has_var) {
      report$callout("lot_error", "Please assign a measurement variable or specify sample statistics.", level = "error", title = "Accept/Reject Lots")
      return(report)
    }
    if (is.null(data) || !(meas_col %in% data$columns)) {
      report$callout("lot_error", sprintf("Variable '%s' is not available in the dataset.", jaspNg::jasp_decode(meas_col)), level = "error", title = "Accept/Reject Lots")
      return(report)
    }
    sub <- data$select(meas_col)
    var_label <- sub$display_name(meas_col)
    st <- step_decide_variable_stats_from_view(sub, meas_col)
    if (!is.null(st$error)) {
      report$callout("lot_error", st$error, level = "error", title = "Accept/Reject Lots")
      return(report)
    }
    n <- st$n
    sample_mean <- st$sample_mean
    sample_sd <- st$sample_sd
  }

  res <- step_decide_variable_lot(
    n                   = n,
    sample_mean         = sample_mean,
    sample_sd           = sample_sd,
    k_value             = opts$k_value,
    has_lsl             = isTRUE(opts$lower_specification_limit),
    lsl_val             = opts$lower_specification_limit_value,
    has_usl             = isTRUE(opts$upper_specification_limit),
    usl_val             = opts$upper_specification_limit_value,
    historical_sd_known = isTRUE(opts$historical_sd_known),
    historical_sd       = opts$historical_sd,
    aql                 = opts$acceptable_quality_level,
    rql                 = opts$rejectable_quality_level
  )

  if (!is.null(res$error)) {
    report$callout("lot_error", res$error, level = "error", title = "Accept/Reject Lots")
    return(report)
  }

  rows <- list(
    list(metric = "Sample Size", value = res$n),
    list(metric = "Sample Mean", value = res$mean),
    list(metric = "Sample Standard Deviation", value = res$sd)
  )
  if (isTRUE(opts$historical_sd_known)) {
    rows[[length(rows) + 1L]] <- list(metric = "Historical Standard Deviation", value = res$comp_sd)
  }
  if (isTRUE(opts$lower_specification_limit)) {
    rows[[length(rows) + 1L]] <- list(metric = "Lower Specification Limit (LSL)", value = opts$lower_specification_limit_value)
  }
  if (isTRUE(opts$upper_specification_limit)) {
    rows[[length(rows) + 1L]] <- list(metric = "Upper Specification Limit (USL)", value = opts$upper_specification_limit_value)
  }
  if (isTRUE(opts$lower_specification_limit)) {
    rows[[length(rows) + 1L]] <- list(metric = "Z.LSL", value = res$z_lsl)
  }
  if (isTRUE(opts$upper_specification_limit)) {
    rows[[length(rows) + 1L]] <- list(metric = "Z.USL", value = res$z_usl)
  }
  rows[[length(rows) + 1L]] <- list(metric = "Critical Distance (k)", value = res$k)

  table_title <- if (!is.null(var_label) && nzchar(var_label)) {
    sprintf("Accept or Reject Lot (Variable: %s)", var_label)
  } else {
    "Accept or Reject Lot"
  }

  report$table(
    "decision_table",
    table_title,
    columns = list(
      jaspNg::jasp_col("metric", "", "string"),
      jaspNg::jasp_col("value", "Value", "number")
    ),
    rows = rows
  )

  if (!is.null(res$decision)) {
    dec_word <- if (isTRUE(res$decision)) "Accept" else "Reject"
    report$text("decision_output", sprintf("**Decision:** %s lot.", dec_word))
  }

  report
}
