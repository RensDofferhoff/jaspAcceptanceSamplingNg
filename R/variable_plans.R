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

.as_emit_var_plan_table <- function(report, res) {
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
}

# ── Cached Compute Steps ──────────────────────────────────────────────────────

step_create_variable_plan <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    lot_size, aql, rql, producer_risk, consumer_risk, historical_sd_known,
    pd_from, pd_to, pd_step) {
  jaspNg::jasp_with_sandbox_guards({
    err <- .as_check_risk_points(aql, rql, producer_risk, consumer_risk) %||%
      .as_check_pd_errors(pd_from, pd_to, pd_step)
    if (!is.null(err)) return(list(error = err))

    pd <- sort(unique(c(.as_make_pd_grid(pd_from, pd_to, pd_step), aql, rql)))
    sd_type <- if (isTRUE(historical_sd_known)) "known" else "unknown"

    vp <- tryCatch(
      suppressWarnings(AcceptanceSampling::find.plan(
        PRP = c(aql, 1 - producer_risk), CRP = c(rql, consumer_risk),
        type = "normal", s.type = sd_type
      )),
      error = function(e) NULL
    )
    if (is.null(vp)) {
      return(list(error = "Variable plan generated for the current quality constraints is invalid. Modify the quality constraints."))
    }

    n <- vp$n
    k <- vp$k
    if (is.null(n) || !is.finite(n) || n <= 0 || (!isTRUE(historical_sd_known) && n <= 1)) {
      return(list(error = "Variable plan generated for the current quality constraints has an invalid sample size (n). Modify the quality constraints."))
    }
    if (is.null(k) || !is.finite(k) || k <= 0) {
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
    if (nrow(df_plan) == 0L) return(list(error = "No valid values found in the plan. Check the inputs."))

    curves <- .as_compute_rectification_curves(pd = df_plan$PD, pa = df_plan$PA, N = lot_size, n = n)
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
  jaspNg::jasp_with_sandbox_guards({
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
    if (isTRUE(do_assess)) pd <- sort(unique(c(pd, aql, rql)))
    if (length(pd) <= 1L) pd <- sort(unique(c(pd, 0, 1)))

    oc <- tryCatch(
      suppressWarnings(AcceptanceSampling::OCvar(n = sample_size, k = k_value, type = "normal", s.type = sd_type, pd = pd)),
      error = function(e) list(error = conditionMessage(e))
    )
    if (is.list(oc) && !is.null(oc$error)) return(list(error = oc$error))

    df_plan <- stats::na.omit(data.frame(PD = as.numeric(oc@pd), PA = as.numeric(oc@paccept)))
    if (nrow(df_plan) == 0L) return(list(error = "No valid values found in the plan. Check the inputs."))

    assess_res <- if (isTRUE(do_assess)) {
      .as_assess_plan(oc, aql, rql, producer_risk, consumer_risk)
    } else {
      NULL
    }

    curves <- .as_compute_rectification_curves(pd = df_plan$PD, pa = df_plan$PA, N = lot_size, n = sample_size)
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
  chk <- jaspNg::jasp_coerce_numeric(
    df[[col]],
    label      = view$display_name(col),
    allow_na   = FALSE,
    allow_inf  = FALSE,
    error_mode = "list"
  )
  if (!isTRUE(chk$ok)) return(list(error = chk$error))
  if (length(chk$value) < 1L) return(list(error = "The selected measurement variable has no observations."))
  ms <- jaspStatsNg::js_safe_mean_and_std(chk$value)
  list(error = NULL, n = ms$n, sample_mean = ms$mean, sample_sd = ms$sd)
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
  z_lsl <- if (isTRUE(has_lsl)) (sample_mean - lsl_val) / comp_sd else NULL
  z_usl <- if (isTRUE(has_usl)) (usl_val - sample_mean) / comp_sd else NULL
  decision <- NULL

  if (isTRUE(has_lsl) && !isTRUE(has_usl)) {
    decision <- z_lsl >= k_value
  } else if (isTRUE(has_usl) && !isTRUE(has_lsl)) {
    decision <- z_usl >= k_value
  } else if (isTRUE(has_lsl) && isTRUE(has_usl)) {
    if (isTRUE(historical_sd_known)) {
      if (!is.finite(aql) || !is.finite(rql) || aql >= rql) {
        return(list(error = "AQL (Acceptable Quality Level) value should be lower than RQL (Rejectable Quality Level) value."))
      }
      p <- stats::pnorm((lsl_val - usl_val) / (2 * historical_sd))
      if (2 * p >= rql) {
        decision <- FALSE
      } else if (2 * p <= aql) {
        decision <- (z_lsl >= k_value) && (z_usl >= k_value)
      } else {
        if (n <= 1L) return(list(error = "Can not accept or reject lot: sample size has to be greater than 1."))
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
      ab <- (n - 2) / 2
      factor_n <- sqrt(n) / (n - 1)
      p_lo <- stats::pbeta(max(0, 0.5 - 0.5 * z_lsl * factor_n), ab, ab)
      p_hi <- stats::pbeta(max(0, 0.5 - 0.5 * z_usl * factor_n), ab, ab)
      m <- stats::pbeta(0.5 * (1 - k_value * factor_n), ab, ab)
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

  .as_emit_var_plan_table(report, res)
  .as_emit_plan_outputs(
    report, "", res,
    show_summary = opts$summary_table,
    show_oc      = opts$operating_characteristic_curve,
    show_aoq     = opts$average_outgoing_quality_curve,
    show_ati     = opts$average_total_inspection_curve
  )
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

  .as_emit_var_plan_table(report, res)
  assess_ok <- if (isTRUE(opts$plan_assessment) && !is.null(res$assess)) {
    .as_emit_assessment(report, "", res$assess)
  } else {
    TRUE
  }
  if (assess_ok) {
    .as_emit_plan_outputs(
      report, "", res,
      show_summary = opts$summary_table,
      show_oc      = opts$operating_characteristic_curve,
      show_aoq     = opts$average_outgoing_quality_curve,
      show_ati     = opts$average_total_inspection_curve
    )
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
  data <- jaspNg::jasp_resolve_dataset(datasets)

  meas_col <- opts$measurement
  has_var <- .as_has_var(meas_col)
  use_stats <- isTRUE(opts$sample_statistics) || (is.null(opts$sample_statistics) && !has_var)

  var_label <- NULL
  if (use_stats) {
    n <- opts$sample_size; sample_mean <- opts$sample_mean; sample_sd <- opts$sample_sd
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
    n <- st$n; sample_mean <- st$sample_mean; sample_sd <- st$sample_sd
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
  if (isTRUE(opts$historical_sd_known)) rows[[length(rows) + 1L]] <- list(metric = "Historical Standard Deviation", value = res$comp_sd)
  if (isTRUE(opts$lower_specification_limit)) rows[[length(rows) + 1L]] <- list(metric = "Lower Specification Limit (LSL)", value = opts$lower_specification_limit_value)
  if (isTRUE(opts$upper_specification_limit)) rows[[length(rows) + 1L]] <- list(metric = "Upper Specification Limit (USL)", value = opts$upper_specification_limit_value)
  if (isTRUE(opts$lower_specification_limit)) rows[[length(rows) + 1L]] <- list(metric = "Z.LSL", value = res$z_lsl)
  if (isTRUE(opts$upper_specification_limit)) rows[[length(rows) + 1L]] <- list(metric = "Z.USL", value = res$z_usl)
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
    report$text("decision_output", sprintf("**Decision:** %s lot.", if (isTRUE(res$decision)) "Accept" else "Reject"))
  }
  report
}
