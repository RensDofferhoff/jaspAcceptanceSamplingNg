# Attribute Sampling analyses: `CreateAttributePlan` and `AnalyzeAttributePlan`.

# ── Option Schemas ────────────────────────────────────────────────────────────

CreateAttributePlanOptions <- jaspNg::jasp_options(
  lot_size                         = jaspNg::opt_int(default = 1000L, min = 1L),
  acceptable_quality_level         = jaspNg::opt_number(default = 0.05),
  rejectable_quality_level         = jaspNg::opt_number(default = 0.15),
  producer_risk                    = jaspNg::opt_number(default = 0.05),
  consumer_risk                    = jaspNg::opt_number(default = 0.10),
  proportion_nonconforming_from    = jaspNg::opt_number(default = 0.0),
  proportion_nonconforming_to      = jaspNg::opt_number(default = 0.15),
  proportion_nonconforming_step    = jaspNg::opt_number(default = 0.01),
  distribution                     = jaspNg::opt_enum(c("binomial", "hypergeometric", "poisson"), default = "binomial"),
  summary_table                    = jaspNg::opt_bool(default = FALSE),
  operating_characteristic_curve   = jaspNg::opt_bool(default = FALSE),
  average_outgoing_quality_curve   = jaspNg::opt_bool(default = FALSE),
  average_total_inspection_curve   = jaspNg::opt_bool(default = FALSE),
  average_sample_number_curve      = jaspNg::opt_bool(default = FALSE)
)

MultiplePlanStageSchema <- jaspNg::jasp_options(
  sample_size       = jaspNg::opt_int(default = 30L, min = 1L),
  acceptance_number = jaspNg::opt_int(default = 0L, min = 0L),
  rejection_number  = jaspNg::opt_int(default = 2L, min = 1L)
)

.DEFAULT_MULTI_STAGES <- list(
  list(sampleSize = 30L, acceptanceNumber = 0L, rejectionNumber = 2L),
  list(sampleSize = 30L, acceptanceNumber = 3L, rejectionNumber = 4L)
)

AnalyzeAttributePlanOptions <- jaspNg::jasp_options(
  # Single sampling plan
  single_plan_lot_size                               = jaspNg::opt_int(default = 1000L, min = 1L),
  single_plan_sample_size                            = jaspNg::opt_int(default = 100L, min = 1L),
  single_plan_acceptance_number                      = jaspNg::opt_int(default = 4L, min = 0L),
  single_plan_rejection_number                       = jaspNg::opt_int(default = NULL),
  single_plan_distribution                           = jaspNg::opt_enum(c("binomial", "hypergeometric", "poisson"), default = "binomial"),
  single_plan_assessment                             = jaspNg::opt_bool(default = FALSE),
  single_plan_assessment_acceptable_quality_level    = jaspNg::opt_number(default = 0.05),
  single_plan_assessment_rejectable_quality_level    = jaspNg::opt_number(default = 0.15),
  single_plan_assessment_producer_risk               = jaspNg::opt_number(default = 0.05),
  single_plan_assessment_consumer_risk               = jaspNg::opt_number(default = 0.10),
  single_plan_proportion_nonconforming_from          = jaspNg::opt_number(default = 0.0),
  single_plan_proportion_nonconforming_to            = jaspNg::opt_number(default = 0.15),
  single_plan_proportion_nonconforming_step          = jaspNg::opt_number(default = 0.01),
  single_plan_summary_table                          = jaspNg::opt_bool(default = FALSE),
  single_plan_operating_characteristic_curve         = jaspNg::opt_bool(default = FALSE),
  single_plan_average_outgoing_quality_curve         = jaspNg::opt_bool(default = FALSE),
  single_plan_average_total_inspection_curve         = jaspNg::opt_bool(default = FALSE),
  single_plan_average_sample_number_curve            = jaspNg::opt_bool(default = FALSE),
  # Multiple sampling plan
  multiple_plan_lot_size                             = jaspNg::opt_int(default = 1000L, min = 1L),
  multiple_plan_stages_count                         = jaspNg::opt_int(default = 2L, min = 2L),
  multiple_plan_stages                               = jaspNg::opt_list(default = .DEFAULT_MULTI_STAGES, item_schema = MultiplePlanStageSchema),
  multiple_plan_distribution                         = jaspNg::opt_enum(c("binomial", "hypergeometric", "poisson"), default = "binomial"),
  multiple_plan_assessment                           = jaspNg::opt_bool(default = FALSE),
  multiple_plan_assessment_acceptable_quality_level  = jaspNg::opt_number(default = 0.05),
  multiple_plan_assessment_rejectable_quality_level  = jaspNg::opt_number(default = 0.15),
  multiple_plan_assessment_producer_risk             = jaspNg::opt_number(default = 0.05),
  multiple_plan_assessment_consumer_risk             = jaspNg::opt_number(default = 0.10),
  multiple_plan_proportion_nonconforming_from        = jaspNg::opt_number(default = 0.0),
  multiple_plan_proportion_nonconforming_to          = jaspNg::opt_number(default = 0.15),
  multiple_plan_proportion_nonconforming_step        = jaspNg::opt_number(default = 0.01),
  multiple_plan_summary_table                        = jaspNg::opt_bool(default = FALSE),
  multiple_plan_operating_characteristic_curve       = jaspNg::opt_bool(default = FALSE),
  multiple_plan_average_outgoing_quality_curve       = jaspNg::opt_bool(default = FALSE),
  multiple_plan_average_total_inspection_curve       = jaspNg::opt_bool(default = FALSE),
  multiple_plan_average_sample_number_curve          = jaspNg::opt_bool(default = FALSE)
)

# ── Cached Compute Steps ──────────────────────────────────────────────────────

step_create_attribute_plan <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    lot_size, aql, rql, producer_risk, consumer_risk,
    pd_from, pd_to, pd_step, distribution) {
  jaspNg::jasp_with_sandbox_guards({
    err <- .as_check_hypergeom(pd_from, pd_to, pd_step, distribution, lot_size, aql = aql, rql = rql) %||%
      .as_check_risk_points(aql, rql, producer_risk, consumer_risk)
    if (!is.null(err)) return(list(error = err))

    pd <- sort(unique(c(.as_make_pd_grid(pd_from, pd_to, pd_step), aql, rql)))
    dist <- .as_sampling_dist_type(distribution)
    prp <- c(aql, 1 - producer_risk)
    crp <- c(rql, consumer_risk)

    plan_vals <- tryCatch({
      if (dist == "hypergeom") {
        AcceptanceSampling::find.plan(PRP = prp, CRP = crp, type = dist, N = lot_size)
      } else {
        AcceptanceSampling::find.plan(PRP = prp, CRP = crp, type = dist)
      }
    }, error = function(e) list(error = conditionMessage(e)))
    if (!is.null(plan_vals$error)) return(list(error = plan_vals$error))

    n <- as.integer(plan_vals$n)
    c_num <- as.integer(plan_vals$c)
    r_num <- as.integer(plan_vals$r)
    if (n > lot_size) {
      return(list(error = sprintf(
        "The generated sample size (%d) exceeds the lot size (%d). Review the plan settings or sampling design.",
        n, as.integer(lot_size)
      )))
    }

    oc <- .as_eval_oc2c(dist, lot_size, n, c_num, r_num, pd)
    if (is.list(oc) && !is.null(oc$error)) return(list(error = oc$error))

    df_plan <- stats::na.omit(data.frame(PD = as.numeric(pd), PA = as.numeric(oc@paccept)))
    if (nrow(df_plan) == 0L) return(list(error = "No valid values found in the plan. Check the inputs."))

    curves <- .as_compute_rectification_curves(pd = df_plan$PD, pa = df_plan$PA, N = lot_size, n = n)
    list(
      error  = NULL,
      n      = n,
      c      = c_num,
      r      = r_num,
      aql    = aql,
      rql    = rql,
      pa_aql = as.numeric(df_plan$PA[which.min(abs(df_plan$PD - aql))]),
      pa_rql = as.numeric(df_plan$PA[which.min(abs(df_plan$PD - rql))]),
      pd     = as.numeric(df_plan$PD),
      pa     = as.numeric(df_plan$PA),
      aoq    = as.numeric(curves$aoq),
      ati    = as.numeric(curves$ati)
    )
  })
}

step_analyze_attribute_plan <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    lot_size, n_vec, c_vec, r_vec, distribution,
    pd_from, pd_to, pd_step,
    do_assess, aql, rql, producer_risk, consumer_risk,
    is_multiple) {
  jaspNg::jasp_with_sandbox_guards({
    err <- if (isTRUE(is_multiple)) {
      .as_check_errors_multiple_plan(lot_size, n_vec, c_vec, r_vec)
    } else {
      .as_check_errors_single_plan(lot_size, n_vec[1L], c_vec[1L], r_vec[1L])
    }
    err <- err %||% .as_check_hypergeom(
      pd_from, pd_to, pd_step, distribution, lot_size,
      aql = if (isTRUE(do_assess)) aql else NULL,
      rql = if (isTRUE(do_assess)) rql else NULL
    )
    if (!is.null(err)) return(list(error = err))

    pd <- .as_make_pd_grid(pd_from, pd_to, pd_step)
    if (isTRUE(do_assess)) pd <- sort(unique(c(pd, aql, rql)))
    if (length(pd) <= 1L) pd <- sort(unique(c(pd, 0, 1)))

    dist <- .as_sampling_dist_type(distribution)
    oc <- .as_eval_oc2c(dist, lot_size, n_vec, c_vec, r_vec, pd)
    if (is.list(oc) && !is.null(oc$error)) return(list(error = oc$error))

    df_plan <- stats::na.omit(data.frame(PD = as.numeric(oc@pd), PA = as.numeric(oc@paccept)))
    if (nrow(df_plan) == 0L) return(list(error = "No valid values found in the plan. Check the inputs."))

    assess_res <- if (isTRUE(do_assess)) {
      .as_assess_plan(oc, aql, rql, producer_risk, consumer_risk)
    } else {
      NULL
    }

    curves <- .as_compute_rectification_curves(
      pd = df_plan$PD, pa = df_plan$PA, N = lot_size,
      n = n_vec, c_num = c_vec, r_num = r_vec, dist = dist, is_multiple = is_multiple
    )

    list(
      error  = NULL,
      n      = as.integer(n_vec),
      c      = as.integer(c_vec),
      r      = as.integer(r_vec),
      pd     = as.numeric(df_plan$PD),
      pa     = as.numeric(df_plan$PA),
      aoq    = as.numeric(curves$aoq),
      ati    = as.numeric(curves$ati),
      asn    = if (!is.null(curves$asn)) as.numeric(curves$asn) else NULL,
      assess = assess_res
    )
  })
}

# ── Exported Analyses ─────────────────────────────────────────────────────────

#' Create Attribute Sampling Plan (NEO R NG)
#' @export
CreateAttributePlan <- jaspNg::jasp_analysis(
  "CreateAttributePlan",
  options    = CreateAttributePlanOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  res <- step_create_attribute_plan(
    lot_size      = opts$lot_size,
    aql           = opts$acceptable_quality_level,
    rql           = opts$rejectable_quality_level,
    producer_risk = opts$producer_risk,
    consumer_risk = opts$consumer_risk,
    pd_from       = opts$proportion_nonconforming_from,
    pd_to         = opts$proportion_nonconforming_to,
    pd_step       = opts$proportion_nonconforming_step,
    distribution  = opts$distribution
  )
  if (!is.null(res$error)) {
    report$callout("plan_error", res$error, level = "error", title = "Create Attribute Plan")
    return(report)
  }

  report$table(
    "findPlanTable",
    "Generated Sampling Plan",
    columns = list(
      jaspNg::jasp_col("metric", "", "string"),
      jaspNg::jasp_col("value", "Value", "int")
    ),
    rows = list(
      list(metric = "Sample Size", value = res$n),
      list(metric = "Acceptance Number", value = res$c)
    )
  )

  report$table(
    "findProbTable",
    "Acceptance Probabilities at AQL and RQL",
    columns = list(
      jaspNg::jasp_col("level", "", "string"),
      jaspNg::jasp_col("pd", "Proportion Non-conforming", "number"),
      jaspNg::jasp_col("pa", "Acceptance Probability", "number"),
      jaspNg::jasp_col("pr", "Rejection Probability", "number")
    ),
    rows = list(
      list(level = "AQL", pd = res$aql, pa = res$pa_aql, pr = 1 - res$pa_aql),
      list(level = "RQL", pd = res$rql, pa = res$pa_rql, pr = 1 - res$pa_rql)
    )
  )

  report$text(
    "description",
    sprintf(
      "If the number of defective items out of %d sampled is \u2264 %d, accept the lot. Reject otherwise.",
      res$n, res$c
    )
  )

  .as_emit_plan_outputs(
    report, "", res,
    show_summary = opts$summary_table,
    show_oc      = opts$operating_characteristic_curve,
    show_aoq     = opts$average_outgoing_quality_curve,
    show_ati     = opts$average_total_inspection_curve
  )
  report
}

#' Analyze Attribute Sampling Plan (Single & Multiple Stage, NEO R NG)
#' @export
AnalyzeAttributePlan <- jaspNg::jasp_analysis(
  "AnalyzeAttributePlan",
  options    = AnalyzeAttributePlanOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  # 1. Single Sampling Plan
  if (!is.null(opts$single_plan_sample_size) && opts$single_plan_sample_size > 0L &&
      !is.null(opts$single_plan_acceptance_number) && opts$single_plan_acceptance_number >= 0L) {
    single_r <- as.integer(opts$single_plan_rejection_number %||% (opts$single_plan_acceptance_number + 1L))
    s_res <- step_analyze_attribute_plan(
      lot_size      = opts$single_plan_lot_size,
      n_vec         = as.integer(opts$single_plan_sample_size),
      c_vec         = as.integer(opts$single_plan_acceptance_number),
      r_vec         = single_r,
      distribution  = opts$single_plan_distribution,
      pd_from       = opts$single_plan_proportion_nonconforming_from,
      pd_to         = opts$single_plan_proportion_nonconforming_to,
      pd_step       = opts$single_plan_proportion_nonconforming_step,
      do_assess     = isTRUE(opts$single_plan_assessment),
      aql           = opts$single_plan_assessment_acceptable_quality_level,
      rql           = opts$single_plan_assessment_rejectable_quality_level,
      producer_risk = opts$single_plan_assessment_producer_risk,
      consumer_risk = opts$single_plan_assessment_consumer_risk,
      is_multiple   = FALSE
    )

    s_rep <- jaspNg::jasp_report()
    if (!is.null(s_res$error)) {
      s_rep$callout("single_error", s_res$error, level = "error", title = "Single Sampling Plan")
    } else {
      s_rep$table(
        "single_plan_table",
        "Acceptance Sampling Plan",
        columns = list(
          jaspNg::jasp_col("metric", "", "string"),
          jaspNg::jasp_col("value", "Value", "int")
        ),
        rows = list(
          list(metric = "Sample Size", value = s_res$n[1L]),
          list(metric = "Acceptance Number", value = s_res$c[1L])
        )
      )
      assess_ok <- if (isTRUE(opts$single_plan_assessment) && !is.null(s_res$assess)) {
        .as_emit_assessment(s_rep, "single_", s_res$assess)
      } else {
        TRUE
      }
      if (assess_ok) {
        .as_emit_plan_outputs(
          s_rep, "single_", s_res,
          show_summary = opts$single_plan_summary_table,
          show_oc      = opts$single_plan_operating_characteristic_curve,
          show_aoq     = opts$single_plan_average_outgoing_quality_curve,
          show_ati     = opts$single_plan_average_total_inspection_curve
        )
      }
    }
    report$section("singleContainer", "Single Sampling Plan", s_rep$to_document()$nodes)
  }

  # 2. Multiple Sampling Plan
  stages <- opts$multiple_plan_stages
  if (is.list(stages) && length(stages) > 1L) {
    n_vec <- vapply(stages, function(st) as.integer(st$sample_size %||% st[["sampleSize"]]), integer(1L))
    c_vec <- vapply(stages, function(st) as.integer(st$acceptance_number %||% st[["acceptanceNumber"]]), integer(1L))
    r_vec <- vapply(stages, function(st) as.integer(st$rejection_number %||% st[["rejectionNumber"]]), integer(1L))

    m_res <- step_analyze_attribute_plan(
      lot_size      = opts$multiple_plan_lot_size,
      n_vec         = n_vec,
      c_vec         = c_vec,
      r_vec         = r_vec,
      distribution  = opts$multiple_plan_distribution,
      pd_from       = opts$multiple_plan_proportion_nonconforming_from,
      pd_to         = opts$multiple_plan_proportion_nonconforming_to,
      pd_step       = opts$multiple_plan_proportion_nonconforming_step,
      do_assess     = isTRUE(opts$multiple_plan_assessment),
      aql           = opts$multiple_plan_assessment_acceptable_quality_level,
      rql           = opts$multiple_plan_assessment_rejectable_quality_level,
      producer_risk = opts$multiple_plan_assessment_producer_risk,
      consumer_risk = opts$multiple_plan_assessment_consumer_risk,
      is_multiple   = TRUE
    )

    m_rep <- jaspNg::jasp_report()
    if (!is.null(m_res$error)) {
      m_rep$callout("mult_error", m_res$error, level = "error", title = "Multiple Sampling Plan")
    } else {
      m_rep$table(
        "mult_plan_table",
        "Acceptance Sampling Plan",
        columns = list(
          jaspNg::jasp_col("sample", "Sample", "int"),
          jaspNg::jasp_col("n", "Sample Size", "int"),
          jaspNg::jasp_col("cum_n", "Cum. Sample Size", "int"),
          jaspNg::jasp_col("c", "Acc. Number", "int"),
          jaspNg::jasp_col("r", "Rej. Number", "int")
        ),
        rows = jaspNg::jasp_df_to_rows(data.frame(
          sample = seq_along(m_res$n),
          n      = m_res$n,
          cum_n  = as.integer(cumsum(m_res$n)),
          c      = m_res$c,
          r      = m_res$r
        ))
      )
      assess_ok <- if (isTRUE(opts$multiple_plan_assessment) && !is.null(m_res$assess)) {
        .as_emit_assessment(m_rep, "mult_", m_res$assess)
      } else {
        TRUE
      }
      if (assess_ok) {
        .as_emit_plan_outputs(
          m_rep, "mult_", m_res,
          show_summary = opts$multiple_plan_summary_table,
          show_oc      = opts$multiple_plan_operating_characteristic_curve,
          show_aoq     = opts$multiple_plan_average_outgoing_quality_curve,
          show_ati     = opts$multiple_plan_average_total_inspection_curve,
          show_asn     = opts$multiple_plan_average_sample_number_curve
        )
      }
    }
    report$section("multContainer", "Multiple Sampling Plan", m_rep$to_document()$nodes)
  }

  report
}
