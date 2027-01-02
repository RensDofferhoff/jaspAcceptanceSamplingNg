# Comprehensive 4-layer test suite (Layers 0-3) for `jaspAcceptanceSamplingNg`
# Covers:
#   Layer 0: Static manifest / QML / option hygiene & forbidden-dependency gate
#   Layer 1: Direct CRAN (`AcceptanceSampling`, `rstan`) & Classic numerical parity
#   Layer 2: Local-disk BLAKE3 CAS warm hits on display/threshold/plot toggles
#   Layer 3: Empty datasets, D11 `_end` encoding, QML `{types, value}` envelopes,
#            document schema validation, zero leaked tokens, zero `Rplots.pdf`,
#            and strict Node `vega-lite` + `vega.parse()` compilation (0 err, 0 warn)

# Helper: recursively collect all Vega-Lite plot nodes from a neo-v2 document
.collect_vl_plots <- function(nodes, analysis_name) {
  out <- list()
  for (nd in unclass(nodes)) {
    if (identical(nd$type, "plot") && identical(nd$kind, "vega_lite") && is.list(nd$spec)) {
      out[[length(out) + 1L]] <- list(
        analysis = analysis_name,
        id       = nd$id,
        title    = nd$title,
        spec     = nd$spec
      )
    } else if (identical(nd$type, "section") && is.list(nd$children)) {
      out <- c(out, .collect_vl_plots(nd$children, analysis_name))
    }
  }
  out
}

# Helper: recursively find a node by id inside a neo-v2 document
.find_node <- function(nodes, target_id) {
  for (nd in unclass(nodes)) {
    if (identical(nd$id, target_id)) return(nd)
    if (identical(nd$type, "section") && is.list(nd$children)) {
      hit <- .find_node(nd$children, target_id)
      if (!is.null(hit)) return(hit)
    }
  }
  NULL
}

# Helper: locate vega-lite@6.x node_modules in repo for strict VL6 compile tests
.find_vl_node_modules <- function() {
  roots <- c(
    "/home/sp42/jasp-desktop/web",
    file.path(getwd(), "web"),
    file.path(getwd(), "..", "..", "..", "web")
  )
  for (w in roots) {
    if (!dir.exists(w)) next
    # 1. Prefer pnpm vega-lite@6.* store directory (exact vega-lite@6.5.0 + vega@6.4.0)
    pnpm_v6 <- Sys.glob(file.path(w, "node_modules", ".pnpm", "vega-lite@6*", "node_modules", "vega-lite"))
    pnpm_v6 <- pnpm_v6[dir.exists(pnpm_v6)]
    if (length(pnpm_v6) > 0L) return(dirname(pnpm_v6[length(pnpm_v6)]))
    # 2. Check results-ui package node_modules
    rui <- file.path(w, "packages", "results-ui", "node_modules")
    if (dir.exists(file.path(rui, "vega-lite"))) return(rui)
    # 3. Fallback to any vega-lite in .pnpm (sorted descending to prefer highest version)
    pnpm_any <- sort(Sys.glob(file.path(w, "node_modules", ".pnpm", "vega-lite@*", "node_modules", "vega-lite")), decreasing = TRUE)
    pnpm_any <- pnpm_any[dir.exists(pnpm_any)]
    if (length(pnpm_any) > 0L) return(dirname(pnpm_any[1L]))
  }
  NULL
}

# Shared collector for strict Node Vega-Lite v6 compile check across all tests
.CAPTURED_PLOTS <- new.env(parent = emptyenv())
.CAPTURED_PLOTS$items <- list()

.record_doc_plots <- function(doc, analysis_name) {
  ps <- .collect_vl_plots(doc$nodes, analysis_name)
  if (length(ps) > 0L) {
    .CAPTURED_PLOTS$items <- c(.CAPTURED_PLOTS$items, ps)
  }
  invisible(ps)
}

# ══════════════════════════════════════════════════════════════════════════════
# LAYER 0 — Static manifest, QML option parity, and hygiene checks
# ══════════════════════════════════════════════════════════════════════════════

test_that("Layer 0: jasp_check passes with 0 warnings and zero forbidden dependencies", {
  warns <- jaspNg::jasp_check(jaspAcceptanceSamplingNg::MODULE, check_qml_options = TRUE)
  expect_identical(warns, character(0))

  # Check DESCRIPTION & NAMESPACE have zero forbidden dependencies
  pkg_path <- tryCatch(getNamespaceInfo("jaspAcceptanceSamplingNg", "path"), error = function(e) "")
  desc_file <- file.path(pkg_path, "DESCRIPTION")
  expect_true(file.exists(desc_file))
  desc_txt <- paste(readLines(desc_file, warn = FALSE), collapse = "\n")

  forbidden <- c("jaspBase", "jaspGraphs\\b", "ggplot2", "svglite", "gridExtra", "jaspResults", "jaspbayes-rs")
  for (pat in forbidden) {
    expect_false(grepl(pat, desc_txt, perl = TRUE), info = paste("Forbidden dep in DESCRIPTION:", pat))
  }

  # Verify no R source file calls forbidden packages or references JMP
  r_dir <- file.path(pkg_path, "R")
  if (dir.exists(r_dir)) {
    r_files <- list.files(r_dir, pattern = "\\.R$", full.names = TRUE)
    for (rf in r_files) {
      txt <- paste(readLines(rf, warn = FALSE), collapse = "\n")
      for (pat in c("jaspBase::", "jaspGraphs::", "ggplot2::", "svglite::", "gridExtra::", "\\bJMP\\b")) {
        expect_false(grepl(pat, txt, perl = TRUE), info = paste("Forbidden ref", pat, "in", basename(rf)))
      }
    }
  }

  # Exact 7 registered analyses
  expect_setequal(
    names(jaspAcceptanceSamplingNg::MODULE$analyses),
    c(
      "CreateAttributePlan", "AnalyzeAttributePlan",
      "CreateVariablePlan", "AnalyzeVariablePlan", "DecideVariableLots",
      "BayesianSampling", "BayesianSSMforAS"
    )
  )
})

# ══════════════════════════════════════════════════════════════════════════════
# LAYER 1 — Classical Attribute Plans Parity (`AcceptanceSampling` CRAN engine)
# ══════════════════════════════════════════════════════════════════════════════

test_that("Layer 1: CreateAttributePlan matches AcceptanceSampling::find.plan & OC2c", {
  for (dist in c("binomial", "hypergeometric", "poisson")) {
    as_type <- switch(dist, binomial = "binom", hypergeometric = "hypergeom", poisson = "poisson")
    ref_plan <- if (as_type == "hypergeom") {
      AcceptanceSampling::find.plan(PRP = c(0.05, 0.95), CRP = c(0.15, 0.10), type = as_type, N = 1000)
    } else {
      AcceptanceSampling::find.plan(PRP = c(0.05, 0.95), CRP = c(0.15, 0.10), type = as_type)
    }
    pd_grid <- sort(unique(c(seq(0, 0.15, by = 0.01), 0.05, 0.15)))
    ref_oc <- if (as_type == "hypergeom") {
      AcceptanceSampling::OC2c(N = 1000, n = ref_plan$n, c = ref_plan$c, r = ref_plan$r, type = as_type, pd = pd_grid)
    } else {
      AcceptanceSampling::OC2c(n = ref_plan$n, c = ref_plan$c, r = ref_plan$r, type = as_type, pd = pd_grid)
    }

    res <- jaspNg::jasp_test_run(
      CreateAttributePlan,
      options = list(
        lotSize = 1000L,
        acceptableQualityLevel = 0.05,
        rejectableQualityLevel = 0.15,
        producerRisk = 0.05,
        consumerRisk = 0.10,
        proportionNonconformingFrom = 0.0,
        proportionNonconformingTo = 0.15,
        proportionNonconformingStep = 0.01,
        distribution = dist,
        summaryTable = TRUE,
        operatingCharacteristicCurve = TRUE,
        averageOutgoingQualityCurve = TRUE,
        averageTotalInspectionCurve = TRUE
      )
    )
    jaspNg::expect_valid_document(res$document)
    jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
    .record_doc_plots(res$document, paste0("CreateAttributePlan_", dist))

    plan_tbl <- res$table("findPlanTable")
    expect_equal(plan_tbl$rows[[1L]]$value, ref_plan$n)
    expect_equal(plan_tbl$rows[[2L]]$value, ref_plan$c)

    prob_tbl <- res$table("findProbTable")
    expect_equal(prob_tbl$rows[[1L]]$pa, ref_oc@paccept[which.min(abs(pd_grid - 0.05))], tolerance = 1e-10)
    expect_equal(prob_tbl$rows[[2L]]$pa, ref_oc@paccept[which.min(abs(pd_grid - 0.15))], tolerance = 1e-10)

    sum_tbl <- res$table("summaryTable")
    expect_equal(length(sum_tbl$rows), length(pd_grid))
    expect_equal(sum_tbl$rows[[1L]]$pa, round(ref_oc@paccept[1L], 6L), tolerance = 1e-6)
  }

  # Error validation: AQL >= RQL
  err_res <- jaspNg::jasp_test_run(
    CreateAttributePlan,
    options = list(acceptableQualityLevel = 0.20, rejectableQualityLevel = 0.10)
  )
  jaspNg::expect_valid_document(err_res$document)
  expect_equal(.find_node(err_res$document$nodes, "plan_error")$level, "error")
})

test_that("Layer 1: AnalyzeAttributePlan matches AcceptanceSampling::OC2c & assess (Single + Multiple)", {
  # Single + 2-stage multiple with assessment and all curves including ASN
  stages <- list(
    list(sampleSize = 30L, acceptanceNumber = 0L, rejectionNumber = 2L),
    list(sampleSize = 30L, acceptanceNumber = 3L, rejectionNumber = 4L)
  )
  res <- jaspNg::jasp_test_run(
    AnalyzeAttributePlan,
    options = list(
      singlePlanLotSize = 1000L,
      singlePlanSampleSize = 100L,
      singlePlanAcceptanceNumber = 4L,
      singlePlanRejectionNumber = 5L,
      singlePlanDistribution = "binomial",
      singlePlanAssessment = TRUE,
      singlePlanAssessmentAcceptableQualityLevel = 0.02,
      singlePlanAssessmentRejectableQualityLevel = 0.10,
      singlePlanAssessmentProducerRisk = 0.05,
      singlePlanAssessmentConsumerRisk = 0.10,
      singlePlanSummaryTable = TRUE,
      singlePlanOperatingCharacteristicCurve = TRUE,
      singlePlanAverageOutgoingQualityCurve = TRUE,
      singlePlanAverageTotalInspectionCurve = TRUE,
      multiplePlanLotSize = 1000L,
      multiplePlanStagesCount = 2L,
      multiplePlanStages = stages,
      multiplePlanDistribution = "binomial",
      multiplePlanAssessment = TRUE,
      multiplePlanAssessmentAcceptableQualityLevel = 0.05,
      multiplePlanAssessmentRejectableQualityLevel = 0.15,
      multiplePlanAssessmentProducerRisk = 0.05,
      multiplePlanAssessmentConsumerRisk = 0.10,
      multiplePlanSummaryTable = TRUE,
      multiplePlanOperatingCharacteristicCurve = TRUE,
      multiplePlanAverageOutgoingQualityCurve = TRUE,
      multiplePlanAverageTotalInspectionCurve = TRUE,
      multiplePlanAverageSampleNumberCurve = TRUE
    )
  )
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "AnalyzeAttributePlan")

  pd_s <- sort(unique(c(seq(0, 0.15, by = 0.01), 0.02, 0.10)))
  ref_s <- AcceptanceSampling::OC2c(n = 100, c = 4, r = 5, type = "binom", pd = pd_s)
  ref_s_assess <- suppressWarnings(AcceptanceSampling::assess(ref_s, PRP = c(0.02, 0.95), CRP = c(0.10, 0.10), print = FALSE))

  s_risk <- .find_node(res$document$nodes, "single_riskTable")
  expect_false(is.null(s_risk))
  expect_equal(s_risk$rows[[1L]]$act_pa, as.numeric(ref_s_assess$PRP[3L]), tolerance = 1e-10)
  expect_equal(s_risk$rows[[2L]]$act_pa, as.numeric(ref_s_assess$CRP[3L]), tolerance = 1e-10)

  pd_m <- sort(unique(c(seq(0, 0.15, by = 0.01), 0.05, 0.15)))
  ref_m <- AcceptanceSampling::OC2c(n = c(30, 30), c = c(0, 3), r = c(2, 4), type = "binom", pd = pd_m)
  m_sum <- .find_node(res$document$nodes, "mult_summaryTable")
  expect_false(is.null(m_sum))
  expect_equal(m_sum$rows[[6L]]$pa, round(ref_m@paccept[6L], 6L), tolerance = 1e-6)

  # 3-stage plan check (verifies k >= 3 path in stage probabilities)
  stages3 <- list(
    list(sampleSize = 20L, acceptanceNumber = 0L, rejectionNumber = 3L),
    list(sampleSize = 20L, acceptanceNumber = 2L, rejectionNumber = 5L),
    list(sampleSize = 20L, acceptanceNumber = 5L, rejectionNumber = 6L)
  )
  res3 <- jaspNg::jasp_test_run(
    AnalyzeAttributePlan,
    options = list(
      multiplePlanStagesCount = 3L,
      multiplePlanStages = stages3,
      multiplePlanDistribution = "hypergeometric",
      multiplePlanLotSize = 1000L,
      multiplePlanSummaryTable = TRUE,
      multiplePlanAverageOutgoingQualityCurve = TRUE,
      multiplePlanAverageTotalInspectionCurve = TRUE,
      multiplePlanAverageSampleNumberCurve = TRUE
    )
  )
  jaspNg::expect_valid_document(res3$document)
  .record_doc_plots(res3$document, "AnalyzeAttributePlan_3stage")
  expect_false(is.null(.find_node(res3$document$nodes, "mult_asnCurve")))
})

# ══════════════════════════════════════════════════════════════════════════════
# LAYER 1 — Variable Plans & DecideVariableLots Parity
# ══════════════════════════════════════════════════════════════════════════════

test_that("Layer 1: CreateVariablePlan & AnalyzeVariablePlan match AcceptanceSampling::find.plan & OCvar", {
  for (known in c(TRUE, FALSE)) {
    sd_type <- if (known) "known" else "unknown"
    ref <- suppressWarnings(AcceptanceSampling::find.plan(PRP = c(0.05, 0.95), CRP = c(0.15, 0.10), type = "normal", s.type = sd_type))
    pd_grid <- sort(unique(c(seq(0, 0.15, by = 0.01), 0.05, 0.15)))
    ref_oc <- suppressWarnings(AcceptanceSampling::OCvar(n = ref$n, k = ref$k, type = "normal", s.type = sd_type, pd = pd_grid))
    ref_assess <- suppressWarnings(AcceptanceSampling::assess(ref_oc, PRP = c(0.05, 0.95), CRP = c(0.15, 0.10), print = FALSE))

    res <- jaspNg::jasp_test_run(
      CreateVariablePlan,
      options = list(
        lotSize = 1000L,
        acceptableQualityLevel = 0.05,
        rejectableQualityLevel = 0.15,
        producerRisk = 0.05,
        consumerRisk = 0.10,
        historicalSdKnown = known,
        summaryTable = TRUE,
        operatingCharacteristicCurve = TRUE,
        averageOutgoingQualityCurve = TRUE,
        averageTotalInspectionCurve = TRUE
      )
    )
    jaspNg::expect_valid_document(res$document)
    .record_doc_plots(res$document, paste0("CreateVariablePlan_", sd_type))
    pt <- res$table("plan_table")
    expect_equal(pt$rows[[1L]]$value, ref$n)
    expect_equal(pt$rows[[2L]]$value, ref$k, tolerance = 1e-10)
    st <- res$table("summaryTable")
    expect_equal(st$rows[[6L]]$pa, round(ref_oc@paccept[6L], 6L), tolerance = 1e-6)

    # AnalyzeVariablePlan parity
    ares <- jaspNg::jasp_test_run(
      AnalyzeVariablePlan,
      options = list(
        lotSize = 1000L,
        sampleSize = as.integer(ref$n),
        kValue = ref$k,
        historicalSdKnown = known,
        planAssessment = TRUE,
        planAssessmentAcceptableQualityLevel = 0.05,
        planAssessmentRejectableQualityLevel = 0.15,
        planAssessmentProducerRisk = 0.05,
        planAssessmentConsumerRisk = 0.10,
        summaryTable = TRUE,
        operatingCharacteristicCurve = TRUE,
        averageOutgoingQualityCurve = TRUE,
        averageTotalInspectionCurve = TRUE
      )
    )
    jaspNg::expect_valid_document(ares$document)
    .record_doc_plots(ares$document, paste0("AnalyzeVariablePlan_", sd_type))
    rt <- ares$table("riskTable")
    expect_equal(rt$rows[[1L]]$act_pa, as.numeric(ref_assess$PRP[3L]), tolerance = 1e-10)
    expect_equal(rt$rows[[2L]]$act_pa, as.numeric(ref_assess$CRP[3L]), tolerance = 1e-10)
    expect_match(rt$title, if (isTRUE(ref_assess$OK)) "CAN meet" else "CAN NOT meet")
  }
})

test_that("Layer 1 & 3: DecideVariableLots handles empty dataset + D11 encoded dataset + LSL/USL branches", {
  # 1. Empty dataset (0-input) with LSL only -> Accept
  r1 <- jaspNg::jasp_test_run(
    DecideVariableLots,
    data = list(),
    options = list(
      sampleStatistics = TRUE,
      sampleSize = 24L,
      sampleMean = 1.5,
      sampleSd = 1.0,
      kValue = 1.309,
      lowerSpecificationLimit = TRUE,
      lowerSpecificationLimitValue = 0.1,
      upperSpecificationLimit = FALSE,
      historicalSdKnown = FALSE
    )
  )
  jaspNg::expect_valid_document(r1$document)
  expect_match(.find_node(r1$document$nodes, "decision_output")$content, "Accept")

  # 2. Empty dataset with both LSL and USL, unknown SD -> exact Classic test cases (Reject at LSL=17, Accept at LSL=16)
  r_rej <- jaspNg::jasp_test_run(
    DecideVariableLots,
    data = list(),
    options = list(
      sampleStatistics = TRUE, sampleSize = 785L, sampleMean = 35.2, sampleSd = 8.92,
      kValue = 2.0, lowerSpecificationLimit = TRUE, lowerSpecificationLimitValue = 17,
      upperSpecificationLimit = TRUE, upperSpecificationLimitValue = 60,
      historicalSdKnown = FALSE
    )
  )
  expect_match(.find_node(r_rej$document$nodes, "decision_output")$content, "Reject")

  r_acc <- jaspNg::jasp_test_run(
    DecideVariableLots,
    data = list(),
    options = list(
      sampleStatistics = TRUE, sampleSize = 785L, sampleMean = 35.2, sampleSd = 8.92,
      kValue = 2.0, lowerSpecificationLimit = TRUE, lowerSpecificationLimitValue = 16,
      upperSpecificationLimit = TRUE, upperSpecificationLimitValue = 60,
      historicalSdKnown = FALSE
    )
  )
  expect_match(.find_node(r_acc$document$nodes, "decision_output")$content, "Accept")

  # 3. Empty dataset with both LSL & USL, known SD -> Reject at USL=55, Accept at USL=56
  r_k_rej <- jaspNg::jasp_test_run(
    DecideVariableLots,
    data = list(),
    options = list(
      sampleStatistics = TRUE, sampleSize = 785L, sampleMean = 35.2, sampleSd = 8.92,
      kValue = 2.0, lowerSpecificationLimit = TRUE, lowerSpecificationLimitValue = 10,
      upperSpecificationLimit = TRUE, upperSpecificationLimitValue = 55,
      historicalSdKnown = TRUE, historicalSd = 10.12,
      acceptableQualityLevel = 0.05, rejectableQualityLevel = 0.15
    )
  )
  expect_match(.find_node(r_k_rej$document$nodes, "decision_output")$content, "Reject")

  r_k_acc <- jaspNg::jasp_test_run(
    DecideVariableLots,
    data = list(),
    options = list(
      sampleStatistics = TRUE, sampleSize = 785L, sampleMean = 35.2, sampleSd = 8.92,
      kValue = 2.0, lowerSpecificationLimit = TRUE, lowerSpecificationLimitValue = 10,
      upperSpecificationLimit = TRUE, upperSpecificationLimitValue = 56,
      historicalSdKnown = TRUE, historicalSd = 10.12,
      acceptableQualityLevel = 0.05, rejectableQualityLevel = 0.15
    )
  )
  expect_match(.find_node(r_k_acc$document$nodes, "decision_output")$content, "Accept")

  # 4. D11-encoded open dataset with spaces/punctuation/Unicode + QML {types, value} envelope
  df_lot <- data.frame(
    `Diameter (mm) °` = c(10.2, 10.5, 9.9, 10.1, 10.4, 10.0, 10.3, 10.2, 10.6, 10.1),
    check.names = FALSE
  )
  r_enc <- jaspNg::jasp_test_run(
    DecideVariableLots,
    data = list(main = df_lot),
    encoded = TRUE,
    options = list(
      measurement = list(types = list("scale"), value = "Diameter (mm) °"),
      sampleStatistics = FALSE,
      kValue = 1.309,
      lowerSpecificationLimit = TRUE,
      lowerSpecificationLimitValue = 9.0,
      upperSpecificationLimit = TRUE,
      upperSpecificationLimitValue = 11.5,
      historicalSdKnown = FALSE
    )
  )
  jaspNg::expect_valid_document(r_enc$document)
  jaspNg::expect_no_leaked_tokens(r_enc$document, check_ids = TRUE)
  dt <- r_enc$table("decision_table")
  expect_match(dt$title, "Diameter \\(mm\\) °")
  expect_equal(dt$rows[[1L]]$value, 10L)
  expect_equal(dt$rows[[2L]]$value, mean(df_lot[[1L]]), tolerance = 1e-10)
  expect_equal(dt$rows[[3L]]$value, stats::sd(df_lot[[1L]]), tolerance = 1e-10)
  expect_match(.find_node(r_enc$document$nodes, "decision_output")$content, "Accept")
})

# ══════════════════════════════════════════════════════════════════════════════
# LAYER 1 — BayesianSampling Parity (Classic Golden Values + Exact Log-Beta)
# ══════════════════════════════════════════════════════════════════════════════

test_that("Layer 1: BayesianSampling matches Classic golden values, 3-region prior, and CRAN Bayesian engines", {
  # Verify required Bayesian CRAN engines load cleanly
  expect_true(requireNamespace("BayesFactor", quietly = TRUE))
  expect_true(requireNamespace("abtest", quietly = TRUE))
  expect_true(requireNamespace("conting", quietly = TRUE))

  # 1. Default impartial unimodal planning + inference + all plots
  res <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningAcceptableQualityLevel = 0.05,
      planningRejectableQualityLevel = 0.15,
      planningPriorDistribution = "impartial",
      planningPriorImpartialShape = "unimodal",
      planningMaximumSampleSize = 40L,
      planningMinimumBayesFactor = 30.0,
      planningPlanTable = TRUE,
      planningPriorPlot = TRUE,
      planningThreeHypothesisBayesFactorTable = TRUE,
      inferencePosterior = TRUE,
      inferenceSampleSize = 30L,
      inferenceObservedDefectives = 0L,
      inferenceLotSize = 100L,
      inferenceDecisionTable = TRUE,
      inferencePosteriorPlot = TRUE,
      inferencePosteriorPredictivePlot = TRUE
    )
  )
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "BayesianSampling_impartial")

  # Classic golden planning rows (from Classic test-BayesianSampling.R)
  pt <- .find_node(res$document$nodes, "planTable")
  expect_gte(length(pt$rows), 3L)
  expect_equal(pt$rows[[1L]]$c, 0L)
  expect_equal(pt$rows[[1L]]$n, 19L)
  expect_equal(round(pt$rows[[1L]]$prior_p, 4L), 0.5)
  expect_equal(round(pt$rows[[1L]]$post_p, 4L), 0.9708)
  expect_equal(round(pt$rows[[1L]]$bf_odds, 4L), 33.2465)

  expect_equal(pt$rows[[2L]]$c, 1L)
  expect_equal(pt$rows[[2L]]$n, 30L)
  expect_equal(round(pt$rows[[2L]]$post_p, 4L), 0.9690)
  expect_equal(round(pt$rows[[2L]]$bf_odds, 4L), 31.2231)

  expect_equal(pt$rows[[3L]]$c, 2L)
  expect_equal(pt$rows[[3L]]$n, 40L)
  expect_equal(round(pt$rows[[3L]]$post_p, 4L), 0.9678)
  expect_equal(round(pt$rows[[3L]]$bf_odds, 4L), 30.0741)

  # Classic golden inference table (n = 30, d = 0, N = 100)
  it <- .find_node(res$document$nodes, "inferenceDecisionTable")
  expect_equal(length(it$rows), 9L)
  expect_equal(it$rows[[3L]]$value, "1")
  expect_equal(as.numeric(it$rows[[6L]]$value), 188.832, tolerance = 1e-3)
  expect_equal(as.numeric(it$rows[[7L]]$value), 0.889, tolerance = 1e-3)
  expect_equal(as.numeric(it$rows[[8L]]$value), 0.110, tolerance = 1e-3)
  expect_equal(as.numeric(it$rows[[9L]]$value), 0.001, tolerance = 1e-3)

  # 2. Three-region impartial prior partition check
  res3 <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningPriorDistribution = "impartialThreeRegion",
      planningAcceptableQualityLevel = 0.05,
      planningRejectableQualityLevel = 0.15,
      planningThreeHypothesisBayesFactorTable = TRUE,
      planningPriorPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(res3$document)
  .record_doc_plots(res3$document, "BayesianSampling_3region")
  t3 <- .find_node(res3$document$nodes, "threeBFTable")
  expect_gte(length(t3$rows), 1L)
  r0 <- t3$rows[[1L]]
  expect_equal(r0$prior_good, 1/3, tolerance = 1e-8)
  expect_equal(r0$prior_middle, 1/3, tolerance = 1e-8)
  expect_equal(r0$prior_bad, 1/3, tolerance = 1e-8)
  expect_equal(r0$post_good + r0$post_middle + r0$post_bad, 1.0, tolerance = 1e-10)

  # 3. U-shaped impartial prior + Uniform prior + Custom extreme prior
  res_u <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningAcceptableQualityLevel = 0.2,
      planningRejectableQualityLevel = 0.6,
      planningPriorDistribution = "impartial",
      planningPriorImpartialShape = "uShaped",
      planningPlanTable = TRUE,
      planningPriorPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(res_u$document)
  .record_doc_plots(res_u$document, "BayesianSampling_ushaped")
  expect_false(is.null(.find_node(res_u$document$nodes, "planTable")))

  # 4. Uniform Beta(1,1) cross-check against exact analytic Beta CDF / BayesFactor sanity
  res_unif <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningAcceptableQualityLevel = 0.05,
      planningRejectableQualityLevel = 0.15,
      planningPriorDistribution = "uniform",
      inferencePosterior = TRUE,
      inferenceSampleSize = 20L,
      inferenceObservedDefectives = 1L,
      inferenceLotSize = 100L,
      inferenceDecisionTable = TRUE
    )
  )
  jaspNg::expect_valid_document(res_unif$document)
  prior_odds <- stats::pbeta(0.15, 1, 1) / stats::pbeta(0.15, 1, 1, lower.tail = FALSE)
  post_odds  <- stats::pbeta(0.15, 2, 20) / stats::pbeta(0.15, 2, 20, lower.tail = FALSE)
  expected_bf <- post_odds / prior_odds
  it_u <- .find_node(res_unif$document$nodes, "inferenceDecisionTable")
  expect_equal(as.numeric(it_u$rows[[6L]]$value), expected_bf, tolerance = 1e-2)

  # 5. Error paths: d > n, collinear covariates / extreme custom prior
  res_ext <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningAcceptableQualityLevel = 0.05,
      planningRejectableQualityLevel = 0.10,
      planningPriorDistribution = "custom",
      planningPriorAlpha = 100000,
      planningPriorBeta = 100000,
      planningMaximumSampleSize = 5L,
      planningMinimumBayesFactor = 30.0,
      planningPlanTable = TRUE
    )
  )
  jaspNg::expect_valid_document(res_ext$document)

  res_err <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      inferencePosterior = TRUE,
      inferenceSampleSize = 10L,
      inferenceObservedDefectives = 15L,
      inferenceLotSize = 100L,
      inferenceDecisionTable = TRUE
    )
  )
  jaspNg::expect_valid_document(res_err$document)
  expect_equal(.find_node(res_err$document$nodes, "inputError")$level, "error")
})

test_that("Regression: BayesianSampling PPD bars anchor at y = 0 and AQL/RQL labels never clip at frame edges", {
  extract_label_marks <- function(spec) {
    out <- list()
    for (ly in unclass(spec$layer)) {
      if (identical(ly$mark$type, "text")) {
        vals <- ly$data$values
        if (is.data.frame(vals)) {
          for (i in seq_len(nrow(vals))) {
            out[[as.character(vals$label[i])]] <- list(mark = ly$mark, row = as.list(vals[i, , drop = FALSE]))
          }
        } else {
          for (row in vals) {
            out[[as.character(row$label)]] <- list(mark = ly$mark, row = row)
          }
        }
      }
    }
    out
  }

  # 1. Exact `bayes_samp_custom_beta_full` scenario (AQL=0.03 near left edge, RQL=0.12)
  res <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningAcceptableQualityLevel = 0.03,
      planningRejectableQualityLevel = 0.12,
      planningPriorDistribution = "custom",
      planningPriorAlpha = 2.0,
      planningPriorBeta = 18.0,
      planningMaximumSampleSize = 45L,
      planningMinimumBayesFactor = 10.0,
      planningPriorPlot = TRUE,
      inferencePosterior = TRUE,
      inferenceSampleSize = 40L,
      inferenceObservedDefectives = 1L,
      inferenceLotSize = 250L,
      inferencePosteriorPlot = TRUE,
      inferencePosteriorPredictivePlot = TRUE
    )
  )
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "BayesianSampling_custom_beta")

  # PPD bars explicitly anchor y2 at datum 0 with zero = TRUE
  ppd_spec <- .find_node(res$document$nodes, "ppdPlot")$spec
  bar_ly <- Filter(function(ly) identical(ly$mark$type, "bar"), unclass(ppd_spec$layer))[[1L]]
  expect_identical(bar_ly$encoding$y2$datum, 0)
  expect_true(isTRUE(bar_ly$encoding$y$scale$zero))
  expect_equal(as.numeric(bar_ly$encoding$y$scale$domain[[1L]]), 0.0)

  # AQL aligned to right of its vertical line (align="left", dx > 0) across all 3 plots
  for (pid in c("distPlotPrior", "distPlotPosterior", "ppdPlot")) {
    sp <- .find_node(res$document$nodes, pid)$spec
    lbls <- extract_label_marks(sp)
    expect_true(all(c("AQL", "RQL") %in% names(lbls)), info = pid)
    expect_identical(lbls[["AQL"]]$mark$align, "left")
    expect_gt(as.numeric(lbls[["AQL"]]$mark$dx), 0)
    expect_identical(lbls[["RQL"]]$mark$align, "left")
    expect_gt(as.numeric(lbls[["RQL"]]$mark$dx), 0)
  }

  # 2. Right-edge RQL (0.96) flips to align="right", dx < 0; AQL (0.80) stays align="right"
  res_hi <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningAcceptableQualityLevel = 0.80,
      planningRejectableQualityLevel = 0.96,
      planningPriorDistribution = "uniform",
      planningPriorPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(res_hi$document)
  .record_doc_plots(res_hi$document, "BayesianSampling_right_edge")
  hi_lbls <- extract_label_marks(.find_node(res_hi$document$nodes, "distPlotPrior")$spec)
  expect_identical(hi_lbls[["AQL"]]$mark$align, "right")
  expect_lt(as.numeric(hi_lbls[["AQL"]]$mark$dx), 0)
  expect_identical(hi_lbls[["RQL"]]$mark$align, "right")
  expect_lt(as.numeric(hi_lbls[["RQL"]]$mark$dx), 0)

  # 3. Tight gap (AQL=0.05, RQL=0.10) vertically staggers RQL below AQL
  res_tight <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningAcceptableQualityLevel = 0.05,
      planningRejectableQualityLevel = 0.10,
      planningPriorDistribution = "uniform",
      planningPriorPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(res_tight$document)
  .record_doc_plots(res_tight$document, "BayesianSampling_tight_gap")
  tight_lbls <- extract_label_marks(.find_node(res_tight$document$nodes, "distPlotPrior")$spec)
  expect_identical(tight_lbls[["AQL"]]$mark$align, "left")
  expect_lt(as.numeric(tight_lbls[["RQL"]]$row$y), as.numeric(tight_lbls[["AQL"]]$row$y))
})

# ══════════════════════════════════════════════════════════════════════════════
# LAYER 1 & 3 — BayesianSSMforAS Real Precompiled Stan Fit + D11 Hygiene
# ══════════════════════════════════════════════════════════════════════════════

test_that("Layer 1 & 3: BayesianSSMforAS runs real compiled Stan models (simple + complex), empty ds, D11, & zero externalptrs", {
  # 1. Empty dataset (0-input) returns empty summary table cleanly
  r_empty <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(),
    options = list()
  )
  jaspNg::expect_valid_document(r_empty$document)
  expect_equal(length(r_empty$table("summaryTable")$rows), 0L)

  # 2. Unsorted simple model (tiny MCMC: chains = 2, iter = 200, warmup = 100)
  df_unsorted <- data.frame(
    `Defect Count (#)` = c(3L, 1L, 2L, 1L),
    `Sample Size [n]`  = c(20L, 20L, 20L, 20L),
    `Lot Size (N)`     = c(100L, 100L, 100L, 100L),
    `Lot Nr. °`        = c(30, 10, 20, 40),
    check.names = FALSE
  )
  tiny_mcmc_opts <- list(
    defectCount = list(types = list("scale"), value = "Defect Count (#)"),
    sampleSize  = list(types = list("scale"), value = "Sample Size [n]"),
    lotSize     = list(types = list("scale"), value = "Lot Size (N)"),
    lotNumber   = list(types = list("scale"), value = "Lot Nr. °"),
    plotStateTimeSeries = TRUE,
    plotPosteriorPredictive = TRUE,
    plotLatestDefectRate = TRUE,
    mcmcDiagnosticReport = TRUE,
    mcmcDiagnosticOverviewTable = TRUE,
    mcmcDiagnosticOverviewTheta = TRUE,
    mcmcDiagnosticOverviewSigma = TRUE,
    mcmcDiagnosticOverviewPrediction = TRUE,
    advancedMcmcBurnin = 100L,
    advancedMcmcSamples = 100L,
    advancedMcmcChains = 2L,
    advancedMcmcThinning = 1L,
    advancedMcmcSeed = 123L,
    advancedMcmcAdaptDelta = 0.9,
    advancedMcmcMaxTreeDepth = 8L
  )

  r_simple <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_unsorted),
    encoded = TRUE,
    options = tiny_mcmc_opts
  )
  jaspNg::expect_valid_document(r_simple$document)
  jaspNg::expect_no_leaked_tokens(r_simple$document, check_ids = TRUE)
  .record_doc_plots(r_simple$document, "BayesianSSMforAS_simple")

  st <- r_simple$table("summaryTable")
  expect_equal(length(st$rows), 1L)
  expect_equal(st$rows[[1L]]$t, "40")
  expect_equal(st$rows[[1L]]$y, 1L)
  expect_true(st$rows[[1L]]$decision %in% c("Consider to Accept", "Consider to Reject", "Consider to Continue"))
  expect_true(st$rows[[1L]]$massAQL >= 0 && st$rows[[1L]]$massAQL <= 1)
  expect_true(st$rows[[1L]]$massRQL >= 0 && st$rows[[1L]]$massRQL <= 1)

  mt <- r_simple$table("mcmcSummary")
  pars <- vapply(mt$rows, function(x) x$parameter, character(1L))
  expect_true(all(c("theta[1]", "theta[4]", "sigma_eta", "y_pred") %in% pars))

  # Verify zero external pointers in step_ssm_fit return object
  step_out <- jaspAcceptanceSamplingNg:::step_ssm_fit(
    y_int = c(1L, 2L, 3L, 1L), n_int = rep(20L, 4L), s_int = rep(100L, 4L),
    X_mat = matrix(numeric(0), nrow = 4L, ncol = 0L),
    prior_a = 1, prior_b = 1, prior_sigma_sd = 1, prior_beta_scale = 0.707,
    burnin = 100L, samples = 100L, chains = 2L, thinning = 1L,
    seed = 123L, adapt_delta = 0.9, max_treedepth = 8L
  )
  expect_false(jaspNg::jasp_has_externalptr(step_out))

  # Determinism check across identical seed
  r_simple2 <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_unsorted),
    encoded = TRUE,
    options = tiny_mcmc_opts
  )
  expect_equal(r_simple$table("summaryTable")$rows[[1L]]$pred, r_simple2$table("summaryTable")$rows[[1L]]$pred)
  expect_equal(r_simple$table("summaryTable")$rows[[1L]]$massAQL, r_simple2$table("summaryTable")$rows[[1L]]$massAQL)

  # 3. Single lot (T = 1) exercises single-lot trajectory linerange+point plot
  df_one <- data.frame(y = 2L, n = 20L, s = 100L, t = 1L)
  r_one <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_one),
    options = list(
      defectCount = "y", sampleSize = "n", lotSize = "s", lotNumber = "t",
      plotStateTimeSeries = TRUE, plotPosteriorPredictive = TRUE,
      advancedMcmcBurnin = 100L, advancedMcmcSamples = 100L,
      advancedMcmcChains = 2L, advancedMcmcSeed = 7L,
      advancedMcmcAdaptDelta = 0.9, advancedMcmcMaxTreeDepth = 8L
    )
  )
  jaspNg::expect_valid_document(r_one$document)
  .record_doc_plots(r_one$document, "BayesianSSMforAS_single_lot")
  expect_equal(r_one$table("summaryTable")$rows[[1L]]$t, "1")

  # 4. Complex model with 2 D11-encoded covariates + numeric-labeled Ordinal lotNumber
  df_cov <- data.frame(
    `Defects (#)`   = c(1L, 0L, 3L, 2L, 4L, 1L),
    `Tested [n]`    = rep(20L, 6L),
    `Lot (N)`       = rep(100L, 6L),
    `Lot Order`     = ordered(c("10", "20", "30", "40", "50", "60"), levels = c("10", "20", "30", "40", "50", "60")),
    `Temp (°C)`     = c(20.1, 19.5, 22.3, 21.0, 23.4, 20.0),
    `Humidity %`    = c(45, 50, 48, 55, 60, 47),
    check.names = FALSE
  )
  r_complex <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_cov),
    encoded = TRUE,
    options = list(
      defectCount = list(types = list("scale"), value = "Defects (#)"),
      sampleSize  = list(types = list("scale"), value = "Tested [n]"),
      lotSize     = list(types = list("scale"), value = "Lot (N)"),
      lotNumber   = list(types = list("ordinal"), value = "Lot Order"),
      covariates  = list(types = list("scale", "scale"), value = list("Temp (°C)", "Humidity %")),
      plotStateTimeSeries = TRUE,
      plotPosteriorPredictive = TRUE,
      plotLatestDefectRate = TRUE,
      plotPredictorCoefficient = TRUE,
      mcmcDiagnosticOverviewTable = TRUE,
      mcmcDiagnosticOverviewBeta = TRUE,
      advancedMcmcBurnin = 100L,
      advancedMcmcSamples = 100L,
      advancedMcmcChains = 2L,
      advancedMcmcSeed = 42L,
      advancedMcmcAdaptDelta = 0.9,
      advancedMcmcMaxTreeDepth = 8L
    )
  )
  jaspNg::expect_valid_document(r_complex$document)
  jaspNg::expect_no_leaked_tokens(r_complex$document, check_ids = TRUE)
  .record_doc_plots(r_complex$document, "BayesianSSMforAS_complex_2cov")

  ps <- r_complex$table("predictorSummary")
  expect_equal(length(ps$rows), 2L)
  expect_equal(ps$rows[[1L]]$predictor, "Temp (°C)")
  expect_equal(ps$rows[[2L]]$predictor, "Humidity %")
  ms <- r_complex$table("mcmcSummary")
  expect_equal(ms$rows[[1L]]$parameter, "beta_predictor[1] (Temp (°C))")
  expect_equal(ms$rows[[2L]]$parameter, "beta_predictor[2] (Humidity %)")

  # 5. Complex model with 1 covariate (exercises single-panel betaPlot) + mcmcDiagnosticReport = FALSE warnings
  r_complex1 <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_cov),
    encoded = TRUE,
    options = list(
      defectCount = "Defects (#)",
      sampleSize  = "Tested [n]",
      lotSize     = "Lot (N)",
      lotNumber   = "Lot Order",
      covariates  = list("Temp (°C)"),
      plotStateTimeSeries = FALSE,
      plotPosteriorPredictive = FALSE,
      plotPredictorCoefficient = TRUE,
      mcmcDiagnosticReport = FALSE,
      advancedMcmcBurnin = 100L,
      advancedMcmcSamples = 100L,
      advancedMcmcChains = 2L,
      advancedMcmcSeed = 42L,
      advancedMcmcAdaptDelta = 0.9,
      advancedMcmcMaxTreeDepth = 8L
    )
  )
  jaspNg::expect_valid_document(r_complex1$document)
  jaspNg::expect_no_leaked_tokens(r_complex1$document, check_ids = TRUE)
  .record_doc_plots(r_complex1$document, "BayesianSSMforAS_complex_1cov")
  expect_false(is.null(.find_node(r_complex1$document$nodes, "betaPlot")))

  # 6. Validation error paths fail gracefully before Stan (y > n, constant, collinear covariates)
  df_bad <- data.frame(y = c(25L, 1L), n = c(20L, 20L), s = c(100L, 100L), t = 1:2)
  r_bad <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_bad),
    options = list(defectCount = "y", sampleSize = "n", lotSize = "s", lotNumber = "t")
  )
  jaspNg::expect_valid_document(r_bad$document)
  expect_match(.find_node(r_bad$document$nodes, "analysisError")$content, "cannot exceed")

  df_const <- data.frame(y = c(1L, 2L, 1L), n = rep(20L, 3L), s = rep(100L, 3L), t = 1:3, x = c(5, 5, 5))
  r_const <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_const),
    options = list(defectCount = "y", sampleSize = "n", lotSize = "s", lotNumber = "t", covariates = "x")
  )
  expect_match(.find_node(r_const$document$nodes, "analysisError")$content, "must vary")

  df_col <- data.frame(
    y = c(1L, 2L, 1L, 3L), n = rep(20L, 4L), s = rep(100L, 4L), t = 1:4,
    x1 = c(1, 2, 3, 4), x2 = c(2, 4, 6, 8)
  )
  r_col <- jaspNg::jasp_test_run(
    BayesianSSMforAS,
    data = list(main = df_col),
    options = list(defectCount = "y", sampleSize = "n", lotSize = "s", lotNumber = "t", covariates = c("x1", "x2"))
  )
  expect_match(.find_node(r_col$document$nodes, "analysisError")$content, "linearly dependent")
})

# ══════════════════════════════════════════════════════════════════════════════
# LAYER 2 — Local-Disk BLAKE3 CAS Warm Hits on Display / Threshold Toggles
# ══════════════════════════════════════════════════════════════════════════════

test_that("Layer 2: CAS hits on display/plot/threshold toggles for Classical, BayesianSampling, and BayesianSSMforAS", {
  cas_dir <- tempfile("jasp-as-cas-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 1. CreateAttributePlan CAS warm hit when toggling plots/summary table
  r1 <- jaspNg::jasp_test_run(
    CreateAttributePlan,
    options = list(summaryTable = FALSE, operatingCharacteristicCurve = FALSE),
    cache = cas, cas_threshold_ms = 0
  )
  r2 <- jaspNg::jasp_test_run(
    CreateAttributePlan,
    options = list(summaryTable = TRUE, operatingCharacteristicCurve = TRUE, averageOutgoingQualityCurve = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(r2$stats$hits, 1L)

  # 2. BayesianSampling CAS warm hit when toggling plots/tables
  b1 <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningPlanTable = TRUE,
      planningPriorPlot = FALSE,
      inferencePosterior = TRUE,
      inferenceDecisionTable = TRUE,
      inferencePosteriorPlot = FALSE
    ),
    cache = cas, cas_threshold_ms = 0
  )
  b2 <- jaspNg::jasp_test_run(
    BayesianSampling,
    options = list(
      planningPlanTable = TRUE,
      planningPriorPlot = TRUE,
      inferencePosterior = TRUE,
      inferenceDecisionTable = TRUE,
      inferencePosteriorPlot = TRUE,
      inferencePosteriorPredictivePlot = TRUE
    ),
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(b2$stats$hits, 3L)

  # 3. BayesianSSMforAS CAS warm hit when toggling thresholds/plots/diagnostics (Stan does NOT re-run!)
  df_ssm <- data.frame(y = c(1L, 0L, 2L, 1L), n = rep(20L, 4L), s = rep(100L, 4L), t = 1:4)
  s_opts <- list(
    defectCount = "y", sampleSize = "n", lotSize = "s", lotNumber = "t",
    settingsAcceptableQualityLevel = 0.05,
    settingsRejectableQualityLevel = 0.10,
    plotStateTimeSeries = FALSE,
    plotPosteriorPredictive = FALSE,
    plotLatestDefectRate = FALSE,
    mcmcDiagnosticReport = FALSE,
    advancedMcmcBurnin = 100L,
    advancedMcmcSamples = 100L,
    advancedMcmcChains = 2L,
    advancedMcmcSeed = 99L,
    advancedMcmcAdaptDelta = 0.9,
    advancedMcmcMaxTreeDepth = 8L
  )
  s1 <- jaspNg::jasp_test_run(BayesianSSMforAS, data = list(main = df_ssm), options = s_opts,
                              cache = cas, cas_threshold_ms = 0)
  s_opts2 <- s_opts
  s_opts2$settingsAcceptableQualityLevel <- 0.03
  s_opts2$settingsRejectableQualityLevel <- 0.12
  s_opts2$plotStateTimeSeries <- TRUE
  s_opts2$plotPosteriorPredictive <- TRUE
  s_opts2$plotLatestDefectRate <- TRUE
  s_opts2$mcmcDiagnosticReport <- TRUE
  s2 <- jaspNg::jasp_test_run(BayesianSSMforAS, data = list(main = df_ssm), options = s_opts2,
                              cache = cas, cas_threshold_ms = 0)
  expect_gte(s2$stats$hits, 1L)
})

# ══════════════════════════════════════════════════════════════════════════════
# LAYER 3 — Strict Node Vega-Lite v6 + vega.parse() Compilation Gate & Hygiene
# ══════════════════════════════════════════════════════════════════════════════

test_that("Layer 3: ALL emitted VL6 plots compile cleanly via Node vega-lite + vega.parse() with 0 errs, 0 warns, and legends", {
  plots <- .CAPTURED_PLOTS$items
  expect_gte(length(plots), 15L)

  # Ensure zero jasp_zoom leaks in any emitted spec
  for (it in plots) {
    js_str <- jsonlite::toJSON(it$spec, auto_unbox = TRUE, null = "null")
    expect_false(grepl("jasp_zoom", js_str, fixed = TRUE), info = paste("jasp_zoom leaked in", it$analysis, it$id))
  }

  # Ensure zero Rplots.pdf leaked in working directory
  expect_false(file.exists("Rplots.pdf"))

  node_mods <- .find_vl_node_modules()
  skip_if(is.null(node_mods), "Node vega-lite not found in web/node_modules")

  tmp_specs <- tempfile("as_ng_vl_specs_", fileext = ".jsonl")
  on.exit(unlink(tmp_specs, force = TRUE), add = TRUE)
  lines <- vapply(plots, function(p) jsonlite::toJSON(p, auto_unbox = TRUE, null = "null"), character(1L))
  writeLines(lines, tmp_specs)

  js_code <- '
import fs from "node:fs";
import path from "node:path";
import { pathToFileURL } from "node:url";

const nodeMods = process.argv[2];
const specsFile = process.argv[3];
const vlPkg = JSON.parse(fs.readFileSync(path.join(nodeMods, "vega-lite", "package.json"), "utf8"));
const vlEntry = vlPkg.exports?.["."]?.default || vlPkg.module || vlPkg.main || "build/index.js";
const vegaPkg = JSON.parse(fs.readFileSync(path.join(nodeMods, "vega", "package.json"), "utf8"));
const vegaEntry = vegaPkg.exports?.["."]?.default || vegaPkg.module || vegaPkg.main || "build/vega.module.js";

const vl = await import(pathToFileURL(path.join(nodeMods, "vega-lite", vlEntry)).href);
const vega = await import(pathToFileURL(path.join(nodeMods, "vega", vegaEntry)).href);

const raw = fs.readFileSync(specsFile, "utf8").trim();
const items = raw.split(/\\r?\\n/).map(l => JSON.parse(l));
let errs = 0, warns = 0, checked = 0;
const seen = new Set();
const legendIds = new Set(["distPlotPosterior", "ppdPlot"]);
for (const it of items) {
  const sig = JSON.stringify(it.spec);
  if (seen.has(sig)) continue;
  seen.add(sig);
  checked++;
  const logger = {
    level: () => 4,
    warn: (...a) => { warns++; console.error("VL WARN", it.analysis, it.id, ...a); },
    error: (...a) => { errs++; console.error("VL ERR ", it.analysis, it.id, ...a); },
    info: () => {}, debug: () => {}
  };
  try {
    const compiled = vl.compile(it.spec, { logger });
    vega.parse(compiled.spec);
    if (legendIds.has(it.id)) {
      const legs = compiled.spec.legends || [];
      if (legs.length < 1) {
        errs++;
        console.error("MISSING LEGEND", it.analysis, it.id);
      }
    }
    if (it.id === "ppdPlot") {
      const barMark = (compiled.spec.marks || []).find(m => Array.isArray(m.style) && m.style.includes("bar"));
      const upd = barMark?.encode?.update || {};
      if (!upd.y || !upd.y2 || upd.yc) {
        errs++;
        console.error("UNANCHORED PPD BAR", it.analysis, JSON.stringify(upd));
      }
    }
  } catch (e) {
    errs++;
    console.error("COMPILE/PARSE EXCEPTION", it.analysis, it.id, e.message);
  }
}
console.log(JSON.stringify({ vlVersion: vlPkg.version, vegaVersion: vegaPkg.version, checked, total: items.length, errs, warns }));
if (errs > 0 || warns > 0) process.exit(1);
'
  tmp_js <- tempfile("as_ng_vl_check_", fileext = ".mjs")
  on.exit(unlink(tmp_js, force = TRUE), add = TRUE)
  writeLines(js_code, tmp_js)

  out <- system2("node", args = c(shQuote(tmp_js), shQuote(node_mods), shQuote(tmp_specs)), stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status") %||% 0L
  expect_equal(status, 0L, info = paste(out, collapse = "\n"))
  summary_line <- out[length(out)]
  parsed <- jsonlite::fromJSON(summary_line)
  expect_true(startsWith(as.character(parsed$vlVersion), "6."), info = paste("Expected vega-lite 6.x, got", parsed$vlVersion))
  expect_equal(parsed$errs, 0L)
  expect_equal(parsed$warns, 0L)
  expect_gte(parsed$checked, 15L)
})
