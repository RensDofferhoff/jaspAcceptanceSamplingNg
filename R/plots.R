# Theme-free Vega-Lite v6 plot builders for `jaspAcceptanceSamplingNg`
# Built strictly with `jaspGraphsNg::vl_*` DSL (zero ggplot2, zero hardcoded themes,
# zero `jasp_zoom`, `clip = TRUE` on all data layers, lazy `data.frame` values).

.as_safe_domain <- function(vals, min_span = 1e-6, pad_zero = FALSE) {
  v <- as.numeric(vals)
  v <- v[is.finite(v)]
  if (length(v) == 0L) return(c(0.0, 1.0))
  lo <- min(v)
  hi <- max(v)
  if (isTRUE(pad_zero)) lo <- min(0.0, lo)
  if ((hi - lo) < min_span) {
    if (isTRUE(pad_zero) && lo == 0.0 && hi == 0.0) return(c(0.0, 1.0))
    pad <- max(min_span, abs(lo) * 0.05 + 0.5)
    lo <- if (isTRUE(pad_zero)) max(0.0, lo - pad) else lo - pad
    hi <- hi + pad
  }
  c(lo, hi)
}

# ── Classical OC / AOQ / ATI / ASN plan curve ─────────────────────────────────

.as_plot_plan_curve <- function(x_vals, y_vals, x_title, y_title,
                                hline_y = NULL, hline_label = NULL,
                                y_zero = FALSE, y_domain = NULL,
                                width = 480L, height = 320L) {
  xa <- as.numeric(x_vals)
  ya <- as.numeric(y_vals)
  keep <- is.finite(xa) & is.finite(ya)
  xa <- xa[keep]
  ya <- ya[keep]

  df <- data.frame(pd = xa, value = ya)
  x_dom <- .as_safe_domain(xa, min_span = 1e-9, pad_zero = FALSE)
  y_dom <- if (!is.null(y_domain)) {
    as.numeric(y_domain)
  } else {
    y_all <- c(ya, if (!is.null(hline_y) && is.finite(hline_y)) hline_y * 1.15 else numeric(0))
    .as_safe_domain(y_all, min_span = 1e-9, pad_zero = y_zero)
  }

  x_enc <- jaspGraphsNg::vl_q("pd", title = x_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = TRUE))
  y_enc <- jaspGraphsNg::vl_q("value", title = y_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(y_dom), nice = TRUE, zero = y_zero))

  line_layer <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 1.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

  point_layer <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 36, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = y_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("pd:Q", title = x_title, format = ".4f"),
        jaspGraphsNg::vl_tooltip("value:Q", title = y_title, format = ".4f")
      )
    )

  layers <- list(line_layer, point_layer)

  if (!is.null(hline_y) && is.finite(hline_y)) {
    x_mid <- 0.5 * (x_dom[1L] + x_dom[2L])
    hdf <- data.frame(
      y_ref = as.numeric(hline_y),
      x_lbl = as.numeric(x_mid),
      lbl   = as.character(hline_label %||% "")
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(hdf) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(2, 2), strokeWidth = 1.3, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y_ref", title = y_title))

    if (!is.null(hline_label) && nzchar(hline_label)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(hdf) |>
        jaspGraphsNg::vl_mark_text(dy = -8, fontSize = 11, fontWeight = "bold", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("x_lbl", title = x_title),
          y    = jaspGraphsNg::vl_q("y_ref", title = y_title),
          text = jaspGraphsNg::vl_text("lbl")
        )
    }
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian Sampling: Prior / Posterior Beta density plot ────────────────────

.as_beta_density_grid <- function(alpha, beta) {
  edge <- 10^seq(-12, -3, length.out = 91L)
  probs <- sort(unique(c(edge, seq(0.001, 0.999, length.out = 301L), 1 - edge)))
  q_pts <- suppressWarnings(stats::qbeta(probs, alpha, beta))
  q_pts <- q_pts[is.finite(q_pts)]
  mode_pt <- if (alpha > 1 && beta > 1) (alpha - 1) / (alpha + beta - 2) else numeric(0)
  x <- sort(unique(pmin(1, pmax(0, c(seq(0, 1, length.out = 301L), edge, 1 - edge, q_pts, mode_pt)))))
  dens <- suppressWarnings(stats::dbeta(x, alpha, beta))

  ref_lo <- if (alpha < 1) 1e-6 else 0
  ref_hi <- if (beta < 1) 1 - 1e-6 else 1
  ref_mask <- (x >= ref_lo) & (x <= ref_hi) & is.finite(dens)
  y_max <- if (any(ref_mask)) max(dens[ref_mask]) else 1.0
  if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0

  cap <- y_max * 1.15
  dens_clean <- ifelse(is.finite(dens), pmin(dens, cap), cap)
  list(x = x, density = dens_clean, y_max = y_max)
}

.as_plot_beta_distribution <- function(aql, rql, alpha, beta,
                                       kind = c("Prior", "Posterior"),
                                       prior_alpha = NULL, prior_beta = NULL,
                                       width = 500L, height = 380L) {
  kind <- match.arg(kind)
  main_grid <- .as_beta_density_grid(alpha, beta)
  has_overlay <- identical(kind, "Posterior") && !is.null(prior_alpha) && !is.null(prior_beta)

  y_max <- main_grid$y_max
  if (has_overlay) {
    prior_grid <- .as_beta_density_grid(prior_alpha, prior_beta)
    y_max <- max(y_max, prior_grid$y_max)
    y_lim <- y_max * 1.08
    d_main <- pmin(main_grid$density, y_lim * 1.05)
    d_pr   <- pmin(prior_grid$density, y_lim * 1.05)
    df_lines <- data.frame(
      x       = c(main_grid$x, prior_grid$x),
      density = c(d_main, d_pr),
      dist    = c(rep("Posterior", length(main_grid$x)), rep("Prior", length(prior_grid$x))),
      stringsAsFactors = FALSE
    )
  } else {
    y_lim <- y_max * 1.08
    d_main <- pmin(main_grid$density, y_lim * 1.05)
    df_lines <- data.frame(
      x       = main_grid$x,
      density = d_main,
      dist    = rep(kind, length(main_grid$x)),
      stringsAsFactors = FALSE
    )
  }

  df_area <- data.frame(x = main_grid$x, density = d_main)

  x_title <- "Lot Proportion Defective"
  y_title <- "Density"
  x_enc <- jaspGraphsNg::vl_q("x", title = x_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(c(0.0, 1.0))))
  y_enc <- jaspGraphsNg::vl_q("density", title = y_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(c(0.0, y_lim)), nice = FALSE))

  area_layer <- jaspGraphsNg::vl_chart(df_area) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

  if (has_overlay) {
    dash_enc <- jaspGraphsNg::vl_n(
      "dist",
      title  = "Distribution",
      sort   = c("Posterior", "Prior"),
      scale  = jaspGraphsNg::vl_scale(
        domain = as.list(c("Posterior", "Prior")),
        range  = list(I(c(1, 0)), I(c(5, 4)))
      ),
      legend = jaspGraphsNg::vl_legend(title = "Distribution", orient = "top-right")
    )
    line_layer <- jaspGraphsNg::vl_chart(df_lines) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x          = x_enc,
        y          = y_enc,
        strokeDash = dash_enc,
        tooltip    = list(
          jaspGraphsNg::vl_tooltip("dist:N", title = "Distribution"),
          jaspGraphsNg::vl_tooltip("x:Q", title = x_title, format = ".4f"),
          jaspGraphsNg::vl_tooltip("density:Q", title = y_title, format = ".3f")
        )
      )
  } else {
    line_layer <- jaspGraphsNg::vl_chart(df_lines) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc,
        y       = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", title = x_title, format = ".4f"),
          jaspGraphsNg::vl_tooltip("density:Q", title = y_title, format = ".3f")
        )
      )
  }

  aql_lbl_x <- max(0.0, aql - 0.015)
  rql_lbl_x <- min(1.0, rql + 0.015)
  y_lbl <- y_lim * 0.96

  df_rules <- data.frame(x = c(as.numeric(aql), as.numeric(rql)))
  df_aql   <- data.frame(x = as.numeric(aql_lbl_x), y = as.numeric(y_lbl), label = "AQL")
  df_rql   <- data.frame(x = as.numeric(rql_lbl_x), y = as.numeric(y_lbl), label = "RQL")

  rule_layer <- jaspGraphsNg::vl_chart(df_rules) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_title))

  aql_txt <- jaspGraphsNg::vl_chart(df_aql) |>
    jaspGraphsNg::vl_mark_text(align = "right", baseline = "top", fontSize = 11, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_q("x", title = x_title),
      y    = jaspGraphsNg::vl_q("y", title = y_title),
      text = jaspGraphsNg::vl_text("label")
    )

  rql_txt <- jaspGraphsNg::vl_chart(df_rql) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "top", fontSize = 11, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_q("x", title = x_title),
      y    = jaspGraphsNg::vl_q("y", title = y_title),
      text = jaspGraphsNg::vl_text("label")
    )

  spec <- jaspGraphsNg::vl_layer(area_layer, line_layer, rule_layer, aql_txt, rql_txt) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))

  if (has_overlay) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(strokeDash = "shared") |>
      jaspGraphsNg::vl_resolve_legend(strokeDash = "shared")
  }
  spec
}

# ── Bayesian Sampling: Posterior Predictive Distribution plot ─────────────────

.as_plot_bayesian_ppd <- function(d_tot, pmf, aql_limit, rql_limit,
                                  width = 500L, height = 380L) {
  d_arr <- as.numeric(d_tot)
  p_arr <- as.numeric(pmf)

  x_min <- if (length(d_arr) > 0L) min(d_arr) else 0
  x_max <- if (length(d_arr) > 0L) max(d_arr) else 1
  x_dom <- c(x_min - 0.5, x_max + 0.5)

  regions <- ifelse(d_arr <= aql_limit, "Good",
                    ifelse(d_arr <= rql_limit, "Middle", "Bad"))
  bar_half <- 0.4
  df <- data.frame(
    d_tot   = d_arr,
    x_start = d_arr - bar_half,
    x_end   = d_arr + bar_half,
    pmf     = p_arr,
    region  = regions,
    stringsAsFactors = FALSE
  )

  y_max <- if (length(p_arr) > 0L && any(is.finite(p_arr))) max(p_arr[is.finite(p_arr)]) else 1.0
  if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0
  y_lim <- y_max * 1.08

  x_title <- "Total Defectives in Lot"
  y_title <- "Probability"
  reg_levels <- c("Good", "Middle", "Bad")

  x_enc <- jaspGraphsNg::vl_q(
    "x_start",
    title = x_title,
    scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = FALSE)
  )
  y_enc <- jaspGraphsNg::vl_q(
    "pmf",
    title = y_title,
    scale = jaspGraphsNg::vl_scale(domain = as.list(c(0.0, y_lim)), nice = TRUE)
  )
  col_enc <- jaspGraphsNg::vl_n(
    "region",
    title  = "Quality Region",
    sort   = reg_levels,
    scale  = jaspGraphsNg::vl_scale(domain = as.list(reg_levels)),
    legend = jaspGraphsNg::vl_legend(title = "Quality Region", orient = "top-right")
  )

  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = x_enc,
      x2      = jaspGraphsNg::vl_field("x_end"),
      y       = y_enc,
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("d_tot:Q", title = "Total Defectives", format = "d"),
        jaspGraphsNg::vl_tooltip("pmf:Q", title = "Probability", format = ".4f"),
        jaspGraphsNg::vl_tooltip("region:N", title = "Quality Region")
      )
    )

  layers <- list(bars)
  span <- max(1.0, x_dom[2L] - x_dom[1L])
  offset <- max(span * 0.02, 0.75)
  y_lbl <- y_lim * 0.96

  thresholds <- list(
    list(x = as.numeric(aql_limit) + 0.5, lbl = "AQL", side = "left"),
    list(x = as.numeric(rql_limit) + 0.5, lbl = "RQL", side = "right")
  )
  for (th in thresholds) {
    if (is.finite(th$x) && th$x >= x_dom[1L] && th$x <= x_dom[2L]) {
      lbl_x <- if (th$side == "left") max(x_dom[1L], th$x - offset) else min(x_dom[2L], th$x + offset)
      tdf <- data.frame(x = th$x, label_x = lbl_x, y = y_lbl, label = th$lbl, stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(tdf) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_title))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(tdf) |>
        jaspGraphsNg::vl_mark_text(
          align    = if (th$side == "left") "right" else "left",
          baseline = "top",
          fontSize = 11,
          clip     = TRUE
        ) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("label_x", title = x_title),
          y    = jaspGraphsNg::vl_q("y", title = y_title),
          text = jaspGraphsNg::vl_text("label")
        )
    }
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian SSM: Latent State Trajectory plot ────────────────────────────────

.as_plot_ssm_state <- function(lot_nums, mean_pct, lo_pct, hi_pct,
                               width = 600L, height = 380L) {
  df <- data.frame(
    lot   = as.numeric(lot_nums),
    mean  = as.numeric(mean_pct),
    lower = as.numeric(lo_pct),
    upper = as.numeric(hi_pct)
  )
  x_dom <- .as_safe_domain(df$lot, min_span = 1.0, pad_zero = FALSE)
  y_all <- c(df$lower, df$upper, df$mean)
  y_dom <- if (all(y_all == 0)) c(0.0, 1.0) else .as_safe_domain(y_all, min_span = 1e-4, pad_zero = TRUE)

  x_title <- "Lot"
  y_title <- "Defect Rate (%)"
  x_enc <- jaspGraphsNg::vl_q("lot", title = x_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = TRUE))
  y_enc <- jaspGraphsNg::vl_q("mean", title = y_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(y_dom), nice = TRUE))

  if (nrow(df) == 1L) {
    err_bar <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, opacity = 0.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = x_enc,
        y  = jaspGraphsNg::vl_q("lower", title = y_title),
        y2 = jaspGraphsNg::vl_field("upper")
      )
    pt <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("lot:Q", title = "Lot"),
          jaspGraphsNg::vl_tooltip("mean:Q", title = "Mean (%)", format = ".2f"),
          jaspGraphsNg::vl_tooltip("lower:Q", title = "2.5% (%)", format = ".2f"),
          jaspGraphsNg::vl_tooltip("upper:Q", title = "97.5% (%)", format = ".2f")
        )
      )
    return(
      jaspGraphsNg::vl_layer(err_bar, pt) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  ribbon <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = jaspGraphsNg::vl_q("lower", title = y_title),
      y2 = jaspGraphsNg::vl_field("upper")
    )
  line <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = y_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("lot:Q", title = "Lot"),
        jaspGraphsNg::vl_tooltip("mean:Q", title = "Mean (%)", format = ".2f"),
        jaspGraphsNg::vl_tooltip("lower:Q", title = "2.5% (%)", format = ".2f"),
        jaspGraphsNg::vl_tooltip("upper:Q", title = "97.5% (%)", format = ".2f")
      )
    )

  jaspGraphsNg::vl_layer(ribbon, line) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian SSM: Posterior Predictive Binned Histogram plot ──────────────────

.as_plot_ssm_prediction <- function(y_pred, pmf, aql_limit, rql_limit,
                                    width = 520L, height = 380L) {
  qs <- stats::quantile(y_pred, probs = c(0.001, 0.999), na.rm = TRUE, names = FALSE)
  x_min <- max(0, floor(min(qs[1L], aql_limit, rql_limit)))
  x_max <- ceiling(max(qs[2L], aql_limit, rql_limit))
  if (!is.finite(x_max) || x_max <= x_min) x_max <- x_min + 1

  count_span <- x_max - x_min + 1
  bin_width <- max(1, ceiling(count_span / 30))
  n_bins <- max(1L, as.integer(ceiling(count_span / bin_width)))
  edges <- (x_min - 0.5) + seq.int(0L, n_bins) * bin_width

  plotted <- pmf[pmf$defects >= x_min & pmf$defects <= x_max, , drop = FALSE]
  if (nrow(plotted) == 0L) plotted <- pmf

  bin_probs <- numeric(n_bins)
  for (i in seq_len(nrow(plotted))) {
    b_idx <- as.integer(floor((plotted$defects[i] - edges[1L]) / bin_width)) + 1L
    if (b_idx >= 1L && b_idx <= n_bins) {
      bin_probs[b_idx] <- bin_probs[b_idx] + plotted$prob[i]
    }
  }

  df <- data.frame(
    x_start = edges[-length(edges)],
    x_end   = edges[-1L],
    prob    = bin_probs
  )

  x_dom <- c(min(edges[1L], aql_limit, rql_limit), max(edges[length(edges)], aql_limit, rql_limit))
  y_max <- if (length(bin_probs) > 0L && any(is.finite(bin_probs))) max(bin_probs) else 1.0
  if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0
  y_dom <- c(0.0, y_max * 1.12)

  x_title <- "Defects in Current Lot"
  y_title <- "Posterior Predictive Probability"

  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE, strokeOpacity = 0.8) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q(
        "x_start",
        bin   = list(binned = TRUE),
        title = x_title,
        scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = FALSE)
      ),
      x2 = jaspGraphsNg::vl_field("x_end"),
      y = jaspGraphsNg::vl_q(
        "prob",
        title = y_title,
        scale = jaspGraphsNg::vl_scale(domain = as.list(y_dom), nice = TRUE)
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x_start:Q", title = "Bin Start", format = ".1f"),
        jaspGraphsNg::vl_tooltip("x_end:Q", title = "Bin End", format = ".1f"),
        jaspGraphsNg::vl_tooltip("prob:Q", title = "Probability", format = ".4f")
      )
    )

  df_rules <- data.frame(
    x     = c(as.numeric(aql_limit), as.numeric(rql_limit)),
    y     = rep(as.numeric(y_max * 1.04), 2L),
    label = c("AQL", "RQL"),
    stringsAsFactors = FALSE
  )

  rules <- jaspGraphsNg::vl_chart(df_rules) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.3, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_title))

  labels <- jaspGraphsNg::vl_chart(df_rules) |>
    jaspGraphsNg::vl_mark_text(dx = 4, align = "left", baseline = "bottom", fontSize = 11, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_q("x", title = x_title),
      y    = jaspGraphsNg::vl_q("y", title = y_title),
      text = jaspGraphsNg::vl_text("label")
    )

  jaspGraphsNg::vl_layer(bars, rules, labels) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian SSM: Latest Defect Rate KDE plot ─────────────────────────────────

.as_plot_ssm_latest_defect_rate <- function(theta_last_pct, width = 500L, height = 380L) {
  d <- stats::density(as.numeric(theta_last_pct))
  df <- data.frame(x = as.numeric(d$x), density = as.numeric(d$y))
  x_dom <- .as_safe_domain(df$x, min_span = 1e-4, pad_zero = FALSE)
  y_max <- max(df$density, na.rm = TRUE)
  if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0
  y_dom <- c(0.0, y_max * 1.08)

  x_title <- "Defect Rate (%)"
  y_title <- "Density"
  x_enc <- jaspGraphsNg::vl_q("x", title = x_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = TRUE))
  y_enc <- jaspGraphsNg::vl_q("density", title = y_title,
                              scale = jaspGraphsNg::vl_scale(domain = as.list(y_dom), nice = TRUE))

  area <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
  line <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = y_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", title = x_title, format = ".2f"),
        jaspGraphsNg::vl_tooltip("density:Q", title = y_title, format = ".4f")
      )
    )

  jaspGraphsNg::vl_layer(area, line) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian SSM: Predictor Coefficients KDE plot(s) ──────────────────────────

.as_plot_ssm_beta_coefficients <- function(beta_mat, cov_labels, width = 460L, panel_height = 240L) {
  k <- ncol(beta_mat)
  x_title <- "Coefficient \u03B2 (per SD)"
  y_title <- "Density"

  panels <- lapply(seq_len(k), function(i) {
    d <- stats::density(as.numeric(beta_mat[, i]))
    df <- data.frame(x = as.numeric(d$x), density = as.numeric(d$y))
    x_dom <- .as_safe_domain(c(df$x, 0.0), min_span = 1e-4, pad_zero = FALSE)
    y_max <- max(df$density, na.rm = TRUE)
    if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0
    y_dom <- c(0.0, y_max * 1.08)

    x_enc <- jaspGraphsNg::vl_q("x", title = x_title,
                                scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = TRUE))
    y_enc <- jaspGraphsNg::vl_q("density", title = y_title,
                                scale = jaspGraphsNg::vl_scale(domain = as.list(y_dom), nice = TRUE))

    area <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    line <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", title = x_title, format = ".3f"),
          jaspGraphsNg::vl_tooltip("density:Q", title = y_title, format = ".4f")
        )
      )
    zero_rule <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_title))

    jaspGraphsNg::vl_layer(area, line, zero_rule) |>
      jaspGraphsNg::vl_properties(
        title  = as.character(cov_labels[i]),
        width  = as.integer(width),
        height = as.integer(panel_height)
      )
  })

  if (length(panels) == 1L) {
    return(panels[[1L]])
  }
  jaspGraphsNg::vl_vconcat(panels)
}
