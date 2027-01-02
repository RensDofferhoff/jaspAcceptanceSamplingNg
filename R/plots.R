# Theme-free Vega-Lite v6 plot builders for `jaspAcceptanceSamplingNg`
# Delegates canonical chart layouts to `jaspGraphsNg` (`jg_curve_with_bands`,
# `jg_distribution_plot`, `jg_ribbon_line`, `jg_marginal_posterior`) with thin
# clipped VL6 layers for AQL/RQL threshold annotations and discrete PMF histograms.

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

.as_add_vl_layers <- function(spec, extra_layers) {
  if (length(extra_layers) == 0L) return(spec)
  s <- unclass(spec)
  existing <- if (!is.null(s$layer)) {
    unclass(s$layer)
  } else {
    base <- s
    base[["$schema"]] <- NULL; base$width <- NULL; base$height <- NULL; base$resolve <- NULL
    list(base)
  }
  added <- lapply(extra_layers, function(el) {
    e <- unclass(el); e[["$schema"]] <- NULL; e
  })
  out <- list(
    `$schema` = s[["$schema"]] %||% "https://vega.github.io/schema/vega-lite/v6.json",
    layer     = I(unname(c(existing, added)))
  )
  if (!is.null(s$resolve)) out$resolve <- s$resolve
  if (!is.null(s$width))   out$width   <- s$width
  if (!is.null(s$height))  out$height  <- s$height
  structure(out, class = "jasp_vl_spec")
}

# Compute edge-safe, non-clipping, non-overlapping positions for AQL/RQL annotations.
.as_threshold_label_df <- function(aql_x, rql_x, x_lo, x_hi, y_lim) {
  span <- max(1e-9, as.numeric(x_hi) - as.numeric(x_lo))
  edge_frac <- 0.10
  aql_left_room  <- (as.numeric(aql_x) - as.numeric(x_lo)) / span
  rql_right_room <- (as.numeric(x_hi) - as.numeric(rql_x)) / span

  aql_align <- if (aql_left_room >= edge_frac) "right" else "left"
  aql_dx    <- if (identical(aql_align, "right")) -4 else 4
  rql_align <- if (rql_right_room >= edge_frac) "left" else "right"
  rql_dx    <- if (identical(rql_align, "left")) 4 else -4

  y_aql <- as.numeric(y_lim) * 0.97
  y_rql <- as.numeric(y_lim) * 0.97
  gap_frac <- abs(as.numeric(rql_x) - as.numeric(aql_x)) / span
  if ((identical(aql_align, "left") || identical(rql_align, "right")) && gap_frac < 0.09) {
    y_rql <- as.numeric(y_lim) * 0.89
  }

  df <- data.frame(
    x       = c(as.numeric(aql_x), as.numeric(rql_x)),
    label_x = c(as.numeric(aql_x), as.numeric(rql_x)),
    y       = c(y_aql, y_rql),
    label   = c("AQL", "RQL"),
    align   = c(aql_align, rql_align),
    dx      = c(aql_dx, rql_dx),
    stringsAsFactors = FALSE
  )
  df[is.finite(df$x) & df$x >= as.numeric(x_lo) & df$x <= as.numeric(x_hi), , drop = FALSE]
}

# Build vertical dashed threshold rule + aligned label layers (AQL / RQL).
.as_threshold_layers <- function(df, x_title, y_title,
                                 baseline = "top", dx = NULL, stroke_width = 1.2) {
  if (is.null(df) || nrow(df) == 0L) return(list())
  rule <- jaspGraphsNg::vl_chart(data.frame(x = as.numeric(df$x))) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = stroke_width, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_title))

  has_dx_col <- "dx" %in% names(df)
  txt_layers <- lapply(seq_len(nrow(df)), function(i) {
    row <- df[i, , drop = FALSE]
    dx_val <- if (has_dx_col) as.numeric(row$dx[1L]) else if (!is.null(dx)) as.numeric(dx) else 0
    tdf <- data.frame(
      x     = as.numeric(row$label_x[1L]),
      y     = as.numeric(row$y[1L]),
      label = as.character(row$label[1L]),
      stringsAsFactors = FALSE
    )
    jaspGraphsNg::vl_chart(tdf) |>
      jaspGraphsNg::vl_mark_text(
        align = as.character(row$align[1L]),
        baseline = baseline,
        dx = dx_val,
        fontSize = 11,
        clip = TRUE
      ) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x", title = x_title),
        y    = jaspGraphsNg::vl_q("y", title = y_title),
        text = jaspGraphsNg::vl_text("label")
      )
  })
  c(list(rule), txt_layers)
}

# ── Classical OC / AOQ / ATI / ASN plan curve ─────────────────────────────────

.as_plot_plan_curve <- function(x_vals, y_vals, x_title, y_title,
                                hline_y = NULL, hline_label = NULL,
                                y_zero = FALSE, y_domain = NULL,
                                width = 480L, height = 320L) {
  xa <- as.numeric(x_vals)
  ya <- as.numeric(y_vals)
  keep <- is.finite(xa) & is.finite(ya)
  df <- data.frame(pd = xa[keep], value = ya[keep])
  x_dom <- .as_safe_domain(df$pd, min_span = 1e-9, pad_zero = FALSE)
  y_dom <- if (!is.null(y_domain)) {
    as.numeric(y_domain)
  } else {
    y_all <- c(df$value, if (!is.null(hline_y) && is.finite(hline_y)) hline_y * 1.15 else numeric(0))
    .as_safe_domain(y_all, min_span = 1e-9, pad_zero = y_zero)
  }
  x_sc <- jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = TRUE)
  y_sc <- jaspGraphsNg::vl_scale(domain = as.list(y_dom), nice = TRUE, zero = y_zero)
  x_enc <- jaspGraphsNg::vl_q("pd", title = x_title, scale = x_sc)
  y_enc <- jaspGraphsNg::vl_q("value", title = y_title, scale = y_sc)

  # Match Classic & Python NG: dashed curve + small filled points (theme-free ink)
  layers <- list(
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc),
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 36, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("pd:Q", title = x_title, format = ".4f"),
          jaspGraphsNg::vl_tooltip("value:Q", title = y_title, format = ".4f")
        )
      )
  )

  if (!is.null(hline_y) && is.finite(hline_y)) {
    # Match Classic & Python NG: dotted AOQL horizontal reference line
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y = as.numeric(hline_y))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(2, 2), strokeWidth = 1.3, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc))
    lbl_txt <- as.character(hline_label %||% "")[1L]
    if (nzchar(lbl_txt)) {
      lbl_df <- data.frame(
        x     = 0.5 * (x_dom[1L] + x_dom[2L]),
        y     = as.numeric(hline_y),
        label = lbl_txt,
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
        jaspGraphsNg::vl_mark_text(dy = -8, baseline = "bottom", fontSize = 11, fontWeight = "bold", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("x", title = x_title, scale = x_sc),
          y    = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
          text = jaspGraphsNg::vl_text("label")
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

  ref_mask <- (x >= if (alpha < 1) 1e-6 else 0) & (x <= if (beta < 1) 1 - 1e-6 else 1) & is.finite(dens)
  y_max <- if (any(ref_mask)) max(dens[ref_mask]) else 1.0
  if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0

  cap <- y_max * 1.15
  list(x = x, density = ifelse(is.finite(dens), pmin(dens, cap), cap), y_max = y_max)
}

.as_plot_beta_distribution <- function(aql, rql, alpha, beta,
                                       kind = c("Prior", "Posterior"),
                                       prior_alpha = NULL, prior_beta = NULL,
                                       width = 500L, height = 380L) {
  kind <- match.arg(kind)
  main_grid <- .as_beta_density_grid(alpha, beta)
  has_overlay <- identical(kind, "Posterior") && !is.null(prior_alpha) && !is.null(prior_beta)

  x_title <- "Lot Proportion Defective"
  y_title <- "Density"

  if (has_overlay) {
    prior_grid <- .as_beta_density_grid(prior_alpha, prior_beta)
    y_lim <- max(main_grid$y_max, prior_grid$y_max) * 1.12
    d_main <- pmin(main_grid$density, y_lim * 1.05)
    d_pr <- pmin(prior_grid$density, y_lim * 1.05)

    x_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_lim), nice = FALSE)
    x_enc <- jaspGraphsNg::vl_q("x", title = x_title, scale = x_sc)
    y_enc <- jaspGraphsNg::vl_q("density", title = y_title, scale = y_sc)

    # Match Classic & Python NG: monochrome theme-free solid Posterior (with shaded area) + dashed Prior
    post_area_df <- data.frame(x = main_grid$x, density = d_main)
    comb_df <- rbind(
      data.frame(x = main_grid$x,  density = d_main, dist = "Posterior", stringsAsFactors = FALSE),
      data.frame(x = prior_grid$x, density = d_pr,   dist = "Prior",     stringsAsFactors = FALSE)
    )
    dist_order <- c("Posterior", "Prior")
    dash_range <- I(list(I(list(1, 0)), I(list(5, 4))))

    area_layer <- jaspGraphsNg::vl_chart(post_area_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.25, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

    lines_layer <- jaspGraphsNg::vl_chart(comb_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x          = x_enc,
        y          = y_enc,
        strokeDash = jaspGraphsNg::vl_n(
          "dist",
          title  = NULL,
          sort   = dist_order,
          scale  = jaspGraphsNg::vl_scale(domain = dist_order, range = dash_range),
          legend = jaspGraphsNg::vl_legend(title = NULL, orient = "top-right")
        ),
        tooltip    = list(
          jaspGraphsNg::vl_tooltip("dist:N", title = "Distribution"),
          jaspGraphsNg::vl_tooltip("x:Q", title = x_title, format = ".4f"),
          jaspGraphsNg::vl_tooltip("density:Q", title = y_title, format = ".3f")
        )
      )

    th_df <- .as_threshold_label_df(aql, rql, 0.0, 1.0, y_lim)
    return(
      jaspGraphsNg::vl_layer(c(list(area_layer, lines_layer), .as_threshold_layers(th_df, x_title, y_title))) |>
        jaspGraphsNg::vl_resolve_scale(strokeDash = "shared") |>
        jaspGraphsNg::vl_resolve_legend(strokeDash = "shared") |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  y_lim <- main_grid$y_max * 1.12
  d_main <- pmin(main_grid$density, y_lim * 1.05)
  base <- jaspGraphsNg::jg_distribution_plot(
    x            = main_grid$x,
    y            = d_main,
    type         = "continuous",
    curve_label  = kind,
    x_label      = x_title,
    y_label      = y_title,
    highlight_df = NULL,
    overlay_df   = NULL,
    x_domain     = c(0.0, 1.0),
    y_domain     = c(0.0, y_lim),
    width        = width,
    height       = height
  )

  th_df <- .as_threshold_label_df(aql, rql, 0.0, 1.0, y_lim)
  .as_add_vl_layers(base, .as_threshold_layers(th_df, x_title, y_title))
}

# ── Bayesian Sampling: Posterior Predictive Distribution plot ─────────────────

.as_plot_bayesian_ppd <- function(d_tot, pmf, aql_limit, rql_limit,
                                  width = 500L, height = 380L) {
  d_arr <- as.numeric(d_tot)
  p_arr <- as.numeric(pmf)
  if (length(d_arr) > 0L) {
    x_min <- min(d_arr)
    x_max <- max(d_arr)
    x_lo_raw <- if (x_min == 0) {
      -0.5
    } else if (x_min > 0 && x_min <= max(20, 0.25 * x_max)) {
      0.0
    } else {
      x_min - 0.5
    }
    x_brks <- as.numeric(jaspGraphsNg::jg_pretty_breaks(max(0.0, x_lo_raw), x_max + 0.5, n = 8L))
    x_brks <- x_brks[is.finite(x_brks)]
    x_hi_dom <- if (length(x_brks) > 0L) max(x_max + 0.5, max(x_brks)) else x_max + 0.5
    x_dom <- c(x_lo_raw, x_hi_dom)
  } else {
    x_dom <- c(-0.5, 1.5)
  }

  df <- data.frame(
    d_tot   = d_arr,
    x_start = d_arr - 0.4,
    x_end   = d_arr + 0.4,
    pmf     = p_arr,
    region  = ifelse(d_arr <= aql_limit, "Good", ifelse(d_arr <= rql_limit, "Middle", "Bad")),
    stringsAsFactors = FALSE
  )

  y_max <- if (length(p_arr) > 0L && any(is.finite(p_arr))) max(p_arr[is.finite(p_arr)]) else 1.0
  if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0
  y_lim <- y_max * 1.12

  x_title <- "Total Defectives in Lot"
  y_title <- "Probability"
  reg_levels <- c("Good", "Middle", "Bad")

  # Anchor y2 explicitly at datum 0 so Vega-Lite renders vertical bars from y = 0 to pmf
  # instead of inferring horizontal range bars across [x_start, x_end].
  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x_start", title = x_title,
                                   scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = FALSE)),
      x2      = jaspGraphsNg::vl_field("x_end"),
      y       = jaspGraphsNg::vl_q("pmf", title = y_title,
                                   scale = jaspGraphsNg::vl_scale(domain = as.list(c(0.0, y_lim)), nice = TRUE, zero = TRUE)),
      y2      = jaspGraphsNg::vl_datum(0),
      color   = jaspGraphsNg::vl_n("region", title = "Quality Region", sort = reg_levels,
                                   scale = jaspGraphsNg::vl_scale(domain = as.list(reg_levels)),
                                   legend = jaspGraphsNg::vl_legend(title = "Quality Region", orient = "top-right")),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("d_tot:Q", title = "Total Defectives", format = "d"),
        jaspGraphsNg::vl_tooltip("pmf:Q", title = "Probability", format = ".4f"),
        jaspGraphsNg::vl_tooltip("region:N", title = "Quality Region")
      )
    )

  th_df <- .as_threshold_label_df(
    as.numeric(aql_limit) + 0.5,
    as.numeric(rql_limit) + 0.5,
    x_dom[1L],
    x_dom[2L],
    y_lim
  )

  jaspGraphsNg::vl_layer(c(list(bars), .as_threshold_layers(th_df, x_title, y_title))) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian SSM: Latent State Trajectory plot ────────────────────────────────

.as_plot_ssm_state <- function(lot_nums, mean_pct, lo_pct, hi_pct,
                               width = 600L, height = 380L) {
  if (length(lot_nums) > 1L) {
    return(jaspGraphsNg::jg_ribbon_line(
      t          = as.numeric(lot_nums),
      mean       = as.numeric(mean_pct),
      lo         = as.numeric(lo_pct),
      hi         = as.numeric(hi_pct),
      x_label    = "Lot",
      y_label    = "Defect Rate (%)",
      line_label = "Mean (%)",
      width      = width,
      height     = height
    ))
  }

  df <- data.frame(
    lot = as.numeric(lot_nums), mean = as.numeric(mean_pct),
    lower = as.numeric(lo_pct), upper = as.numeric(hi_pct)
  )
  x_dom <- .as_safe_domain(df$lot, min_span = 1.0, pad_zero = FALSE)
  y_all <- c(df$lower, df$upper, df$mean)
  y_dom <- if (all(y_all == 0)) c(0.0, 1.0) else .as_safe_domain(y_all, min_span = 1e-4, pad_zero = TRUE)
  x_enc <- jaspGraphsNg::vl_q("lot", title = "Lot",
                              scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = TRUE))
  y_sc <- jaspGraphsNg::vl_scale(domain = as.list(y_dom), nice = TRUE)

  err_bar <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lower", title = "Defect Rate (%)", scale = y_sc),
                            y2 = jaspGraphsNg::vl_field("upper"))
  pt <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc, y = jaspGraphsNg::vl_q("mean", title = "Defect Rate (%)", scale = y_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("lot:Q", title = "Lot"),
        jaspGraphsNg::vl_tooltip("mean:Q", title = "Mean (%)", format = ".2f"),
        jaspGraphsNg::vl_tooltip("lower:Q", title = "2.5% (%)", format = ".2f"),
        jaspGraphsNg::vl_tooltip("upper:Q", title = "97.5% (%)", format = ".2f")
      )
    )
  jaspGraphsNg::vl_layer(err_bar, pt) |>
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

  b_idx <- as.integer(floor((plotted$defects - edges[1L]) / bin_width)) + 1L
  valid_b <- b_idx >= 1L & b_idx <= n_bins
  bin_probs <- numeric(n_bins)
  if (any(valid_b)) {
    sums <- rowsum(plotted$prob[valid_b], b_idx[valid_b], reorder = FALSE)
    bin_probs[as.integer(rownames(sums))] <- as.numeric(sums[, 1L])
  }

  df <- data.frame(x_start = edges[-length(edges)], x_end = edges[-1L], prob = bin_probs)
  x_dom <- c(min(edges[1L], aql_limit, rql_limit), max(edges[length(edges)], aql_limit, rql_limit))
  y_max <- if (length(bin_probs) > 0L && any(is.finite(bin_probs))) max(bin_probs) else 1.0
  if (!is.finite(y_max) || y_max <= 0) y_max <- 1.0

  x_title <- "Defects in Current Lot"
  y_title <- "Posterior Predictive Probability"
  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE, strokeOpacity = 0.8) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x_start", bin = list(binned = TRUE), title = x_title,
                             scale = jaspGraphsNg::vl_scale(domain = as.list(x_dom), nice = FALSE)),
      x2 = jaspGraphsNg::vl_field("x_end"),
      y = jaspGraphsNg::vl_q("prob", title = y_title,
                             scale = jaspGraphsNg::vl_scale(domain = as.list(c(0.0, y_max * 1.12)), nice = TRUE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x_start:Q", title = "Bin Start", format = ".1f"),
        jaspGraphsNg::vl_tooltip("x_end:Q", title = "Bin End", format = ".1f"),
        jaspGraphsNg::vl_tooltip("prob:Q", title = "Probability", format = ".4f")
      )
    )

  th_df <- data.frame(
    x       = c(as.numeric(aql_limit), as.numeric(rql_limit)),
    label_x = c(as.numeric(aql_limit), as.numeric(rql_limit)),
    y       = rep(as.numeric(y_max * 1.04), 2L),
    label   = c("AQL", "RQL"),
    align   = c("left", "left"),
    stringsAsFactors = FALSE
  )
  jaspGraphsNg::vl_layer(c(list(bars), .as_threshold_layers(th_df, x_title, y_title, baseline = "bottom", dx = 4, stroke_width = 1.3))) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian SSM: Latest Defect Rate & Predictor Coefficients KDE plots ──────

.as_plot_ssm_latest_defect_rate <- function(theta_last_pct, width = 500L, height = 380L) {
  d <- stats::density(as.numeric(theta_last_pct))
  jaspGraphsNg::jg_marginal_posterior(
    x               = d$x,
    density         = d$y,
    zero_line       = FALSE,
    parameter_label = "Defect Rate (%)",
    y_label         = "Density",
    x_domain        = .as_safe_domain(d$x, min_span = 1e-4),
    width           = width,
    height          = height
  )
}

.as_plot_ssm_beta_coefficients <- function(beta_mat, cov_labels, width = 460L, panel_height = 240L) {
  panels <- lapply(seq_len(ncol(beta_mat)), function(i) {
    d <- stats::density(as.numeric(beta_mat[, i]))
    jaspGraphsNg::jg_marginal_posterior(
      x               = d$x,
      density         = d$y,
      zero_line       = TRUE,
      reference_value = 0.0,
      parameter_label = "Coefficient \u03B2 (per SD)",
      y_label         = "Density",
      x_domain        = .as_safe_domain(c(d$x, 0.0), min_span = 1e-4),
      width           = width,
      height          = panel_height
    ) |>
      jaspGraphsNg::vl_properties(title = as.character(cov_labels[i]))
  })
  if (length(panels) == 1L) panels[[1L]] else jaspGraphsNg::vl_vconcat(panels)
}
