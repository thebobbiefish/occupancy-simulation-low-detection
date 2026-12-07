## ---------------------------------------------------------------------------
## Heat maps of the occupancy simulation.
## Blue-orange diverging scale for bias. Viridis for coverage.
## Sequential blues for RMSE and for the boundary rate.
## No red-green scales.
## ---------------------------------------------------------------------------

blue_orange <- function(n) {
  grDevices::colorRampPalette(c("#2166AC", "#92C5DE", "#F7F7F7", "#FDB863", "#E66101"))(n)
}

viridis_pal <- function(n) {
  grDevices::colorRampPalette(c(
    "#440154", "#482878", "#3E4989", "#31688E", "#26828E",
    "#1F9E89", "#35B779", "#6DCD59", "#B4DE2C", "#FDE725"
  ))(n)
}

blues_pal <- function(n) {
  grDevices::colorRampPalette(c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"))(n)
}

text_color <- function(fill) {
  rgb <- grDevices::col2rgb(fill)[, 1] / 255
  lin <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  L <- sum(c(0.2126, 0.7152, 0.0722) * lin)
  if (L > 0.45) "#1A1A1A" else "#FFFFFF"
}

color_at <- function(val, zlim, colors) {
  n <- length(colors)
  if (!is.finite(val)) return("#BDBDBD")
  if (val <= zlim[1]) return(colors[1])
  if (val >= zlim[2]) return(colors[n])
  idx <- 1 + (val - zlim[1]) / (zlim[2] - zlim[1]) * (n - 1)
  colors[min(n, max(1L, as.integer(round(idx))))]
}

open_png <- function(path, width, height) {
  ok <- tryCatch({
    grDevices::png(path, width = width, height = height, units = "in", res = 140, type = "cairo")
    TRUE
  }, error = function(e) FALSE)
  if (!ok) grDevices::png(path, width = width, height = height, units = "in", res = 140)
}

draw_legend <- function(colors, zlim, title, fmt) {
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  n <- length(colors)
  y0 <- 0.12
  y1 <- 0.82
  ys <- seq(y0, y1, length.out = n + 1L)
  for (i in seq_len(n)) {
    rect(0.08, ys[i], 0.38, ys[i + 1L], col = colors[i], border = NA)
  }
  rect(0.08, y0, 0.38, y1, border = "#333333")
  at <- pretty(zlim, n = 5)
  at <- at[at >= zlim[1] - 1e-8 & at <= zlim[2] + 1e-8]
  if (length(at) < 2L) at <- zlim
  yat <- y0 + (at - zlim[1]) / (zlim[2] - zlim[1]) * (y1 - y0)
  text(0.46, yat, sprintf(fmt, at), adj = 0, cex = 0.75)
  text(0.5, 0.94, title, cex = 0.8, font = 2)
}

site_mode_label <- function(mode, n_sites) {
  if (mode == "median_stratum") {
    sprintf("%d sites, one median stratum", n_sites)
  } else {
    sprintf("%d sites, all strata", n_sites)
  }
}

draw_heatmaps <- function(df, column, path, title, footer, palette, zlim, fmt, legend) {
  modes <- unique(df$site_mode)
  ks <- sort(unique(df$n_surveys))
  psis <- sort(unique(df$psi))
  ps <- sort(unique(df$p))
  n_row <- length(modes)
  n_col <- length(ks)
  colors <- palette(256)

  width <- 3.15 * n_col + 1.7
  height <- 3.15 * n_row + 1.35
  open_png(path, width, height)
  on.exit(grDevices::dev.off(), add = TRUE)

  mat <- matrix(0L, n_row, n_col + 1L)
  idx <- 1L
  for (r in seq_len(n_row)) {
    for (c in seq_len(n_col)) {
      mat[r, c] <- idx
      idx <- idx + 1L
    }
  }
  mat[, n_col + 1L] <- idx
  layout(mat, widths = c(rep(1, n_col), 0.62))
  par(oma = c(2.6, 0.5, 2.5, 0.3), mar = c(3.5, 3.8, 2.0, 0.45), mgp = c(1.9, 0.5, 0),
      bg = "white", family = "sans")

  cex_cell <- if (length(psis) >= 7) 0.48 else 0.68
  for (mode in modes) {
    n_sites <- df$n_sites[df$site_mode == mode][1]
    for (k in ks) {
      plot.new()
      plot.window(
        xlim = c(0.5, length(ps) + 0.5),
        ylim = c(0.5, length(psis) + 0.5),
        xaxs = "i", yaxs = "i"
      )
      sub <- df[df$site_mode == mode & df$n_surveys == k, ]
      for (i in seq_along(psis)) {
        for (j in seq_along(ps)) {
          val <- sub[[column]][sub$psi == psis[i] & sub$p == ps[j]]
          val <- if (length(val) == 1L) val else NA_real_
          fill <- color_at(val, zlim, colors)
          rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, col = fill, border = "white")
          lab <- if (!is.finite(val)) {
            "NA"
          } else if (abs(val) < 0.005 && grepl("f$", fmt)) {
            sprintf(fmt, 0)
          } else {
            sprintf(fmt, val)
          }
          text(j, i, lab, cex = cex_cell, col = text_color(fill))
        }
      }
      axis(1, at = seq_along(ps), labels = sprintf("%.2f", ps), tick = FALSE, cex.axis = 0.78)
      axis(2, at = seq_along(psis), labels = sprintf("%.2f", psis), tick = FALSE, las = 1, cex.axis = 0.78)
      box(col = "#4D4D4D")
      mtext(sprintf("%d surveys, %d sites", k, n_sites), side = 3, line = 0.25, cex = 0.72)
      if (k == ks[1]) mtext("Occupancy (psi)", side = 2, line = 2.15, cex = 0.72)
      if (mode == modes[n_row]) mtext("Detection (p)", side = 1, line = 1.85, cex = 0.72)
    }
  }
  par(mar = c(3.3, 0.2, 2.1, 0.4))
  draw_legend(colors, zlim, legend, fmt)
  mtext(title, side = 3, outer = TRUE, font = 2, cex = 1.02, line = 0.55)
  mtext(footer, side = 1, outer = TRUE, cex = 0.68, line = 0.7)
}

symmetric_limit <- function(x, floor_value = 0.05) {
  x <- abs(x[is.finite(x)])
  if (!length(x)) return(0.2)
  cap <- max(floor_value, max(x))
  cap
}

make_figures <- function(root, profile) {
  summary_path <- file.path(root, "results", sprintf("%s_summary.csv", profile))
  if (!file.exists(summary_path)) stop("Missing ", summary_path)
  df <- utils::read.csv(summary_path, stringsAsFactors = FALSE)
  fig_dir <- file.path(root, "figures")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  bias_lim <- symmetric_limit(df$mle_bias)
  draw_heatmaps(
    df, "mle_bias", file.path(fig_dir, "bias_heatmap.png"),
    title = "Bias of the occupancy estimate",
    footer = "Cell value is mean(estimate - true psi) over fits that returned a number. White is zero. Blue is too low, orange is too high. Gray means every fit failed.",
    palette = blue_orange, zlim = c(-bias_lim, bias_lim), fmt = "%.2f", legend = "Bias"
  )

  naive_lim <- symmetric_limit(c(df$naive_bias, df$mle_bias))
  draw_heatmaps(
    df, "naive_bias", file.path(fig_dir, "naive_bias_heatmap.png"),
    title = "Bias of naive occupancy (sites with at least one detection)",
    footer = "Naive occupancy estimates psi times the chance of at least one detection, so it sits below the truth when detection is imperfect. Same blue-orange scale idea: blue is too low.",
    palette = blue_orange, zlim = c(-naive_lim, naive_lim), fmt = "%.2f", legend = "Bias"
  )

  draw_heatmaps(
    df, "coverage", file.path(fig_dir, "coverage_heatmap.png"),
    title = "Coverage of the 95% interval for occupancy",
    footer = "Share of replicates whose logit Wald interval contained the true occupancy. A fit with no interval counts as a miss. Nominal coverage is 0.95.",
    palette = viridis_pal, zlim = c(0, 1), fmt = "%.2f", legend = "Coverage"
  )

  rmse_max <- max(0.05, max(df$mle_rmse, na.rm = TRUE))
  draw_heatmaps(
    df, "mle_rmse", file.path(fig_dir, "rmse_heatmap.png"),
    title = "RMSE of the occupancy estimate",
    footer = "Root mean squared error of estimates that returned a number, on the probability scale. Darker blue is a larger error. Gray means every fit failed.",
    palette = blues_pal, zlim = c(0, rmse_max), fmt = "%.2f", legend = "RMSE"
  )

  draw_heatmaps(
    df, "pct_boundary", file.path(fig_dir, "boundary_heatmap.png"),
    title = "How often the fit hits the boundary or fails",
    footer = "Share of replicates where the fit failed, or where estimated occupancy was 0.99 or higher. Darker blue means this happened more often.",
    palette = blues_pal, zlim = c(0, 1), fmt = "%.2f", legend = "Rate"
  )

  community_path <- file.path(root, "results", sprintf("%s_community.csv", profile))
  if (file.exists(community_path)) {
    draw_community(utils::read.csv(community_path, stringsAsFactors = FALSE),
                   file.path(fig_dir, "community_rmse.png"))
  }
  invisible(fig_dir)
}

draw_community <- function(df, path) {
  modes <- unique(df$site_mode)
  ks <- sort(unique(df$n_surveys))
  n_row <- length(modes)
  n_col <- length(ks)
  width <- 3.4 * n_col + 1.4
  height <- 3.3 * n_row + 1.2
  open_png(path, width, height)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mfrow = c(n_row, n_col), oma = c(3.4, 0.6, 2.8, 0.5),
      mar = c(4.6, 4.2, 2.3, 0.8), mgp = c(2.4, 0.6, 0),
      bg = "white", family = "sans")
  ymax <- max(df$rmse, na.rm = TRUE) * 1.18
  if (!is.finite(ymax) || ymax <= 0) ymax <- 1
  p_true <- df$p[1]
  for (mode in modes) {
    n_sites <- df$n_sites[df$site_mode == mode][1]
    for (k in ks) {
      sub <- df[df$site_mode == mode & df$n_surveys == k, ]
      single <- sub[sub$estimator == "single", ]
      comm <- sub[sub$estimator == "community", ]
      single <- single[order(single$psi), ]
      comm <- comm[order(comm$psi), ]
      plot(single$psi, single$rmse, type = "b", pch = 16, col = "#0072B2", lwd = 2,
           ylim = c(0, ymax), xlim = range(df$psi),
           xlab = "True occupancy", ylab = "RMSE",
           main = sprintf("%d surveys, %d sites", k, n_sites), cex.main = 0.9)
      lines(comm$psi, comm$rmse, type = "b", pch = 17, col = "#E69F00", lwd = 2)
      if (mode == modes[1] && k == ks[1]) {
        legend("topright", c("Single species", "Shared detection"),
               col = c("#0072B2", "#E69F00"), pch = c(16, 17), lwd = 2, bty = "n", cex = 0.75)
      }
    }
  }
  mtext(
    sprintf("Rare versus common species at shared detection p = %.2f", p_true),
    side = 3, outer = TRUE, font = 2, cex = 1.02, line = 0.6
  )
  mtext(
    "RMSE of occupancy. The community fit shares one detection probability and does not shrink occupancy.",
    side = 1, outer = TRUE, cex = 0.7, line = 0.55
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  profile <- if (length(args) >= 1L && nzchar(args[1L])) args[1L] else "demo"
  ca <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", ca[grep("^--file=", ca)])
  root <- if (length(file_arg) >= 1L && nzchar(file_arg[1L])) {
    normalizePath(file.path(dirname(file_arg[1L]), ".."), mustWork = TRUE)
  } else {
    normalizePath(getwd(), mustWork = TRUE)
  }
  make_figures(root, profile)
}
