# Info ----------------------------------------------------------------------

.LINE_COLOR_DEFAULT <- "#1F77B4"
.LINE_COLOR_CONTRAST <- "#73D587"
.LINE_WIDTH_DEFAULT <- 1
.FILL_COLOR_DEFAULT <- "#00FF00"
.FILL_ALPHA_DEFAULT <- 0.08

#' FlowKit's density color palette (256 colors, dark blue to red)
#'
#' @noRd
.HEAT_PALETTE <- c(
  "#000020", "#000021", "#000022", "#000023", "#000024", "#000025", "#000026", "#000027", "#000028", "#000029", "#00002A",
  "#00002B", "#00002C", "#00002D", "#00002E", "#00002F", "#000030", "#000031", "#000032", "#000033", "#000034", "#000035",
  "#000036", "#000037", "#000038", "#00003A", "#00003C", "#00003F", "#000042", "#000045", "#000048", "#00004B", "#00004E",
  "#000151", "#000254", "#000357", "#00045A", "#00045D", "#000560", "#000662", "#000964", "#000C66", "#000F68", "#00126A",
  "#00166D", "#001A6F", "#001E72", "#002274", "#002677", "#002A79", "#002E7B", "#00327E", "#003680", "#003A83", "#003E85",
  "#004287", "#00468A", "#004A8C", "#004E8E", "#005290", "#005692", "#005A94", "#005E96", "#006298", "#006699", "#006A9A",
  "#006F9B", "#00749C", "#007A9D", "#00809E", "#00869F", "#008CA0", "#0091A1", "#0096A2", "#009AA3", "#009EA4", "#00A2A5",
  "#00A6A6", "#00AAA5", "#00ADA4", "#00B0A2", "#00B2A0", "#00B49D", "#00B69A", "#00B797", "#00B894", "#00B991", "#00BA8E",
  "#00BB8B", "#00BC88", "#00BD85", "#00BE82", "#00BF7F", "#00C07C", "#00C179", "#00C276", "#00C373", "#00C470", "#00C56D",
  "#00C56A", "#00C667", "#00C764", "#00C860", "#00C95B", "#00CA55", "#00CB4E", "#00CB47", "#00CC40", "#00CD39", "#00CE32",
  "#00CE2B", "#00CF24", "#02D01F", "#07D11A", "#0CD116", "#12D212", "#17D20E", "#1CD30A", "#22D406", "#27D402", "#2DD500",
  "#34D500", "#3AD600", "#41D600", "#48D700", "#4ED700", "#55D800", "#5CD800", "#62D900", "#68D900", "#6EDA00", "#74DA00",
  "#7ADA00", "#7FDB00", "#85DB00", "#8BDC00", "#90DC00", "#95DC00", "#9ADD00", "#9EDD00", "#A3DD00", "#A8DE00", "#ACDE00",
  "#B1DE00", "#B4DE00", "#B6DF00", "#B8DF00", "#BADF00", "#BCDF00", "#BEDF00", "#C0DF00", "#C2DF00", "#C4DF00", "#C5DF00",
  "#C7E000", "#C9E000", "#CBE000", "#CCE000", "#CEE000", "#D0E000", "#D2DF00", "#D3DE00", "#D5DD00", "#D7DB00", "#D9DA00",
  "#DBD900", "#DCD800", "#DED600", "#DFD500", "#DFD300", "#DFD100", "#E0CF00", "#E0CD00", "#E0CC00", "#E0CA00", "#E1C800",
  "#E1C600", "#E1C500", "#E1C300", "#E1C100", "#E1C000", "#E1BE00", "#E1BC00", "#E1BB00", "#E1B900", "#E1B700", "#E1B600",
  "#E1B400", "#E1B200", "#E1B100", "#E1AF00", "#E1AE00", "#E1AC00", "#E1AA00", "#E1A900", "#E1A700", "#E1A500", "#E1A400",
  "#E1A200", "#E1A000", "#E19F00", "#E09D00", "#E09B00", "#E09900", "#E09800", "#E09600", "#E09400", "#E09300", "#E09100",
  "#E08F00", "#E08E00", "#E08C00", "#E08A00", "#E08900", "#E08700", "#DF8500", "#DF8400", "#DF8200", "#DF8000", "#DF7F00",
  "#DF7D00", "#DF7B00", "#DF7900", "#DF7800", "#DE7600", "#DE7400", "#DD7200", "#DC7000", "#DC6E00", "#DB6C00", "#DA6A00",
  "#DA6800", "#D76200", "#D45B00", "#D05300", "#CD4C00", "#CA4500", "#C63E00", "#C33700", "#C03000", "#BC2A00", "#B72400",
  "#B31F00", "#AE1900", "#AA1300", "#A50E00", "#A10800", "#9D0200", "#990200", "#950100", "#920100", "#8E0100", "#8B0000",
  "#870000", "#840000", "#800000"
)

.heat_palette <- function() .HEAT_PALETTE

.pkg_required <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) Stop(sprintf("Package '%s' is required for this function. Install it with install.packages('%s')", pkg, pkg))
}

# Helpers -------------------------------------------------------------------

.calculate_extent <- function(x, d_min = NULL, d_max = NULL, pad = 0) {
  rng <- range(x, na.rm = TRUE)
  pad_d <- max(abs(rng))*pad
  c(d_min %||% (rng[1L] - pad_d), d_max %||% (rng[2L] + pad_d))
}

#' Bilinear interpolation of a grid at points (like `scipy.interpolate.interpn`)
#'
#' @noRd
.interp_grid <- function(gx, gy, z, x, y) {
  out <- rep_len(NA_real_, length(x))
  nx <- length(gx)
  ny <- length(gy)
  ok <- x >= gx[1L] & x <= gx[nx] & y >= gy[1L] & y <= gy[ny]
  ok[is.na(ok)] <- FALSE
  if (!any(ok)) return(out)
  if (nx < 2L || ny < 2L) {
    out[ok] <- z[1L]
    return(out)
  }
  i <- pmin(findInterval(x[ok], gx, rightmost.closed = TRUE), nx - 1L)
  j <- pmin(findInterval(y[ok], gy, rightmost.closed = TRUE), ny - 1L)
  tx <- (x[ok] - gx[i])/(gx[i + 1L] - gx[i])
  ty <- (y[ok] - gy[j])/(gy[j + 1L] - gy[j])
  out[ok] <- z[cbind(i, j)]*(1 - tx)*(1 - ty) + z[cbind(i + 1L, j)]*tx*(1 - ty) + z[cbind(i, j + 1L)]*(1 - tx)*ty + z[cbind(i + 1L, j + 1L)]*tx*ty
  out
}

#' Density of each point from a 2D histogram (FlowKit's density coloring)
#'
#' @noRd
.point_density <- function(x, y, x_min, x_max, y_min, y_max, bin_width = 4) {
  bin_count <- as.integer(1/(bin_width*0.003))
  x_rng <- range(x)
  y_rng <- range(y)
  x_bins <- max(1L, as.integer(diff(x_rng)/(x_max - x_min)*bin_count))
  y_bins <- max(1L, as.integer(diff(y_rng)/(y_max - y_min)*bin_count))
  x_edges <- seq(x_rng[1L] - diff(x_rng)/x_bins, x_rng[2L] + diff(x_rng)/x_bins, length.out = x_bins + 1L)
  y_edges <- seq(y_rng[1L] - diff(y_rng)/y_bins, y_rng[2L] + diff(y_rng)/y_bins, length.out = y_bins + 1L)
  if (diff(range(x_edges)) == 0 || diff(range(y_edges)) == 0) return(rep_len(0, length(x)))
  xi <- findInterval(x, x_edges, rightmost.closed = TRUE, all.inside = TRUE)
  yi <- findInterval(y, y_edges, rightmost.closed = TRUE, all.inside = TRUE)
  counts <- matrix(tabulate(xi + (yi - 1L)*x_bins, nbins = x_bins*y_bins), nrow = x_bins)
  gx <- (x_edges[-1L] + x_edges[-length(x_edges)])/2
  gy <- (y_edges[-1L] + y_edges[-length(y_edges)])/2
  z <- .interp_grid(gx, gy, counts, x, y)
  z[is.na(z)] <- 0
  z
}

.gate_overlay_layers <- function(layers) layers

# Plot functions ------------------------------------------------------------

#' Histogram plot
#'
#' @param x Numeric vector
#' @param x_label X axis label
#' @param bins Number of bins. If `NULL` (default), the square root rule is used
#' @param title Optional plot title
#' @param x_range Optional length 2 numeric vector for the x axis limits (does not filter data)
#' @returns ggplot object
#' @export
plot_histogram <- function(x, x_label = "x", bins = NULL, title = NULL, x_range = NULL) {
  x <- x[is.finite(x)]
  bins <- bins %||% max(1L, ceiling(sqrt(length(x))))
  rng <- if (length(x) > 0L) range(x) else c(0, 1)
  if (rng[1L] == rng[2L]) rng <- rng + c(-0.5, 0.5)
  edges <- seq(rng[1L], rng[2L], length.out = bins + 1L)
  counts <- tabulate(findInterval(x, edges, rightmost.closed = TRUE, all.inside = TRUE), nbins = bins)
  df <- data.frame(left = edges[-length(edges)], right = edges[-1L], count = counts)
  p <- ggplot2::ggplot(df) +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = .data$left,
        xmax = .data$right,
        ymin = 0,
        ymax = .data$count
      ),
      fill = .LINE_COLOR_DEFAULT,
      alpha = 0.5
    ) +
    ggplot2::labs(
      x = x_label,
      y = "Event Count",
      title = title
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.04))
    ) +
    .theme_fk()
  if (!is.null(x_range)) {
    p <- p + ggplot2::coord_cartesian(xlim = x_range)
  }
  p
}

#' Scatter plot with optional density coloring
#'
#' Points are colored by local density (like a heat map) using FlowKit's algorithm: a 2D histogram interpolated at each point
#' @param x,y Numeric vectors
#' @param x_label,y_label Axis labels
#' @param event_mask Optional logical vector of events to plot. Takes precedence over `highlight_mask`
#' @param highlight_mask Optional logical vector of events to highlight; other events are light grey
#' @param x_min,x_max,y_min,y_max Axis limits. If `NULL`, the data range plus 2% padding is used
#' @param color_density If `TRUE` (default), color points by density
#' @param bin_width Bin size for density coloring, in units of point size. Default is `4`
#' @param title Optional plot title
#' @param point_size Point size. Default is `0.4`
#' @returns ggplot object
#' @export
plot_scatter <- function(
    x,
    y,
    x_label = NULL,
    y_label = NULL,
    event_mask = NULL,
    highlight_mask = NULL,
    x_min = NULL,
    x_max = NULL,
    y_min = NULL,
    y_max = NULL,
    color_density = TRUE,
    bin_width = 4,
    title = NULL,
    point_size = 0.4) {
  if (!is.null(event_mask)) {
    x <- x[event_mask]
    y <- y[event_mask]
    if (!is.null(highlight_mask)) {
      highlight_mask <- highlight_mask[event_mask]
    }
  }
  n <- length(x)
  if (n == 0L) {
    xr <- c(x_min %||% 0, x_max %||% 1)
    yr <- c(y_min %||% 0, y_max %||% 1)
    color_density <- FALSE
  } else {
    xr <- .calculate_extent(x, x_min, x_max, pad = 0.02)
    yr <- .calculate_extent(y, y_min, y_max, pad = 0.02)
  }
  pal <- .heat_palette()
  if (color_density && n > 1L) {
    z <- .point_density(x, y, xr[1L], xr[2L], yr[1L], yr[2L], bin_width = bin_width)
    ord <- order(z, method = "radix")
    x <- x[ord]
    y <- y[ord]
    z <- z[ord]
    if (!is.null(highlight_mask)) {
      highlight_mask <- highlight_mask[ord]
    }
    z_min <- min(z)
    z_max <- max(z)
    z_norm <- if (z_max - z_min == 0) rep_len(0, length(z)) else (z - z_min)/(z_max - z_min)
  } else {
    z_norm <- rep_len(0, length(x))
  }
  colors <- pal[as.integer(z_norm*255) + 1L]
  alpha <- rep_len(0.4, length(x))
  if (!is.null(highlight_mask)) {
    highlight_mask <- as.logical(highlight_mask)
    colors[!highlight_mask] <- "#D3D3D3"
    alpha[!highlight_mask] <- 0.3
    ord <- c(which(!highlight_mask), which(highlight_mask))
    x <- x[ord]
    y <- y[ord]
    colors <- colors[ord]
    alpha <- alpha[ord]
  }
  df <- data.frame(x = x, y = y, color = colors, alpha = alpha, stringsAsFactors = FALSE)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(
      mapping = ggplot2::aes(color = .data$color, alpha = .data$alpha),
      size = point_size,
      stroke = 0,
      shape = 16
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_alpha_identity() +
    ggplot2::coord_cartesian(
      xlim = xr,
      ylim = yr,
      expand = FALSE
    ) +
    ggplot2::labs(
      x = x_label,
      y = y_label,
      title = title
    ) +
    .theme_fk()
}

#' 2D Gaussian kernel density on a grid
#'
#' Full-covariance Gaussian KDE with Scott's bandwidth (like `scipy.stats.gaussian_kde`), computed on a grid via binning and FFT convolution
#' @param x,y Numeric vectors
#' @param grid_size Number of grid points per axis. Default is `200`
#' @param pad_factor Grid padding beyond the data, in bandwidths. Default is `3`
#' @returns List with "x", "y" (grid coordinates) and "z" (density matrix, `length(x)` rows)
#' @export
kde_2d <- function(x, y, grid_size = 200L, pad_factor = 3) {
  n <- length(x)
  data <- cbind(x, y)
  factor <- n^(-1/6)
  cov_k <- stats::cov(data)*factor^2
  bw <- sqrt(diag(cov_k))
  gx <- seq(min(x) - bw[1L]*pad_factor, max(x) + bw[1L]*pad_factor, length.out = grid_size)
  gy <- seq(min(y) - bw[2L]*pad_factor, max(y) + bw[2L]*pad_factor, length.out = grid_size)
  dx <- gx[2L] - gx[1L]
  dy <- gy[2L] - gy[1L]
  # Linear binning of the data onto the grid
  fx <- (x - gx[1L])/dx
  fy <- (y - gy[1L])/dy
  ix <- pmin(pmax(floor(fx), 0), grid_size - 2L)
  iy <- pmin(pmax(floor(fy), 0), grid_size - 2L)
  wx <- fx - ix
  wy <- fy - iy
  counts <- matrix(0, grid_size, grid_size)
  add <- function(ii, jj, w) {
    idx <- (ii + 1) + jj*grid_size
    s <- tapply(w, idx, sum)
    counts[as.integer(names(s))] <<- counts[as.integer(names(s))] + s
  }
  add(ix, iy, (1 - wx)*(1 - wy))
  add(ix + 1, iy, wx*(1 - wy))
  add(ix, iy + 1, (1 - wx)*wy)
  add(ix + 1, iy + 1, wx*wy)
  # Kernel on grid offsets
  inv <- solve(cov_k)
  z <- seq(-(grid_size - 1L), grid_size - 1L)
  ox <- z*dx
  oy <- z*dy
  q <- outer(ox^2*inv[1L, 1L], oy^2*inv[2L, 2L], "+") + 2*inv[1L, 2L]*outer(ox, oy)
  kern <- exp(-0.5*q)/(2*pi*sqrt(det(cov_k)))
  # FFT convolution with zero padding
  m <- 2L*grid_size - 1L
  size <- 2L^ceiling(log2(m + grid_size))
  pad <- function(a) {
    out <- matrix(0, size, size)
    out[seq_len(nrow(a)), seq_len(ncol(a))] <- a
    out
  }
  conv <- Re(stats::fft(stats::fft(pad(counts))*stats::fft(pad(kern)), inverse = TRUE))/(size*size)
  off <- grid_size - 1L
  idx <- seq_len(grid_size)
  z <- conv[off + idx, off + idx]/n
  z[z < 0] <- 0
  list(
    x = gx,
    y = gy,
    z = z
  )
}

.quantiles_to_levels <- function(z, quantiles) {
  v <- sort(as.vector(z), decreasing = TRUE)
  cum <- cumsum(v)/sum(v)
  idx <- findInterval(1 - quantiles, cum, left.open = TRUE) + 1L
  v[pmin(pmax(idx, 1L), length(v))]
}

#' Contour plot of 2D event density
#'
#' @inheritParams plot_scatter
#' @param plot_events If `TRUE`, also plot the events. Default is `FALSE`
#' @param fill If `TRUE`, fill the contours. Default is `FALSE`
#' @returns ggplot object
#' @export
plot_contours <- function(
    x,
    y,
    x_label = NULL,
    y_label = NULL,
    x_min = NULL,
    x_max = NULL,
    y_min = NULL,
    y_max = NULL,
    plot_events = FALSE,
    fill = FALSE,
    title = NULL) {
  kde <- kde_2d(x, y)
  quantiles <- round(seq(0.04, 1, length.out = 9L), 2)
  levels <- .quantiles_to_levels(kde$z, quantiles)
  xr <- c(x_min %||% min(kde$x), x_max %||% max(kde$x))
  yr <- c(y_min %||% min(kde$y), y_max %||% max(kde$y))
  p <- if (plot_events) {
    plot_scatter(x, y, x_label = x_label, y_label = y_label, x_min = xr[1L], x_max = xr[2L], y_min = yr[1L], y_max = yr[2L], title = title)
  } else {
    ggplot2::ggplot() +
      ggplot2::coord_cartesian(
        xlim = xr,
        ylim = yr,
        expand = FALSE
      ) +
      ggplot2::labs(
        x = x_label,
        y = y_label,
        title = title
      ) +
      .theme_fk()
  }
  pal <- .heat_palette()
  paths <- list()
  for (i in seq_along(levels)) {
    lines <- grDevices::contourLines(kde$x, kde$y, kde$z, levels = levels[i])
    for (k in seq_along(lines)) {
      paths[[length(paths) + 1L]] <- data.frame(
        x = lines[[k]]$x,
        y = lines[[k]]$y,
        group = sprintf("%i_%i", i, k),
        q = quantiles[i]
      )
    }
  }
  if (length(paths) == 0L) return(p)
  df <- do.call(rbind, paths)
  if (fill) {
    df$fill <- pal[as.integer(df$q*255) + 1L]
    df$alpha <- pmin(df$q*2, 1)
    p + ggplot2::geom_polygon(
      data = df,
      ggplot2::aes(
        x = .data$x,
        y = .data$y,
        group = .data$group,
        fill = .data$fill,
        alpha = .data$alpha
      ),
      color = NA
    ) +
      ggplot2::scale_fill_identity() +
      ggplot2::scale_alpha_identity()
  } else {
    p + ggplot2::geom_path(
      data = df,
      ggplot2::aes(
        x = .data$x,
        y = .data$y,
        group = .data$group
      ),
      color = .LINE_COLOR_DEFAULT,
      linewidth = 0.6
    )
  }
}

.theme_fk <- function() {
  ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, face = "italic"),
      panel.grid.minor = ggplot2::element_blank()
    )
}

# Gate overlays -------------------------------------------------------------

.render_polygon <- function(vertices) {
  v <- .as_vertex_matrix(vertices)
  ggplot2::geom_polygon(
    data = data.frame(x = v[, 1L], y = v[, 2L]),
    ggplot2::aes(x = .data$x, y = .data$y),
    fill = .FILL_COLOR_DEFAULT,
    alpha = .FILL_ALPHA_DEFAULT,
    color = .LINE_COLOR_CONTRAST,
    linewidth = .LINE_WIDTH_DEFAULT,
    inherit.aes = FALSE
  )
}

.render_ellipse <- function(center_x, center_y, covariance_matrix, distance_square, n = 200L) {
  e <- eigen(covariance_matrix, symmetric = TRUE)
  t <- seq(0, 2*pi, length.out = n)
  pts <- cbind(cos(t), sin(t)) %*% diag(sqrt(pmax(e$values, 0)*distance_square)) %*% t(e$vectors)
  .render_polygon(cbind(pts[, 1L] + center_x, pts[, 2L] + center_y))
}

.render_ranges <- function(dim_min, dim_max) {
  out <- list()
  vl <- c(dim_min[[1L]], dim_max[[1L]])
  if (length(vl) != 0L) {
    out <- c(out, list(ggplot2::geom_vline(xintercept = vl, color = .LINE_COLOR_DEFAULT, linewidth = .LINE_WIDTH_DEFAULT)))
  }
  ymin <- -Inf
  ymax <- Inf
  if (length(dim_min) > 1L) {
    hl <- c(dim_min[[2L]], dim_max[[2L]])
    if (length(hl) != 0L) {
      out <- c(out, list(ggplot2::geom_hline(yintercept = hl, color = .LINE_COLOR_DEFAULT, linewidth = .LINE_WIDTH_DEFAULT)))
    }
    ymin <- dim_min[[2L]] %||% -Inf
    ymax <- dim_max[[2L]] %||% Inf
  }
  box <- ggplot2::annotate(
    "rect",
    xmin = dim_min[[1L]] %||% -Inf,
    xmax = dim_max[[1L]] %||% Inf,
    ymin = ymin,
    ymax = ymax,
    fill = .FILL_COLOR_DEFAULT,
    alpha = .FILL_ALPHA_DEFAULT
  )
  c(out, list(box))
}

.render_rectangle <- function(dim_min, dim_max) {
  ggplot2::annotate(
    geom = "rect",
    xmin = dim_min[[1L]],
    xmax = dim_max[[1L]],
    ymin = dim_min[[2L]],
    ymax = dim_max[[2L]],
    fill = .FILL_COLOR_DEFAULT,
    alpha = .FILL_ALPHA_DEFAULT,
    color = .LINE_COLOR_DEFAULT,
    linewidth = .LINE_WIDTH_DEFAULT
  )
}

.render_dividers <- function(x_locs, y_locs) {
  out <- list()
  if (length(x_locs) != 0L) {
    out <- c(out, list(ggplot2::geom_vline(xintercept = x_locs, color = .LINE_COLOR_DEFAULT, linewidth = .LINE_WIDTH_DEFAULT)))
  }
  if (length(y_locs) != 0L) {
    out <- c(out, list(ggplot2::geom_hline(yintercept = y_locs, color = .LINE_COLOR_DEFAULT, linewidth = .LINE_WIDTH_DEFAULT)))
  }
  out
}

#' Plot a gate with its events
#'
#' Histogram for 1-dimension gates, scatter plot for 2-dimension gates, with the gate boundary overlaid. Only events in the parent gate (`event_mask`) are shown
#' @param gate_id List of gate name and gate path, e.g. `list("Live", c("root", "Singlets"))`
#' @param gating_strategy A [GatingStrategy]
#' @param sample A [Sample]
#' @param subsample_count Number of events to subsample. Default is `10000`
#' @param random_seed Random seed for subsampling. Default is `1`
#' @param event_mask Optional logical vector of events to include (e.g. parent gate membership)
#' @param x_min,x_max,y_min,y_max,color_density,bin_width See [plot_scatter()]
#' @param hist_bins Number of histogram bins for 1-dimension gates
#' @returns ggplot object
#' @export
plot_gate <- function(
    gate_id,
    gating_strategy,
    sample,
    subsample_count = 10000,
    random_seed = 1,
    event_mask = NULL,
    x_min = NULL,
    x_max = NULL,
    y_min = NULL,
    y_max = NULL,
    color_density = TRUE,
    bin_width = 4,
    hist_bins = NULL) {
  gate_name <- gate_id[[1L]]
  gate_path <- .as_gate_path(gate_id[[2L]])
  gate <- gating_strategy$get_gate(gate_name, gate_path = gate_path, sample_id = sample$id)
  if (inherits(gate, "BooleanGate")) Stop(sprintf("Plotting Boolean gates is not allowed (gate %s)", gate$gate_name))
  dims <- gate$dimensions
  dim_ids <- character(0)
  dim_is_ratio <- logical(0)
  dim_comp <- dim_min <- dim_max <- list()
  for (dim in dims) {
    if (inherits(dim, "RatioDimension")) {
      dim_ids <- c(dim_ids, dim$ratio_ref)
      dim_is_ratio <- c(dim_is_ratio, TRUE)
      dim_min[length(dim_min) + 1L] <- list(dim$min)
      dim_max[length(dim_max) + 1L] <- list(dim$max)
    } else if (inherits(dim, "QuadrantDivider")) {
      dim_ids <- c(dim_ids, dim$dimension_ref)
      dim_is_ratio <- c(dim_is_ratio, FALSE)
      dim_min[length(dim_min) + 1L] <- list(NULL)
      dim_max[length(dim_max) + 1L] <- list(NULL)
    } else {
      dim_ids <- c(dim_ids, dim$id)
      dim_is_ratio <- c(dim_is_ratio, FALSE)
      dim_min[length(dim_min) + 1L] <- list(dim$min)
      dim_max[length(dim_max) + 1L] <- list(dim$max)
    }
    dim_comp[length(dim_comp) + 1L] <- list(dim$compensation_ref)
  }
  n_dims <- length(dim_ids)
  if (n_dims > 2L) Stop("Plotting of gates with >2 dimensions is not supported")
  if (n_dims == 0L) Stop(sprintf("Gate %s appears to not reference any dimensions", gate_name))
  sample$subsample_events(subsample_count = subsample_count, random_seed = random_seed)
  events <- gating_strategy$preprocess_sample_events(sample, gate)
  is_sub <- seq_len(sample$event_count) %in% sample$subsample_indices
  idx <- if (is.null(event_mask)) is_sub else (event_mask & is_sub)
  labels <- pnn_labels <- character(0)
  for (i in seq_len(n_dims)) {
    if (dim_is_ratio[i]) {
      labels <- c(labels, dim_ids[i])
      pnn_labels <- c(pnn_labels, NA_character_)
      next
    }
    ch_idx <- match(dim_ids[i], sample$pnn_labels)
    if (is.na(ch_idx)) {
      ch_idx <- match(dim_ids[i], sample$pns_labels)
    }
    if (is.na(ch_idx)) {
      ch_idx <- match(dim_ids[i], gsub("/", "_", sample$pnn_labels, fixed = TRUE))
    }
    if (is.na(ch_idx)) {
      m <- gating_strategy$get_comp_matrix(dim_comp[[i]])
      k <- match(dim_ids[i], m$fluorochromes)
      if (is.na(k)) Stop(sprintf("%s not found in list of matrix fluorochromes", dim_ids[i]))
      ch_idx <- match(m$detectors[k], sample$pnn_labels)
    }
    pnn_labels <- c(pnn_labels, sample$pnn_labels[ch_idx])
    labels <- c(labels, .channel_label(sample, ch_idx))
  }
  x <- events[[dim_ids[1L]]][idx]
  p <- if (n_dims == 2L) {
    y <- events[[dim_ids[2L]]][idx]
    plot_scatter(x, y, x_label = labels[1L], y_label = labels[2L], x_min = x_min, x_max = x_max, y_min = y_min, y_max = y_max, color_density = color_density, bin_width = bin_width)
  } else {
    plot_histogram(x, labels[1L], bins = hist_bins)
  }
  if (inherits(gate, "PolygonGate")) {
    p <- p + .render_polygon(gate$vertices)
  } else if (inherits(gate, "EllipsoidGate")) {
    p <- p + .render_ellipse(gate$coordinates[1L], gate$coordinates[2L], gate$covariance_matrix, gate$distance_square)
  } else if (inherits(gate, "RectangleGate")) {
    has_null <- any(vapply(c(dim_min, dim_max), is.null, logical(1)))
    p <- if (has_null || n_dims == 1L) p + .render_ranges(dim_min, dim_max) else p + .render_rectangle(dim_min, dim_max)
  } else if (inherits(gate, "QuadrantGate")) {
    x_locs <- y_locs <- numeric(0)
    for (div in gate$dimensions) {
      if (identical(div$dimension_ref, pnn_labels[1L])) {
        x_locs <- c(x_locs, div$values)
      } else if (n_dims > 1L && identical(div$dimension_ref, pnn_labels[2L])) {
        y_locs <- c(y_locs, div$values)
      }
    }
    p <- p + .render_dividers(x_locs, y_locs)
  }
  sub_title <- paste(c(gate_path[-1L], gate_name), collapse = " > ")
  if (nchar(sub_title) > 72L) {
    sub_title <- paste0("...", substr(sub_title, nchar(sub_title) - 68L, nchar(sub_title)))
  }
  p + ggplot2::labs(title = sample$id, subtitle = sub_title)
}

# Sample plot methods -------------------------------------------------------

.plot_sample_channel <- function(
    sample,
    channel_label_or_number,
    source = "xform",
    subsample = TRUE,
    color_density = TRUE,
    bin_width = 4,
    event_mask = NULL,
    highlight_mask = NULL,
    x_min = NULL,
    x_max = NULL,
    y_min = NULL,
    y_max = NULL) {
  idx <- sample$get_channel_index(channel_label_or_number)
  y <- sample$get_channel_events(idx, source = source, subsample = subsample)
  if (subsample) {
    x <- sample$subsample_indices
    if (!is.null(event_mask)) {
      event_mask <- event_mask[sample$subsample_indices]
    }
    if (!is.null(highlight_mask)) {
      highlight_mask <- highlight_mask[sample$subsample_indices]
    }
  } else {
    x <- seq_len(sample$event_count)
  }
  p <- plot_scatter(
    x,
    y,
    x_label = "Events",
    y_label = .channel_label(sample, idx),
    event_mask = event_mask,
    highlight_mask = highlight_mask,
    x_min = x_min,
    x_max = x_max,
    y_min = y_min,
    y_max = y_max,
    color_density = color_density,
    bin_width = bin_width,
    title = sample$id
  ) +
    ggplot2::theme(aspect.ratio = 1/3)
  p
}

.plot_sample_contour <- function(
    sample,
    x_label_or_number,
    y_label_or_number,
    source = "xform",
    subsample = TRUE,
    plot_events = FALSE,
    fill = FALSE,
    x_min = NULL,
    x_max = NULL,
    y_min = NULL,
    y_max = NULL) {
  xi <- sample$get_channel_index(x_label_or_number)
  yi <- sample$get_channel_index(y_label_or_number)
  plot_contours(
    sample$get_channel_events(xi, source = source, subsample = subsample),
    sample$get_channel_events(yi, source = source, subsample = subsample),
    x_label = .channel_label(sample, xi),
    y_label = .channel_label(sample, yi),
    x_min = x_min,
    x_max = x_max,
    y_min = y_min,
    y_max = y_max,
    plot_events = plot_events,
    fill = fill,
    title = sample$id
  )
}

.plot_sample_scatter <- function(
    sample,
    x_label_or_number,
    y_label_or_number,
    source = "xform",
    subsample = TRUE,
    color_density = TRUE,
    bin_width = 4,
    event_mask = NULL,
    highlight_mask = NULL,
    x_min = NULL,
    x_max = NULL,
    y_min = NULL,
    y_max = NULL) {
  xi <- sample$get_channel_index(x_label_or_number)
  yi <- sample$get_channel_index(y_label_or_number)
  x <- sample$get_channel_events(xi, source = source, subsample = subsample)
  y <- sample$get_channel_events(yi, source = source, subsample = subsample)
  if (!is.null(highlight_mask) && subsample) {
    highlight_mask <- highlight_mask[sample$subsample_indices]
  }
  if (!is.null(event_mask)) {
    if (subsample) {
      event_mask <- event_mask[sample$subsample_indices]
    }
    if (sum(event_mask) == 0L) Stop("There are no events to plot for the specified options")
  }
  plot_scatter(
    x,
    y,
    x_label = .channel_label(sample, xi),
    y_label = .channel_label(sample, yi),
    event_mask = event_mask,
    highlight_mask = highlight_mask,
    x_min = x_min,
    x_max = x_max,
    y_min = y_min,
    y_max = y_max,
    color_density = color_density,
    bin_width = bin_width,
    title = sample$id
  )
}

.plot_sample_histogram <- function(
    sample,
    channel_label_or_number,
    source = "xform",
    subsample = FALSE,
    bins = NULL,
    data_min = NULL,
    data_max = NULL,
    x_range = NULL) {
  idx <- sample$get_channel_index(channel_label_or_number)
  x <- sample$get_channel_events(idx, source = source, subsample = subsample)
  if (!is.null(data_min)) {
    x <- x[x >= data_min]
  }
  if (!is.null(data_max)) {
    x <- x[x <= data_max]
  }
  plot_histogram(
    x,
    x_label = sample$pnn_labels[idx],
    bins = bins,
    title = sample$id,
    x_range = x_range
  )
}

.plot_sample_scatter_matrix <- function(
    sample,
    channel_labels_or_numbers = NULL,
    source = "xform",
    subsample = TRUE,
    event_mask = NULL,
    highlight_mask = NULL,
    color_density = FALSE) {
  channels <- if (is.null(channel_labels_or_numbers)) {
    sample$pnn_labels
  } else {
    unique(vapply(channel_labels_or_numbers, function(z) sample$pnn_labels[sample$get_channel_index(z)], character(1)))
  }
  channels <- channels[channels != "Time"]
  plots <- list()
  for (cy in channels) {
    for (cx in channels) {
      p <- if (cx == cy) {
        .plot_sample_histogram(sample, cx, source = source, subsample = subsample)
      } else {
        .plot_sample_scatter(sample, cx, cy, source = source, subsample = subsample, event_mask = event_mask, highlight_mask = highlight_mask, color_density = color_density)
      }
      plots[[length(plots) + 1L]] <- p +
        ggplot2::labs(title = NULL) +
        ggplot2::theme(
          axis.title = ggplot2::element_text(size = 7),
          axis.text = ggplot2::element_text(size = 6)
        )
    }
  }
  structure(list(plots = plots, ncol = length(channels)), class = "fk_plot_grid")
}

#' Print grid of ggplot objects
#'
#' @param x Object of class `fk_plot_grid`, returned by `Sample$plot_scatter_matrix()`
#' @param ... Ignored
#' @returns `x`, invisibly
#' @export
print.fk_plot_grid <- function(x, ...) {
  n <- length(x$plots)
  if (n == 0L) return(invisible(x))
  ncol <- x$ncol
  nrow <- ceiling(n/ncol)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
  for (i in seq_len(n)) {
    j <- i - 1L
    r <- j %/% ncol + 1L
    c <- j %% ncol + 1L
    print(x$plots[[i]], vp = grid::viewport(layout.pos.row = r, layout.pos.col = c))
  }
  grid::popViewport()
  invisible(x)
}
