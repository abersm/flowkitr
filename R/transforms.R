# Low-level transform functions ---------------------------------------------

.apply_vec <- function(x, f) .keep_shape(f(as.numeric(x)), x)

#' Logicle transformation
#'
#' Logicle scale as defined in the Gating-ML 2.0 specification (Moore & Parks, 2012). Vectorized over `x`; matrix shape is kept
#' @param x Numeric vector or matrix
#' @param t Top of the linear scale (e.g. `262144`)
#' @param m Number of decades the logarithmic part approaches at the high end
#' @param w Approximate number of decades in the linear region
#' @param a Additional number of negative decades
#' @returns Numeric vector or matrix with same shape as `x`
#' @export
logicle <- function(x, t = 262144, m = 4.5, w = 0.5, a = 0) {
  .apply_vec(x, function(z) .Call(C_logicle, z, as.numeric(t), as.numeric(w), as.numeric(m), as.numeric(a), FALSE, FALSE))
}

#' @rdname logicle
#' @export
logicle_inverse <- function(x, t = 262144, m = 4.5, w = 0.5, a = 0) {
  .apply_vec(x, function(z) .Call(C_logicle, z, as.numeric(t), as.numeric(w), as.numeric(m), as.numeric(a), TRUE, FALSE))
}

#' Hyperlog transformation
#'
#' Hyperlog scale as defined in the Gating-ML 2.0 specification (Bagwell, 2005)
#' @inheritParams logicle
#' @returns Numeric vector or matrix with same shape as `x`
#' @export
hyperlog <- function(x, t = 262144, m = 4.5, w = 0.5, a = 0) {
  .apply_vec(x, function(z) .Call(C_logicle, z, as.numeric(t), as.numeric(w), as.numeric(m), as.numeric(a), FALSE, TRUE))
}

#' @rdname hyperlog
#' @export
hyperlog_inverse <- function(x, t = 262144, m = 4.5, w = 0.5, a = 0) {
  .apply_vec(x, function(z) .Call(C_logicle, z, as.numeric(t), as.numeric(w), as.numeric(m), as.numeric(a), TRUE, TRUE))
}

#' Parametrized inverse hyperbolic sine transformation
#'
#' @inheritParams logicle
#' @returns Numeric vector or matrix with same shape as `x`
#' @export
asinh_transform <- function(x, t, m, a) {
  z <- log(10)
  pre_scale <- sinh(m*z)/t
  transpose <- a*z
  divisor <- (m + a)*z
  (asinh(x*pre_scale) + transpose)/divisor
}

#' @rdname asinh_transform
#' @export
asinh_inverse <- function(x, t, m, a) {
  z <- log(10)
  pre_scale <- sinh(m*z)/t
  transpose <- a*z
  divisor <- (m + a)*z
  sinh(x*divisor - transpose)/pre_scale
}

#' Parametrized logarithmic transformation
#'
#' `(1/m)*log10(x/t) + 1`
#' @inheritParams logicle
#' @returns Numeric vector or matrix with same shape as `x`. Values <= 0 return `NaN` or `-Inf`
#' @export
log_transform <- function(x, t, m) suppressWarnings((1/m)*log10(x/t) + 1)

#' @rdname log_transform
#' @export
log_inverse <- function(x, t, m) t*(10^((x - 1)*m))

#' Linear interpolation matching `scipy.interpolate.interp1d`
#' @noRd
.interp1d <- function(x, xp, yp, left, right) {
  n <- length(xp)
  xv <- as.numeric(x)
  k <- findInterval(xv, xp, left.open = TRUE)
  k[k < 1L] <- 1L
  k[k > n - 1L] <- n - 1L
  x_lo <- xp[k]
  x_hi <- xp[k + 1L]
  y_lo <- yp[k]
  y_hi <- yp[k + 1L]
  slope <- (y_hi - y_lo)/(x_hi - x_lo)
  out <- slope*(xv - x_lo) + y_lo
  idx <- !is.na(xv)
  out[idx & xv < xp[1L]] <- left
  out[idx & xv > xp[n]] <- right
  .keep_shape(out, x)
}

#' Generate FlowJo compatible biex lookup table
#'
#' Ported from FlowKit (originally from the cytolib library, a port of FlowJo's legacy Java code)
#' @param channel_range Maximum positive value of the output range
#' @param pos Number of decades
#' @param neg Number of extra negative decades
#' @param width_basis Controls how much of the input range is compressed in the linear region near zero
#' @param max_value Maximum input value to scale
#' @returns List with "x" (input values) and "y" (output values)
#' @export
generate_biex_lut <- function(
    channel_range = 4096,
    pos = 4.418540,
    neg = 0,
    width_basis = -10,
    max_value = 262144.000029) {
  ln10 <- log(10)
  decades <- pos
  width <- log10(-width_basis)
  decades <- decades - width/2
  extra <- neg
  if (extra < 0) extra <- 0
  extra <- extra + width/2
  zero_point <- trunc((extra*channel_range)/(extra + decades))
  zero_point <- trunc(min(zero_point, channel_range/2))
  if (zero_point > 0) decades <- extra*channel_range/zero_point
  width <- width/(2*decades)
  positive_range <- ln10*decades
  minimum <- max_value/exp(positive_range)
  negative_range <- .Call(C_wsp_log_root, positive_range, width)
  n_points <- channel_range + 1
  values <- seq.int(from = 0, length.out = n_points)
  positive <- exp(values/n_points*positive_range)
  negative <- exp(values/n_points*-negative_range)
  s <- exp((positive_range + negative_range)*(width + extra/decades))
  negative <- negative*s
  zp <- zero_point + 1
  s <- positive[zp] - negative[zp]
  idx <- zp:n_points
  positive[idx] <- positive[idx] - negative[idx]
  positive[idx] <- minimum*(positive[idx] - s)
  if (zero_point > 0) {
    j <- seq.int(from = 0, length.out = zero_point)
    positive[j + 1] <- -positive[2*zero_point - j + 1]
  }
  list(x = positive, y = values)
}

# Classes -------------------------------------------------------------------

#' Transform base class
#'
#' Abstract base class for all transforms. Every transform has an `$apply(events)` method and most have `$inverse(events)`. `events` may be a numeric vector or matrix; the shape is preserved
#' @export
Transform <- R6::R6Class(
  "Transform",
  inherit = FKObject,
  public = list(
    dimensions = NULL,
    initialize = function() {
      self$dimensions <- character(0)
    },
    apply = function(events) Stop("'apply' is not implemented for the Transform base class")
  )
)

#' Ratio transformation
#'
#' Gating-ML 2.0 ratio transformation: `A*((x - B)/(y - C))`. Applied to a [Sample] (uses its raw events). There is no inverse
#' @section Methods:
#' * `$new(dim_ids, param_a, param_b, param_c)`: `dim_ids` is a length 2 character vector of PnN labels (numerator, denominator)
#' * `$apply(sample)`: Numeric vector of ratio values
#' @export
RatioTransform <- R6::R6Class(
  "RatioTransform",
  inherit = Transform,
  public = list(
    param_a = NULL,
    param_b = NULL,
    param_c = NULL,
    initialize = function(dim_ids, param_a, param_b, param_c) {
      if (length(dim_ids) != 2L) Stop(sprintf("RatioTransform takes exactly 2 dimension IDs but received %i", length(dim_ids)))
      self$dimensions <- as.character(dim_ids)
      self$param_a <- param_a
      self$param_b <- param_b
      self$param_c <- param_c
    },
    print = function(...) {
      cat(sprintf("RatioTransform(%s / %s, a: %s, b: %s, c: %s)\n", self$dimensions[1L], self$dimensions[2L], self$param_a, self$param_b, self$param_c))
      invisible(self)
    },
    apply = function(sample) {
      if (!inherits(sample, "Sample")) Stop("RatioTransform must be applied to a Sample instance")
      events <- sample$get_events(source = "raw")
      x <- events[, match(self$dimensions[1L], sample$pnn_labels)]
      y <- events[, match(self$dimensions[2L], sample$pnn_labels)]
      self$param_a*((x - self$param_b)/(y - self$param_c))
    }
  )
)

#' Linear transformation
#'
#' Gating-ML 2.0 linear transformation: `(x + A)/(T + A)`
#' @section Methods:
#' * `$new(param_t, param_a)`
#' * `$apply(events)`, `$inverse(events)`
#' @export
LinearTransform <- R6::R6Class(
  "LinearTransform",
  inherit = Transform,
  public = list(
    param_t = NULL,
    param_a = NULL,
    initialize = function(param_t, param_a) {
      super$initialize()
      self$param_a <- param_a
      self$param_t <- param_t
    },
    print = function(...) {
      cat(sprintf("LinearTransform(t: %s, a: %s)\n", self$param_t, self$param_a))
      invisible(self)
    },
    apply = function(events) (events + self$param_a)/(self$param_t + self$param_a),
    inverse = function(events) (events*(self$param_t + self$param_a)) - self$param_a
  )
)

#' Logarithmic transformation
#'
#' Gating-ML 2.0 log transformation: `(1/M)*log10(x/T) + 1`
#' @section Methods:
#' * `$new(param_t, param_m)`
#' * `$apply(events)`, `$inverse(events)`
#' @export
LogTransform <- R6::R6Class(
  "LogTransform",
  inherit = Transform,
  public = list(
    param_t = NULL,
    param_m = NULL,
    initialize = function(param_t, param_m) {
      super$initialize()
      self$param_m <- param_m
      self$param_t <- param_t
    },
    print = function(...) {
      cat(sprintf("LogTransform(t: %s, m: %s)\n", self$param_t, self$param_m))
      invisible(self)
    },
    apply = function(events) log_transform(events, self$param_t, self$param_m),
    inverse = function(events) log_inverse(events, self$param_t, self$param_m)
  )
)

#' Hyperlog transformation
#'
#' Gating-ML 2.0 Hyperlog transformation
#' @section Methods:
#' * `$new(param_t, param_w, param_m, param_a)`
#' * `$apply(events)`, `$inverse(events)`
#' @export
HyperlogTransform <- R6::R6Class(
  "HyperlogTransform",
  inherit = Transform,
  public = list(
    param_t = NULL,
    param_w = NULL,
    param_m = NULL,
    param_a = NULL,
    initialize = function(param_t, param_w, param_m, param_a) {
      super$initialize()
      self$param_a <- param_a
      self$param_m <- param_m
      self$param_t <- param_t
      self$param_w <- param_w
    },
    print = function(...) {
      cat(sprintf("HyperlogTransform(t: %s, w: %s, m: %s, a: %s)\n", self$param_t, self$param_w, self$param_m, self$param_a))
      invisible(self)
    },
    apply = function(events) hyperlog(events, t = self$param_t, m = self$param_m, w = self$param_w, a = self$param_a),
    inverse = function(events) hyperlog_inverse(events, t = self$param_t, m = self$param_m, w = self$param_w, a = self$param_a)
  )
)

#' Logicle transformation
#'
#' Gating-ML 2.0 Logicle transformation (Moore & Parks, 2012)
#' @section Methods:
#' * `$new(param_t, param_w, param_m, param_a)`
#' * `$apply(events)`, `$inverse(events)`
#' @export
LogicleTransform <- R6::R6Class(
  "LogicleTransform",
  inherit = Transform,
  public = list(
    param_t = NULL,
    param_w = NULL,
    param_m = NULL,
    param_a = NULL,
    initialize = function(param_t, param_w, param_m, param_a) {
      super$initialize()
      self$param_a <- param_a
      self$param_m <- param_m
      self$param_t <- param_t
      self$param_w <- param_w
    },
    print = function(...) {
      cat(sprintf("LogicleTransform(t: %s, w: %s, m: %s, a: %s)\n", self$param_t, self$param_w, self$param_m, self$param_a))
      invisible(self)
    },
    apply = function(events) logicle(events, t = self$param_t, m = self$param_m, w = self$param_w, a = self$param_a),
    inverse = function(events) logicle_inverse(events, t = self$param_t, m = self$param_m, w = self$param_w, a = self$param_a)
  )
)

#' Inverse hyperbolic sine transformation
#'
#' Gating-ML 2.0 parametrized arcsinh transformation
#' @section Methods:
#' * `$new(param_t, param_m, param_a)`
#' * `$apply(events)`, `$inverse(events)`
#' @export
AsinhTransform <- R6::R6Class(
  "AsinhTransform",
  inherit = Transform,
  public = list(
    param_t = NULL,
    param_m = NULL,
    param_a = NULL,
    initialize = function(param_t, param_m, param_a) {
      super$initialize()
      self$param_a <- param_a
      self$param_m <- param_m
      self$param_t <- param_t
    },
    print = function(...) {
      cat(sprintf("AsinhTransform(t: %s, m: %s, a: %s)\n", self$param_t, self$param_m, self$param_a))
      invisible(self)
    },
    apply = function(events) asinh_transform(events, self$param_t, self$param_m, self$param_a),
    inverse = function(events) asinh_inverse(events, self$param_t, self$param_m, self$param_a)
  )
)

#' FlowJo logarithmic transformation
#'
#' Log transform as implemented in FlowJo 10: values below `offset` are set to `offset`, then `(log10(x) - log10(offset))/decades`
#' @section Methods:
#' * `$new(offset, decades)`
#' * `$apply(events)`
#' @export
WSPLogTransform <- R6::R6Class(
  "WSPLogTransform",
  inherit = Transform,
  public = list(
    offset = NULL,
    decades = NULL,
    initialize = function(offset, decades) {
      super$initialize()
      self$offset <- offset
      self$decades <- decades
    },
    print = function(...) {
      cat(sprintf("WSPLogTransform(offset: %s, decades: %s)\n", self$offset, self$decades))
      invisible(self)
    },
    apply = function(events) {
      out <- events
      out[!is.na(out) & out < self$offset] <- self$offset
      1/self$decades*(log10(out) - log10(self$offset))
    },
    inverse = function(events) 10^(events*self$decades + log10(self$offset))
  )
)

#' FlowJo biex transformation
#'
#' Biex transform as implemented in FlowJo 10, applied through a lookup table exactly like FlowJo. Output is on a 0 to 4096 scale
#' @section Methods:
#' * `$new(negative = 0, width = -10, positive = 4.418540, max_value = 262144.000029)`
#' * `$apply(events)`, `$inverse(events)`
#' @export
WSPBiexTransform <- R6::R6Class(
  "WSPBiexTransform",
  inherit = Transform,
  public = list(
    negative = NULL,
    width = NULL,
    positive = NULL,
    max_value = NULL,
    initialize = function(negative = 0, width = -10, positive = 4.418540, max_value = 262144.000029) {
      super$initialize()
      self$negative <- negative
      self$width <- width
      self$positive <- positive
      self$max_value <- max_value
      private$lut <- generate_biex_lut(neg = negative, width_basis = width, pos = positive, max_value = max_value)
    },
    print = function(...) {
      cat(sprintf("WSPBiexTransform(width: %s, neg: %s, pos: %s, top: %s)\n", self$width, self$negative, self$positive, self$max_value))
      invisible(self)
    },
    apply = function(events) {
      lut <- private$lut
      .interp1d(events, lut$x, lut$y, min(lut$y), max(lut$y))
    },
    inverse = function(events) {
      lut <- private$lut
      .interp1d(events, lut$y, lut$x, min(lut$x), max(lut$x))
    }
  ),
  private = list(lut = NULL)
)

#' Test whether an object is a flowkitr transform
#' @param x Object
#' @returns Length 1 logical vector
#' @export
is_transform <- function(x) inherits(x, "Transform")
