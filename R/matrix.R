# Compensation helpers --------------------------------------------------------

#' Parse an FCS $SPILL/$SPILLOVER keyword value
#'
#' @param text Single string with the spillover value: the number of channels, the channel labels, then the matrix values row by row, all comma-separated
#' @returns List with "matrix" (numeric matrix) and "markers" (character vector of channel labels)
#' @export
get_spill <- function(text) {
  spill <- strsplit(text, ",", fixed = TRUE)[[1L]]
  n <- as.integer(spill[1L])
  list(
    matrix = matrix(as.numeric(gsub("\n", "", trimws(spill[-seq_len(n + 1L)]), fixed = TRUE)), nrow = n, ncol = n, byrow = TRUE),
    markers = gsub("\n", "", trimws(spill[seq_len(n) + 1L]), fixed = TRUE)
  )
}

.validate_channel_label_sets <- function(header_labels, fluoro_labels) {
  in_fcs_not_comp <- setdiff(fluoro_labels, header_labels)
  in_comp_not_fcs <- setdiff(header_labels, fluoro_labels)
  if (length(in_fcs_not_comp) == 0L && length(in_comp_not_fcs) == 0L) return(invisible(TRUE))
  msg <- "Matrix labels do not match given fluorescent labels"
  if (length(in_fcs_not_comp) != 0L) {
    msg <- paste(msg, "", "Labels in FCS file not found in comp matrix (null channels?):", paste(in_fcs_not_comp, collapse = ", "), "", "Null channels can be specified when creating a Sample instance", sep = "\n")
  }
  if (length(in_comp_not_fcs) != 0L) {
    msg <- paste(msg, "", "Labels in comp matrix not found in FCS file (wrong matrix chosen?):", paste(in_comp_not_fcs, collapse = ", "), sep = "\n")
  }
  Stop(msg)
}

.parse_multiline_matrix <- function(lines, fluoro_labels) {
  header <- NULL
  header_idx <- NA_integer_
  for (i in seq_along(lines)) {
    line <- sub("^#\\s*", "", lines[i])
    vals <- strsplit(line, "[\t,]")[[1L]]
    if (setequal(vals, fluoro_labels) && length(unique(vals)) == length(unique(fluoro_labels))) {
      header <- vals
      header_idx <- i
      break
    }
  }
  if (is.null(header)) Stop("Matrix labels do not match given fluorescent labels")
  n <- length(fluoro_labels)
  if (length(lines) < header_idx + n) Stop("Too few rows in compensation")
  rows <- lines[header_idx + seq_len(n)]
  out <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n)) {
    vals <- as.numeric(strsplit(rows[i], "[\t,]")[[1L]])
    n_vals <- length(vals)
    if (n_vals > n) Stop(sprintf("Too many values in line: %s", rows[i]))
    if (n_vals < n) Stop(sprintf("Too few values in line: %s", rows[i]))
    out[i, ] <- vals
  }
  list(
    matrix = out,
    header = header
  )
}

#' Parse compensation matrix from text, file, or numeric matrix
#'
#' Modified version of `flowutils.compensate.parse_compensation_matrix`. The result's first row holds the (1-based) channel numbers of the fluorescent channels
#' @param compensation Numeric matrix, path to a CSV/TSV file, or a string of matrix text. Text may be a multi-line CSV/TSV (with a header row of channel labels) or a single-line FCS spill value
#' @param channel_labels PnN labels in the order found in the FCS file
#' @param null_channels Optional PnN labels of null channels, which are ignored
#' @returns Numeric matrix with 1 more row than columns
#' @export
parse_compensation_matrix <- function(compensation, channel_labels, null_channels = NULL) {
  non_fluoro <- c("FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", "Time", null_channels)
  fluoro_indices <- which(!(channel_labels %in% non_fluoro))
  fluoro_labels <- channel_labels[fluoro_indices]
  if (is.character(compensation)) {
    matrix_text <- if (length(compensation) == 1L && file.exists(compensation) && !dir.exists(compensation)) {
      .read_text(compensation)
    } else {
      paste(compensation, collapse = "\n")
    }
    lines <- strsplit(matrix_text, "\r\n|\n|\r")[[1L]]
    if (length(lines) == 0L) Stop("Matrix text appears to be empty")
    parsed <- if (length(lines) == 1L) {
      z <- get_spill(lines)
      list(matrix = z$matrix, header = z$markers)
    } else {
      .parse_multiline_matrix(lines, fluoro_labels)
    }
    .validate_channel_label_sets(parsed$header, fluoro_labels)
    idx <- match(fluoro_labels, parsed$header)
    mat <- parsed$matrix[idx, idx, drop = FALSE]
    header_numbers <- fluoro_indices[match(parsed$header, fluoro_labels)]
    out <- rbind(header_numbers, mat)
  } else if (is.matrix(compensation) || is.data.frame(compensation)) {
    out <- as.matrix(compensation)
  } else {
    Stop("Compensation given is not a string or a numeric matrix")
  }
  n_out <- length(out)
  n <- length(fluoro_labels) + 1L
  if (n_out > n) Stop("Too many rows in compensation matrix")
  if (n_out < n) Stop("Too few rows in compensation matrix")
  dimnames(out) <- NULL
  out
}

#' Compensate event data with spillover matrix
#'
#' Solves `events %*% solve(spill_matrix)` for the fluorescent columns
#' @param event_data Numeric matrix of events
#' @param spill_matrix Square numeric spillover matrix (no header)
#' @param fluoro_indices Column indices (1-based) of `event_data` in the order of the matrix columns. If `NULL` (default), all columns are compensated
#' @returns Numeric matrix with same shape as `event_data`
#' @export
compensate <- function(event_data, spill_matrix, fluoro_indices = NULL) {
  out <- event_data
  sub <- if (is.null(fluoro_indices)) event_data else event_data[, fluoro_indices, drop = FALSE]
  comp <- t.default(solve(t.default(spill_matrix), t.default(sub)))
  if (is.null(fluoro_indices)) {
    out[] <- comp
  } else {
    out[, fluoro_indices] <- comp
  }
  out
}

#' Reverse compensation of event data
#'
#' @inheritParams compensate
#' @returns Numeric matrix with same shape as `event_data`
#' @export
inverse_compensate <- function(event_data, spill_matrix, fluoro_indices = NULL) {
  out <- event_data
  sub <- if (is.null(fluoro_indices)) event_data else event_data[, fluoro_indices, drop = FALSE]
  inv <- sub %*% spill_matrix
  if (is.null(fluoro_indices)) {
    out[] <- inv
  } else {
    out[, fluoro_indices] <- inv
  }
  out
}

#' Spectral compensation by ordinary least squares
#'
#' @param event_data Numeric matrix of events
#' @param spill_matrix Numeric matrix (true fluorochromes x detectors)
#' @param fluoro_indices Column indices (1-based) of the detectors in `event_data`, ordered like the matrix columns. The first `nrow(spill_matrix)` are the true detectors
#' @returns Numeric matrix with same shape as `event_data`
#' @export
compensate_spectral_ols <- function(event_data, spill_matrix, fluoro_indices = NULL) {
  out <- event_data
  sub <- if (is.null(fluoro_indices)) event_data else event_data[, fluoro_indices, drop = FALSE]
  comp <- t.default(qr.coef(qr(t.default(spill_matrix)), t.default(sub)))
  n_true <- nrow(spill_matrix)
  if (is.null(fluoro_indices)) {
    out[, seq_len(n_true)] <- comp
  } else {
    out[, fluoro_indices[seq_len(n_true)]] <- comp
  }
  out
}

# Classes -------------------------------------------------------------------

.check_detectors <- function(detectors, sample, what = "the Sample's fluorochromes") {
  fluoro <- sample$pnn_labels[sample$fluoro_indices]
  if (!all(detectors %in% fluoro)) Stop(sprintf("Detectors must be a subset of %s", what))
  match(detectors, sample$pnn_labels)
}

#' Compensation matrix
#'
#' Represents single compensation (spillover) matrix
#' @section Methods:
#' * `$new(spill_data_or_file, detectors, fluorochromes = NULL, null_channels = NULL)`: `spill_data_or_file` can be a numeric matrix, text of an FCS `$SPILL` value, CSV/TSV text, or a CSV/TSV file path. `detectors` are the PnN labels of the matrix channels. `fluorochromes` default to empty strings
#' * `$apply(sample)`: Compensated event matrix for a [Sample]
#' * `$inverse(sample)`: Un-compensated events from the sample's compensated events
#' * `$as_dataframe(fluoro_labels = FALSE)`: Matrix as a data frame labeled by detectors (or fluorochromes)
#' @section Fields:
#' `matrix`, `detectors`, `fluorochromes`
#' @export
Matrix <- R6::R6Class(
  "Matrix",
  inherit = FKObject,
  public = list(
    matrix = NULL,
    detectors = NULL,
    fluorochromes = NULL,
    initialize = function(spill_data_or_file, detectors, fluorochromes = NULL, null_channels = NULL) {
      detectors <- as.character(detectors)
      self$matrix <- spill <- if (is.matrix(spill_data_or_file) && is.numeric(spill_data_or_file)) {
        unname(spill_data_or_file)
      } else {
        parse_compensation_matrix(spill_data_or_file, detectors, null_channels = null_channels)[-1L, , drop = FALSE]
      }
      if (!is.null(null_channels)) {
        detectors <- detectors[!(detectors %in% null_channels)]
      }
      self$detectors <- detectors
      self$fluorochromes <- if (is.null(fluorochromes)) rep_len("", length(detectors)) else as.character(fluorochromes)
    },
    print = function(...) {
      cat(sprintf("Matrix(dims: %i)\n", length(self$detectors)))
      invisible(self)
    },
    apply = function(sample) {
      idx <- .check_detectors(self$detectors, sample)
      compensate(sample$get_events(source = "raw"), self$matrix, idx)
    },
    inverse = function(sample) {
      idx <- .check_detectors(self$detectors, sample)
      inverse_compensate(sample$get_events(source = "comp"), self$matrix, idx)
    },
    as_dataframe = function(fluoro_labels = FALSE) {
      labels <- if (fluoro_labels) self$fluorochromes else self$detectors
      out <- as.data.frame(self$matrix, optional = TRUE)
      names(out) <- labels
      if (!anyDuplicated(labels)) {
        rownames(out) <- labels
      }
      out
    }
  )
)

#' Spectral compensation matrix
#'
#' Spectral compensation using ordinary least squares (OLS). The matrix has 1 row per true fluorochrome and 1 column per detector. There is no inverse
#' @section Methods:
#' * `$new(spill_data_array, detectors, true_detectors)`: `true_detectors` must match the first elements of `detectors`
#' * `$apply(sample)`: Compensated event matrix
#' * `$as_dataframe()`: Matrix as a data frame
#' @export
SpectralMatrix <- R6::R6Class(
  "SpectralMatrix",
  inherit = FKObject,
  public = list(
    matrix = NULL,
    detectors = NULL,
    true_detectors = NULL,
    initialize = function(spill_data_array, detectors, true_detectors) {
      for (i in seq_along(true_detectors)) {
        if (true_detectors[i] != detectors[i]) Stop("`true_detectors` must match the first elements of `detectors`")
      }
      self$matrix <- unname(as.matrix(spill_data_array))
      self$detectors <- as.character(detectors)
      self$true_detectors <- as.character(true_detectors)
    },
    print = function(...) {
      cat(sprintf("SpectralMatrix(detectors: %i, true_detectors: %i)\n", length(self$detectors), length(self$true_detectors)))
      invisible(self)
    },
    apply = function(sample) {
      idx <- .check_detectors(self$detectors, sample, "the Sample channels")
      compensate_spectral_ols(sample$get_events(source = "raw"), self$matrix, idx)
    },
    as_dataframe = function() {
      out <- as.data.frame(self$matrix, optional = TRUE)
      names(out) <- self$detectors
      rownames(out) <- self$true_detectors
      out
    }
  )
)
