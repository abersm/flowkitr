#' Sample
#'
#' Single FCS sample, read from an FCS file, a [FlowData] object, a numeric matrix or a data frame
#'
#' Event data are available in 3 versions (the `source` argument of many methods): `"raw"` (preprocessed for gain, log scaling and time step, but not compensated), `"comp"` (raw + compensation) and `"xform"` (comp + transformation). Channel indices are 1-based
#'
#' @section Creating a Sample:
#' `Sample$new(fcs_path_or_data, sample_id = NULL, filename_as_id = FALSE, channel_labels = NULL, compensation = NULL, null_channel_list = NULL, ignore_offset_error = FALSE, ignore_offset_discrepancy = FALSE, use_header_offsets = FALSE, preprocess = TRUE, use_flowjo_labels = FALSE, subsample = 10000)`
#' * `fcs_path_or_data`: FCS file path, `FlowData` object, numeric matrix (requires `sample_id` and `channel_labels`) or data frame (column names are PnN labels; requires `sample_id`). Matrix and data frame input is stored as 32-bit floats, like an FCS file
#' * `sample_id`: Sample ID. Defaults to the `$FIL` keyword, then the file name
#' * `filename_as_id`: If `TRUE`, use the file name as the ID
#' * `channel_labels`: PnN labels for matrix input (or a list of c(PnN, PnS) pairs)
#' * `compensation`: Passed to `$apply_compensation()`
#' * `null_channel_list`: PnN labels of channels without useful data, excluded from compensation
#' * `preprocess`: If `TRUE` (default), apply gain, log (PnE) and time step scaling
#' * `use_flowjo_labels`: If `TRUE`, replace `/` with `_` in PnN labels, like FlowJo
#' * `subsample`: Number of events to subsample for plotting
#'
#' @section Methods:
#' * `$get_events(source = "xform", subsample = FALSE, event_mask = NULL, col_order = NULL)`: Event matrix
#' * `$as_dataframe(source = "xform", subsample = FALSE, event_mask = NULL, col_order = NULL, col_names = NULL, col_multi_index = TRUE)`: Data frame of events. Column names are PnN labels; with `col_multi_index = TRUE` the PnS labels are stored in the "pns_labels" attribute
#' * `$get_channel_events(channel_label_or_number, source = "xform", subsample = FALSE, event_mask = NULL)`
#' * `$get_channel_number_by_label(label)`, `$get_channel_index(channel_label_or_number)`
#' * `$apply_compensation(compensation)`: A [Matrix]/[SpectralMatrix], numeric matrix, CSV/TSV file path, matrix text or FCS spill text. `NULL` removes compensation
#' * `$apply_transform(transform, include_scatter = FALSE)`: A [Transform] for all fluorescent channels, or a named list of transforms keyed by PnN label
#' * `$subsample_events(subsample_count = 10000, random_seed = 1)`
#' * `$filter_negative_scatter(reapply_subsample = TRUE)`, `$set_flagged_events(event_indices)`
#' * `$get_index_sorted_locations()`: List of well locations for index sorted data
#' * `$get_metadata()`: Named character vector of FCS keywords
#' * `$rename_channel(current_label, new_label, new_pns_label = NULL)`
#' * `$export(filename, source = "xform", exclude_neg_scatter = FALSE, exclude_flagged = FALSE, exclude_normal = FALSE, subsample = FALSE, include_metadata = FALSE, directory = NULL)`: Write an FCS or CSV file (chosen by extension)
#' * Plots (ggplot2): `$plot_channel()`, `$plot_contour()`, `$plot_scatter()`, `$plot_scatter_matrix()`, `$plot_histogram()`. See [plot_scatter()] and friends for arguments
#' @export
Sample <- R6::R6Class(
  "Sample",
  inherit = FKObject,
  public = list(
    id = NULL,
    version = NULL,
    event_count = NULL,
    null_channels = NULL,
    channels = NULL,
    pnn_labels = NULL,
    pns_labels = NULL,
    fluoro_indices = NULL,
    scatter_indices = NULL,
    time_index = NULL,
    metadata = NULL,
    is_preprocessed = NULL,
    compensation = NULL,
    transform = NULL,
    current_filename = NULL,
    original_filename = NULL,
    acquisition_date = NULL,
    negative_scatter_indices = NULL,
    flagged_indices = NULL,
    subsample_indices = NULL,
    initialize = function(
        fcs_path_or_data,
        sample_id = NULL,
        filename_as_id = FALSE,
        channel_labels = NULL,
        compensation = NULL,
        null_channel_list = NULL,
        ignore_offset_error = FALSE,
        ignore_offset_discrepancy = FALSE,
        use_header_offsets = FALSE,
        preprocess = TRUE,
        use_flowjo_labels = FALSE,
        subsample = 10000) {
      fd_args <- list(
        ignore_offset_error = ignore_offset_error,
        ignore_offset_discrepancy = ignore_offset_discrepancy,
        use_header_offsets = use_header_offsets,
        null_channel_list = null_channel_list
      )
      if (inherits(fcs_path_or_data, "FlowData")) {
        flow_data <- fcs_path_or_data
        self$current_filename <- flow_data$name
      } else if (is.character(fcs_path_or_data) && length(fcs_path_or_data) == 1L) {
        flow_data <- do.call(FlowData$new, c(list(fcs_path_or_data), fd_args))
        self$current_filename <- basename(fcs_path_or_data)
      } else if (is.matrix(fcs_path_or_data) || is.data.frame(fcs_path_or_data)) {
        if (is.null(sample_id)) Stop(sprintf("'sample_id' is required for a %s", if (is.matrix(fcs_path_or_data)) "numeric matrix" else "data frame"))
        pns <- NULL
        if (is.data.frame(fcs_path_or_data)) {
          pnn <- names(fcs_path_or_data)
          pns <- attr(fcs_path_or_data, "pns_labels")
          events <- as.matrix(fcs_path_or_data)
        } else {
          if (is.null(channel_labels)) Stop("'channel_labels' is required for a numeric matrix")
          if (is.list(channel_labels)) {
            pnn <- vapply(channel_labels, function(z) z[1L], character(1))
            pns <- vapply(channel_labels, function(z) if (length(z) > 1L) z[2L] else "", character(1))
          } else if (is.matrix(channel_labels)) {
            pnn <- channel_labels[, 1L]
            pns <- channel_labels[, 2L]
          } else {
            pnn <- as.character(channel_labels)
          }
          events <- fcs_path_or_data
        }
        tmp <- tempfile(fileext = ".fcs")
        on.exit(unlink(tmp), add = TRUE)
        create_fcs(tmp, events, pnn, opt_channel_names = pns)
        flow_data <- FlowData$new(tmp, null_channel_list = null_channel_list)
        flow_data$name <- "InMemoryFile"
      } else {
        Stop("'fcs_path_or_data' is not a supported type")
      }
      self$version <- flow_data$version
      self$event_count <- flow_data$event_count
      self$null_channels <- flow_data$null_channels
      self$channels <- flow_data$channels
      self$pnn_labels <- flow_data$pnn_labels
      self$pns_labels <- flow_data$pns_labels
      self$fluoro_indices <- flow_data$fluoro_indices
      self$scatter_indices <- flow_data$scatter_indices
      self$time_index <- flow_data$time_index
      self$metadata <- flow_data$text
      if (use_flowjo_labels) {
        self$pnn_labels <- gsub("/", "_", self$pnn_labels, fixed = TRUE)
      }
      private$raw_events <- flow_data$as_array(preprocess = preprocess)
      colnames(private$raw_events) <- NULL
      self$is_preprocessed <- preprocess
      if (!is.null(compensation)) {
        self$apply_compensation(compensation)
      }
      self$acquisition_date <- if (is.na(self$metadata["date"])) NULL else self$metadata[["date"]]
      self$original_filename <- if (is.na(self$metadata["fil"])) self$current_filename else self$metadata[["fil"]]
      self$id <- if (!is.null(sample_id)) {
        sample_id
      } else if (filename_as_id && !is.null(self$current_filename)) {
        self$current_filename
      } else {
        self$original_filename
      }
      self$subsample_events(subsample)
    },
    print = function(...) {
      cat(format(self), "\n", sep = "")
      invisible(self)
    },
    format = function(...) {
      sprintf("Sample(v%s, %s, %i channels, %.0f events)", self$version, self$id, length(self$pnn_labels), self$event_count)
    },
    filter_negative_scatter = function(reapply_subsample = TRUE) {
      scatter_idx <- which(tolower(substr(self$pnn_labels, 1L, 4L)) %in% c("fsc-", "ssc-"))
      neg <- rowSums(private$raw_events[, scatter_idx, drop = FALSE] < 0) > 0
      self$negative_scatter_indices <- which(neg)
      if (reapply_subsample && !is.null(private$subsample_count)) {
        self$subsample_events(private$subsample_count, private$subsample_seed)
      }
      invisible(self)
    },
    set_flagged_events = function(event_indices) {
      self$flagged_indices <- as.integer(event_indices)
      invisible(self)
    },
    get_index_sorted_locations = function() {
      base <- "index sorting locations"
      keys <- names(self$metadata)[startsWith(names(self$metadata), base)]
      if (length(keys) == 0L) {
        Warning("Sample does not contain index sorted data")
        return(list())
      }
      loc <- paste(vapply(seq_along(keys), function(i) self$metadata[[paste(base, i, sep = "_")]], character(1), USE.NAMES = FALSE), collapse = "")
      loc <- gsub("^;+|;+$", "", loc)
      lapply(strsplit(loc, ";", fixed = TRUE)[[1L]], function(z) strsplit(z, ",", fixed = TRUE)[[1L]])
    },
    subsample_events = function(subsample_count = 10000, random_seed = 1) {
      n_raw <- nrow(private$raw_events)
      idx <- seq_len(n_raw)
      private$subsample_seed <- random_seed
      bad_idx <- sort(unique(c(self$negative_scatter_indices, self$flagged_indices)))
      if (length(bad_idx) != 0L) {
        idx <- idx[-bad_idx]
      }
      n_bad <- length(bad_idx)
      private$subsample_count <- if ((n_raw - n_bad) < subsample_count) self$event_count - n_bad else subsample_count
      self$subsample_indices <- .with_seed(random_seed, idx[sample.int(length(idx))])[seq_len(private$subsample_count)]
      invisible(self)
    },
    apply_compensation = function(compensation) {
      tmp_matrix <- if (inherits(compensation, c("Matrix", "SpectralMatrix"))) {
        compensation
      } else if (!is.null(compensation)) {
        detectors <- self$pnn_labels[self$fluoro_indices]
        fluorochromes <- self$pns_labels[self$fluoro_indices]
        Matrix$new(compensation, detectors, fluorochromes)
      } else {
        NULL
      }
      if (!is.null(tmp_matrix)) {
        private$comp_events <- tmp_matrix$apply(self)
        self$compensation <- tmp_matrix
      } else {
        private$comp_events <- self$compensation <- NULL
      }
      if (!is.null(self$transform)) {
        private$transformed_events <- private$do_transform(self$transform, private$include_scatter)
      }
      invisible(self)
    },
    get_metadata = function() {
      self$metadata
    },
    get_events = function(source = c("xform", "comp", "raw"), subsample = FALSE, event_mask = NULL, col_order = NULL) {
      source <- match.arg(source)
      events <- switch(
        source,
        xform = {
          if (is.null(private$transformed_events)) Stop("Transformed events were requested but do not exist.\nCall a transform method prior to retrieving transformed events.")
          private$transformed_events
        },
        comp = {
          if (is.null(private$comp_events)) Stop("Compensated events were requested but do not exist.\nCall a apply_compensation method prior to retrieving compensated events.")
          private$comp_events
        },
        raw = private$raw_events
      )
      if (subsample) {
        events <- events[self$subsample_indices, , drop = FALSE]
        if (!is.null(event_mask)) {
          event_mask <- event_mask[self$subsample_indices]
        }
      }
      if (!is.null(event_mask)) {
        events <- events[as.logical(event_mask), , drop = FALSE]
      }
      if (!is.null(col_order)) {
        events <- events[, vapply(col_order, self$get_channel_index, numeric(1), USE.NAMES = FALSE), drop = FALSE]
      }
      events
    },
    as_dataframe = function(
        source = c("xform", "comp", "raw"),
        subsample = FALSE,
        event_mask = NULL,
        col_order = NULL,
        col_names = NULL,
        col_multi_index = TRUE) {
      source <- match.arg(source)
      events <- self$get_events(source = source, subsample = subsample, event_mask = event_mask)
      out <- as.data.frame(events, optional = TRUE)
      names(out) <- self$pnn_labels
      pns <- self$pns_labels
      if (!is.null(col_order)) {
        idx <- match(col_order, self$pnn_labels)
        out <- out[, idx, drop = FALSE]
        pns <- pns[idx]
      }
      if (!is.null(col_names)) {
        names(out) <- col_names
      }
      if (col_multi_index) {
        attr(out, "pns_labels") <- pns
      }
      out
    },
    get_channel_number_by_label = function(label) {
      idx <- match(label, self$pnn_labels)
      if (is.na(idx)) Stop(sprintf("Label %s was not found in the PnN labels", label))
      idx
    },
    get_channel_index = function(channel_label_or_number) {
      if (length(channel_label_or_number) != 1L) Stop("channel_label_or_number must be a single label string or channel number")
      if (is.character(channel_label_or_number)) return(self$get_channel_number_by_label(channel_label_or_number))
      if (is.numeric(channel_label_or_number)) {
        if (channel_label_or_number < 1) Stop(sprintf("Channel numbers are indexed at 1, got %s", channel_label_or_number))
        return(as.integer(channel_label_or_number))
      }
      Stop("channel_label_or_number must be a label string or channel number")
    },
    get_channel_events = function(channel_label_or_number, source = "xform", subsample = FALSE, event_mask = NULL) {
      idx <- self$get_channel_index(channel_label_or_number)
      self$get_events(source = source, subsample = subsample, event_mask = event_mask)[, idx]
    },
    rename_channel = function(current_label, new_label, new_pns_label = NULL) {
      idx <- match(current_label, self$pnn_labels)
      if (is.na(idx)) Stop(sprintf("Label %s was not found in the PnN labels", current_label))
      self$pnn_labels[idx] <- new_label
      if (!is.null(new_pns_label)) {
        self$pns_labels[idx] <- new_pns_label
      }
      self$channels$pnn <- self$pnn_labels
      self$channels$pns <- self$pns_labels
      invisible(self)
    },
    apply_transform = function(transform, include_scatter = FALSE) {
      private$transformed_events <- private$do_transform(transform, include_scatter)
      private$include_scatter <- include_scatter
      self$transform <- transform
      invisible(self)
    },
    plot_channel = function(channel_label_or_number, source = "xform", subsample = TRUE, ...) {
      .plot_sample_channel(self, channel_label_or_number, source = source, subsample = subsample, ...)
    },
    plot_contour = function(x_label_or_number, y_label_or_number, source = "xform", subsample = TRUE, ...) {
      .plot_sample_contour(self, x_label_or_number, y_label_or_number, source = source, subsample = subsample, ...)
    },
    plot_scatter = function(x_label_or_number, y_label_or_number, source = "xform", subsample = TRUE, ...) {
      .plot_sample_scatter(self, x_label_or_number, y_label_or_number, source = source, subsample = subsample, ...)
    },
    plot_scatter_matrix = function(channel_labels_or_numbers = NULL, source = "xform", subsample = TRUE, ...) {
      .plot_sample_scatter_matrix(self, channel_labels_or_numbers, source = source, subsample = subsample, ...)
    },
    plot_histogram = function(channel_label_or_number, source = "xform", subsample = FALSE, ...) {
      .plot_sample_histogram(self, channel_label_or_number, source = source, subsample = subsample, ...)
    },
    export = function(
        filename,
        source = "xform",
        exclude_neg_scatter = FALSE,
        exclude_flagged = FALSE,
        exclude_normal = FALSE,
        subsample = FALSE,
        include_metadata = FALSE,
        directory = NULL) {
      ext <- tolower(tools::file_ext(filename))
      if (ext == "csv" && source == "orig") {
        Warning("Exporting original events as CSV will not include the metadata (gain, timestep, etc.) to properly interpret the exported event values.")
      } else if (ext == "fcs" && source == "orig") {
        if (self$metadata[["datatype"]] != "F") {
          Stop(sprintf("Exporting original events is not supported for FCS files with data type %s.", self$metadata[["datatype"]]))
        }
      }
      if (source == "orig") {
        if (self$is_preprocessed) Stop("Original events are only available for Samples created with preprocess = FALSE")
        source <- "raw"
      }
      output_path <- if (is.null(directory)) filename else file.path(directory, filename)
      n <- nrow(private$raw_events)
      idx <- if (subsample) seq_len(n) %in% self$subsample_indices else rep_len(TRUE, n)
      if (exclude_flagged && length(self$flagged_indices) > 0L) {
        idx[self$flagged_indices] <- FALSE
      }
      if (exclude_neg_scatter && length(self$negative_scatter_indices) > 0L) {
        idx[self$negative_scatter_indices] <- FALSE
      }
      if (exclude_normal) {
        is_bad <- rep_len(FALSE, n)
        is_bad[c(self$negative_scatter_indices, self$flagged_indices)] <- TRUE
        idx <- idx & is_bad
      }
      events <- self$get_events(source = source)[idx, , drop = FALSE]
      if (ext == "csv") {
        con <- file(output_path, "w")
        on.exit(close(con), add = TRUE)
        writeLines(paste(self$pnn_labels, collapse = ","), con)
        if (nrow(events) > 0L) {
          txt <- matrix(sprintf("%.18e", events), nrow = nrow(events))
          writeLines(do.call(paste, c(as.data.frame(txt), sep = ",")), con)
        }
      } else if (ext == "fcs") {
        metadata <- private$metadata_for_export(source, include_all = include_metadata)
        create_fcs(output_path, events, self$pnn_labels, opt_channel_names = self$pns_labels, metadata = metadata)
      } else {
        Stop("Export file type must be .fcs or .csv")
      }
      invisible(output_path)
    }
  ),
  private = list(
    raw_events = NULL,
    comp_events = NULL,
    transformed_events = NULL,
    subsample_count = NULL,
    subsample_seed = NULL,
    include_scatter = FALSE,
    do_transform = function(transform, include_scatter = FALSE) {
      if (inherits(transform, "RatioTransform")) {
        Stop(
          "RatioTransform cannot be applied to a Sample instance directly.\n",
          "To apply a RatioTransform, either:\n",
          "    1) Provide the Sample instance to the transform `apply` method\n",
          "    2) Use the RatioTransform as part of a GatingStrategy\n"
        )
      }
      events <- if (!is.null(private$comp_events)) private$comp_events else private$raw_events
      if (is.list(transform) && !R6::is.R6(transform)) {
        for (label in self$pnn_labels) {
          xform <- transform[[label]]
          if (is.null(xform)) next
          idx <- self$get_channel_index(label)
          events[, idx] <- xform$apply(events[, idx])
        }
      } else {
        idx <- if (include_scatter) c(self$scatter_indices, self$fluoro_indices) else self$fluoro_indices
        events[, idx] <- transform$apply(events[, idx, drop = FALSE])
      }
      events
    },
    metadata_for_export = function(source, include_all = FALSE) {
      meta <- list()
      ignore <- "timestep"
      ch <- self$channels
      if (source == "raw" && !self$is_preprocessed) {
        if (!is.na(self$metadata["timestep"]) && !is.null(self$time_index)) meta$TIMESTEP <- self$metadata[["timestep"]]
        for (i in seq_len(Nrow(ch))) {
          n <- ch$channel_number[i]
          meta[[sprintf("p%ig", n)]] <- .py_num(ch$png[i])
          meta[[sprintf("p%ie", n)]] <- paste(.py_num(ch$pne_decades[i]), .py_num(ch$pne_log0[i]), sep = ",")
          meta[[sprintf("p%ir", n)]] <- .py_num(ch$pnr[i])
          ignore <- c(ignore, sprintf("p%i%s", n, c("g", "e", "r")))
        }
      } else {
        meta$datatype <- "F"
        for (i in seq_len(Nrow(ch))) {
          n <- ch$channel_number[i]
          meta[[sprintf("p%ig", n)]] <- "1.0"
          meta[[sprintf("p%ie", n)]] <- "0,0"
          meta[[sprintf("p%ir", n)]] <- "262144"
          ignore <- c(ignore, sprintf("p%i%s", n, c("g", "e", "r")))
        }
      }
      if (include_all) {
        for (k in names(self$metadata)) {
          if (k %in% ignore || k %in% names(meta)) next
          meta[[k]] <- self$metadata[[k]]
        }
      }
      meta
    }
  )
)

#' Run an expression with a temporary random seed, restoring the global RNG state
#' @noRd
.with_seed <- function(seed, expr) {
  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed)
  expr
}
