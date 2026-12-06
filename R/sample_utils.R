#' Load multiple samples
#'
#' Returns a list of [Sample] objects from a file path, a directory (all `.fcs` files), a `Sample`, or a list/vector of these. Mixed types are not allowed
#' @param fcs_samples `Sample`, list of `Sample` objects, file or directory path, or character vector of file paths
#' @param filename_as_id If `TRUE`, use file names as sample IDs. Default is `FALSE`
#' @param compensation Compensation applied to every sample (see `Sample$apply_compensation()`)
#' @param null_channel_list PnN labels of null channels, applied to every sample
#' @param preprocess If `TRUE` (default), apply gain, log and time step scaling
#' @param use_flowjo_labels If `TRUE`, replace `/` with `_` in PnN labels. Default is `FALSE`
#' @returns List of `Sample` objects sorted by sample ID
#' @export
load_samples <- function(
    fcs_samples,
    filename_as_id = FALSE,
    compensation = NULL,
    null_channel_list = NULL,
    preprocess = TRUE,
    use_flowjo_labels = FALSE) {
  if (is.null(fcs_samples)) return(list())
  paths <- NULL
  samples <- list()
  if (inherits(fcs_samples, "Sample")) {
    samples <- list(fcs_samples)
  } else if (is.list(fcs_samples)) {
    is_sample <- vapply(fcs_samples, function(z) inherits(z, "Sample"), logical(1), USE.NAMES = FALSE)
    is_path <- vapply(fcs_samples, is.character, logical(1), USE.NAMES = FALSE)
    if (length(fcs_samples) != 0L && !(all(is_sample) || all(is_path))) {
      Stop("Found multiple object types for 'fcs_samples' option. Each item in 'fcs_samples' list must be of the same type (FCS file path or Sample instance).")
    }
    if (all(is_sample)) {
      samples <- fcs_samples
    } else {
      paths <- unlist(fcs_samples, use.names = FALSE)
    }
  } else if (is.character(fcs_samples)) {
    if (length(fcs_samples) == 1L && dir.exists(fcs_samples)) {
      z <- list.files(fcs_samples, pattern = "\\.fcs$", full.names = TRUE)
      if (length(z) != 0L) {
        paths <- z
      }
    } else {
      paths <- fcs_samples
    }
  } else {
    Stop("'fcs_samples' must be a Sample, a list of Samples, or file/directory paths")
  }
  if (!is.null(paths)) {
    samples <- lapply(paths, function(p) {
      Sample$new(
        p,
        filename_as_id = filename_as_id,
        compensation = compensation,
        null_channel_list = null_channel_list,
        preprocess = preprocess,
        use_flowjo_labels = use_flowjo_labels
      )
    })
  }
  if (length(samples) == 0L) return(list())
  samples[order(vapply(samples, function(z) as.character(z$id), character(1), USE.NAMES = FALSE), method = "radix")]
}

#' Read all data sets from a multi-data set FCS file
#'
#' @param fcs_file FCS file path or raw vector
#' @param ignore_offset_error,ignore_offset_discrepancy,use_header_offsets See [FlowData]
#' @param preprocess If `TRUE` (default), apply gain, log and time step scaling
#' @returns List of [Sample] objects, 1 per data set
#' @export
read_multi_dataset_fcs <- function(
    fcs_file,
    ignore_offset_error = FALSE,
    ignore_offset_discrepancy = FALSE,
    use_header_offsets = FALSE,
    preprocess = TRUE) {
  fds <- read_multiple_data_sets(
    fcs_file,
    ignore_offset_error = ignore_offset_error,
    ignore_offset_discrepancy = ignore_offset_discrepancy,
    use_header_offsets = use_header_offsets
  )
  lapply(fds, function(fd) Sample$new(fd, preprocess = preprocess))
}

#' Extract FCS metadata without reading event data
#'
#' @param fcs_file FCS file path or raw vector
#' @returns Named character vector of FCS keywords (lowercase, without `$`)
#' @export
extract_fcs_metadata <- function(fcs_file) {
  FlowData$new(fcs_file, only_text = TRUE, use_header_offsets = TRUE)$text
}

#' Generate default transforms for sample's channels
#'
#' Creates transform per channel based on channel type (scatter, fluorescent, time). The top of scale is the channel's PnR value; for the time channel it is the maximum time value. Defaults when given a class:
#' * `LinearTransform`: t = PnR, a = 0
#' * `LogTransform`: t = PnR, m = 4
#' * `LogicleTransform`: t = PnR, w = 0.5, m = 4, a = 0
#' * `AsinhTransform`: t = PnR, m = 3.5, a = 0
#' * `HyperlogTransform`: t = PnR, w = 0.5, m = 4, a = 0
#' * `WSPBiexTransform`: width = -10, neg = 0, pos = 4.41854, top = PnR
#' @param sample A [Sample]
#' @param scatter_xform_class,fluoro_xform_class,time_xform_class Transform class generator (e.g. `LinearTransform`) or a transform object to copy
#' @returns Named list of transforms keyed by PnN label
#' @export
generate_transforms <- function(
    sample,
    scatter_xform_class = LinearTransform,
    fluoro_xform_class = LogicleTransform,
    time_xform_class = LinearTransform) {
  make <- function(cls, top) {
    if (inherits(cls, "Transform")) return(cls$clone(deep = TRUE))
    .create_transform(cls, top)
  }
  out <- list()
  ch <- sample$channels
  for (i in seq_len(Nrow(ch))) {
    idx <- sample$get_channel_index(ch$channel_number[i])
    pnn <- sample$pnn_labels[idx]
    xform <- if (idx %in% sample$scatter_indices) {
      make(scatter_xform_class, ch$pnr[i])
    } else if (idx %in% sample$fluoro_indices) {
      make(fluoro_xform_class, ch$pnr[i])
    } else if (!is.null(sample$time_index) && idx == sample$time_index) {
      if (inherits(time_xform_class, "Transform")) {
        make(time_xform_class, NULL)
      } else {
        make(time_xform_class, max(sample$get_channel_events(pnn, source = "raw")))
      }
    } else {
      NULL
    }
    if (!is.null(xform)) {
      out[[pnn]] <- xform
    }
  }
  out
}

.create_transform <- function(cls, top_range) {
  name <- cls$classname
  switch(
    name,
    LinearTransform = LinearTransform$new(param_t = top_range, param_a = 0),
    LogTransform = LogTransform$new(param_t = top_range, param_m = 4),
    HyperlogTransform = HyperlogTransform$new(param_t = top_range, param_w = 0.5, param_m = 4, param_a = 0),
    LogicleTransform = LogicleTransform$new(param_t = top_range, param_w = 0.5, param_m = 4, param_a = 0),
    AsinhTransform = AsinhTransform$new(param_t = top_range, param_m = 3.5, param_a = 0),
    WSPBiexTransform = WSPBiexTransform$new(max_value = top_range, positive = 4.418540, width = -10, negative = 0),
    Stop(sprintf("Auto-generating %s instances is not yet supported.", name))
  )
}
