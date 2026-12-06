# Gating utilities ----------------------------------------------------------

.estimate_cpu_count <- function(sample_count, total_event_count) {
  n_cpu <- max(1L, parallel::detectCores(logical = TRUE) - 1L, na.rm = TRUE)
  mem_available <- tryCatch({
    z <- readLines("/proc/meminfo", warn = FALSE)
    z <- z[startsWith(z, "MemAvailable:")]
    as.numeric(gsub("[^0-9]", "", z))*1024
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
  if (length(mem_available) == 0L || is.na(mem_available)) return(n_cpu)
  workload_per_sample <- total_event_count*8*5/sample_count
  max_concurrent <- floor((mem_available*0.8)/workload_per_sample)
  if (max_concurrent <= 2) return(1L)
  if (n_cpu > max_concurrent) {
    n_cpu <- max_concurrent - 1
  }
  as.integer(n_cpu)
}

#' Gate multiple samples, in parallel when possible
#'
#' @param sample_data List of lists, each with "gating_strategy" and "sample"
#' @param cache_events Passed to `GatingStrategy$gate_sample()`
#' @param verbose If `TRUE`, print progress
#' @param use_mp If `TRUE`, use forked processes (`parallel::mclapply`) on non-Windows systems
#' @returns List of [GatingResults]
#' @noRd
.gate_samples <- function(sample_data, cache_events = FALSE, verbose = FALSE, use_mp = FALSE) {
  n <- length(sample_data)
  total <- sum(vapply(sample_data, function(z) z$sample$event_count*length(z$sample$pnn_labels), numeric(1)))
  n_cpu <- if (n > 1L && use_mp && .Platform$OS.type != "windows") min(n, .estimate_cpu_count(n, total)) else 1L
  run <- function(z) z$gating_strategy$gate_sample(z$sample, cache_events = cache_events, verbose = verbose)
  if (n_cpu > 1L) {
    if (verbose) message(sprintf("#### Processing gates for %i samples (multiprocessing is enabled - %i cpus) ####", n, n_cpu))
    out <- parallel::mclapply(sample_data, run, mc.cores = n_cpu, mc.preschedule = FALSE)
    is_err <- vapply(out, function(z) inherits(z, "try-error"), logical(1))
    if (any(is_err)) Stop(paste("Gating failed:", as.character(out[[which(is_err)[1L]]])))
    return(out)
  }
  if (verbose) message(sprintf("#### Processing gates for %i samples (multiprocessing is disabled) ####", n))
  lapply(sample_data, run)
}

# Session -------------------------------------------------------------------

#' Session
#'
#' Coordinates a single [GatingStrategy] with a set of [Sample] objects for batch analysis
#' @section Creating a Session:
#' `Session$new(gating_strategy = NULL, fcs_samples = NULL)`: `gating_strategy` is a `GatingStrategy`, a Gating-ML 2.0 file path, or `NULL` (empty strategy). `fcs_samples` is passed to [load_samples()]
#' @section Methods:
#' * `$add_samples(fcs_samples)`, `$get_sample_ids()`, `$get_sample(sample_id)`
#' * `$get_gate_ids()`, `$add_gate(gate, gate_path, sample_id = NULL)`, `$rename_gate(gate_name, new_gate_name, gate_path = NULL)`, `$remove_gate(gate_name, gate_path = NULL, sample_id = NULL, keep_children = FALSE)`
#' * `$add_transform(transform_id, transform)`, `$get_transforms()`, `$get_transform(transform_id)`
#' * `$add_comp_matrix(matrix_id, matrix)`, `$get_comp_matrices()`, `$get_comp_matrix(matrix_id)`
#' * `$find_matching_gate_paths(gate_name)`, `$get_child_gate_ids(gate_name, gate_path = NULL)`, `$get_gate(gate_name, gate_path = NULL, sample_id = NULL)`, `$get_sample_gates(sample_id)`, `$get_gate_hierarchy(output = "ascii", ...)`
#' * `$export_gml(file_handle, sample_id = NULL)`, `$export_wsp(file_handle, group_name)`
#' * `$analyze_samples(sample_id = NULL, cache_events = FALSE, use_mp = TRUE, verbose = FALSE)`
#' * `$get_gating_results(sample_id)`, `$get_analysis_report()`, `$get_gate_membership(sample_id, gate_name, gate_path = NULL)`
#' * `$get_gate_events(sample_id, gate_name = NULL, gate_path = NULL, matrix = NULL, transform = NULL)`: Data frame of events
#' * `$plot_gate(sample_id, gate_name, gate_path = NULL, subsample_count = 10000, random_seed = 1, ...)`
#' * `$plot_scatter(sample_id, x_dim, y_dim, gate_name = NULL, gate_path = NULL, subsample_count = 10000, random_seed = 1, ...)`: `x_dim`, `y_dim` are [Dimension] objects
#' @section Fields:
#' `gating_strategy`, `sample_lut` (named list of samples)
#' @export
Session <- R6::R6Class(
  "Session",
  inherit = FKObject,
  public = list(
    gating_strategy = NULL,
    sample_lut = NULL,
    initialize = function(gating_strategy = NULL, fcs_samples = NULL) {
      self$sample_lut <- list()
      private$results_lut <- list()
      if (inherits(gating_strategy, "GatingStrategy")) {
        self$gating_strategy <- gating_strategy
      } else if (is.character(gating_strategy) || inherits(gating_strategy, c("connection", "xml_document"))) {
        self$gating_strategy <- parse_gating_xml(gating_strategy)
      } else if (is.null(gating_strategy)) {
        self$gating_strategy <- GatingStrategy$new()
      } else {
        Stop("'gating_strategy' must be a GatingStrategy instance, GatingML document path, or NULL")
      }
      self$add_samples(fcs_samples)
    },
    print = function(...) {
      cat(sprintf("Session(%i samples)\n", length(self$sample_lut)))
      invisible(self)
    },
    add_samples = function(fcs_samples) {
      for (s in load_samples(fcs_samples)) {
        if (!is.null(self$sample_lut[[s$id]])) {
          Warning(sprintf("A sample with ID %s already exists...skipping", s$id))
          next
        }
        self$sample_lut[[s$id]] <- s
      }
      invisible(self)
    },
    get_sample_ids = function() names(self$sample_lut) %||% character(0),
    get_gate_ids = function() self$gating_strategy$get_gate_ids(),
    add_gate = function(gate, gate_path, sample_id = NULL) {
      self$gating_strategy$add_gate(gate$clone(deep = TRUE), gate_path = gate_path, sample_id = sample_id)
      invisible(self)
    },
    rename_gate = function(gate_name, new_gate_name, gate_path = NULL) {
      self$gating_strategy$rename_gate(gate_name, new_gate_name, gate_path = gate_path)
      invisible(self)
    },
    remove_gate = function(gate_name, gate_path = NULL, sample_id = NULL, keep_children = FALSE) {
      self$gating_strategy$remove_gate(gate_name, gate_path = gate_path, sample_id = sample_id, keep_children = keep_children)
      invisible(self)
    },
    add_transform = function(transform_id, transform) {
      self$gating_strategy$add_transform(transform_id, transform$clone(deep = TRUE))
      invisible(self)
    },
    get_transforms = function() self$gating_strategy$transformations,
    get_transform = function(transform_id) self$gating_strategy$get_transform(transform_id),
    add_comp_matrix = function(matrix_id, matrix) {
      self$gating_strategy$add_comp_matrix(matrix_id, matrix$clone(deep = TRUE))
      invisible(self)
    },
    get_comp_matrices = function() self$gating_strategy$comp_matrices,
    get_comp_matrix = function(matrix_id) self$gating_strategy$get_comp_matrix(matrix_id),
    find_matching_gate_paths = function(gate_name) self$gating_strategy$find_matching_gate_paths(gate_name),
    get_child_gate_ids = function(gate_name, gate_path = NULL) self$gating_strategy$get_child_gate_ids(gate_name, gate_path),
    get_gate = function(gate_name, gate_path = NULL, sample_id = NULL) {
      self$gating_strategy$get_gate(gate_name, gate_path = gate_path, sample_id = sample_id)
    },
    get_sample_gates = function(sample_id) {
      lapply(self$gating_strategy$get_gate_ids(), function(z) {
        tryCatch(
          self$gating_strategy$get_gate(z$gate_name, gate_path = z$gate_path, sample_id = sample_id),
          QuadrantReferenceError = function(e) NULL
        )
      })
    },
    get_gate_hierarchy = function(output = "ascii", ...) self$gating_strategy$get_gate_hierarchy(output, ...),
    export_gml = function(file_handle, sample_id = NULL) export_gatingml(self$gating_strategy, file_handle, sample_id = sample_id),
    export_wsp = function(file_handle, group_name) {
      export_flowjo_wsp(self$gating_strategy, group_name, unname(self$sample_lut), file_handle)
    },
    get_sample = function(sample_id) {
      s <- self$sample_lut[[sample_id]]
      if (is.null(s)) Stop(sprintf("Sample %s was not found in the Session", sample_id))
      s
    },
    analyze_samples = function(sample_id = NULL, cache_events = FALSE, use_mp = TRUE, verbose = FALSE) {
      samples <- unname(self$sample_lut)
      if (length(samples) == 0L) {
        Warning("No samples have been loaded in the Session")
        return(invisible(self))
      }
      if (!is.null(sample_id)) {
        samples <- list(self$get_sample(sample_id))
      }
      data <- lapply(samples, function(s) list(gating_strategy = self$gating_strategy, sample = s))
      if (!is.null(sample_id)) {
        private$results_lut[[sample_id]] <- NULL
      }
      for (r in .gate_samples(data, cache_events, verbose, use_mp = use_mp)) {
        private$results_lut[[r$sample_id]] <- r
      }
      invisible(self)
    },
    get_gating_results = function(sample_id) {
      r <- private$results_lut[[sample_id]]
      if (is.null(r)) Stop(sprintf("No results for %s. Have you run `analyze_samples`?", sample_id))
      r$clone(deep = TRUE)
    },
    get_analysis_report = function() {
      reports <- lapply(private$results_lut, function(z) z$report)
      reports <- Filter(function(z) Nrow(z) > 0L, reports)
      if (length(reports) == 0L) return(.empty_report())
      out <- do.call(rbind, unname(reports))
      rownames(out) <- NULL
      out
    },
    get_gate_membership = function(sample_id, gate_name, gate_path = NULL) {
      r <- private$results_lut[[sample_id]]
      if (is.null(r)) Stop(sprintf("No results for %s. Have you run `analyze_samples`?", sample_id))
      r$get_gate_membership(gate_name, gate_path = gate_path)
    },
    get_gate_events = function(sample_id, gate_name = NULL, gate_path = NULL, matrix = NULL, transform = NULL) {
      sample <- self$get_sample(sample_id)$clone(deep = TRUE)
      source <- "raw"
      if (!is.null(matrix)) {
        sample$apply_compensation(matrix)
        source <- "comp"
      }
      if (!is.null(transform)) {
        sample$apply_transform(transform)
        source <- "xform"
      }
      df <- sample$as_dataframe(source = source)
      if (!is.null(gate_name)) {
        idx <- self$get_gate_membership(sample_id, gate_name, gate_path)
        pns <- attr(df, "pns_labels")
        df <- df[idx, , drop = FALSE]
        attr(df, "pns_labels") <- pns
      }
      df
    },
    plot_gate = function(sample_id, gate_name, gate_path = NULL, subsample_count = 10000, random_seed = 1, ...) {
      .plot_gate_for(self, self$gating_strategy, sample_id, gate_name, gate_path, subsample_count, random_seed, ...)
    },
    plot_scatter = function(
        sample_id,
        x_dim,
        y_dim,
        gate_name = NULL,
        gate_path = NULL,
        subsample_count = 10000,
        random_seed = 1,
        ...) {
      sample <- self$get_sample(sample_id)
      sample$subsample_events(subsample_count = subsample_count, random_seed = random_seed)
      get_axis <- function(dim) {
        idx <- sample$get_channel_index(dim$id)
        v <- if (!is.null(dim$compensation_ref) && dim$compensation_ref != "uncompensated") {
          self$gating_strategy$get_comp_matrix(dim$compensation_ref)$apply(sample)[, idx]
        } else {
          sample$get_channel_events(dim$id, source = "raw")
        }
        if (!is.null(dim$transformation_ref)) {
          v <- self$gating_strategy$get_transform(dim$transformation_ref)$apply(v)
        }
        list(v = v, label = .channel_label(sample, idx))
      }
      x <- get_axis(x_dim)
      y <- get_axis(y_dim)
      is_gate <- if (is.null(gate_name)) rep_len(TRUE, sample$event_count) else self$get_gating_results(sample_id)$get_gate_membership(gate_name, gate_path)
      idx <- is_gate & (seq_len(sample$event_count) %in% sample$subsample_indices)
      if (sum(idx) == 0L) Stop("There are no events to plot for the specified options")
      plot_scatter(x$v[idx], y$v[idx], x_label = x$label, y_label = y$label, title = sample$id, ...)
    }
  ),
  private = list(results_lut = NULL)
)

.channel_label <- function(sample, idx) {
  if (nzchar(sample$pns_labels[idx])) sprintf("%s (%s)", sample$pns_labels[idx], sample$pnn_labels[idx]) else sample$pnn_labels[idx]
}

#' Shared gate plotting logic for Session and Workspace
#'
#' @noRd
.plot_gate_for <- function(owner, gating_strategy, sample_id, gate_name, gate_path, subsample_count, random_seed, ...) {
  if (is.null(gate_path)) {
    paths <- if (inherits(owner, "Workspace")) owner$find_matching_gate_paths(sample_id, gate_name) else owner$find_matching_gate_paths(gate_name)
    if (length(paths) > 1L) {
      Stop(sprintf("Multiple gates exist with gate name '%s'. Specify a gate_path to disambiguate.", gate_name), class = "GateReferenceError")
    }
    if (length(paths) == 0L) Stop(sprintf("Gate name %s was not found in gating strategy", gate_name), class = "GateReferenceError")
    gate_path <- paths[[1L]]
  }
  gate_path <- .as_gate_path(gate_path)
  parent_name <- gate_path[length(gate_path)]
  parent_path <- gate_path[-length(gate_path)]
  sample <- owner$get_sample(sample_id)
  parent_mask <- if (parent_name != "root") owner$get_gate_membership(sample_id, parent_name, parent_path) else NULL
  plot_gate(
    list(gate_name, gate_path),
    gating_strategy,
    sample,
    subsample_count = subsample_count,
    random_seed = random_seed,
    event_mask = parent_mask,
    ...
  )
}
