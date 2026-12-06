#' FlowJo Workspace
#'
#' Load FlowJo 10 wsp file with associated FCS samples. Gates, compensation and transforms are taken from the workspace and can be re-analyzed
#' @section Creating Workspace:
#' `Workspace$new(wsp_file_path, fcs_samples = NULL, load_missing_file_data = FALSE, find_fcs_files_from_wsp = FALSE, filename_as_id = FALSE)`
#' * `fcs_samples`: Passed to [load_samples()]. Sample IDs must match the workspace sample names
#' * `load_missing_file_data`: If `TRUE`, keep gate data for samples whose FCS files were not loaded
#' * `find_fcs_files_from_wsp`: If `TRUE`, load FCS files from the paths (URIs) stored in the workspace; `fcs_samples` is ignored
#' * `filename_as_id`: If `TRUE`, use file names as sample IDs
#' @section Methods:
#' * `$summary()`: Data frame of sample groups
#' * `$get_sample_ids(group_name = NULL, loaded_only = TRUE)`, `$get_sample(sample_id)`, `$get_samples(group_name = NULL)`
#' * `$get_keywords(sample_id)`, `$get_sample_groups()`
#' * `$get_gate_ids(sample_id)`, `$find_matching_gate_paths(sample_id, gate_name)`, `$get_child_gate_ids(sample_id, gate_name, gate_path = NULL)`, `$get_gate_hierarchy(sample_id, output = "ascii", ...)`
#' * `$get_gating_strategy(sample_id)`: Copy of the sample's [GatingStrategy]
#' * `$get_comp_matrix(sample_id)`, `$get_transform(sample_id, transform_id)`, `$get_transforms(sample_id)`, `$get_gate(sample_id, gate_name, gate_path = NULL)`
#' * `$analyze_samples(group_name = NULL, sample_id = NULL, cache_events = FALSE, use_mp = TRUE, verbose = FALSE)`
#' * `$get_gating_results(sample_id)`, `$get_analysis_report(group_name = NULL)`, `$get_gate_membership(sample_id, gate_name, gate_path = NULL)`
#' * `$get_gate_events(sample_id, gate_name = NULL, gate_path = NULL, source = NULL)`: Data frame of processed events with a "sample_id" column. `source` is `NULL` (workspace processing), `"raw"`, `"comp"` or `"xform"`
#' * `$archive_results(group_name, out_dir, output_prefix = NULL, df_sample_metadata = NULL, overwrite = FALSE, format = NULL)`: Save panel, gate tree, gate lookup table, gating report, events and gate membership. `format` is `"feather"` (requires arrow), `"csv"` or `"rds"`; default is feather when arrow is installed, otherwise rds
#' * `$plot_gate(sample_id, gate_name, gate_path = NULL, subsample_count = 10000, random_seed = 1, ...)`
#' * `$plot_scatter(sample_id, x_label, y_label, gate_name = NULL, gate_path = NULL, subsample_count = 10000, random_seed = 1, ...)`
#' @export
Workspace <- R6::R6Class(
  "Workspace",
  inherit = FKObject,
  public = list(
    initialize = function(
        wsp_file_path,
        fcs_samples = NULL,
        load_missing_file_data = FALSE,
        find_fcs_files_from_wsp = FALSE,
        filename_as_id = FALSE) {
      private$sample_lut <- private$sample_data_lut <- private$results_lut <- tmp_lut <- list()
      for (i in load_samples(fcs_samples, filename_as_id = filename_as_id, use_flowjo_labels = TRUE)) {
        tmp_lut[[i$id]] <- i
      }
      wsp_data <- parse_wsp(wsp_file_path)
      if (find_fcs_files_from_wsp) {
        if (!is.null(fcs_samples)) Warning("When `find_fcs_files_from_wsp` is TRUE, `fcs_samples` will be ignored")
        tmp_lut <- list()
        for (name in names(wsp_data$samples)) {
          uri <- wsp_data$samples[[name]]$sample_uri
          if (is.null(uri)) next
          path <- .uri_to_path(uri, wsp_file_path)
          if (!file.exists(path)) {
            Warning(sprintf("Sample file not found at path: %s", path))
            next
          }
          s <- load_samples(path, filename_as_id = filename_as_id)[[1L]]
          s$id <- name
          tmp_lut[[name]] <- s
        }
      }
      group_lut <- wsp_data$groups
      for (sample_id in names(wsp_data$samples)) {
        sample_dict <- wsp_data$samples[[sample_id]]
        if (!is.null(tmp_lut[[sample_id]])) {
          private$sample_lut[[sample_id]] <- tmp_lut[[sample_id]]
          private$sample_data_lut[[sample_id]] <- sample_dict
        } else if (load_missing_file_data) {
          private$sample_data_lut[[sample_id]] <- sample_dict
        } else {
          Warning(sprintf("WSP references %s, but sample was not loaded.", sample_id))
          for (g in names(group_lut)) {
            group_lut[[g]]$samples <- setdiff(group_lut[[g]]$samples, sample_id)
          }
        }
      }
      private$group_lut <- group_lut
    },
    print = function(...) {
      cat(sprintf("Workspace(%i samples loaded, %i sample groups)\n", length(private$sample_lut), length(private$group_lut)))
      invisible(self)
    },
    summary = function() {
      rows <- lapply(names(private$group_lut), function(g) {
        ids <- private$group_lut[[g]]$samples
        n_loaded <- sum(ids %in% names(private$sample_lut))
        if (length(ids) != 0L && !is.null(private$sample_data_lut[[ids[1L]]])) {
          gs <- private$sample_data_lut[[ids[1L]]]$gating_strategy
          gates <- length(gs$get_gate_ids())
          depth <- gs$get_max_depth()
        } else {
          gates <- depth <- 0L
        }
        data.frame(
          samples = length(ids),
          loaded_samples = n_loaded,
          gates = gates,
          max_gate_depth = depth
        )
      })
      out <- do.call(rbind, rows) %||% data.frame(samples = integer(0), loaded_samples = integer(0), gates = integer(0), max_gate_depth = integer(0))
      rownames(out) <- names(private$group_lut)
      out
    },
    get_sample_ids = function(group_name = NULL, loaded_only = TRUE) {
      ids <- if (!is.null(group_name)) {
        g <- private$group_lut[[group_name]]
        if (is.null(g)) Stop(sprintf("Sample group '%s' was not found", group_name))
        g$samples
      } else {
        names(private$sample_data_lut)
      }
      ids <- unique(ids)
      if (loaded_only) {
        ids <- ids[ids %in% names(private$sample_lut)]
      }
      sort(as.character(ids), method = "radix")
    },
    get_sample = function(sample_id) {
      s <- private$sample_lut[[sample_id]]
      if (is.null(s)) Stop(sprintf("Sample %s was not loaded", sample_id))
      s
    },
    get_samples = function(group_name = NULL) {
      lapply(self$get_sample_ids(group_name = group_name), function(z) private$sample_lut[[z]])
    },
    get_keywords = function(sample_id) {
      private$data(sample_id)$keywords
    },
    get_sample_groups = function() {
      names(private$group_lut) %||% character(0)
    },
    get_gate_ids = function(sample_id) {
      private$data(sample_id)$gating_strategy$get_gate_ids()
    },
    find_matching_gate_paths = function(sample_id, gate_name) {
      private$data(sample_id)$gating_strategy$find_matching_gate_paths(gate_name)
    },
    get_child_gate_ids = function(sample_id, gate_name, gate_path = NULL) {
      private$data(sample_id)$gating_strategy$get_child_gate_ids(gate_name, gate_path)
    },
    get_gate_hierarchy = function(sample_id, output = "ascii", ...) {
      private$data(sample_id)$gating_strategy$get_gate_hierarchy(output, ...)
    },
    get_gating_strategy = function(sample_id) private$data(sample_id)$gating_strategy$clone(deep = TRUE),
    get_comp_matrix = function(sample_id) {
      comp <- private$data(sample_id)$compensation
      if (is.null(comp)) NULL else comp$matrix$clone(deep = TRUE)
    },
    get_transform = function(sample_id, transform_id) {
      xforms <- private$data(sample_id)$transforms
      if (is.null(xforms) || is.null(xforms[[transform_id]])) return(NULL)
      xforms[[transform_id]]$clone(deep = TRUE)
    },
    get_transforms = function(sample_id) {
      xforms <- private$data(sample_id)$transforms
      if (is.null(xforms)) NULL else .deep_copy(xforms)
    },
    get_gate = function(sample_id, gate_name, gate_path = NULL) {
      private$data(sample_id)$gating_strategy$get_gate(gate_name, gate_path = gate_path)
    },
    analyze_samples = function(group_name = NULL, sample_id = NULL, cache_events = FALSE, use_mp = TRUE, verbose = FALSE) {
      ids <- sample_id %||% self$get_sample_ids(group_name = group_name)
      if (length(ids) == 0L) {
        Warning("No samples were found to analyze")
        return(invisible(self))
      }
      data <- list()
      for (s_id in ids) {
        if (is.null(private$sample_data_lut[[s_id]])) {
          Warning(sprintf("Sample %s has no gate data", s_id))
          next
        }
        data[[length(data) + 1L]] <- list(gating_strategy = private$sample_data_lut[[s_id]]$gating_strategy, sample = self$get_sample(s_id))
        private$results_lut[[s_id]] <- NULL
      }
      for (r in .gate_samples(data, cache_events, verbose, use_mp = use_mp)) {
        private$results_lut[[r$sample_id]] <- r
      }
      invisible(self)
    },
    get_gating_results = function(sample_id) {
      r <- private$results_lut[[sample_id]]
      if (is.null(r)) Stop(sprintf("No results found for %s. Have you run `analyze_samples`?", sample_id))
      r$clone(deep = TRUE)
    },
    get_analysis_report = function(group_name = NULL) {
      ids <- self$get_sample_ids(group_name)
      reports <- lapply(ids, function(z) private$results_lut[[z]]$report)
      reports <- Filter(function(z) !is.null(z) && Nrow(z) != 0L, reports)
      if (length(reports) == 0L) return(.empty_report())
      out <- do.call(rbind, reports)
      rownames(out) <- NULL
      out
    },
    get_gate_membership = function(sample_id, gate_name, gate_path = NULL) {
      r <- private$results_lut[[sample_id]]
      if (is.null(r)) Stop(sprintf("No results found for %s. Have you run `analyze_samples`?", sample_id))
      r$get_gate_membership(gate_name, gate_path = gate_path)
    },
    get_gate_events = function(sample_id, gate_name = NULL, gate_path = NULL, source = NULL) {
      df <- private$processed_events(sample_id, source = source)
      pns <- attr(df, "pns_labels")
      if (!is.null(gate_name)) {
        df <- df[self$get_gate_membership(sample_id, gate_name, gate_path), , drop = FALSE]
      }
      names(df) <- trimws(paste(names(df), pns))
      attr(df, "pns_labels") <- NULL
      rownames(df) <- NULL
      cbind(data.frame(sample_id = rep_len(sample_id, Nrow(df)), stringsAsFactors = FALSE), df)
    },
    archive_results = function(
        group_name,
        out_dir,
        output_prefix = NULL,
        df_sample_metadata = NULL,
        overwrite = FALSE,
        format = NULL) {
      format <- format %||% if (requireNamespace("arrow", quietly = TRUE)) "feather" else "rds"
      format <- match.arg(format, c("feather", "csv", "rds"))
      if (format == "feather" && !requireNamespace("arrow", quietly = TRUE)) Stop("Package 'arrow' is required for feather output")
      dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
      prefix <- if (is.null(output_prefix)) "" else paste0(output_prefix, "_")
      ext <- c(feather = ".feather", csv = ".csv", rds = ".rds")[[format]]
      paths <- list(
        panel = file.path(out_dir, paste0(prefix, "panel.csv")),
        tree = file.path(out_dir, paste0(prefix, "gate_tree.txt")),
        lut = file.path(out_dir, paste0(prefix, "gate_id_lut", ext)),
        report = file.path(out_dir, paste0(prefix, "gating_report", ext)),
        events = file.path(out_dir, paste0(prefix, "all_events", ext)),
        membership = file.path(out_dir, paste0(prefix, "gate_membership", ext))
      )
      if (!overwrite) {
        for (p in paths) {
          if (file.exists(p)) {
            Stop(sprintf("%s already exists, set `overwrite = TRUE` to overwrite file", basename(p)))
          }
        }
      }
      sample_ids <- self$get_sample_ids(group_name = group_name)
      proto <- self$get_sample(sample_ids[1L])
      gate_tree <- self$get_gate_hierarchy(sample_ids[1L])
      gate_ids <- self$get_gate_ids(sample_ids[1L])
      gate_id_str <- vapply(gate_ids, function(z) paste(c(z$gate_path, z$gate_name), collapse = "/"), character(1))
      df_lut <- data.frame(
        gate_id = gate_id_str,
        gate_path = I(lapply(gate_ids, function(z) z$gate_path)),
        gate_name = vapply(gate_ids, function(z) z$gate_name, character(1)),
        stringsAsFactors = FALSE
      )
      report <- self$get_analysis_report(group_name = group_name)
      events <- do.call(rbind, lapply(sample_ids, function(z) self$get_gate_events(z)))
      membership <- do.call(rbind, lapply(sample_ids, function(s_id) {
        cols <- lapply(gate_ids, function(z) self$get_gate_membership(s_id, z$gate_name, gate_path = z$gate_path))
        names(cols) <- gate_id_str
        df <- as.data.frame(cols, optional = TRUE)
        cbind(data.frame(sample_id = rep_len(s_id, Nrow(df)), stringsAsFactors = FALSE), df)
      }))
      if (!is.null(df_sample_metadata)) {
        meta <- df_sample_metadata
        if (!("sample_id" %in% names(meta))) {
          meta <- cbind(data.frame(sample_id = rownames(meta), stringsAsFactors = FALSE), meta)
        }
        add_meta <- function(df) {
          idx <- match(df$sample_id, meta$sample_id)
          keep <- !is.na(idx)
          df <- df[keep, , drop = FALSE]
          m <- meta[idx[keep], setdiff(names(meta), "sample_id"), drop = FALSE]
          out <- cbind(df["sample_id"], m, df[setdiff(names(df), "sample_id")])
          rownames(out) <- NULL
          out
        }
        report <- add_meta(report)
        events <- add_meta(events)
        membership <- add_meta(membership)
      }
      utils::write.csv(proto$channels[c("channel_number", "pnn", "pns")], paths$panel, row.names = FALSE)
      writeLines(gate_tree, paths$tree, useBytes = TRUE)
      writer <- switch(
        format,
        feather = function(df, p) arrow::write_feather(df, p),
        rds = function(df, p) saveRDS(df, p),
        csv = function(df, p) {
          for (nm in names(df)) {
            if (is.list(df[[nm]])) {
              df[[nm]] <- vapply(df[[nm]], function(z) paste(z, collapse = "/"), character(1))
            }
          }
          utils::write.csv(df, p, row.names = FALSE)
        }
      )
      writer(df_lut, paths$lut)
      writer(report, paths$report)
      writer(events, paths$events)
      writer(membership, paths$membership)
      invisible(paths)
    },
    plot_gate = function(sample_id, gate_name, gate_path = NULL, subsample_count = 10000, random_seed = 1, ...) {
      .plot_gate_for(self, self$get_gating_strategy(sample_id), sample_id, gate_name, gate_path, subsample_count, random_seed, ...)
    },
    plot_scatter = function(
        sample_id,
        x_label,
        y_label,
        gate_name = NULL,
        gate_path = NULL,
        subsample_count = 10000,
        random_seed = 1,
        ...) {
      sample <- self$get_sample(sample_id)
      sample$subsample_events(subsample_count = subsample_count, random_seed = random_seed)
      comp <- self$get_comp_matrix(sample_id)
      x_idx <- sample$get_channel_index(x_label)
      y_idx <- sample$get_channel_index(y_label)
      if (is.null(comp)) {
        x <- sample$get_channel_events(x_label, source = "raw")
        y <- sample$get_channel_events(y_label, source = "raw")
      } else {
        ev <- comp$apply(sample)
        x <- ev[, x_idx]
        y <- ev[, y_idx]
      }
      x_xform <- self$get_transform(sample_id, x_label)
      y_xform <- self$get_transform(sample_id, y_label)
      if (!is.null(x_xform)) {
        x <- x_xform$apply(x)
      }
      if (!is.null(y_xform)) {
        y <- y_xform$apply(y)
      }
      is_gate <- if (is.null(gate_name)) rep_len(TRUE, sample$event_count) else self$get_gating_results(sample_id)$get_gate_membership(gate_name, gate_path)
      idx <- is_gate & (seq_len(sample$event_count) %in% sample$subsample_indices)
      if (sum(idx) == 0L) Stop("There are no events to plot for the specified options")
      plot_scatter(x[idx], y[idx], x_label = .channel_label(sample, x_idx), y_label = .channel_label(sample, y_idx), title = sample$id, ...)
    }
  ),
  private = list(
    sample_lut = NULL,
    sample_data_lut = NULL,
    group_lut = NULL,
    results_lut = NULL,
    data = function(sample_id) {
      d <- private$sample_data_lut[[sample_id]]
      if (is.null(d)) Stop(sprintf("Sample %s was not found in the workspace", sample_id))
      d
    },
    processed_events = function(sample_id, source = NULL) {
      sample <- self$get_sample(sample_id)
      comp <- self$get_comp_matrix(sample_id)
      xforms <- self$get_transforms(sample_id)
      ev_source <- "raw"
      if (!is.null(comp) && (is.null(source) || source %in% c("comp", "xform"))) {
        sample$apply_compensation(comp)
        ev_source <- "comp"
      }
      if (!is.null(xforms) && (is.null(source) || source == "xform")) {
        sample$apply_transform(xforms)
        ev_source <- "xform"
      }
      sample$as_dataframe(source = ev_source)
    }
  )
)
