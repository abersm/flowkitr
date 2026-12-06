.key_sep <- "\037"
.node_key <- function(x) paste(x, collapse = .key_sep)
.key_split <- function(x) strsplit(x, .key_sep, fixed = TRUE)[[1L]]

#' Gating strategy
#'
#' Flow cytometry gating strategy: tree of gates plus the compensation matrices and transforms they reference
#'
#' Gate IDs are a gate name plus a gate path. A gate path is a character vector of ancestor gate names starting with `"root"`, e.g. `c("root", "Singlets", "Live")`. A single slash-delimited string (`"/root/Singlets/Live"`) is also accepted
#'
#' @section Methods:
#' * `$add_gate(gate, gate_path, sample_id = NULL)`: Add a gate. With `sample_id`, add a custom gate for that sample (the template gate must already exist)
#' * `$is_custom_gate(sample_id, gate_name, gate_path = NULL)`
#' * `$get_gate(gate_name, gate_path = NULL, sample_id = NULL)`
#' * `$rename_gate(gate_name, new_gate_name, gate_path = NULL)`
#' * `$remove_gate(gate_name, gate_path = NULL, sample_id = NULL, keep_children = FALSE)`
#' * `$add_transform(transform_id, transform)`, `$get_transform(transform_id)`
#' * `$add_comp_matrix(matrix_id, matrix)`, `$get_comp_matrix(matrix_id)`
#' * `$find_matching_gate_paths(gate_name)`: List of gate paths
#' * `$get_root_gates(sample_id = NULL)`: List of root-level gates
#' * `$get_parent_gate_id(gate_name, gate_path = NULL)`: List with "gate_name" and "gate_path", or `NULL`
#' * `$get_child_gate_ids(gate_name, gate_path = NULL)`: List of gate IDs
#' * `$get_gate_ids()`: List of gate IDs (each a list with "gate_name" and "gate_path")
#' * `$get_max_depth()`
#' * `$get_gate_hierarchy(output = "ascii", ...)`: `"ascii"` text, `"dict"` nested list, or `"json"` string. `...` is passed to `jsonlite::toJSON`
#' * `$export_gate_hierarchy_image(output_file_path)`: Requires Graphviz (`dot`). Also writes the DOT source if Graphviz is missing
#' * `$gate_sample(sample, cache_events = FALSE, verbose = FALSE)`: [GatingResults]
#' * `$preprocess_sample_events(sample, gate, cache_events = FALSE)`: Data frame of compensated and transformed events for a gate's dimensions
#' * `$clear_cache()`
#' @section Fields:
#' `transformations` and `comp_matrices` are named lists
#' @export
GatingStrategy <- R6::R6Class(
  "GatingStrategy",
  inherit = FKObject,
  public = list(
    transformations = NULL,
    comp_matrices = NULL,
    initialize = function() {
      self$transformations <- list()
      self$comp_matrices <- list()
      private$gate_tree <- GateNode$new(NULL, NULL)
      private$cache <- new.env(parent = emptyenv())
      private$rebuild_dag()
    },
    print = function(...) {
      cat(sprintf(
        "GatingStrategy(%i gates, %i transforms, %i compensations)\n",
        length(private$gate_tree$descendants()),
        length(self$transformations),
        length(self$comp_matrices)
      ))
      invisible(self)
    },
    add_gate = function(gate, gate_path, sample_id = NULL) {
      if (!inherits(gate, "Gate")) Stop("gate must be a sub-class of the Gate class")
      gate_path <- .as_gate_path(gate_path)
      if (!is.character(gate_path) || length(gate_path) == 0L) Stop("gate_path must be a character vector of gate names")
      if (gate$gate_name %in% c(".", "..")) {
        Stop(sprintf("Gate name '%s' is incompatible with FlowKit. Gate was found in path: /%s", gate$gate_name, .path_str(gate_path)), class = "GateTreeError")
      }
      parent_node <- private$resolve(gate_path)
      if (is.null(parent_node)) Stop(sprintf("Parent gate /%s doesn't exist", .path_str(gate_path)), class = "GateTreeError")
      if (parent_node$name != "root" && inherits(parent_node$gate, "QuadrantGate")) {
        Stop(sprintf("Parent gate %s is a QuadrantGate and cannot be used as a parent gate directly. Only an individual Quadrant can be used as a parent.", parent_node$name), class = "GateTreeError")
      }
      node <- private$resolve(c(gate_path, gate$gate_name))
      if (!is.null(node)) {
        if (is.null(sample_id)) Stop(sprintf("Gate /%s already exists", .path_str(c(gate_path, gate$gate_name))), class = "GateTreeError")
        node$add_custom_gate(sample_id, gate)
      } else {
        GateNode$new(gate, parent_node)
        private$rebuild_dag()
      }
      invisible(self)
    },
    is_custom_gate = function(sample_id, gate_name, gate_path = NULL) {
      private$get_gate_node(gate_name, gate_path)$is_custom_gate(sample_id)
    },
    get_gate = function(gate_name, gate_path = NULL, sample_id = NULL) {
      node <- private$get_gate_node(gate_name, gate_path)
      if (inherits(node$gate, "Quadrant")) {
        Stop(sprintf("%s references a Quadrant, specify the owning QuadrantGate %s instead", gate_name, node$parent$name), class = "QuadrantReferenceError")
      }
      node$get_gate(sample_id = sample_id)
    },
    rename_gate = function(gate_name, new_gate_name, gate_path = NULL) {
      gate_node <- private$get_gate_node(gate_name, gate_path)
      gate <- gate_node$gate
      orig_full <- gate_node$path_names()
      new_full <- c(orig_full[-length(orig_full)], new_gate_name)
      successors <- private$get_successor_node_paths(gate_node)
      self$clear_cache()
      for (s_key in successors) {
        s_tuple <- .key_split(s_key)
        s_node <- private$get_gate_node(s_tuple[length(s_tuple)], s_tuple[-length(s_tuple)])
        s_gate <- s_node$gate
        if (inherits(s_gate, "BooleanGate")) {
          refs <- s_gate$gate_refs
          for (i in seq_along(refs)) {
            ref_full <- c(refs[[i]]$path, refs[[i]]$ref)
            if (identical(ref_full, orig_full)) {
              refs[[i]]$ref <- new_gate_name
            } else if (length(ref_full) >= length(orig_full)) {
              n_orig <- length(orig_full)
              p <- refs[[i]]$path
              if (length(p) >= n_orig && identical(p[seq_len(n_orig)], orig_full)) {
                refs[[i]]$path <- c(new_full, p[-seq_len(n_orig)])
              }
            }
          }
          s_gate$gate_refs <- refs
        }
      }
      gate_node$name <- new_gate_name
      if (inherits(gate, "Quadrant")) {
        gate$id <- new_gate_name
        owning <- gate_node$parent$gate
        owning$quadrants <- .rename_list_item(owning$quadrants, gate_name, new_gate_name)
        for (custom_quad_gate in gate_node$parent$custom_gates) {
          custom_quad_gate$quadrants[[gate_name]]$id <- new_gate_name
          custom_quad_gate$quadrants <- .rename_list_item(custom_quad_gate$quadrants, gate_name, new_gate_name)
        }
      } else {
        gate$gate_name <- new_gate_name
        for (custom_gate in gate_node$custom_gates) {
          custom_gate$gate_name <- new_gate_name
        }
      }
      private$rebuild_dag()
      invisible(self)
    },
    remove_gate = function(gate_name, gate_path = NULL, sample_id = NULL, keep_children = FALSE) {
      gate_node <- private$get_gate_node(gate_name, gate_path)
      if (is.null(sample_id)) {
        private$remove_template_gate(gate_node, keep_children = keep_children)
      } else {
        gate_node$remove_custom_gate(sample_id)
      }
      invisible(self)
    },
    add_transform = function(transform_id, transform) {
      if (!inherits(transform, "Transform")) Stop("transform must be a sub-class of the Transform class")
      if (!is.null(self$transformations[[transform_id]])) Stop(sprintf("Transform ID '%s' is already defined", transform_id))
      self$transformations[[transform_id]] <- transform
      invisible(self)
    },
    get_transform = function(transform_id) {
      out <- self$transformations[[transform_id]]
      if (is.null(out)) Stop(sprintf("Transform ID '%s' was not found", transform_id))
      out
    },
    add_comp_matrix = function(matrix_id, matrix) {
      if (identical(matrix_id, "uncompensated") || tolower(matrix_id) == "fcs") {
        Stop("Matrix IDs 'uncompensated' and 'FCS' are reserved compensation references used in Dimension instances ", "to specify that channel data should either be uncompensated or compensated using the spill value from a Sample's metadata")
      }
      if (!inherits(matrix, c("Matrix", "SpectralMatrix"))) Stop("matrix must be an instance of the Matrix class")
      if (!is.null(self$comp_matrices[[matrix_id]])) Stop(sprintf("Matrix ID '%s' is already defined", matrix_id))
      self$comp_matrices[[matrix_id]] <- matrix
      invisible(self)
    },
    get_comp_matrix = function(matrix_id) {
      out <- self$comp_matrices[[matrix_id]]
      if (is.null(out)) Stop(sprintf("Matrix ID '%s' was not found", matrix_id))
      out
    },
    find_matching_gate_paths = function(gate_name) {
      nodes <- private$find_nodes(gate_name)
      lapply(nodes, function(z) z$ancestor_names())
    },
    get_root_gates = function(sample_id = NULL) {
      lapply(private$gate_tree$children, function(z) z$get_gate(sample_id = sample_id))
    },
    get_parent_gate_id = function(gate_name, gate_path = NULL) {
      node <- private$get_gate_node(gate_name, gate_path)
      if (node$parent$name == "root") return(NULL)
      list(gate_name = node$parent$name, gate_path = node$parent$ancestor_names())
    },
    get_child_gate_ids = function(gate_name, gate_path = NULL) {
      node <- private$get_gate_node(gate_name, gate_path)
      lapply(node$children, function(z) list(gate_name = z$name, gate_path = z$ancestor_names()))
    },
    get_gate_ids = function() {
      lapply(private$gate_tree$descendants(), function(z) list(gate_name = z$name, gate_path = z$ancestor_names()))
    },
    get_max_depth = function() {
      private$gate_tree$height()
    },
    get_gate_hierarchy = function(output = c("ascii", "json", "dict"), ...) {
      output <- match.arg(output)
      switch(
        output,
        ascii = .render_tree(private$gate_tree),
        json = {
          if (!requireNamespace("jsonlite", quietly = TRUE)) Stop("Package 'jsonlite' is required for JSON output")
          as.character(jsonlite::toJSON(.tree_to_list(private$gate_tree, include_gate = FALSE), auto_unbox = TRUE, ...))
        },
        dict = .tree_to_list(private$gate_tree, include_gate = TRUE)
      )
    },
    export_gate_hierarchy_image = function(output_file_path) {
      dot <- .tree_to_dot(private$gate_tree)
      ext <- tolower(tools::file_ext(output_file_path))
      if (ext %in% c("dot", "gv")) {
        writeLines(dot, output_file_path)
        return(invisible(output_file_path))
      }
      dot_bin <- Sys.which("dot")
      if (!nzchar(dot_bin)) {
        dot_path <- paste0(tools::file_path_sans_ext(output_file_path), ".dot")
        writeLines(dot, dot_path)
        Stop(sprintf("Graphviz ('dot') is required to render images. The DOT source was written to '%s'", dot_path))
      }
      fmt <- if (ext == "jpg") "jpeg" else if (ext == "tif") "tiff" else ext
      tmp <- tempfile(fileext = ".dot")
      on.exit(unlink(tmp), add = TRUE)
      writeLines(dot, tmp)
      status <- system2(dot_bin, c(paste0("-T", fmt), shQuote(tmp), "-o", shQuote(output_file_path)))
      if (status != 0) Stop("Graphviz failed to render the gate hierarchy")
      invisible(output_file_path)
    },
    clear_cache = function() {
      private$cache <- new.env(parent = emptyenv())
      invisible(self)
    },
    preprocess_sample_events = function(sample, gate, cache_events = FALSE) {
      pnn <- sample$pnn_labels
      pns <- sample$pns_labels
      fj_pnn <- gsub("/", "_", pnn, fixed = TRUE)
      dim_indices <- integer(0)
      dim_ids <- dim_comp_refs <- new_dim_ids <- character(0)
      new_dims <- dim_xform <- list()
      for (dim in gate$dimensions) {
        dim_comp <- FALSE
        if (!is.null(dim$compensation_ref) && dim$compensation_ref != "uncompensated") {
          dim_comp_refs <- union(dim_comp_refs, dim$compensation_ref)
          dim_comp <- TRUE
        }
        if (inherits(dim, "RatioDimension")) {
          new_dims[[length(new_dims) + 1L]] <- dim
          new_dim_ids <- c(new_dim_ids, dim$ratio_ref)
          next
        }
        dim_id <- if (inherits(dim, "QuadrantDivider")) dim$dimension_ref else dim$id
        if (dim_id %in% pnn) {
          dim_indices <- c(dim_indices, match(dim_id, pnn))
        } else if (dim_id %in% pns) {
          dim_indices <- c(dim_indices, match(dim_id, pns))
        } else if (dim_id %in% fj_pnn) {
          dim_indices <- c(dim_indices, match(dim_id, fj_pnn))
        } else {
          if (!dim_comp) {
            Stop(sprintf("%s is not found as a channel label or channel reference in Sample %s", dim_id, sample$id))
          }
          matrix <- self$comp_matrices[[dim$compensation_ref]]
          idx <- match(dim_id, matrix$fluorochromes)
          if (is.na(idx)) Stop(sprintf("%s not found in list of matrix fluorochromes", dim_id))
          dim_indices <- c(dim_indices, match(matrix$detectors[idx], pnn))
        }
        dim_ids <- c(dim_ids, dim_id)
        dim_xform[length(dim_xform) + 1L] <- list(dim$transformation_ref)
      }
      events <- private$compensate_sample(dim_comp_refs, sample)
      comp_ref <- if (length(dim_comp_refs) > 0L) dim_comp_refs[1L] else NULL
      for (i in seq_along(dim_indices)) {
        xform_id <- dim_xform[[i]]
        if (is.null(xform_id)) next
        d <- dim_indices[i]
        xform <- self$get_transform(xform_id)
        cached <- if (cache_events) private$get_cached(sample$id, comp_ref, xform_id, d) else NULL
        if (!is.null(cached)) {
          events[, d] <- cached
        } else {
          xform_events <- xform$apply(events[, d])
          events[, d] <- xform_events
          if (cache_events) {
            private$set_cached(xform_events, sample$id, comp_ref, xform_id, d)
          }
        }
      }
      out <- lapply(dim_indices, function(z) events[, z])
      names(out) <- dim_ids
      if (length(new_dims) > 0L) {
        new_events <- private$process_new_dims(sample, new_dims)
        names(new_events) <- new_dim_ids
        out <- c(out, new_events)
      }
      structure(out, class = "data.frame", row.names = c(NA_integer_, -nrow(events)))
    },
    gate_sample = function(sample, cache_events = FALSE, verbose = FALSE) {
      sample_id <- sample$id
      results <- list()
      process_order <- private$dag_order
      process_order <- process_order[process_order != "root"]
      for (item in process_order) {
        item <- .key_split(item)
        n_item <- length(item)
        g_id <- item[n_item]
        g_path <- item[-n_item]
        g_key <- .node_key(item)
        n_g_path <- length(g_path)
        p_id <- g_path[n_g_path]
        p_path <- g_path[-n_g_path]
        p_key <- .node_key(g_path)
        if (!is.null(results[[g_key]])) next
        gate <- tryCatch(self$get_gate(g_id, g_path, sample_id = sample_id), QuadrantReferenceError = function(e) NULL)
        if (is.null(gate)) next
        if (verbose) {
          custom_str <- if (self$is_custom_gate(sample_id, g_id, g_path)) " [custom]" else ""
          message(sprintf("%s: processing gate %s%s", sample_id, g_id, custom_str))
        }
        parent_results <- NULL
        if (p_id != "root") {
          p_node <- private$get_gate_node(p_id, p_path)
          if (inherits(p_node$gate, "Quadrant")) {
            q_key <- .node_key(p_path)
            if (!is.null(results[[q_key]])) {
              parent_results <- results[[q_key]][[p_id]]
            }
          } else if (!is.null(results[[p_key]])) {
            parent_results <- results[[p_key]]
          }
        }
        if (inherits(gate, "BooleanGate")) {
          ref_results <- list()
          for (ref in gate$gate_refs) {
            ref_node <- private$get_gate_node(ref$ref, ref$path)
            key <- .bool_ref_key(ref$ref, ref$path)
            ref_results[[key]] <- if (inherits(ref_node$gate, "Quadrant")) {
              results[[.node_key(ref$path)]][[ref$ref]]$events
            } else {
              results[[.node_key(c(ref$path, ref$ref))]]$events
            }
          }
          gate_results <- gate$apply(ref_results)
        } else {
          df_events <- self$preprocess_sample_events(sample, gate, cache_events = cache_events)
          gate_results <- gate$apply(df_events)
        }
        res <- .apply_parent_results(sample, gate, gate_results, parent_results)
        if (inherits(gate, "QuadrantGate")) {
          for (q in names(res)) {
            res[[q]]$parent <- p_id
            res[[q]]$gate_path <- g_path
          }
        } else {
          res$parent <- p_id
          res$gate_path <- g_path
        }
        results[[g_key]] <- res
      }
      if (!cache_events) {
        self$clear_cache()
      }
      GatingResults$new(results, sample_id = sample_id)
    }
  ),
  private = list(
    gate_tree = NULL,
    dag_from = NULL,
    dag_to = NULL,
    dag_order = NULL,
    cache = NULL,
    deep_clone = function(name, value) {
      if (name == "gate_tree") return(.copy_tree(value))
      if (name == "cache") return(new.env(parent = emptyenv()))
      .deep_copy(value)
    },
    find_nodes = function(gate_name) {
      nodes <- c(list(private$gate_tree), private$gate_tree$descendants())
      nodes[vapply(nodes, function(z) identical(z$name, gate_name), logical(1), USE.NAMES = FALSE)]
    },
    resolve = function(path) {
      if (length(path) == 0L || path[1L] != "root") return(NULL)
      node <- private$gate_tree
      for (nm in path[-1L]) {
        found <- NULL
        for (child in node$children) {
          if (identical(child$name, nm)) {
            found <- child
            break
          }
        }
        if (is.null(found)) return(NULL)
        node <- found
      }
      node
    },
    get_gate_node = function(gate_name, gate_path = NULL) {
      gate_path <- .as_gate_path(gate_path)
      matches <- private$find_nodes(gate_name)
      node <- NULL
      if (length(matches) == 1L) {
        node <- matches[[1L]]
      } else if (length(matches) > 1L) {
        if (is.null(gate_path)) {
          Stop(sprintf("Found multiple gates with name %s. Provide full 'gate_path' to disambiguate.", gate_name), class = "GateReferenceError")
        }
        gate_matches <- list()
        for (n in matches) {
          anc <- n$ancestor_names()
          if (length(anc) != length(gate_path)) next
          anc <- anc[anc %in% gate_path]
          if (identical(anc, gate_path)) {
            gate_matches[[length(gate_matches) + 1L]] <- n
          }
        }
        if (length(gate_matches) == 1L) {
          node <- gate_matches[[1L]]
        } else if (length(gate_matches) > 1L) {
          Stop(sprintf("Report as bug: Found multiple gates with ID %s and given gate path.", gate_name))
        }
      }
      if (is.null(node)) Stop(sprintf("Gate name %s was not found in gating strategy", gate_name), class = "GateReferenceError")
      node
    },
    rebuild_dag = function() {
      from <- to <- character(0)
      for (node in private$gate_tree$descendants()) {
        node_tuple <- node$path_names()
        node_key <- .node_key(node_tuple)
        from <- c(from, .node_key(node_tuple[-length(node_tuple)]))
        to <- c(to, node_key)
        gate <- node$gate
        if (inherits(gate, "BooleanGate")) {
          for (ref in gate$gate_refs) {
            from <- c(from, .node_key(c(ref$path, ref$ref)))
            to <- c(to, node_key)
          }
        }
        if (inherits(gate, "QuadrantGate")) {
          for (q_id in names(gate$quadrants)) {
            from <- c(from, node_key)
            to <- c(to, .node_key(c(node_tuple, q_id)))
          }
        }
      }
      private$dag_from <- from
      private$dag_to <- to
      private$dag_order <- if (length(from) == 0L) "root" else .topo_sort(from, to)
    },
    get_successor_node_paths = function(gate_node) {
      succ <- function(key) unique(private$dag_to[private$dag_from == key])
      if (inherits(gate_node$gate, "QuadrantGate")) {
        out <- character(0)
        for (q_node in gate_node$children) {
          out <- union(out, succ(.node_key(q_node$path_names())))
        }
        return(out)
      }
      succ(.node_key(gate_node$path_names()))
    },
    remove_template_gate = function(gate_node, keep_children = FALSE) {
      gate <- gate_node$gate
      if (inherits(gate, "Quadrant")) {
        Stop(sprintf("Quadrant '%s' cannot be removed, remove the full QuadrantGate '%s' instead", gate$id, gate_node$parent$name), class = "QuadrantReferenceError")
      }
      for (s_key in private$get_successor_node_paths(gate_node)) {
        s_tuple <- .key_split(s_key)
        s_node <- private$get_gate_node(s_tuple[length(s_tuple)], s_tuple[-length(s_tuple)])
        if (inherits(s_node$gate, "BooleanGate")) {
          Stop(sprintf("BooleanGate %s references gate %s", s_node$gate$gate_name, gate$gate_name), class = "GateTreeError")
        }
      }
      self$clear_cache()
      if (keep_children) {
        parent_node <- gate_node$parent
        child_nodes <- if (inherits(gate, "QuadrantGate")) {
          do.call(c, lapply(gate_node$children, function(z) z$children))
        } else {
          gate_node$children
        }
        for (cn in child_nodes) {
          cn$set_parent(parent_node)
        }
      }
      gate_node$set_parent(NULL)
      private$rebuild_dag()
    },
    cache_key = function(sample_id, comp_ref, xform_ref, dim_idx) {
      paste(sample_id, comp_ref %||% "None", xform_ref %||% "None", dim_idx %||% "None", sep = .key_sep)
    },
    get_cached = function(sample_id, comp_ref, xform_ref, dim_idx = NULL) {
      key <- private$cache_key(sample_id, comp_ref, xform_ref, dim_idx)
      if (exists(key, envir = private$cache, inherits = FALSE)) get(key, envir = private$cache) else NULL
    },
    set_cached = function(events, sample_id, comp_ref, xform_ref, dim_idx = NULL) {
      key <- private$cache_key(sample_id, comp_ref, xform_ref, dim_idx)
      if (!exists(key, envir = private$cache, inherits = FALSE)) {
        assign(key, events, envir = private$cache)
      }
    },
    compensate_sample = function(dim_comp_refs, sample) {
      if (length(dim_comp_refs) == 0L) return(sample$get_events(source = "raw"))
      if (length(dim_comp_refs) > 1L) Stop("Mixed compensation between individual channels is not implemented")
      comp_ref <- dim_comp_refs[1L]
      events <- private$get_cached(sample$id, comp_ref, NULL, NULL)
      if (!is.null(events)) return(events)
      if (comp_ref == "FCS") {
        meta <- sample$get_metadata()
        if (is.na(meta["spill"]) && is.na(meta["spillover"])) return(sample$get_events(source = "raw"))
        spill <- if (!is.na(meta["spillover"])) meta[["spillover"]] else meta[["spill"]]
        detectors <- sample$pnn_labels[sample$fluoro_indices]
        fluorochromes <- sample$pns_labels[sample$fluoro_indices]
        matrix <- Matrix$new(spill, detectors, fluorochromes, null_channels = sample$null_channels)
      } else {
        matrix <- self$get_comp_matrix(comp_ref)
      }
      events <- matrix$apply(sample)
      private$set_cached(events, sample$id, comp_ref, NULL, NULL)
      events
    },
    process_new_dims = function(sample, new_dims) {
      out <- list()
      for (new_dim in new_dims) {
        xform <- self$transformations[[new_dim$ratio_ref]]
        if (is.null(xform)) Stop("New dimensions must provide a transformation")
        xform_events <- xform$apply(sample)
        if (!is.null(new_dim$transformation_ref)) {
          xform_events <- self$get_transform(new_dim$transformation_ref)$apply(xform_events)
        }
        out[[length(out) + 1L]] <- as.numeric(xform_events)
      }
      out
    }
  )
)

.rename_list_item <- function(x, old, new) {
  nms <- names(x)
  nms[nms == old] <- new
  names(x) <- nms
  idx <- which(nms == new)
  c(x[-idx], x[idx])
}

.apply_parent_results <- function(sample, gate, results, parent_results) {
  parent_count <- if (is.null(parent_results)) {
    sample$event_count
  } else {
    results <- if (inherits(gate, "QuadrantGate")) {
      lapply(results, function(z) parent_results$events & z)
    } else {
      parent_results$events & results
    }
    parent_results$count
  }
  n_total <- as.numeric(sample$event_count)
  if (inherits(gate, "QuadrantGate")) {
    out <- list()
    for (q_id in names(results)) {
      q <- results[[q_id]]
      cnt <- sum(q)
      out[[q_id]] <- list(
        sample = sample$id,
        events = q,
        count = cnt,
        absolute_percent = cnt/n_total*100,
        relative_percent = cnt/as.numeric(parent_count)*100,
        gate_type = gate$gate_type
      )
    }
    return(out)
  }
  cnt <- sum(results)
  list(
    sample = sample$id,
    events = results,
    count = cnt,
    absolute_percent = cnt/n_total*100,
    relative_percent = if (parent_count == 0) 0 else cnt/as.numeric(parent_count)*100,
    gate_type = gate$gate_type
  )
}

# Tree rendering ------------------------------------------------------------

.render_tree <- function(root) {
  lines <- "root"
  walk <- function(node, prefix) {
    n <- length(node$children)
    for (i in seq_len(n)) {
      child <- node$children[[i]]
      last <- i == n
      lines <<- c(lines, paste0(prefix, if (last) "\u2570\u2500\u2500 " else "\u251c\u2500\u2500 ", child$name))
      walk(child, paste0(prefix, if (last) "    " else "\u2502   "))
    }
  }
  walk(root, "")
  out <- paste(lines, collapse = "\n")
  Encoding(out) <- "UTF-8"
  out
}

.tree_to_list <- function(node, include_gate = TRUE) {
  out <- list()
  if (!is.null(node$gate_type)) {
    out$gate_type <- node$gate_type
    out$custom_gates <- if (include_gate) node$custom_gates else stats::setNames(list(), character(0))
  }
  if (include_gate && !is.null(node$gate)) {
    out$gate <- node$gate
  }
  out$name <- node$name
  if (length(node$children) != 0L) {
    out$children <- lapply(node$children, .tree_to_list, include_gate = include_gate)
  }
  out
}

.tree_to_dot <- function(root) {
  esc <- function(z) gsub("\"", "\\\\\"", z)
  lines <- "digraph tree {"
  key <- function(node) paste0("/", paste(node$path_names(), collapse = "/"))
  lines <- c(lines, sprintf("    \"%s\" [label=\"%s\"];", esc(key(root)), esc(root$name)))
  for (node in root$descendants()) {
    lines <- c(lines, sprintf("    \"%s\" [label=\"%s\"];", esc(key(node)), esc(node$name)))
  }
  for (node in root$descendants()) {
    lines <- c(lines, sprintf("    \"%s\" -> \"%s\";", esc(key(node$parent)), esc(key(node))))
  }
  c(lines, "}")
}
