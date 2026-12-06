#' Gating results
#'
#' Returned by `GatingStrategy$gate_sample()` and the `get_gating_results()` methods of [Session] and [Workspace]. Not created directly by users
#' @section Fields:
#' * `sample_id`
#' * `report`: Data frame with columns "sample_id", "gate_path" (list column of character vectors), "gate_name", "gate_type", "quadrant_parent", "parent", "count", "absolute_percent", "relative_percent", "level"
#' @section Methods:
#' * `$get_gate_membership(gate_name, gate_path = NULL)`: Logical vector (1 value per sample event)
#' * `$get_gate_count(gate_name, gate_path = NULL)`
#' * `$get_gate_absolute_percent(gate_name, gate_path = NULL)`
#' * `$get_gate_relative_percent(gate_name, gate_path = NULL)`
#' @export
GatingResults <- R6::R6Class(
  "GatingResults",
  inherit = FKObject,
  public = list(
    report = NULL,
    sample_id = NULL,
    initialize = function(results_dict, sample_id) {
      private$raw_results <- results_dict
      self$sample_id <- sample_id
      private$process_results()
    },
    print = function(...) {
      cat(sprintf("GatingResults(sample: %s, %i gates)\n", self$sample_id, Nrow(self$report)))
      invisible(self)
    },
    get_gate_membership = function(gate_name, gate_path = NULL) {
      paths <- private$gate_lut[[gate_name]]
      if (is.null(paths)) Stop(sprintf("Gate name %s was not found in gating results", gate_name), class = "GateReferenceError")
      if (length(paths) > 1L) {
        if (is.null(gate_path)) Stop(sprintf("Gate name %s is ambiguous, specify the full gate path", gate_name))
        path_key <- .node_key(.as_gate_path(gate_path))
      } else {
        path_key <- paths[[1L]]
      }
      rpt <- self$report
      quad_parent <- unique(rpt$quadrant_parent[rpt$sample_id == self$sample_id & rpt$gate_name == gate_name])
      if (length(quad_parent) == 1L && is.na(quad_parent)) {
        res <- private$raw_results[[.node_key(c(.key_split(path_key), gate_name))]]
        if (is.null(res)) Stop(sprintf("Gate %s with the given gate path was not found", gate_name), class = "GateReferenceError")
        return(res$events)
      }
      if (length(quad_parent) == 1L) {
        path <- .key_split(path_key)
        # Accept gate tree path, which ends with owning QuadrantGate
        if (length(path) > 0L && path[length(path)] == quad_parent && !(path_key %in% private$gate_lut[[gate_name]])) {
          path <- path[-length(path)]
        }
        res <- private$raw_results[[.node_key(c(path, quad_parent))]][[gate_name]]
        if (is.null(res)) Stop(sprintf("Gate %s with the given gate path was not found", gate_name), class = "GateReferenceError")
        return(res$events)
      }
      Stop(sprintf("Report as bug: The gate %s appears to have multiple quadrant parents.", gate_name))
    },
    get_gate_count = function(gate_name, gate_path = NULL) private$filter_report(gate_name, gate_path)$count[1L],
    get_gate_absolute_percent = function(gate_name, gate_path = NULL) private$filter_report(gate_name, gate_path)$absolute_percent[1L],
    get_gate_relative_percent = function(gate_name, gate_path = NULL) private$filter_report(gate_name, gate_path)$relative_percent[1L]
  ),
  private = list(
    raw_results = NULL,
    gate_lut = NULL,
    process_results = function() {
      rows <- list()
      lut <- list()
      add_row <- function(res, gate_name, quadrant_parent) {
        rows[[length(rows) + 1L]] <<- list(
          sample_id = res$sample,
          gate_path = res$gate_path,
          gate_name = gate_name,
          gate_type = res$gate_type,
          quadrant_parent = quadrant_parent,
          parent = res$parent,
          count = as.integer(res$count),
          absolute_percent = res$absolute_percent,
          relative_percent = res$relative_percent
        )
        path_key <- .node_key(res$gate_path)
        lut[[gate_name]] <<- c(lut[[gate_name]], path_key)
      }
      for (key in names(private$raw_results)) {
        res <- private$raw_results[[key]]
        if (is.null(res$events)) {
          g_name <- .key_split(key)
          g_name <- g_name[length(g_name)]
          for (q_id in names(res)) {
            add_row(res[[q_id]], q_id, g_name)
          }
        } else {
          parts <- .key_split(key)
          add_row(res, parts[length(parts)], NA_character_)
        }
      }
      private$gate_lut <- lut
      self$report <- .results_rows_to_df(rows)
    },
    filter_report = function(gate_name, gate_path = NULL) {
      rpt <- self$report
      idx <- rpt$sample_id == self$sample_id & rpt$gate_name == gate_name
      if (!is.null(gate_path)) {
        gate_path <- .as_gate_path(gate_path)
        idx <- idx & vapply(rpt$gate_path, function(z) identical(z, gate_path), logical(1))
      } else if (sum(idx) > 1L) {
        Stop(sprintf("Gate name %s is ambiguous, specify the full gate path", gate_name))
      }
      if (!any(idx)) Stop(sprintf("Gate name %s was not found in gating results", gate_name), class = "GateReferenceError")
      rpt[idx, , drop = FALSE]
    }
  )
)

.empty_report <- function() {
  data.frame(
    sample_id = character(0),
    gate_path = I(list()),
    gate_name = character(0),
    gate_type = character(0),
    quadrant_parent = character(0),
    parent = character(0),
    count = integer(0),
    absolute_percent = numeric(0),
    relative_percent = numeric(0),
    level = integer(0),
    stringsAsFactors = FALSE
  )
}

.results_rows_to_df <- function(rows) {
  if (length(rows) == 0L) return(.empty_report())
  get <- function(nm, type) vapply(rows, function(z) z[[nm]], type)
  gate_path <- lapply(rows, function(z) z$gate_path)
  df <- data.frame(
    sample_id = get("sample_id", character(1)),
    gate_path = I(gate_path),
    gate_name = get("gate_name", character(1)),
    gate_type = get("gate_type", character(1)),
    quadrant_parent = get("quadrant_parent", character(1)),
    parent = get("parent", character(1)),
    count = get("count", integer(1)),
    absolute_percent = get("absolute_percent", numeric(1)),
    relative_percent = get("relative_percent", numeric(1)),
    stringsAsFactors = FALSE
  )
  df$level <- lengths(gate_path)
  .sort_report(df)
}

.sort_report <- function(df) {
  ord <- order(df$sample_id, df$level, df$gate_name, method = "radix")
  df <- df[ord, , drop = FALSE]
  rownames(df) <- NULL
  df
}
