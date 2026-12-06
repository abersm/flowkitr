# Conditions ----------------------------------------------------------------

.fk_condition <- function(message, class, type = c("error", "warning")) {
  structure(
    class = c(class, match.arg(type), "condition"),
    list(message = message, call = NULL)
  )
}

#' FlowKit error and warning classes
#'
#' Errors raised by flowkitr carry a class so they can be caught selectively with `tryCatch()`. Every error inherits from `"FlowKitException"`. Subclasses:
#' * `"GateTreeError"`: an error modifying a gate tree
#' * `"GateReferenceError"`: a gate could not be found or is ambiguous
#' * `"QuadrantReferenceError"`: a single `Quadrant` was requested where a gate is required
#' * `"FlowJoWSPParsingError"`: an error parsing a FlowJo workspace
#' * `"FCSParsingError"`, `"DataOffsetDiscrepancyError"`, `"MultipleDataSetsError"`: errors reading FCS files
#'
#' Warnings inherit from `"FlowKitWarning"` (subclass `"FlowJoWSPParsingWarning"`)
#' @name flowkit_exceptions
#' @examples
#' # tryCatch(gs$get_gate("missing"), GateReferenceError = function(e) NULL)
NULL

#' Signal a classed FlowKit error
#'
#' @param ... Message pieces, pasted together without a separator
#' @param class Character vector of condition classes added before `"FlowKitException"`
#' @returns Nothing. Called for its side effect of signaling an error
#' @noRd
Stop <- function(..., class = NULL) stop(.fk_condition(paste0(...), c(class, "FlowKitException")))

#' Signal a classed FlowKit warning
#'
#' @param ... Message pieces, pasted together without a separator
#' @param class Character vector of condition classes added before `"FlowKitWarning"`
#' @returns Nothing. Called for its side effect of signaling a warning
#' @noRd
Warning <- function(..., class = NULL) warning(.fk_condition(paste0(...), c(class, "FlowKitWarning"), type = "warning"))

# Helpers -------------------------------------------------------------------

#' Recursively deep copy R6 objects, including those nested in lists
#'
#' @param x Any R object
#' @returns Copy of `x` where every R6 object (also inside lists) is cloned
#' @noRd
.deep_copy <- function(x) {
  if (R6::is.R6(x)) return(x$clone(deep = TRUE))
  if (is.list(x) && !is.data.frame(x)) {
    x_attrs <- attributes(x)
    x <- lapply(x, .deep_copy)
    attributes(x) <- x_attrs
  }
  x
}

#' Format numbers the way Python's `str(float)` does
#'
#' Produces the shortest representation that round trips, with a trailing `.0` for whole numbers. Used when writing XML so output matches FlowKit
#' @param x Numeric vector
#' @returns Character vector with same length as `x`
#' @noRd
.py_num <- function(x) {
  if (is.character(x)) return(x)
  if (is.logical(x)) return(ifelse(x, "True", "False"))
  x <- as.numeric(x)
  out <- character(length(x))
  for (i in seq_along(x)) {
    v <- x[i]
    if (is.na(v)) {
      out[i] <- if (is.nan(v)) "nan" else "None"
    } else if (is.infinite(v)) {
      out[i] <- if (v > 0) "inf" else "-inf"
    } else if (v == round(v) && abs(v) < 1e16) {
      out[i] <- sprintf("%.1f", v)
    } else {
      z <- NA_character_
      for (d in 1L:17L) {
        z <- sprintf(paste0("%.", d, "g"), v)
        if (as.numeric(z) == v) break
      }
      # Python uses exponent notation only below 1e-4 or at/above 1e16
      if (grepl("e", z, fixed = TRUE)) {
        z_exp <- as.integer(sub("^.*e", "", z))
        if (z_exp >= -4L && z_exp < 16L) {
          z <- format(v, scientific = FALSE, digits = 17L)
          for (d in 1L:17L) {
            zz <- formatC(v, digits = d, format = "fg")
            if (as.numeric(zz) == v) {
              z <- zz
              break
            }
          }
          z <- trimws(z)
        } else {
          # e.g. "1e-05", "1.5e+16"
          z <- sub("e([+-])0?(\\d\\d)$", "e\\1\\2", z)
        }
      }
      out[i] <- z
    }
  }
  out
}

#' Convert a gate path into a character vector
#'
#' Accepts a character vector of gate names or a single string delimited by forward slashes, e.g. `"/root/singlets/live"`
#' @param gate_path `NULL`, character vector or slash-delimited string
#' @returns `NULL` or character vector
#' @noRd
.as_gate_path <- function(gate_path) {
  if (is.null(gate_path)) return(NULL)
  if (is.list(gate_path)) {
    gate_path <- unlist(gate_path, use.names = FALSE)
  }
  gate_path <- as.character(gate_path)
  if (length(gate_path) == 1L && grepl("/", gate_path, fixed = TRUE)) {
    gate_path <- strsplit(gate_path, "/", fixed = TRUE)[[1L]]
    gate_path <- gate_path[nzchar(gate_path)]
  }
  gate_path
}

.path_str <- function(gate_path) paste(gate_path, collapse = "/")

.quote_collapse <- function(x) paste0("'", x, "'", collapse = ", ")

#' Pythonic tuple formatting of a gate path, used in messages
#' @noRd
.tuple_str <- function(x) {
  if (length(x) == 1L) return(sprintf("('%s',)", x))
  sprintf("(%s)", .quote_collapse(x))
}

#' Read a whole file (or connection) as text
#' @noRd
.read_text <- function(x) {
  if (inherits(x, "connection")) return(paste(readLines(x, warn = FALSE), collapse = "\n"))
  paste(readLines(x, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

#' Pick the subset of a numeric matrix by column, always returning a matrix
#' @noRd
.cols <- function(x, j) x[, j, drop = FALSE]

#' Keep numeric matrix shape after a vectorized transform
#' @noRd
.keep_shape <- function(new, old) {
  if (!is.null(dim(old))) {
    dim(new) <- dim(old)
    dimnames(new) <- dimnames(old)
  }
  new
}

#' Stable topological sort (Kahn's algorithm by generations)
#'
#' Ordering matches `networkx.topological_sort`: nodes in order of first appearance, successors in edge insertion order
#' @param from,to Character vectors of edge endpoints
#' @returns Character vector of node keys
#' @noRd
.topo_sort <- function(from, to) {
  nodes <- unique(as.vector(rbind(from, to)))
  edge_key <- paste(from, to, sep = "\r")
  keep <- !duplicated(edge_key)
  from <- from[keep]
  to <- to[keep]
  indeg <- tabulate(match(to, nodes), nbins = length(nodes))
  succ <- split(to, factor(from, levels = nodes))
  out <- character(0)
  zero <- nodes[indeg == 0L]
  names(indeg) <- nodes
  while (length(zero) > 0L) {
    gen <- zero
    zero <- character(0)
    for (node in gen) {
      for (child in succ[[node]]) {
        indeg[[child]] <- indeg[[child]] - 1L
        if (indeg[[child]] == 0L) {
          zero <- c(zero, child)
        }
      }
    }
    out <- c(out, gen)
  }
  if (length(out) != length(nodes)) Stop("Cyclic gate dependencies are not allowed", class = "GateTreeError")
  out
}

.is_whole <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x) && x == round(x)

#' Base class for all flowkitr R6 objects
#'
#' Provides deep cloning that also copies R6 objects stored in lists
#' @noRd
FKObject <- R6::R6Class(
  "FKObject",
  cloneable = TRUE,
  private = list(deep_clone = function(name, value) .deep_copy(value))
)

#' Compare the public, non-function fields of 2 R6 objects
#'
#' @noRd
.r6_equal <- function(x, y) {
  if (!identical(class(x), class(y))) return(FALSE)
  nms <- setdiff(ls(x, sorted = TRUE), c(".__enclos_env__", "clone"))
  nms <- nms[!vapply(nms, function(z) is.function(x[[z]]) || startsWith(z, "."), logical(1), USE.NAMES = FALSE)]
  for (nm in nms) {
    a <- x[[nm]]
    b <- y[[nm]]
    if (R6::is.R6(a) && R6::is.R6(b)) {
      if (!.r6_equal(a, b)) return(FALSE)
    } else if (is.list(a) && is.list(b)) {
      if (length(a) != length(b)) return(FALSE)
      for (i in seq_along(a)) {
        if (R6::is.R6(a[[i]])) {
          if (!.r6_equal(a[[i]], b[[i]])) return(FALSE)
        } else if (!isTRUE(all.equal(a[[i]], b[[i]], tolerance = 0, check.attributes = FALSE))) {
          return(FALSE)
        }
      }
    } else if (!isTRUE(all.equal(a, b, tolerance = 0, check.attributes = FALSE))) {
      return(FALSE)
    }
  }
  TRUE
}

#' Test whether 2 flowkitr objects are equal
#'
#' Equivalent to Python's `__eq__` for FlowKit objects. Compares all public data fields (methods are ignored). `Sample` objects are compared by ID
#' @param x,y flowkitr objects (transforms, matrices, dimensions, gates, samples)
#' @returns Length 1 logical vector
#' @export
fk_equal <- function(x, y) {
  if (inherits(x, "Sample") && inherits(y, "Sample")) return(identical(x$id, y$id))
  .r6_equal(x, y)
}
