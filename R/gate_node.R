#' Gate tree node
#'
#' Node in [GatingStrategy] gate tree. Holds the template gate and any custom sample gates. Nodes can be used to navigate the tree but should not be used to modify it
#' @section Fields:
#' `name`, `gate`, `gate_type`, `custom_gates` (named list by sample ID), `parent`, `children`
#' @section Methods:
#' * `$add_custom_gate(sample_id, gate)`, `$is_custom_gate(sample_id)`, `$remove_custom_gate(sample_id)`
#' * `$get_gate(sample_id = NULL)`: Custom gate for `sample_id` if one exists, otherwise the template gate
#' * `$path()`: List of nodes from the root to this node
#' * `$path_names()`, `$ancestor_names()`: Character vectors of node names
#' * `$descendants()`: List of descendant nodes in pre-order
#' * `$height()`: Height of the subtree below this node
#' @export
GateNode <- R6::R6Class(
  "GateNode",
  public = list(
    name = NULL,
    gate = NULL,
    gate_type = NULL,
    custom_gates = NULL,
    parent = NULL,
    children = NULL,
    initialize = function(gate, parent_node) {
      self$gate <- gate
      self$custom_gates <- list()
      self$children <- list()
      if (is.null(gate)) {
        self$name <- "root"
        self$gate_type <- NULL
      } else {
        self$gate_type <- class(gate)[1L]
        self$name <- if (inherits(gate, "Quadrant")) gate$id else gate$gate_name
      }
      if (!is.null(parent_node)) {
        self$set_parent(parent_node)
      }
      if (inherits(gate, "QuadrantGate")) {
        for (q in gate$quadrants) {
          GateNode$new(q, self)
        }
      }
    },
    set_parent = function(parent_node) {
      if (!is.null(self$parent)) {
        sibs <- self$parent$children
        self$parent$children <- sibs[!vapply(sibs, function(z) identical(z, self), logical(1), USE.NAMES = FALSE)]
      }
      self$parent <- parent_node
      if (!is.null(parent_node)) {
        parent_node$children[[length(parent_node$children) + 1L]] <- self
      }
      invisible(self)
    },
    add_custom_gate = function(sample_id, gate) {
      gate_type <- class(gate)[1L]
      if (gate_type != self$gate_type) {
        Stop(sprintf("Custom gate must match the template gate type (given %s, should be %s)", gate_type, self$gate_type), class = "GateTreeError")
      }
      if (!is.null(self$custom_gates[[sample_id]])) Stop(sprintf("A custom gate already exists for %s", sample_id), class = "GateTreeError")
      if (!identical(self$gate$get_dimension_ids(), gate$get_dimension_ids())) {
        Stop("Custom gate dimensions IDs must match the template gate", class = "GateTreeError")
      }
      self$custom_gates[[sample_id]] <- gate
      invisible(self)
    },
    is_custom_gate = function(sample_id) !is.null(sample_id) && !is.null(self$custom_gates[[sample_id]]),
    remove_custom_gate = function(sample_id) {
      self$custom_gates[[sample_id]] <- NULL
      invisible(self)
    },
    get_gate = function(sample_id = NULL) {
      if (!is.null(sample_id) && !is.null(self$custom_gates[[sample_id]])) return(self$custom_gates[[sample_id]])
      self$gate
    },
    path = function() {
      out <- list(self)
      node <- self$parent
      while (!is.null(node)) {
        out <- c(list(node), out)
        node <- node$parent
      }
      out
    },
    path_names = function() vapply(self$path(), function(z) z$name, character(1)),
    ancestor_names = function() {
      z <- self$path_names()
      z[-length(z)]
    },
    descendants = function() {
      out <- list()
      for (child in self$children) {
        out <- c(out, list(child), child$descendants())
      }
      out
    },
    height = function() {
      if (length(self$children) == 0L) return(0L)
      1L + max(vapply(self$children, function(z) z$height(), integer(1), USE.NAMES = FALSE))
    },
    print = function(...) {
      cat(sprintf("GateNode('/%s')\n", paste(self$path_names(), collapse = "/")))
      invisible(self)
    }
  )
)

#' Deep copy a gate tree
#' @noRd
.copy_tree <- function(node, parent = NULL) {
  new_node <- GateNode$new(NULL, NULL)
  new_node$name <- node$name
  new_node$gate_type <- node$gate_type
  new_node$gate <- .deep_copy(node$gate)
  new_node$custom_gates <- .deep_copy(node$custom_gates)
  if (!is.null(parent)) {
    new_node$set_parent(parent)
  }
  # Quadrant nodes must share the Quadrant objects of their (copied) QuadrantGate
  for (child in node$children) .copy_tree(child, new_node)
  if (inherits(new_node$gate, "QuadrantGate")) {
    for (child in new_node$children) {
      q <- new_node$gate$quadrants[[child$name]]
      if (!is.null(q)) {
        child$gate <- q
      }
    }
  }
  new_node
}
