#' Dimension
#'
#' Single dimension of FCS event data, used to define gates
#' @section Methods:
#' * `$new(dimension_id, compensation_ref = "uncompensated", transformation_ref = NULL, range_min = NULL, range_max = NULL)`
#' @section Fields:
#' * `id`: Dimension ID, typically a PnN label
#' * `compensation_ref`: ID of a compensation matrix, `"uncompensated"`, or `"FCS"` (use the sample's spill)
#' * `transformation_ref`: ID of a transform, or `NULL`
#' * `min`, `max`: Rectangle gate boundaries (`NULL` means unbounded)
#' @export
Dimension <- R6::R6Class(
  "Dimension",
  inherit = FKObject,
  public = list(
    id = NULL,
    compensation_ref = NULL,
    transformation_ref = NULL,
    min = NULL,
    max = NULL,
    initialize = function(
        dimension_id,
        compensation_ref = "uncompensated",
        transformation_ref = NULL,
        range_min = NULL,
        range_max = NULL) {
      self$compensation_ref <- compensation_ref
      self$id <- dimension_id
      if (!is.null(transformation_ref) && !is.character(transformation_ref)) {
        Stop("Transformation reference must be a text string or NULL")
      }
      self$transformation_ref <- transformation_ref
      self$min <- .as_bound(range_min)
      self$max <- .as_bound(range_max)
    },
    print = function(...) {
      cat(sprintf("Dimension(id: %s)\n", self$id))
      invisible(self)
    }
  )
)

.as_bound <- function(x) if (is.null(x) || (length(x) == 1L && is.na(x))) NULL else as.numeric(x)

#' Ratio dimension
#'
#' Dimension defined by a [RatioTransform] of 2 channels
#' @section Methods:
#' * `$new(ratio_ref, compensation_ref, transformation_ref = NULL, range_min = NULL, range_max = NULL)`: `ratio_ref` is the ID of `RatioTransform`
#' @export
RatioDimension <- R6::R6Class(
  "RatioDimension",
  inherit = FKObject,
  public = list(
    ratio_ref = NULL,
    compensation_ref = NULL,
    transformation_ref = NULL,
    min = NULL,
    max = NULL,
    initialize = function(
        ratio_ref,
        compensation_ref,
        transformation_ref = NULL,
        range_min = NULL,
        range_max = NULL) {
      self$ratio_ref <- ratio_ref
      self$compensation_ref <- compensation_ref
      self$transformation_ref <- transformation_ref
      self$min <- .as_bound(range_min)
      self$max <- .as_bound(range_max)
    },
    print = function(...) {
      cat(sprintf("RatioDimension(ratio_reference: %s)\n", self$ratio_ref))
      invisible(self)
    }
  ),
  active = list(id = function() self$ratio_ref)
)

#' Quadrant divider
#'
#' Divides single dimension at 1 or more values, used to define a [QuadrantGate]
#' @section Methods:
#' * `$new(divider_id, dimension_ref, compensation_ref, values, transformation_ref = NULL)`
#' @export
QuadrantDivider <- R6::R6Class(
  "QuadrantDivider",
  inherit = FKObject,
  public = list(
    id = NULL,
    dimension_ref = NULL,
    compensation_ref = NULL,
    transformation_ref = NULL,
    values = NULL,
    initialize = function(divider_id, dimension_ref, compensation_ref, values, transformation_ref = NULL) {
      self$id <- divider_id
      self$dimension_ref <- dimension_ref
      self$compensation_ref <- compensation_ref
      self$transformation_ref <- transformation_ref
      self$values <- as.numeric(unlist(values))
    },
    print = function(...) {
      cat(sprintf("QuadrantDivider(id: %s, dim_ref: %s)\n", self$id, self$dimension_ref))
      invisible(self)
    }
  )
)
