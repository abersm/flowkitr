# Gating helpers ------------------------------------------------------------

#' Test which points fall inside a polygon
#'
#' Uses winding number method, which handles self-intersecting polygons. Points on the edge may be inside or outside
#' @param poly_vertices Numeric matrix with 2 columns (x, y), or list of length 2 numeric vectors
#' @param points Numeric matrix with 2 columns
#' @returns Logical vector with 1 value per row of `points`
#' @export
points_in_polygon <- function(poly_vertices, points) {
  v <- .as_vertex_matrix(poly_vertices)
  points <- as.matrix(points)
  wind <- .Call(C_points_in_polygon, as.numeric(v[, 1L]), as.numeric(v[, 2L]), as.numeric(points[, 1L]), as.numeric(points[, 2L]))
  wind %% 2L != 0L
}

#' Test which points fall inside an ellipsoid
#'
#' Points on the boundary are inside. Works in any number of dimensions
#' @param ellipsoid_covariance_matrix Covariance matrix (n x n)
#' @param ellipsoid_means Center of the ellipsoid (length n)
#' @param ellipsoid_distance_square Square of the Mahalanobis distance of the boundary
#' @param points Numeric matrix with n columns
#' @returns Logical vector with 1 value per row of `points`
#' @export
points_in_ellipsoid <- function(ellipsoid_covariance_matrix, ellipsoid_means, ellipsoid_distance_square, points) {
  points <- as.matrix(points)
  translated <- sweep(points, 2L, as.numeric(ellipsoid_means))
  cov_inv <- solve(as.matrix(ellipsoid_covariance_matrix))
  rot <- (translated %*% cov_inv)*translated
  out <- rowSums(rot) <= ellipsoid_distance_square
  out[is.na(out)] <- FALSE
  out
}

.as_vertex_matrix <- function(vertices) {
  out <- if (is.matrix(vertices)) {
    vertices
  } else if (is.data.frame(vertices)) {
    as.matrix(vertices)
  } else {
    do.call(rbind, lapply(vertices, as.numeric))
  }
  storage.mode(out) <- "double"
  dimnames(out) <- NULL
  out
}

.dim_lookup_id <- function(dim) if (inherits(dim, "RatioDimension")) dim$ratio_ref else dim$id

.column <- function(df_events, id) {
  out <- if (is.matrix(df_events)) df_events[, id] else .subset2(df_events, id)
  if (is.null(out)) Stop(sprintf("Column '%s' not found in event data", id))
  out
}

.bool_ref_key <- function(ref, path) paste(c(path, ref), collapse = "/")

# Classes -------------------------------------------------------------------

#' Gate base class
#'
#' Abstract base class for gates. All gates have a `gate_name`, a list of `dimensions` and a `gate_type`
#' @section Methods:
#' * `$get_dimension(dim_id)`: Dimension with the given ID (or `NULL`)
#' * `$get_dimension_ids()`: Character vector of dimension IDs
#' * `$apply(df_events)`: Logical vector of gate membership. `df_events` is a data frame (or named list) with columns named by dimension IDs
#' @export
Gate <- R6::R6Class(
  "Gate",
  inherit = FKObject,
  public = list(
    gate_name = NULL,
    dimensions = NULL,
    gate_type = NULL,
    initialize = function(gate_name, dimensions) {
      self$gate_name <- gate_name
      self$dimensions <- if (is.null(dimensions)) list() else .as_dim_list(dimensions)
    },
    get_dimension = function(dim_id) {
      for (dim in self$dimensions) {
        if (identical(dim$id, dim_id)) return(dim)
      }
      NULL
    },
    get_dimension_ids = function() {
      vapply(self$dimensions, function(z) z$id %||% NA_character_, character(1))
    },
    apply = function(df_events) {
      Stop("'apply' is not implemented for the Gate base class")
    }
  )
)

.as_dim_list <- function(dimensions) {
  if (R6::is.R6(dimensions)) return(list(dimensions))
  as.list(dimensions)
}

#' Rectangle gate
#'
#' Gating-ML rectangle gate. Can have 1 (range gate) or more dimensions; each dimension sets a minimum, a maximum, or both. Events are inside when `min <= x < max`
#' @section Methods:
#' * `$new(gate_name, dimensions, use_complement = FALSE)`: `dimensions` is a list of [Dimension] (or [RatioDimension]) objects
#' * `$apply(df_events)`: Logical vector of gate membership
#' @export
RectangleGate <- R6::R6Class(
  "RectangleGate",
  inherit = Gate,
  public = list(
    use_complement = FALSE,
    initialize = function(gate_name, dimensions, use_complement = FALSE) {
      super$initialize(gate_name, dimensions)
      self$gate_type <- "RectangleGate"
      self$use_complement <- use_complement
    },
    print = function(...) {
      cat(sprintf("RectangleGate(%s, dims: %i)\n", self$gate_name, length(self$dimensions)))
      invisible(self)
    },
    apply = function(df_events) {
      n <- if (is.matrix(df_events)) nrow(df_events) else length(.subset2(df_events, 1L))
      out <- rep_len(TRUE, n)
      for (dim in self$dimensions) {
        v <- .column(df_events, .dim_lookup_id(dim))
        if (!is.null(dim$min)) {
          out <- out & (v >= dim$min)
        }
        if (!is.null(dim$max)) {
          out <- out & (v < dim$max)
        }
      }
      out[is.na(out)] <- FALSE
      if (self$use_complement) {
        out <- !out
      }
      out
    }
  )
)

#' Polygon gate
#'
#' Gating-ML polygon gate with exactly 2 dimensions and at least 3 vertices. Interior regions follow the winding number rule
#' @section Methods:
#' * `$new(gate_name, dimensions, vertices, use_complement = FALSE)`: `vertices` is a 2-column numeric matrix or a list of length 2 numeric vectors
#' * `$apply(df_events)`: Logical vector of gate membership
#' @export
PolygonGate <- R6::R6Class(
  "PolygonGate",
  inherit = Gate,
  public = list(
    use_complement = FALSE,
    initialize = function(gate_name, dimensions, vertices, use_complement = FALSE) {
      super$initialize(gate_name, dimensions)
      self$vertices <- vertices
      self$gate_type <- "PolygonGate"
      self$use_complement <- use_complement
    },
    print = function(...) {
      cat(sprintf("PolygonGate(%s, vertices: %i)\n", self$gate_name, nrow(self$vertices)))
      invisible(self)
    },
    apply = function(df_events) {
      ids <- vapply(self$dimensions, .dim_lookup_id, character(1))
      pts <- cbind(.column(df_events, ids[1L]), .column(df_events, ids[2L]))
      out <- points_in_polygon(self$vertices, pts)
      if (self$use_complement) {
        out <- !out
      }
      out
    }
  ),
  private = list(.vertices = NULL),
  active = list(
    # Always stored as a 2-column numeric matrix
    vertices = function(value) {
      if (missing(value)) return(private$.vertices)
      private$.vertices <- .as_vertex_matrix(value)
    }
  )
)

#' Ellipsoid gate
#'
#' Gating-ML ellipsoid gate with 2 or more dimensions, defined by a center (`coordinates`), a covariance matrix and the square of the Mahalanobis distance of the boundary
#' @section Methods:
#' * `$new(gate_name, dimensions, coordinates, covariance_matrix, distance_square)`
#' * `$apply(df_events)`: Logical vector of gate membership
#' @export
EllipsoidGate <- R6::R6Class(
  "EllipsoidGate",
  inherit = Gate,
  public = list(
    coordinates = NULL,
    covariance_matrix = NULL,
    distance_square = NULL,
    initialize = function(gate_name, dimensions, coordinates, covariance_matrix, distance_square) {
      super$initialize(gate_name, dimensions)
      self$gate_type <- "EllipsoidGate"
      coordinates <- as.numeric(unlist(coordinates))
      if (is.list(covariance_matrix)) {
        covariance_matrix <- do.call(rbind, lapply(covariance_matrix, as.numeric))
      }
      covariance_matrix <- as.matrix(covariance_matrix)
      dimnames(covariance_matrix) <- NULL
      if (length(coordinates) == 1L) Stop("Ellipsoids must have at least 2 dimensions")
      if (nrow(covariance_matrix) != length(coordinates)) Stop("Covariance row entry value count must match # of dimensions")
      self$coordinates <- coordinates
      self$covariance_matrix <- covariance_matrix
      self$distance_square <- distance_square
    },
    print = function(...) {
      cat(sprintf("EllipsoidGate(%s, coords: [%s])\n", self$gate_name, paste(self$coordinates, collapse = ", ")))
      invisible(self)
    },
    apply = function(df_events) {
      ids <- vapply(self$dimensions, .dim_lookup_id, character(1))
      pts <- do.call(cbind, lapply(ids, function(z) .column(df_events, z)))
      points_in_ellipsoid(self$covariance_matrix, self$coordinates, self$distance_square, pts)
    }
  )
)

#' Quadrant
#'
#' Single region of [QuadrantGate], bounded by ranges of [QuadrantDivider] objects
#' @section Methods:
#' * `$new(quadrant_id, divider_refs, divider_ranges)`: `divider_ranges` is a list with 1 length 2 numeric vector (min, max) per divider reference. Use `NA` (or `NULL`) for an unbounded side
#' * `$get_divider_range(div_ref)`: Length 2 numeric vector (min, max)
#' @export
Quadrant <- R6::R6Class(
  "Quadrant",
  inherit = FKObject,
  public = list(
    id = NULL,
    divider_refs = NULL,
    initialize = function(quadrant_id, divider_refs, divider_ranges) {
      self$id <- quadrant_id
      divider_refs <- as.character(divider_refs)
      if (length(divider_refs) != length(divider_ranges)) Stop("A min/max range must be specified for each divider reference")
      self$divider_refs <- divider_refs
      ranges <- list()
      for (i in seq_along(divider_ranges)) {
        r <- divider_ranges[[i]]
        if (is.list(r)) {
          r <- vapply(r, function(z) if (is.null(z)) NA_real_ else as.numeric(z), numeric(1))
        }
        if (length(r) != 2L) Stop("Each divider range must have both a min & max value")
        ranges[[divider_refs[i]]] <- as.numeric(r)
      }
      if (length(ranges) != length(divider_refs)) Stop("Failed to parse divider ranges")
      private$divider_ranges <- ranges
    },
    get_divider_range = function(div_ref) private$divider_ranges[[div_ref]],
    print = function(...) {
      cat(sprintf("Quadrant(%s, dividers: %i)\n", self$id, length(self$divider_refs)))
      invisible(self)
    }
  ),
  private = list(divider_ranges = NULL)
)

#' Quadrant gate
#'
#' Gating-ML quadrant gate: collection of [Quadrant] regions defined by 1 or more [QuadrantDivider] objects. Only individual quadrants can be used as parent gates or in Boolean gates
#' @section Methods:
#' * `$new(gate_name, dividers, quadrants)`: Lists of `QuadrantDivider` and `Quadrant` objects
#' * `$apply(df_events)`: Named list (1 element per quadrant ID) of logical vectors
#' @section Fields:
#' `dimensions` holds the dividers; `quadrants` is a named list of `Quadrant` objects
#' @export
QuadrantGate <- R6::R6Class(
  "QuadrantGate",
  inherit = Gate,
  public = list(
    quadrants = NULL,
    initialize = function(gate_name, dividers, quadrants) {
      super$initialize(gate_name, dividers)
      self$gate_type <- "QuadrantGate"
      if (length(self$dimensions) < 1L) Stop("Quadrant gates must have at least 1 divider")
      div_ids <- vapply(self$dimensions, function(z) z$id, character(1))
      quadrants <- if (R6::is.R6(quadrants)) list(quadrants) else as.list(quadrants)
      for (q in quadrants) {
        if (!all(q$divider_refs %in% div_ids)) Stop("Quadrant must define a divider reference")
      }
      self$quadrants <- stats::setNames(quadrants, vapply(quadrants, function(z) z$id, character(1)))
    },
    print = function(...) {
      cat(sprintf("QuadrantGate(%s, quadrants: %i)\n", self$gate_name, length(self$quadrants)))
      invisible(self)
    },
    apply = function(df_events) {
      dim_lut <- stats::setNames(
        vapply(self$dimensions, function(z) z$dimension_ref, character(1)),
        vapply(self$dimensions, function(z) z$id, character(1))
      )
      out <- list()
      n <- if (is.matrix(df_events)) nrow(df_events) else length(.subset2(df_events, 1L))
      for (q in self$quadrants) {
        res <- rep_len(TRUE, n)
        for (div_ref in q$divider_refs) {
          v <- .column(df_events, dim_lut[[div_ref]])
          r <- q$get_divider_range(div_ref)
          if (!is.na(r[1L])) {
            res <- res & (v >= r[1L])
          }
          if (!is.na(r[2L])) {
            res <- res & (v < r[2L])
          }
        }
        res[is.na(res)] <- FALSE
        out[[q$id]] <- res
      }
      out
    }
  )
)

#' Boolean gate
#'
#' Gating-ML Boolean gate combining other gates with AND, OR or NOT
#' @section Methods:
#' * `$new(gate_name, bool_type, gate_refs)`: `bool_type` is `"and"`, `"or"` or `"not"` (case-insensitive). `gate_refs` is a list of gate references, each a list with elements "ref" (gate name), "path" (character vector of the referenced gate's ancestors, starting with `"root"`) and "complement" (logical)
#' * `$apply(df_events)`: Logical vector. `df_events` is a named list (or data frame) of logical vectors, named by each reference's full path, e.g. `"root/Gate1"`
#' @export
BooleanGate <- R6::R6Class(
  "BooleanGate",
  inherit = Gate,
  public = list(
    type = NULL,
    gate_refs = NULL,
    initialize = function(gate_name, bool_type, gate_refs) {
      super$initialize(gate_name, NULL)
      self$gate_type <- "BooleanGate"
      bool_type <- tolower(bool_type)
      if (!(bool_type %in% c("and", "or", "not"))) Stop("Boolean gate must specify one of 'and', 'or', or 'not'")
      self$type <- bool_type
      self$gate_refs <- lapply(gate_refs, function(z) {
        list(ref = z$ref, path = .as_gate_path(z$path), complement = isTRUE(z$complement))
      })
    },
    print = function(...) {
      cat(sprintf("BooleanGate(%s, type: %s)\n", self$gate_name, self$type))
      invisible(self)
    },
    apply = function(df_events) {
      all_results <- lapply(self$gate_refs, function(z) {
        v <- .column(df_events, .bool_ref_key(z$ref, z$path))
        if (z$complement) !v else v
      })
      switch(
        self$type,
        and = Reduce(`&`, all_results),
        or = Reduce(`|`, all_results),
        not = !all_results[[1L]],
        Stop("Boolean gate must specify one of 'and', 'or', or 'not'")
      )
    }
  )
)

#' Test whether an object is a flowkitr gate
#'
#' @param x Object
#' @returns Length 1 logical vector
#' @export
is_gate <- function(x) inherits(x, "Gate")

# FlowJo ellipse ------------------------------------------------------------

#' FlowJo ellipsoid gate (internal)
#'
#' FlowJo stores ellipses as foci plus 4 edge points in a 256 x 256 display space. Converted to polygon for analysis
#' @noRd
WSPEllipsoidGate <- R6::R6Class(
  "WSPEllipsoidGate",
  inherit = Gate,
  public = list(
    foci = NULL,
    edge_vertices = NULL,
    use_complement = FALSE,
    parent = NULL,
    initialize = function(gate_name, dimensions, foci, edge_vertices, use_complement = FALSE) {
      super$initialize(gate_name, dimensions)
      self$gate_type <- "WSPEllipsoidGate"
      self$foci <- foci
      self$edge_vertices <- edge_vertices
      self$use_complement <- use_complement
    },
    convert_to_polygon_gate = function(transforms, n_vertices = 128L) {
      foci <- self$foci/256
      center <- (foci[1L, ] + foci[2L, ])/2
      slope <- (foci[2L, 2L] - foci[1L, 2L])/(foci[2L, 1L] - foci[1L, 1L])
      theta <- atan(slope)
      r <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), nrow = 2L)
      foci_origin <- sweep(foci, 2L, center)
      edge_origin <- sweep(self$edge_vertices/256, 2L, center)
      foci_rot <- as.numeric(foci_origin[1L, ] %*% r)
      rv1 <- abs(as.numeric(edge_origin[1L, ] %*% r))
      rv3 <- abs(as.numeric(edge_origin[3L, ] %*% r))
      rv1_pos <- which.max(rv1)
      rv3_pos <- which.max(rv3)
      if (rv1_pos == rv3_pos) {
        Stop(sprintf("Cannot determine major axis of FlowJo ellipse gate '%s'", self$gate_name), class = "FlowJoWSPParsingError")
      }
      a <- if (rv1[rv1_pos] >= rv3[rv3_pos]) rv1[rv1_pos] else rv3[rv3_pos]
      b <- sqrt(abs(foci_rot[1L]^2 - a^2))
      angles <- 2*pi*(seq.int(from = 0, length.out = n_vertices)/n_vertices)
      if (rv1_pos == 1L) {
        x <- a*cos(angles)
        y <- b*sin(angles)
      } else {
        x <- b*cos(angles)
        y <- a*sin(angles)
      }
      xy <- cbind(x, y) %*% solve(r)
      xy <- sweep(xy, 2L, center, "+")
      for (i in seq_along(transforms)) {
        xform_range <- if (inherits(transforms[[i]], "WSPBiexTransform")) 4096 else 1
        xy[, i] <- xy[, i]*xform_range
      }
      PolygonGate$new(self$gate_name, self$dimensions, xy, use_complement = self$use_complement)
    },
    apply = function(df_events) NULL
  )
)
