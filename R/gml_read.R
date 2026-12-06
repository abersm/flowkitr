# XML helpers ---------------------------------------------------------------

.GML_NS <- c(
  gating = "http://www.isac-net.org/std/Gating-ML/v2.0/gating",
  dt = "http://www.isac-net.org/std/Gating-ML/v2.0/datatypes",
  transforms = "http://www.isac-net.org/std/Gating-ML/v2.0/transformations"
)

#' Location of an XML element for error messages (its XPath)
#'
#' @noRd
.xml_line <- function(el) tryCatch(xml2::xml_path(el), error = function(e) "?")

#' Value of a namespaced attribute, or NULL when missing
#'
#' @noRd
.xattr <- function(el, name) {
  z <- xml2::xml_attr(el, name, ns = .GML_NS)
  if (length(z) == 0L || is.na(z)) NULL else z
}

.xfind <- function(el, xpath) xml2::xml_find_all(el, xpath, ns = .GML_NS)

.xfind1 <- function(el, xpath) {
  z <- .xfind(el, xpath)
  if (length(z) == 0L) NULL else z[[1L]]
}

.local_name <- function(el) sub("^.*:", "", xml2::xml_name(el))

.read_xml_doc <- function(x) {
  if (inherits(x, "xml_document")) return(x)
  if (inherits(x, "connection")) return(xml2::read_xml(x))
  xml2::read_xml(path.expand(x))
}

#' Determine whether an XML document is Gating-ML 2.0 or FlowJo workspace
#'
#' @noRd
.get_xml_type <- function(xml_file_or_path) {
  doc <- .read_xml_doc(xml_file_or_path)
  root <- xml2::xml_root(doc)
  schema <- xml2::read_xml(system.file("extdata", "Gating-ML.v2.0.xsd", package = "flowkitr"))
  valid <- isTRUE(suppressWarnings(tryCatch(xml2::xml_validate(doc, schema), error = function(e) FALSE)))
  if (valid) {
    doc_type <- "gatingml"
  } else {
    fj_version <- xml2::xml_attr(root, "flowJoVersion")
    if (!is.na(fj_version)) {
      if (as.integer(strsplit(fj_version, ".", fixed = TRUE)[[1L]][1L]) >= 10L) {
        doc_type <- "flowjo"
      } else {
        Stop("FlowKit only supports FlowJo workspaces for version 10 or higher.")
      }
    } else {
      Stop("File is neither GatingML 2.0 compliant nor a FlowJo workspace.")
    }
  }
  ns <- xml2::xml_ns(doc)
  if (!(.GML_NS[["gating"]] %in% ns)) Stop("GatingML namespace reference is missing from GatingML file")
  list(doc_type = doc_type, doc = doc, root = root)
}

# Element parsers -----------------------------------------------------------

.parse_dimension_element <- function(dim_el) {
  comp_ref <- .xattr(dim_el, "gating:compensation-ref")
  xform_ref <- .xattr(dim_el, "gating:transformation-ref")
  range_min <- .xattr(dim_el, "gating:min")
  range_max <- .xattr(dim_el, "gating:max")
  range_min <- if (is.null(range_min)) NULL else as.numeric(range_min)
  range_max <- if (is.null(range_max)) NULL else as.numeric(range_max)
  fcs_dim_el <- .xfind1(dim_el, "dt:fcs-dimension")
  if (is.null(fcs_dim_el)) {
    new_dim_el <- .xfind1(dim_el, "dt:new-dimension")
    if (is.null(new_dim_el)) {
      Stop(sprintf("Dimension invalid: neither fcs-dimension or new-dimension tags found (at %s)", .xml_line(dim_el)))
    }
    ratio_ref <- .xattr(new_dim_el, "dt:transformation-ref")
    if (is.null(ratio_ref)) Stop(sprintf("New dimensions must provide a transform reference (at %s)", .xml_line(dim_el)))
    return(RatioDimension$new(ratio_ref, comp_ref, xform_ref, range_min = range_min, range_max = range_max))
  }
  dim_id <- .xattr(fcs_dim_el, "dt:name")
  if (is.null(dim_id)) Stop(sprintf("Dimension name not found (at %s)", .xml_line(fcs_dim_el)))
  Dimension$new(dim_id, comp_ref, xform_ref, range_min = range_min, range_max = range_max)
}

.parse_divider_element <- function(div_el) {
  div_id <- .xattr(div_el, "gating:id")
  comp_ref <- .xattr(div_el, "gating:compensation-ref")
  xform_ref <- .xattr(div_el, "gating:transformation-ref")
  fcs_dim_el <- .xfind1(div_el, "dt:fcs-dimension")
  dim_id <- if (is.null(fcs_dim_el)) NULL else .xattr(fcs_dim_el, "dt:name")
  if (is.null(dim_id)) Stop(sprintf("Divider dimension name not found (at %s)", .xml_line(div_el)))
  values <- as.numeric(xml2::xml_text(.xfind(div_el, "gating:value")))
  QuadrantDivider$new(div_id, dim_id, comp_ref, values, xform_ref)
}

#' Parse ID, parent ID, and dimensions (or dividers) of gate element
#'
#' @noRd
.parse_gate_element <- function(gate_el) {
  gate_id <- .xattr(gate_el, "gating:id")
  parent_id <- .xattr(gate_el, "gating:parent_id")
  div_els <- .xfind(gate_el, "gating:divider")
  dims <- if (length(div_els) == 0L) {
    lapply(.xfind(gate_el, "gating:dimension"), .parse_dimension_element)
  } else {
    lapply(div_els, .parse_divider_element)
  }
  list(
    gate_id = gate_id,
    parent_id = parent_id,
    dimensions = dims
  )
}

.parse_coordinate_values <- function(parent_el) {
  coord_els <- .xfind(parent_el, "gating:coordinate")
  vapply(coord_els, function(z) {
    v <- .xattr(z, "dt:value")
    if (is.null(v)) Stop(sprintf("Coordinate must have only 1 value (at %s)", .xml_line(z)))
    as.numeric(v)
  }, numeric(1))
}

.parse_vertex_element <- function(vertex_el) {
  coord_els <- .xfind(vertex_el, "gating:coordinate")
  if (length(coord_els) != 2L) Stop(sprintf("Vertex must contain 2 coordinate values (at %s)", .xml_line(vertex_el)))
  .parse_coordinate_values(vertex_el)
}

#' Parse a Gating-ML gate element into a gate plus its parent ID
#' @noRd
.parse_gml_gate <- function(gate_el, gate_type, use_complement = FALSE) {
  info <- .parse_gate_element(gate_el)
  gate <- switch(
    gate_type,
    RectangleGate = RectangleGate$new(info$gate_id, info$dimensions, use_complement = use_complement),
    PolygonGate = {
      verts <- lapply(.xfind(gate_el, "gating:vertex"), .parse_vertex_element)
      PolygonGate$new(info$gate_id, info$dimensions, verts, use_complement = use_complement)
    },
    EllipsoidGate = {
      mean_el <- .xfind1(gate_el, "gating:mean")
      if (length(.xfind(mean_el, "gating:coordinate")) == 1L) {
        Stop(sprintf("Ellipsoids must have at least 2 dimensions (at %s)", .xml_line(gate_el)))
      }
      coords <- .parse_coordinate_values(mean_el)
      cov_el <- .xfind1(gate_el, "gating:covarianceMatrix")
      cov_rows <- lapply(.xfind(cov_el, "gating:row"), function(row_el) {
        vals <- as.numeric(xml2::xml_attr(.xfind(row_el, "gating:entry"), "dt:value", ns = .GML_NS))
        if (length(vals) != length(coords)) {
          Stop(sprintf("Covariance row entry value count must match # of dimensions (at %s)", .xml_line(row_el)))
        }
        vals
      })
      dist_el <- .xfind1(gate_el, "gating:distanceSquare")
      dist_sq <- as.numeric(.xattr(dist_el, "dt:value"))
      EllipsoidGate$new(info$gate_id, info$dimensions, coords, do.call(rbind, cov_rows), dist_sq)
    },
    QuadrantGate = {
      dividers <- info$dimensions
      if (length(dividers) < 1L) Stop(sprintf("Quadrant gates must have at least 1 divider (at %s)", .xml_line(gate_el)))
      quadrants <- lapply(.xfind(gate_el, "gating:Quadrant"), function(q_el) {
        q_id <- .xattr(q_el, "gating:id")
        refs <- character(0)
        ranges <- list()
        for (pos_el in .xfind(q_el, "gating:position")) {
          div_ref <- .xattr(pos_el, "gating:divider_ref")
          location <- as.numeric(.xattr(pos_el, "gating:location"))
          q_min <- q_max <- NA_real_
          dim_id <- NULL
          for (div in dividers) {
            if (!identical(div$id, div_ref)) next
            dim_id <- div$dimension_ref
            for (v in sort(div$values)) {
              if (v > location) {
                q_max <- v
                break
              }
              q_min <- v
            }
          }
          if (is.null(dim_id)) Stop(sprintf("Quadrant must define a divider reference (at %s)", .xml_line(pos_el)))
          refs <- c(refs, div_ref)
          ranges[[length(ranges) + 1L]] <- c(q_min, q_max)
        }
        Quadrant$new(q_id, divider_refs = refs, divider_ranges = ranges)
      })
      QuadrantGate$new(info$gate_id, dividers, quadrants)
    },
    BooleanGate = {
      op_el <- NULL
      for (op in c("and", "or", "not")) {
        op_el <- .xfind1(gate_el, paste0("gating:", op))
        if (!is.null(op_el)) {
          bool_type <- op
          break
        }
      }
      if (is.null(op_el)) {
        Stop(sprintf("Boolean gate must specify one of 'and', 'or', or 'not' (at %s)", .xml_line(gate_el)))
      }
      refs <- lapply(.xfind(op_el, "gating:gateReference"), function(ref_el) {
        ref <- .xattr(ref_el, "gating:ref")
        if (is.null(ref)) Stop(sprintf("Boolean gate reference must specify a 'ref' attribute (at %s)", .xml_line(ref_el)))
        comp <- .xattr(ref_el, "gating:use-as-complement")
        list(ref = ref, path = NULL, complement = !is.null(comp) && comp == "true")
      })
      BooleanGate$new(info$gate_id, bool_type, refs)
    },
    Stop(sprintf("Gate type %s is not supported", gate_type))
  )
  list(gate = gate, parent = info$parent_id)
}

.parse_matrix_element <- function(matrix_el) {
  matrix_id <- .xattr(matrix_el, "transforms:id")
  names_of <- function(xpath) {
    vapply(.xfind(matrix_el, xpath), function(z) {
      v <- .xattr(z, "dt:name")
      if (is.null(v)) Stop(sprintf("Dimension name not found (at %s)", .xml_line(z)))
      v
    }, character(1))
  }
  fluorochromes <- names_of("transforms:fluorochromes/dt:fcs-dimension")
  detectors <- names_of("transforms:detectors/dt:fcs-dimension")
  rows <- lapply(.xfind(matrix_el, "transforms:spectrum"), function(sp_el) {
    vapply(.xfind(sp_el, "transforms:coefficient"), function(co_el) {
      v <- .xattr(co_el, "transforms:value")
      if (is.null(v)) Stop(sprintf("Matrix coefficient must have only 1 value (at %s)", .xml_line(co_el)))
      as.numeric(v)
    }, numeric(1))
  })
  mat <- do.call(rbind, rows)
  list(
    id = matrix_id,
    matrix = Matrix$new(mat, detectors, fluorochromes)
  )
}

.parse_transformation_element <- function(xform_el) {
  xform_id <- .xattr(xform_el, "transforms:id")
  xform <- NULL
  req <- function(el, params, what) {
    vals <- lapply(params, function(p) .xattr(el, paste0("transforms:", p)))
    if (any(vapply(vals, is.null, logical(1)))) {
      Stop(sprintf("%s transform must provide %s attributes (at %s)", what, .quote_collapse(params), .xml_line(el)))
    }
    stats::setNames(as.numeric(unlist(vals)), params)
  }
  for (child in xml2::xml_children(xform_el)) {
    xform_type <- .local_name(child)
    xform <- switch(
      xform_type,
      fratio = {
        p <- req(child, c("A", "B", "C"), "Ratio")
        dim_ids <- vapply(.xfind(child, "dt:fcs-dimension"), function(z) {
          v <- .xattr(z, "dt:name")
          if (is.null(v)) Stop(sprintf("Dimension name not found (at %s)", .xml_line(z)))
          v
        }, character(1))
        RatioTransform$new(dim_ids, p[["A"]], p[["B"]], p[["C"]])
      },
      flog = {
        p <- req(child, c("T", "M"), "Log")
        LogTransform$new(p[["T"]], p[["M"]])
      },
      fasinh = {
        p <- req(child, c("T", "M", "A"), "Asinh")
        AsinhTransform$new(p[["T"]], p[["M"]], p[["A"]])
      },
      hyperlog = {
        p <- req(child, c("T", "W", "M", "A"), "Hyperlog")
        HyperlogTransform$new(p[["T"]], p[["W"]], p[["M"]], p[["A"]])
      },
      flin = {
        p <- req(child, c("T", "A"), "Linear")
        LinearTransform$new(p[["T"]], p[["A"]])
      },
      logicle = {
        p <- req(child, c("T", "W", "M", "A"), "Logicle")
        LogicleTransform$new(p[["T"]], p[["W"]], p[["M"]], p[["A"]])
      },
      xform
    )
  }
  list(
    id = xform_id,
    transform = xform
  )
}

# Parse ---------------------------------------------------------------------

.GML_GATE_TYPES <- c(
  "RectangleGate",
  "PolygonGate",
  "EllipsoidGate",
  "QuadrantGate",
  "BooleanGate"
)

#' Parse Gating-ML 2.0 document
#'
#' @param xml_file_or_path Path to Gating-ML 2.0 XML file, connection, or `xml2` document
#' @returns GatingStrategy object
#' @export
parse_gating_xml <- function(xml_file_or_path) {
  info <- .get_xml_type(xml_file_or_path)
  if (info$doc_type == "flowjo") Stop("File is a FlowJo workspace, use parse_wsp or the Workspace class.")
  root <- info$root
  gates <- list()
  for (gate_type in .GML_GATE_TYPES) {
    for (gate_el in .xfind(root, paste0("gating:", gate_type))) {
      g <- .parse_gml_gate(gate_el, gate_type)
      if (!is.null(gates[[g$gate$gate_name]])) {
        Stop(sprintf("Gate '%s' already exists. Duplicate gate names are not allowed.", g$gate$gate_name))
      }
      gates[[g$gate$gate_name]] <- g
    }
  }
  transformations <- list()
  for (xform_el in .xfind(root, "transforms:transformation")) {
    z <- .parse_transformation_element(xform_el)
    if (!is.null(z$transform)) {
      transformations[[z$id]] <- z$transform
    }
  }
  comp_matrices <- list()
  for (matrix_el in .xfind(root, "transforms:spectrumMatrix")) {
    z <- .parse_matrix_element(matrix_el)
    comp_matrices[[z$id]] <- z$matrix
  }
  gs <- GatingStrategy$new()
  for (c_id in names(comp_matrices)) {
    gs$add_comp_matrix(c_id, comp_matrices[[c_id]])
  }
  for (t_id in names(transformations)) {
    gs$add_transform(t_id, transformations[[t_id]])
  }
  .build_gate_tree(gs, gates)
  gs
}

#' Add parsed gates (with parent references) to a GatingStrategy in dependency order
#'
#' @noRd
.build_gate_tree <- function(gs, gates) {
  quadrant_ids <- from <- to <- character(0)
  is_bool_edge <- logical(0)
  for (g_id in names(gates)) {
    gate <- gates[[g_id]]$gate
    parent <- gates[[g_id]]$parent %||% "root"
    from <- c(from, parent)
    to <- c(to, g_id)
    is_bool_edge <- c(is_bool_edge, FALSE)
    if (inherits(gate, "QuadrantGate")) {
      for (q_id in names(gate$quadrants)) {
        from <- c(from, g_id)
        to <- c(to, q_id)
        is_bool_edge <- c(is_bool_edge, FALSE)
        quadrant_ids <- c(quadrant_ids, q_id)
      }
    }
    if (inherits(gate, "BooleanGate")) {
      for (ref in gate$gate_refs) {
        from <- c(from, ref$ref)
        to <- c(to, g_id)
        is_bool_edge <- c(is_bool_edge, TRUE)
      }
    }
  }
  order <- tryCatch(.topo_sort(from, to), GateTreeError = function(e) Stop("The given GatingML 2.0 file is invalid, cyclic gate dependencies are not allowed."))
  order <- order[!(order %in% quadrant_ids)]
  tree_from <- from[!is_bool_edge]
  tree_to <- to[!is_bool_edge]
  path_to <- function(node) {
    out <- seen <- node
    while (node != "root") {
      p <- tree_from[match(node, tree_to)]
      if (is.na(p)) Stop(sprintf("Gate '%s' references a parent that does not exist", node))
      if (p %in% seen) Stop("The given GatingML 2.0 file is invalid, cyclic gate dependencies are not allowed")
      out <- c(p, out)
      seen <- c(seen, p)
      node <- p
    }
    out
  }
  for (g_id in order) {
    if (g_id == "root") next
    if (is.null(gates[[g_id]])) Stop(sprintf("Gate '%s' is referenced but not defined", g_id), class = "GateReferenceError")
    gate <- gates[[g_id]]$gate
    if (inherits(gate, "BooleanGate")) {
      refs <- gate$gate_refs
      for (i in seq_along(refs)) {
        p <- path_to(refs[[i]]$ref)
        refs[[i]]$path <- p[-length(p)]
      }
      gate$gate_refs <- refs
    }
    p <- path_to(g_id)
    gs$add_gate(gate, p[-length(p)])
  }
  invisible(gs)
}
