.ns_attrs <- function() {
  c(
    "xmlns:gating" = .GML_NS[["gating"]],
    "xmlns:data-type" = .GML_NS[["dt"]],
    "xmlns:transforms" = .GML_NS[["transforms"]]
  )
}

.add_child <- function(parent, name, attrs = NULL) {
  do.call(xml2::xml_add_child, c(list(parent, name), as.list(attrs)))
}

.add_matrix_to_gml <- function(root, matrix_id, matrix) {
  m_el <- .add_child(root, "transforms:spectrumMatrix", c("transforms:id" = matrix_id))
  fl_el <- .add_child(m_el, "transforms:fluorochromes")
  for (f in matrix$fluorochromes) {
    .add_child(fl_el, "data-type:fcs-dimension", c("data-type:name" = f))
  }
  det_el <- .add_child(m_el, "transforms:detectors")
  for (d in matrix$detectors) {
    .add_child(det_el, "data-type:fcs-dimension", c("data-type:name" = d))
  }
  mat <- matrix$matrix
  for (i in seq_len(nrow(mat))) {
    row_el <- .add_child(m_el, "transforms:spectrum")
    for (v in mat[i, ]) {
      .add_child(row_el, "transforms:coefficient", c("transforms:value" = .py_num(v)))
    }
  }
  invisible(m_el)
}

.add_transform_to_gml <- function(root, transform_id, transform) {
  x_el <- .add_child(root, "transforms:transformation", c("transforms:id" = transform_id))
  p <- function(nm, v) stats::setNames(.py_num(v), paste0("transforms:", nm))
  if (inherits(transform, "RatioTransform")) {
    r_el <- .add_child(x_el, "transforms:fratio", c(p("A", transform$param_a), p("B", transform$param_b), p("C", transform$param_c)))
    for (d in transform$dimensions) {
      .add_child(r_el, "data-type:fcs-dimension", c("data-type:name" = d))
    }
  } else if (inherits(transform, "LogTransform")) {
    .add_child(x_el, "transforms:flog", c(p("T", transform$param_t), p("M", transform$param_m)))
  } else if (inherits(transform, "AsinhTransform")) {
    .add_child(x_el, "transforms:fasinh", c(p("T", transform$param_t), p("M", transform$param_m), p("A", transform$param_a)))
  } else if (inherits(transform, "LogicleTransform")) {
    .add_child(x_el, "transforms:logicle", c(p("T", transform$param_t), p("W", transform$param_w), p("M", transform$param_m), p("A", transform$param_a)))
  } else if (inherits(transform, "HyperlogTransform")) {
    .add_child(x_el, "transforms:hyperlog", c(p("T", transform$param_t), p("W", transform$param_w), p("M", transform$param_m), p("A", transform$param_a)))
  } else if (inherits(transform, "LinearTransform")) {
    .add_child(x_el, "transforms:flin", c(p("T", transform$param_t), p("A", transform$param_a)))
  }
  invisible(x_el)
}

.add_gate_dims_to_gml <- function(gate_el, gate) {
  for (dim in gate$dimensions) {
    attrs <- character(0)
    if (inherits(dim, "QuadrantDivider")) {
      dim_type <- "quad"
      el_name <- "gating:divider"
      attrs <- c("gating:id" = dim$id)
    } else if (inherits(dim, "RatioDimension")) {
      dim_type <- "ratio"
      el_name <- "gating:dimension"
    } else {
      dim_type <- "dim"
      el_name <- "gating:dimension"
    }
    if (!is.null(dim$compensation_ref)) {
      attrs <- c(attrs, "gating:compensation-ref" = dim$compensation_ref)
    }
    if (!is.null(dim$transformation_ref)) {
      attrs <- c(attrs, "gating:transformation-ref" = dim$transformation_ref)
    }
    if (dim_type != "quad") {
      if (!is.null(dim$min)) {
        attrs <- c(attrs, "gating:min" = .py_num(dim$min))
      }
      if (!is.null(dim$max)) {
        attrs <- c(attrs, "gating:max" = .py_num(dim$max))
      }
    }
    dim_el <- .add_child(gate_el, el_name, attrs)
    if (dim_type == "ratio") {
      .add_child(dim_el, "data-type:new-dimension", c("data-type:transformation-ref" = dim$ratio_ref))
    } else if (dim_type == "dim") {
      .add_child(dim_el, "data-type:fcs-dimension", c("data-type:name" = dim$id))
    } else {
      .add_child(dim_el, "data-type:fcs-dimension", c("data-type:name" = dim$dimension_ref))
      for (v in dim$values) {
        xml2::xml_add_child(dim_el, "gating:value", .py_num(v))
      }
    }
  }
}

.add_gate_to_gml <- function(root, gate) {
  type <- class(gate)[1L]
  if (!(type %in% .GML_GATE_TYPES)) Stop(sprintf("Gate %s is not a valid GatingML 2.0 element", gate$gate_name))
  gate_el <- .add_child(root, paste0("gating:", type), c("gating:id" = gate$gate_name))
  .add_gate_dims_to_gml(gate_el, gate)
  if (inherits(gate, "PolygonGate")) {
    v <- gate$vertices
    for (i in seq_len(nrow(v))) {
      vert_el <- .add_child(gate_el, "gating:vertex")
      for (coord in v[i, ]) {
        .add_child(vert_el, "gating:coordinate", c("data-type:value" = .py_num(coord)))
      }
    }
  } else if (inherits(gate, "BooleanGate")) {
    op_el <- .add_child(gate_el, paste0("gating:", gate$type))
    for (ref in gate$gate_refs) {
      attrs <- c("gating:ref" = ref$ref)
      if (isTRUE(ref$complement)) {
        attrs <- c(attrs, "gating:use-as-complement" = "true")
      }
      .add_child(op_el, "gating:gateReference", attrs)
    }
  } else if (inherits(gate, "EllipsoidGate")) {
    mean_el <- .add_child(gate_el, "gating:mean")
    cov_el <- .add_child(gate_el, "gating:covarianceMatrix")
    .add_child(gate_el, "gating:distanceSquare", c("data-type:value" = .py_num(gate$distance_square)))
    for (cv in gate$coordinates) {
      .add_child(mean_el, "gating:coordinate", c("data-type:value" = .py_num(cv)))
    }
    cm <- gate$covariance_matrix
    for (i in seq_len(nrow(cm))) {
      row_el <- .add_child(cov_el, "gating:row")
      for (v in cm[i, ]) {
        .add_child(row_el, "gating:entry", c("data-type:value" = .py_num(v)))
      }
    }
  } else if (inherits(gate, "QuadrantGate")) {
    for (q_id in names(gate$quadrants)) {
      q <- gate$quadrants[[q_id]]
      q_el <- .add_child(gate_el, "gating:Quadrant", c("gating:id" = q_id))
      for (div_ref in q$divider_refs) {
        r <- q$get_divider_range(div_ref)
        loc <- if (is.na(r[1L])) r[2L]/2 else if (is.na(r[2L])) r[1L]*2 else mean(r)
        .add_child(q_el, "gating:position", c("gating:divider_ref" = div_ref, "gating:location" = .py_num(loc)))
      }
    }
  }
  gate_el
}

.add_gates_from_node <- function(gs, node, root_el, sample_id = NULL) {
  for (child in node$children) {
    gate <- tryCatch(
      gs$get_gate(child$name, child$ancestor_names(), sample_id = sample_id),
      QuadrantReferenceError = function(e) NULL
    )
    if (!is.null(gate)) {
      el <- .add_gate_to_gml(root_el, gate)
      if (node$name != "root") {
        xml2::xml_set_attr(el, "gating:parent_id", node$name)
      }
    }
    if (length(child$children) != 0L) {
      .add_gates_from_node(gs, child, root_el, sample_id = sample_id)
    }
  }
}

#' Build a Gating-ML 2.0 XML document
#' @noRd
.gatingml_document <- function(gating_strategy, sample_id = NULL) {
  doc <- do.call(xml2::xml_new_root, c(list("gating:Gating-ML"), as.list(.ns_attrs())))
  root_el <- xml2::xml_root(doc)
  for (xform_id in names(gating_strategy$transformations)) {
    .add_transform_to_gml(root_el, xform_id, gating_strategy$transformations[[xform_id]])
  }
  for (matrix_id in names(gating_strategy$comp_matrices)) {
    .add_matrix_to_gml(root_el, matrix_id, gating_strategy$comp_matrices[[matrix_id]])
  }
  tree <- gating_strategy$.__enclos_env__$private$gate_tree
  .add_gates_from_node(gating_strategy, tree, root_el, sample_id = sample_id)
  doc
}

#' Export GatingStrategy as Gating-ML 2.0 document
#'
#' @param gating_strategy A [GatingStrategy]
#' @param file_handle Output file path or connection
#' @param sample_id Optional sample ID; that sample's custom gates are exported instead of the template gates
#' @returns `file_handle`, invisibly
#' @export
export_gatingml <- function(gating_strategy, file_handle, sample_id = NULL) {
  doc <- .gatingml_document(gating_strategy, sample_id = sample_id)
  xml2::write_xml(doc, file_handle, options = "format", encoding = "UTF-8")
  invisible(file_handle)
}
