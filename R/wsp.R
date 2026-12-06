# Parse ---------------------------------------------------------------------

.attr_or_null <- function(el, name) {
  z <- xml2::xml_attr(el, name)
  if (is.na(z)) NULL else z
}

.uri_to_path <- function(uri, wsp_file_path) {
  scheme <- if (grepl("^[A-Za-z][A-Za-z0-9+.-]*:", uri) && !grepl("^[A-Za-z]:[\\\\/]", uri)) sub(":.*$", "", uri) else ""
  if (!(tolower(scheme) %in% c("file", ""))) {
    Stop(sprintf("Unsupported URI scheme: %s", scheme))
  }
  path <- if (nzchar(scheme)) sub("^[^:]*:", "", uri) else uri
  if (startsWith(path, "//")) {
    path <- sub("^//[^/]*", "", path)
  }
  path <- utils::URLdecode(path)
  if (grepl("^(/|[A-Za-z]:[\\\\/])", path)) return(path)
  file.path(dirname(normalizePath(wsp_file_path, mustWork = FALSE)), path)
}

.parse_wsp_compensation <- function(sample_el) {
  matrix_els <- .xfind(sample_el, "transforms:spilloverMatrix")
  n <- length(matrix_els)
  if (n > 1L) Stop("Multiple spillover matrices per sample are not supported")
  if (n == 0L) return(NULL)
  m_el <- matrix_els[[1L]]
  matrix_name <- xml2::xml_attr(m_el, "name")
  prefix <- xml2::xml_attr(m_el, "prefix")
  suffix <- xml2::xml_attr(m_el, "suffix")
  prefix <- if (is.na(prefix)) "" else prefix
  suffix <- if (is.na(suffix)) "" else suffix
  spectral <- identical(xml2::xml_attr(m_el, "spectral"), "1")
  if (spectral) {
    algo <- xml2::xml_attr(m_el, "weightOptAlgorithmType")
    if (!identical(algo, "OLS")) Stop(sprintf("Spectral matrices of type %s are not supported.", algo))
  }
  detectors <- xml2::xml_attr(.xfind(m_el, "dt:parameters/dt:parameter"), "dt:name", ns = .GML_NS)
  spill_els <- .xfind(m_el, "transforms:spillover")
  detectors_by_row <- character(0)
  rows <- list()
  for (i in seq_along(spill_els)) {
    co_els <- .xfind(spill_els[[i]], "transforms:coefficient")
    vals <- xml2::xml_attr(co_els, "transforms:value", ns = .GML_NS)
    if (anyNA(vals)) Stop(sprintf("Matrix coefficient must have only 1 value (at %s)", .xml_line(co_els[[which(is.na(vals))[1L]]])))
    rows[[i]] <- as.numeric(vals)
    if (i == 1L) detectors_by_row <- xml2::xml_attr(co_els, "dt:parameter", ns = .GML_NS)
  }
  matrix_array <- do.call(rbind, rows)
  mat <- if (spectral) {
    SpectralMatrix$new(matrix_array, detectors = detectors_by_row, true_detectors = detectors)
  } else {
    Matrix$new(matrix_array, detectors = detectors, fluorochromes = rep_len("", length(detectors)))
  }
  list(
    matrix_name = matrix_name,
    prefix = prefix,
    suffix = suffix,
    detectors = detectors,
    matrix_array = matrix_array,
    matrix = mat
  )
}

.parse_wsp_transforms <- function(transforms_el) {
  out <- list()
  if (is.null(transforms_el)) return(out)
  a <- function(el, nm) {
    z <- .xattr(el, paste0("transforms:", nm))
    if (is.null(z)) NA_real_ else as.numeric(z)
  }
  for (x_el in xml2::xml_children(transforms_el)) {
    x_type <- .local_name(x_el)
    param_el <- .xfind1(x_el, "dt:parameter")
    param_name <- .xattr(param_el, "dt:name")
    out[[param_name]] <- switch(
      x_type,
      linear = LinearTransform$new(param_t = a(x_el, "maxRange"), param_a = a(x_el, "minRange")),
      log = WSPLogTransform$new(offset = a(x_el, "offset"), decades = a(x_el, "decades")),
      logicle = LogicleTransform$new(param_t = a(x_el, "T"), param_w = a(x_el, "W"), param_m = a(x_el, "M"), param_a = a(x_el, "A")),
      biex = {
        len <- .xattr(x_el, "transforms:length")
        if (!identical(len, "256")) Stop(sprintf("FlowJo biex 'length' parameter value of %s is not supported.", len))
        WSPBiexTransform$new(negative = a(x_el, "neg"), width = a(x_el, "width"), positive = a(x_el, "pos"), max_value = a(x_el, "maxRange"))
      },
      fasinh = AsinhTransform$new(param_t = a(x_el, "T"), param_m = a(x_el, "M"), param_a = a(x_el, "A")),
      Stop(
        sprintf("FlowJo transform type '%s' is undocumented and not supported in FlowKit. ", x_type),
        "Please edit the workspace in FlowJo and save all channel transformations as either linear, log, biex, logicle, or ArcSinh"
      )
    )
  }
  out
}

.parse_wsp_keywords <- function(keywords_el) {
  if (is.null(keywords_el)) return(stats::setNames(character(0), character(0)))
  kw <- xml2::xml_children(keywords_el)
  stats::setNames(xml2::xml_attr(kw, "value"), xml2::xml_attr(kw, "name"))
}

.parse_wsp_ellipse <- function(gate_el, use_complement) {
  info <- .parse_gate_element(gate_el)
  for (dim in info$dimensions) {
    if (!is.null(dim$transformation_ref)) Stop("FlowJo ellipse with transformations is not yet supported")
  }
  coords <- function(xpath, min_n, msg) {
    v_els <- .xfind(gate_el, xpath)
    if (length(v_els) < min_n) Stop(sprintf(msg, .xml_line(gate_el)), class = "FlowJoWSPParsingError")
    do.call(rbind, lapply(v_els, .parse_coordinate_values))
  }
  foci <- coords("gating:foci/gating:vertex", 2L, "Ellipsoids must have at least 2 dimensions (at %s)")
  edges <- coords("gating:edge/gating:vertex", 4L, "FlowJo ellipsoids must have 4 edge points (at %s)")
  WSPEllipsoidGate$new(info$gate_id, info$dimensions, foci, edges, use_complement = use_complement)
}

.parse_population_node <- function(pop_el, parent_id) {
  pop_name <- xml2::xml_attr(pop_el, "name")
  gate_el <- xml2::xml_find_first(pop_el, "Gate")
  children <- xml2::xml_children(gate_el)
  if (length(children) != 1L) Stop("Gate element must have only 1 child element")
  child <- children[[1L]]
  gate_type <- .local_name(child)
  events_inside <- xml2::xml_attr(child, "eventsInside")
  use_complement <- !is.na(events_inside) && as.integer(events_inside) != 1L
  g <- if (gate_type == "EllipsoidGate") {
    .parse_wsp_ellipse(child, use_complement)
  } else if (gate_type %in% c("RectangleGate", "PolygonGate")) {
    .parse_gml_gate(child, gate_type, use_complement = use_complement)$gate
  } else if (gate_type %in% c("QuadrantGate", "BooleanGate")) {
    .parse_gml_gate(child, gate_type)$gate
  } else {
    Stop(sprintf("FlowJo gate type %s is not supported", gate_type), class = "FlowJoWSPParsingError")
  }
  g$gate_name <- pop_name
  g
}

.parse_boolean_node <- function(bool_el, bool_type) {
  gate_name <- xml2::xml_attr(bool_el, "name")
  dep_els <- xml2::xml_find_all(bool_el, "Dependents/Dependent")
  refs <- lapply(xml2::xml_attr(dep_els, "name"), function(dep) {
    ref_id <- c("root", strsplit(dep, "/", fixed = TRUE)[[1L]])
    list(ref = ref_id[length(ref_id)], path = ref_id[-length(ref_id)], complement = FALSE)
  })
  BooleanGate$new(gate_name, bool_type, refs)
}

.recurse_wsp_sub_populations <- function(sub_pop_el, gate_path = NULL) {
  out <- list()
  if (is.null(gate_path)) {
    gate_path <- "root"
    parent_name <- NULL
  } else {
    parent_name <- gate_path[length(gate_path)]
  }
  add <- function(g, el) {
    gate_id <- c(gate_path, g$gate_name)
    owning <- xml2::xml_attr(el, "owningGroup")
    out[[length(out) + 1L]] <<- list(gate_id = gate_id, owning_group = if (is.na(owning)) "" else owning, gate = g, gate_path = gate_path)
    for (sp in xml2::xml_find_all(el, "Subpopulations")) {
      out <<- c(out, .recurse_wsp_sub_populations(sp, gate_id))
    }
  }
  for (pop_el in xml2::xml_find_all(sub_pop_el, "Population")) {
    add(.parse_population_node(pop_el, parent_name), pop_el)
  }
  for (bool_type in c("and", "or", "not")) {
    node_name <- c(and = "AndNode", or = "OrNode", not = "NotNode")[[bool_type]]
    for (bool_el in xml2::xml_find_all(sub_pop_el, node_name)) {
      add(.parse_boolean_node(bool_el, bool_type), bool_el)
    }
  }
  # Later entries with the same gate ID replace earlier ones (dict semantics)
  keys <- vapply(out, function(z) .node_key(z$gate_id), character(1), USE.NAMES = FALSE)
  out[!duplicated(keys, fromLast = TRUE)]
}

.parse_wsp_groups <- function(group_node_els) {
  groups <- list()
  for (gn_el in group_node_els) {
    name <- xml2::xml_attr(gn_el, "name")
    sample_ids <- xml2::xml_attr(xml2::xml_find_all(gn_el, "Group/SampleRefs/SampleRef"), "sampleID")
    sp_el <- xml2::xml_find_first(gn_el, "Subpopulations")
    gates <- if (inherits(sp_el, "xml_missing")) list() else .recurse_wsp_sub_populations(sp_el)
    if (length(gates) == 0L && length(sample_ids) == 0L) next
    groups[[name]] <- list(gates = gates, samples = sample_ids)
  }
  groups
}

.parse_wsp_samples <- function(sample_els) {
  samples <- list()
  for (s_el in sample_els) {
    xforms_el <- xml2::xml_find_first(s_el, "Transformations")
    kw_el <- xml2::xml_find_first(s_el, "Keywords")
    sn_el <- xml2::xml_find_first(s_el, "SampleNode")
    ds_el <- xml2::xml_find_first(s_el, "DataSet")
    sample_name <- xml2::xml_attr(sn_el, "name")
    sample_id <- xml2::xml_attr(sn_el, "sampleID")
    uri <- if (inherits(ds_el, "xml_missing")) NA_character_ else xml2::xml_attr(ds_el, "uri")
    sp_el <- xml2::xml_find_first(sn_el, "Subpopulations")
    sample_gates <- if (inherits(sp_el, "xml_missing")) list() else .recurse_wsp_sub_populations(sp_el)
    custom <- Filter(function(z) z$owning_group == "", sample_gates)
    samples[[sample_id]] <- list(
      sample_name = sample_name,
      sample_uri = if (is.na(uri)) NULL else uri,
      sample_gates = sample_gates,
      custom_gate_ids = lapply(custom, function(z) z$gate_id),
      transforms = .parse_wsp_transforms(if (inherits(xforms_el, "xml_missing")) NULL else xforms_el),
      keywords = .parse_wsp_keywords(if (inherits(kw_el, "xml_missing")) NULL else kw_el),
      comp = .parse_wsp_compensation(s_el)
    )
  }
  samples
}

.strip_affix <- function(x, prefix, suffix) {
  if (nzchar(prefix) && startsWith(x, prefix)) {
    x <- substr(x, nchar(prefix) + 1L, nchar(x))
  }
  if (nzchar(suffix) && endsWith(x, suffix)) {
    x <- substr(x, 1L, nchar(x) - nchar(suffix))
  }
  x
}

#' Convert a parsed FlowJo gate into analysis space (compensated & transformed)
#' @noRd
.convert_wsp_gate <- function(wsp_gate, comp, xform_lut) {
  new_dims <- list()
  xforms <- list()
  for (dim in wsp_gate$dimensions) {
    dim_id <- dim$id
    comp_ref <- NULL
    if (!is.null(comp)) {
      dim_id <- .strip_affix(dim_id, comp$prefix, comp$suffix)
      if (dim_id %in% comp$detectors) {
        comp_ref <- comp$matrix_name
      }
    }
    xform <- xform_lut[[dim_id]]
    xforms[length(xforms) + 1L] <- list(xform)
    if (!is.null(xform)) {
      d_min <- if (is.null(dim$min)) NULL else xform$apply(dim$min)
      d_max <- if (is.null(dim$max)) NULL else xform$apply(dim$max)
      xform_id <- dim_id
    } else {
      d_min <- dim$min
      d_max <- dim$max
      xform_id <- NULL
    }
    new_dims[[length(new_dims) + 1L]] <- Dimension$new(dim_id, comp_ref, xform_id, range_min = d_min, range_max = d_max)
  }
  if (inherits(wsp_gate, "PolygonGate")) {
    v <- wsp_gate$vertices
    for (i in seq_along(xforms)) {
      if (!is.null(xforms[[i]])) {
        v[, i] <- xforms[[i]]$apply(v[, i])
      }
    }
    return(PolygonGate$new(wsp_gate$gate_name, new_dims, v, use_complement = wsp_gate$use_complement))
  }
  if (inherits(wsp_gate, "RectangleGate")) {
    return(RectangleGate$new(wsp_gate$gate_name, new_dims, use_complement = wsp_gate$use_complement))
  }
  if (inherits(wsp_gate, "WSPEllipsoidGate")) {
    gate <- wsp_gate$convert_to_polygon_gate(xforms)
    gate$dimensions <- new_dims
    return(gate)
  }
  if (inherits(wsp_gate, "BooleanGate")) return(wsp_gate)
  Stop(sprintf("%s gates for FlowJo workspaces are not currently supported", class(wsp_gate)[1L]))
}

#' Parse FlowJo 10 wsp file
#'
#' @param workspace_file_or_path Path to a FlowJo 10 `.wsp` file, a connection, or an `xml2` document
#' @returns List with elements:
#' * "groups": named list (by group name) of lists with "gates" and "samples" (sample names)
#' * "samples": named list (by sample name) of lists with "keywords", "compensation", "transforms", "custom_gate_ids", "gating_strategy" (a [GatingStrategy]) and "sample_uri"
#' @export
parse_wsp <- function(workspace_file_or_path) {
  info <- .get_xml_type(workspace_file_or_path)
  root <- info$root
  groups <- .parse_wsp_groups(xml2::xml_find_all(root, "Groups/GroupNode"))
  raw_samples <- .parse_wsp_samples(xml2::xml_find_all(root, "SampleList/Sample"))
  for (g in names(groups)) {
    ids <- groups[[g]]$samples
    groups[[g]]$samples <- vapply(ids, function(z) raw_samples[[z]]$sample_name %||% NA_character_, character(1), USE.NAMES = FALSE)
    groups[[g]]$samples <- groups[[g]]$samples[!is.na(groups[[g]]$samples)]
  }
  samples <- list()
  for (s in raw_samples) {
    gs <- GatingStrategy$new()
    if (!is.null(s$comp)) gs$add_comp_matrix(s$comp$matrix_name, s$comp$matrix)
    for (x_id in names(s$transforms)) gs$add_transform(x_id, s$transforms[[x_id]])
    for (g in s$sample_gates) {
      gate <- .convert_wsp_gate(g$gate, s$comp, s$transforms)
      gs$add_gate(gate, g$gate_path, sample_id = s$sample_name)
    }
    samples[[s$sample_name]] <- list(
      keywords = s$keywords,
      compensation = s$comp,
      transforms = s$transforms,
      custom_gate_ids = s$custom_gate_ids,
      gating_strategy = gs,
      sample_uri = s$sample_uri
    )
  }
  list(groups = groups, samples = samples)
}

#' Extract sample metadata from a FlowJo 10 workspace
#'
#' @inheritParams parse_wsp
#' @returns Named list (by sample name) of lists with "keywords", "comp" and "transforms"
#' @export
extract_wsp_sample_data <- function(workspace_file_or_path) {
  info <- .get_xml_type(workspace_file_or_path)
  raw <- .parse_wsp_samples(xml2::xml_find_all(info$root, "SampleList/Sample"))
  out <- list()
  for (s in raw) {
    out[[s$sample_name]] <- list(keywords = s$keywords, comp = s$comp, transforms = s$transforms)
  }
  out
}

# Export --------------------------------------------------------------------

.add_matrix_to_wsp <- function(parent_el, prefix, matrix_id, matrix) {
  m_el <- .add_child(parent_el, "transforms:spilloverMatrix", c(spectral = "0", prefix = prefix, name = matrix_id, version = "FlowJo-10.7.1", suffix = ""))
  params_el <- .add_child(m_el, "data-type:parameters")
  for (d in matrix$detectors) {
    .add_child(params_el, "data-type:parameter", c("data-type:name" = d, userProvidedCompInfix = paste0(prefix, d)))
  }
  mat <- matrix$matrix
  for (i in seq_along(matrix$detectors)) {
    sp_el <- .add_child(m_el, "transforms:spillover", c("data-type:parameter" = matrix$detectors[i], userProvidedCompInfix = paste0(prefix, matrix$detectors[i])))
    for (j in seq_along(matrix$detectors)) {
      .add_child(sp_el, "transforms:coefficient", c("data-type:parameter" = matrix$detectors[j], "transforms:value" = .py_num(mat[i, j])))
    }
  }
}

.add_transform_to_wsp <- function(parent_el, parameter_label, transform) {
  p <- function(nm, v) stats::setNames(.py_num(v), paste0("transforms:", nm))
  x_el <- if (inherits(transform, "LinearTransform")) {
    .add_child(parent_el, "transforms:linear", c(p("minRange", transform$param_a), p("maxRange", transform$param_t)))
  } else if (inherits(transform, "LogicleTransform")) {
    .add_child(parent_el, "transforms:logicle", c("transforms:length" = "256", p("T", transform$param_t), p("A", transform$param_a), p("W", transform$param_w), p("M", transform$param_m)))
  } else if (inherits(transform, "WSPBiexTransform")) {
    .add_child(parent_el, "transforms:biex", c("transforms:length" = "256", p("maxRange", transform$max_value), p("neg", transform$negative), p("width", transform$width), p("pos", transform$positive)))
  } else if (inherits(transform, "WSPLogTransform")) {
    .add_child(parent_el, "transforms:log", c(p("offset", transform$offset), p("decades", transform$decades)))
  } else if (inherits(transform, "AsinhTransform")) {
    .add_child(parent_el, "transforms:fasinh", c("transforms:length" = "256", p("T", transform$param_t), p("A", transform$param_a), p("M", transform$param_m)))
  } else {
    Stop(sprintf("Transform type %s is not yet supported", class(transform)[1L]))
  }
  .add_child(x_el, "data-type:parameter", c("data-type:name" = parameter_label))
}

.add_sample_keywords_to_wsp <- function(parent_el, sample) {
  .add_child(parent_el, "Keyword", c(name = "FJ_FCS_VERSION", value = as.character(sample$version)))
  meta <- sample$metadata
  for (kw in names(meta)) {
    fcs_kw <- kw %in% FCS_STANDARD_KEYWORDS || grepl("^p[0-9]+[bdefglnoprst]$", kw, ignore.case = TRUE)
    name <- if (fcs_kw) paste0("$", toupper(kw)) else toupper(kw)
    .add_child(parent_el, "Keyword", c(name = name, value = meta[[kw]]))
  }
}

.wsp_dim_id <- function(dim_id, comp_prefix) {
  if (substr(dim_id, 1L, 4L) %in% c("FSC-", "SSC-", "Time")) dim_id else paste0(comp_prefix, dim_id)
}

.add_polygon_gate_to_wsp <- function(parent_el, gate, fj_id, fj_parent_id, gs, comp_prefix) {
  attrs <- c(quadID = "-1", gateResolution = "256", "gating:id" = paste0("ID", fj_id))
  if (!is.null(fj_parent_id)) {
    attrs <- c(attrs, "gating:parent_id" = paste0("ID", fj_parent_id))
  }
  g_el <- .add_child(parent_el, "gating:PolygonGate", attrs)
  xform_refs <- list()
  for (dim in gate$dimensions) {
    d_el <- .add_child(g_el, "gating:dimension")
    .add_child(d_el, "data-type:fcs-dimension", c("data-type:name" = .wsp_dim_id(dim$id, comp_prefix)))
    xform_refs[length(xform_refs) + 1L] <- list(dim$transformation_ref)
  }
  v <- gate$vertices
  for (i in seq_len(nrow(v))) {
    v_el <- .add_child(g_el, "gating:vertex")
    for (j in seq_len(ncol(v))) {
      coord <- v[i, j]
      if (!is.null(xform_refs[[j]])) {
        coord <- gs$get_transform(xform_refs[[j]])$inverse(coord)
      }
      .add_child(v_el, "gating:coordinate", c("data-type:value" = .py_num(coord)))
    }
  }
}

.add_rectangle_gate_to_wsp <- function(parent_el, gate, fj_id, fj_parent_id, gs, comp_prefix) {
  attrs <- c(percentX = "0", percentY = "0", "gating:id" = paste0("ID", fj_id))
  if (!is.null(fj_parent_id)) {
    attrs <- c(attrs, "gating:parent_id" = paste0("ID", fj_parent_id))
  }
  g_el <- .add_child(parent_el, "gating:RectangleGate", attrs)
  for (dim in gate$dimensions) {
    xform <- if (is.null(dim$transformation_ref)) NULL else gs$get_transform(dim$transformation_ref)
    d_attrs <- character(0)
    if (!is.null(dim$min)) {
      d_attrs <- c(d_attrs, "gating:min" = .py_num(if (is.null(xform)) dim$min else xform$inverse(dim$min)))
    }
    if (!is.null(dim$max)) {
      d_attrs <- c(d_attrs, "gating:max" = .py_num(if (is.null(xform)) dim$max else xform$inverse(dim$max)))
    }
    d_el <- .add_child(g_el, "gating:dimension", d_attrs)
    .add_child(d_el, "data-type:fcs-dimension", c("data-type:name" = .wsp_dim_id(dim$id, comp_prefix)))
  }
}

.recurse_add_sub_populations <- function(parent_el, gate_name, gate_path, gs, fj_id_lut, comp_prefix, sample_id = NULL) {
  pop_el <- .add_child(parent_el, "Population", c(name = gate_name, annotation = "", owningGroup = ""))
  fj_id <- fj_id_lut[[.node_key(c(gate_path, gate_name))]]
  fj_parent_id <- if (length(gate_path) > 1L) fj_id_lut[[.node_key(gate_path)]] else NULL
  attrs <- c("gating:id" = paste0("ID", fj_id))
  if (!is.null(fj_parent_id)) {
    attrs <- c(attrs, "gating:parent_id" = paste0("ID", fj_parent_id))
  }
  g_el <- .add_child(pop_el, "Gate", attrs)
  gate <- gs$get_gate(gate_name, gate_path, sample_id = sample_id)
  if (inherits(gate, "PolygonGate")) {
    .add_polygon_gate_to_wsp(g_el, gate, fj_id, fj_parent_id, gs, comp_prefix)
  } else if (inherits(gate, "RectangleGate")) {
    .add_rectangle_gate_to_wsp(g_el, gate, fj_id, fj_parent_id, gs, comp_prefix)
  } else {
    Stop(sprintf("Exporting %s gates is not yet implemented", class(gate)[1L]))
  }
  children <- gs$get_child_gate_ids(gate_name, gate_path)
  if (length(children) != 0L) {
    sp_el <- .add_child(pop_el, "Subpopulations")
    for (ch in children) {
      .recurse_add_sub_populations(sp_el, ch$gate_name, ch$gate_path, gs, fj_id_lut, comp_prefix, sample_id = sample_id)
    }
  }
}

#' Export a GatingStrategy and samples as a FlowJo 10 workspace
#'
#' Only rectangle and polygon gates can be exported. Gate coordinates are converted back to FlowJo's untransformed space
#' @param gating_strategy A [GatingStrategy]
#' @param group_name Name of the sample group to create
#' @param samples List of [Sample] objects
#' @param file_handle Output file path or connection
#' @returns `file_handle`, invisibly
#' @export
export_flowjo_wsp <- function(gating_strategy, group_name, samples, file_handle) {
  gs <- gating_strategy
  ns <- .ns_attrs()
  mod_date <- .with_c_time_locale(format(Sys.time(), "%a %b %d %H:%M:%S %Z %Y"))
  doc <- do.call(xml2::xml_new_root, c(list("Workspace"), as.list(ns)))
  root <- xml2::xml_root(doc)
  for (nm in c("version", "modDate", "flowJoVersion", "curGroup")) {
    xml2::xml_set_attr(root, nm, c(version = "20.0", modDate = mod_date, flowJoVersion = "10.6.2", curGroup = "All Samples")[[nm]])
  }
  matrices_el <- .add_child(root, "Matrices")
  groups_el <- .add_child(root, "Groups")
  sample_list_el <- .add_child(root, "SampleList")
  comp_prefix_lut <- list()
  i <- 0L
  for (m_id in names(gs$comp_matrices)) {
    prefix <- if (i == 0L) "Comp-" else sprintf("Comp%i-", i)
    comp_prefix_lut[[m_id]] <- prefix
    .add_matrix_to_wsp(matrices_el, prefix, m_id, gs$comp_matrices[[m_id]])
    i <- i + 1L
  }
  sample_ids <- vapply(samples, function(z) z$id, character(1))
  fj_sample_ids <- as.character(seq_along(samples))
  gn_el <- .add_child(groups_el, "GroupNode", c(name = group_name, annotation = "", owningGroup = group_name))
  g_el <- .add_child(gn_el, "Group", c(name = group_name))
  refs_el <- .add_child(g_el, "SampleRefs")
  for (z in fj_sample_ids) {
    .add_child(refs_el, "SampleRef", c(sampleID = z))
  }
  dim_xform <- list()
  for (gid in gs$get_gate_ids()) {
    gate <- tryCatch(gs$get_gate(gid$gate_name, gid$gate_path), QuadrantReferenceError = function(e) NULL)
    if (is.null(gate)) next
    for (dim in gate$dimensions) {
      did <- dim$id %||% dim$dimension_ref
      dim_xform[[did]] <- unique(c(dim_xform[[did]], dim$transformation_ref %||% NA_character_))
    }
  }
  for (did in names(dim_xform)) {
    if (length(dim_xform[[did]]) > 1L) {
      Stop(sprintf("The given GatingStrategy is incompatible with FlowJo. Multiple transformations are not allowed for the same parameter. Parameter %s has multiple transformation references", did))
    }
  }
  for (k in seq_along(samples)) {
    sample <- samples[[k]]
    fj_sid <- fj_sample_ids[k]
    s_el <- .add_child(sample_list_el, "Sample")
    .add_child(s_el, "DataSet", c(uri = sample$id, sampleID = fj_sid))
    # FlowJo stores the applied matrix on each sample; this lets the workspace be re-imported
    if (length(gs$comp_matrices) != 0L) {
      m_id <- names(gs$comp_matrices)[1L]
      .add_matrix_to_wsp(s_el, comp_prefix_lut[[m_id]], m_id, gs$comp_matrices[[m_id]])
    }
    x_el <- .add_child(s_el, "Transformations")
    for (did in names(dim_xform)) {
      xid <- dim_xform[[did]]
      if (is.na(xid)) next
      xform <- gs$get_transform(xid)
      .add_transform_to_wsp(x_el, did, xform)
      if (substr(did, 1L, 4L) %in% c("FSC-", "SSC-", "Time")) next
      for (prefix in comp_prefix_lut) {
        .add_transform_to_wsp(x_el, paste0(prefix, did), xform)
      }
    }
    .add_sample_keywords_to_wsp(.add_child(s_el, "Keywords"), sample)
    sn_el <- .add_child(s_el, "SampleNode", c(name = sample$id, annotation = "", owningGroup = "", sampleID = fj_sid))
    sp_el <- .add_child(sn_el, "Subpopulations")
    fj_id_lut <- list()
    n <- 1L
    for (gid in gs$get_gate_ids()) {
      fj_id_lut[[.node_key(c(gid$gate_path, gid$gate_name))]] <- paste0(fj_sid, n)
      n <- n + 1L
    }
    comp_prefix <- ""
    for (m_id in names(gs$comp_matrices)) {
      if (!is.null(comp_prefix_lut[[m_id]])) {
        comp_prefix <- comp_prefix_lut[[m_id]]
        break
      }
    }
    for (root_gate in gs$get_root_gates(sample_id = sample$id)) {
      .recurse_add_sub_populations(sp_el, root_gate$gate_name, "root", gs, fj_id_lut, comp_prefix, sample_id = sample$id)
    }
  }
  xml2::write_xml(doc, file_handle, options = "format", encoding = "UTF-8")
  invisible(file_handle)
}

.with_c_time_locale <- function(expr) {
  old <- Sys.getlocale("LC_TIME")
  on.exit(Sys.setlocale("LC_TIME", old), add = TRUE)
  Sys.setlocale("LC_TIME", "C")
  expr
}
