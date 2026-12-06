test_that("gate IDs, depth and hierarchy", {
  gs <- parse_gating_xml(fk_data("gate_ref", "gml", "gml_all_gates.xml"))
  expect_identical(gs$get_max_depth(), 2L)
  ids <- gs$get_gate_ids()
  expect_identical(ids[[2L]], list(gate_name = "ParAnd3", gate_path = c("root", "Range1")))
  h <- gs$get_gate_hierarchy()
  expect_true(startsWith(h, "root\n├── Range1\n│   ╰── ParAnd3"))
  d <- gs$get_gate_hierarchy("dict")
  expect_identical(d$name, "root")
  expect_s3_class(d$children[[1L]]$gate, "RectangleGate")
  skip_if_not_installed("jsonlite")
  j <- jsonlite::fromJSON(gs$get_gate_hierarchy("json"), simplifyVector = FALSE)
  expect_identical(j$children[[1L]]$children[[1L]]$name, "ParAnd3")
  expect_error(gs$get_gate_hierarchy("xml"))
})

test_that("adding gates validates types, parents and names", {
  gs <- GatingStrategy$new()
  expect_error(gs$add_gate("x", "root"), "sub-class of the Gate class")
  expect_error(gs$add_gate(make_range1_gate(), c("root", "missing")), class = "GateTreeError")
  gs$add_gate(make_range1_gate(), "root")
  expect_error(gs$add_gate(make_range1_gate(), "root"), class = "GateTreeError")
  gs$add_gate(make_quad1_gate(), "root")
  expect_error(gs$add_gate(make_poly1_gate(), c("root", "Quadrant1")), class = "GateTreeError")
  bad <- make_range1_gate()
  bad$gate_name <- "."
  expect_error(gs$add_gate(bad, "root"), "incompatible with FlowKit")
  expect_error(gs$get_gate("FL2P-FL4P"), class = "QuadrantReferenceError")
  expect_error(gs$get_gate("nope"), class = "GateReferenceError")
  expect_error(gs$add_comp_matrix("FCS", Matrix$new(diag(2), c("a", "b"))), "reserved")
  expect_error(gs$add_transform("x", "not a transform"), "Transform class")
  gs$add_transform("x", LinearTransform$new(1, 0))
  expect_error(gs$add_transform("x", LinearTransform$new(1, 0)), "already defined")
})

make_reused_gs <- function() {
  gs <- GatingStrategy$new()
  gs$add_gate(RectangleGate$new("Gate_A", list(Dimension$new("Time", range_min = 0.1, range_max = 0.9))), "root")
  v <- list(c(0.33, 0.16), c(0.3, 0.15), c(0.31, 0.85), c(0.35, 0.4), c(0.34, 0.19))
  gs$add_gate(PolygonGate$new("Gate_B", list(Dimension$new("FSC-W"), Dimension$new("FSC-H")), v), c("root", "Gate_A"))
  gs$add_gate(PolygonGate$new("Gate_C", list(Dimension$new("FSC-H"), Dimension$new("FSC-W")), v), c("root", "Gate_A"))
  rp <- PolygonGate$new("ReusedParent", list(Dimension$new("Aqua Amine FLR-A"), Dimension$new("SSC-A")), v)
  gs$add_gate(rp, c("root", "Gate_A", "Gate_B"))
  gs$add_gate(rp$clone(deep = TRUE), c("root", "Gate_A", "Gate_C"))
  rc <- PolygonGate$new("ReusedChild", list(Dimension$new("CD3 APC-H7 FLR-A"), Dimension$new("SSC-A")), v)
  gs$add_gate(rc, c("root", "Gate_A", "Gate_B", "ReusedParent"))
  gs$add_gate(rc, c("root", "Gate_A", "Gate_C", "ReusedParent"))
  gs
}

test_that("reused gate names are resolved by gate path", {
  gs <- make_reused_gs()
  ids <- gs$get_gate_ids()
  truth <- list(
    list("Gate_A", "root"), list("Gate_B", c("root", "Gate_A")), list("ReusedParent", c("root", "Gate_A", "Gate_B")),
    list("ReusedChild", c("root", "Gate_A", "Gate_B", "ReusedParent")), list("Gate_C", c("root", "Gate_A")),
    list("ReusedParent", c("root", "Gate_A", "Gate_C")), list("ReusedChild", c("root", "Gate_A", "Gate_C", "ReusedParent"))
  )
  expect_identical(lapply(ids, unname), truth)
  for (z in ids) expect_identical(gs$get_gate(z$gate_name, z$gate_path)$gate_name, z$gate_name)
  expect_error(gs$get_gate("ReusedParent"), class = "GateReferenceError")
  expect_identical(sort(vapply(gs$get_child_gate_ids("Gate_A", "root"), function(z) z$gate_name, "")), c("Gate_B", "Gate_C"))
  expect_identical(gs$find_matching_gate_paths("ReusedParent"), list(c("root", "Gate_A", "Gate_B"), c("root", "Gate_A", "Gate_C")))
  # Slash-delimited paths are accepted too
  expect_identical(gs$get_gate("ReusedChild", "/root/Gate_A/Gate_C/ReusedParent")$gate_name, "ReusedChild")
})

make_modify_gs <- function() {
  gs <- GatingStrategy$new()
  gs$add_gate(RectangleGate$new("A", list(Dimension$new("FSC-H", range_min = 100))), "root")
  gs$add_gate(RectangleGate$new("B", list(Dimension$new("SSC-H", range_min = 10))), c("root", "A"))
  gs$add_gate(RectangleGate$new("C", list(Dimension$new("FL1-H", range_min = 10))), c("root", "A", "B"))
  gs$add_gate(RectangleGate$new("D", list(Dimension$new("FL2-H", range_min = 10))), c("root", "A", "B"))
  q <- make_quad1_gate()
  q$dimensions[[1L]]$compensation_ref <- "uncompensated"
  q$dimensions[[2L]]$compensation_ref <- "uncompensated"
  gs$add_gate(q, c("root", "A", "B"))
  gs$add_gate(RectangleGate$new("E", list(Dimension$new("FL3-H", range_min = 5))), c("root", "A", "B", "Quadrant1", "FL2P-FL4P"))
  refs <- list(list(ref = "C", path = c("root", "A", "B"), complement = FALSE), list(ref = "FL2N-FL4P", path = c("root", "A", "B", "Quadrant1"), complement = FALSE))
  gs$add_gate(BooleanGate$new("CorQ", "or", refs), c("root", "A", "B"))
  gs
}

test_that("gates are removed, with Boolean dependencies protected", {
  gs <- make_modify_gs()
  s <- Sample$new(data1_path())
  before <- gs$gate_sample(s)$report
  expect_error(gs$remove_gate("FL2P-FL4P"), class = "QuadrantReferenceError")
  expect_error(gs$remove_gate("Quadrant1", keep_children = TRUE), class = "GateTreeError")
  expect_error(gs$remove_gate("C"), class = "GateTreeError")
  gs$remove_gate("CorQ")
  expect_error(gs$get_gate("CorQ"), class = "GateReferenceError")
  gs$remove_gate("Quadrant1", keep_children = TRUE)
  expect_identical(gs$get_parent_gate_id("E"), list(gate_name = "B", gate_path = c("root", "A")))
  gs$remove_gate("B", keep_children = TRUE)
  kids <- vapply(gs$get_child_gate_ids("A"), function(z) z$gate_name, "")
  expect_identical(kids, c("C", "D", "E"))
  gs$remove_gate("A")
  expect_length(gs$get_gate_ids(), 0L)
})

test_that("renaming gates updates Boolean references and quadrants", {
  gs <- make_modify_gs()
  s <- Sample$new(data1_path())
  before <- gs$gate_sample(s)
  gs$rename_gate("B", "B_new")
  expect_identical(gs$get_parent_gate_id("C"), list(gate_name = "B_new", gate_path = c("root", "A")))
  expect_identical(gs$get_gate("CorQ")$gate_refs[[1L]]$path, c("root", "A", "B_new"))
  gs$rename_gate("C", "C_new")
  expect_identical(gs$get_gate("CorQ")$gate_refs[[1L]]$ref, "C_new")
  gs$rename_gate("FL2N-FL4P", "Q2")
  q <- gs$get_gate("Quadrant1")
  expect_true("Q2" %in% names(q$quadrants))
  expect_false("FL2N-FL4P" %in% names(q$quadrants))
  expect_identical(q$quadrants$Q2$id, "Q2")
  expect_identical(gs$get_gate("CorQ")$gate_refs[[2L]]$ref, "Q2")
  after <- gs$gate_sample(s)
  expect_identical(after$get_gate_count("CorQ"), before$get_gate_count("CorQ"))
  expect_identical(after$get_gate_count("Q2"), before$get_gate_count("FL2N-FL4P"))
})

test_that("custom sample gates", {
  gs <- make_modify_gs()
  s <- Sample$new(data1_path())
  g <- gs$get_gate("A")$clone(deep = TRUE)
  d <- g$get_dimension("FSC-H")
  d$min <- 200
  gs$add_gate(g, "root", sample_id = s$id)
  expect_true(gs$is_custom_gate(s$id, "A"))
  expect_false(gs$is_custom_gate("other", "A"))
  expect_false(gs$is_custom_gate(s$id, "B"))
  expect_equal(gs$get_gate("A", sample_id = s$id)$get_dimension("FSC-H")$min, 200)
  expect_equal(gs$get_gate("A")$get_dimension("FSC-H")$min, 100)
  expect_error(gs$add_gate(g, "root", sample_id = s$id), class = "GateTreeError")
  wrong_type <- make_poly1_gate()
  wrong_type$gate_name <- "A"
  expect_error(gs$add_gate(wrong_type, "root", sample_id = "x"), "must match the template gate type")
  res <- gs$gate_sample(s)
  expect_identical(res$get_gate_count("A"), sum(s$get_channel_events("FSC-H", source = "raw") >= 200))
  gs$rename_gate("A", "A2")
  expect_identical(gs$get_gate("A2", sample_id = s$id)$gate_name, "A2")
  gs$remove_gate("A2", sample_id = s$id)
  expect_false(gs$is_custom_gate(s$id, "A2"))
})

test_that("deep copies of a gating strategy are independent", {
  gs <- make_modify_gs()
  gs2 <- gs$clone(deep = TRUE)
  gs2$rename_gate("A", "Z")
  expect_identical(gs$get_gate_ids()[[1L]]$gate_name, "A")
  expect_identical(gs2$get_gate_ids()[[1L]]$gate_name, "Z")
  expect_identical(gs$get_gate("A")$gate_name, "A")
})

test_that("compensation refs to 'FCS' and matrix fluorochromes work", {
  s <- Sample$new(fk_ext_data("8_color_data_set", "fcs_files", "101_DEN084Y5_15_E01_008_clean.fcs"))
  gs <- GatingStrategy$new()
  gs$add_transform("asinh", AsinhTransform$new(262144, 4, 0))
  dim <- Dimension$new("CD3 APC-H7 FLR-A", range_max = -0.4, transformation_ref = "asinh", compensation_ref = "FCS")
  gs$add_gate(RectangleGate$new("cd3_low", list(dim)), "root")
  expect_identical(gs$gate_sample(s)$get_gate_count("cd3_low"), 71L)
})

test_that("absolute and relative percents", {
  gs <- make_modify_gs()
  res <- gs$gate_sample(Sample$new(data1_path()))
  rpt <- res$report
  expect_equal(res$get_gate_absolute_percent("A"), res$get_gate_count("A")/13367*100)
  expect_equal(res$get_gate_relative_percent("B"), res$get_gate_count("B")/res$get_gate_count("A")*100)
  q <- rpt[!is.na(rpt$quadrant_parent), ]
  expect_equal(sum(q$relative_percent), 100)
  expect_true(is.list(rpt$gate_path))
  expect_identical(names(rpt), c("sample_id", "gate_path", "gate_name", "gate_type", "quadrant_parent", "parent", "count", "absolute_percent", "relative_percent", "level"))
})
