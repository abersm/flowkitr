gml <- function(name) fk_data("gate_ref", "gml", name)

test_that("all Gating-ML 2.0 compliance gates match the reference truth", {
  s <- Sample$new(data1_path())
  gs <- parse_gating_xml(gml("gml_all_gates.xml"))
  expect_output(print(gs), "GatingStrategy\\(51 gates, 9 transforms, 1 compensations\\)")
  res <- gs$gate_sample(s)
  expect_identical(Nrow <- nrow(res$report), 49L)
  for (g in res$report$gate_name) expect_identical(res$get_gate_membership(g), read_truth(g), info = g)
})

test_that("each Gating-ML test file matches its truth", {
  s <- Sample$new(data1_path())
  files <- setdiff(list.files(fk_data("gate_ref", "gml")), c("gml_all_gates.xml", "gml_range_gate_attr_testing.xml"))
  for (f in files) {
    res <- parse_gating_xml(gml(f))$gate_sample(s)
    for (g in res$report$gate_name) {
      tf <- fk_data("gate_ref", "truth", paste0("Results_", g, ".txt"))
      if (file.exists(tf)) expect_identical(res$get_gate_membership(g), read_truth(g), info = paste(f, g))
    }
  }
})

test_that("invalid Gating-ML documents are rejected", {
  expect_error(parse_gating_xml(gml("gml_range_gate_attr_testing.xml")), "neither GatingML 2.0 compliant nor a FlowJo workspace")
  expect_error(parse_gating_xml(fk_data("simple_line_example", "simple_poly_and_rect.wsp")), "FlowJo workspace")
})

test_that("Gating-ML export round trips", {
  s <- Sample$new(data1_path())
  gs <- parse_gating_xml(gml("gml_all_gates.xml"))
  f <- tempfile(fileext = ".xml")
  export_gatingml(gs, f)
  gs2 <- parse_gating_xml(f)
  expect_identical(gs2$get_gate_hierarchy(), gs$get_gate_hierarchy())
  r1 <- gs$gate_sample(s)$report
  r2 <- gs2$gate_sample(s)$report
  expect_identical(r2$count, r1$count)
  expect_identical(r2$gate_name, r1$gate_name)
  for (id in names(gs$transformations)) expect_true(fk_equal(gs$get_transform(id), gs2$get_transform(id)), info = id)
  expect_true(fk_equal(gs$comp_matrices[[1L]], gs2$comp_matrices[[1L]]))
})

test_that("programmatic gates export to valid Gating-ML", {
  gs <- GatingStrategy$new()
  gs$add_transform("logicle", LogicleTransform$new(10000, 0.5, 4.5, 0))
  gs$add_comp_matrix("MySpill", Matrix$new(matrix(c(1, 0.02, 0.06, 0.11, 1, 0.07, 0.09, 0.01, 1), 3L, byrow = TRUE), c("FL1-H", "FL2-H", "FL3-H"), c("FITC", "PE", "PerCP")))
  gs$add_gate(make_poly1_gate(), "root")
  gs$add_gate(make_range1_gate(), "root")
  gs$add_gate(make_quad1_gate(), "root")
  gs$add_gate(make_ellipse1_gate(), c("root", "Quadrant1", "FL2P-FL4P"))
  refs <- list(list(ref = "Range1", path = "root", complement = FALSE), list(ref = "FL2N-FL4P", path = c("root", "Quadrant1"), complement = TRUE))
  gs$add_gate(BooleanGate$new("And1", "and", refs), "root")
  f <- tempfile(fileext = ".xml")
  export_gatingml(gs, f)
  schema <- xml2::read_xml(system.file("extdata", "Gating-ML.v2.0.xsd", package = "flowkitr"))
  expect_true(xml2::xml_validate(xml2::read_xml(f), schema))
  gs2 <- parse_gating_xml(f)
  s <- Sample$new(data1_path())
  expect_identical(gs2$gate_sample(s)$report$count, gs$gate_sample(s)$report$count)
})
