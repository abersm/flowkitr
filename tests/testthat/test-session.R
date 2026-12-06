par_gml <- function() fk_data("gate_ref", "gml", "gml_parent_poly1_boolean_and2_gate.xml")

test_that("sessions load samples and gating strategies", {
  sess <- Session$new(par_gml(), data1_path())
  expect_output(print(sess), "Session\\(1 samples\\)")
  expect_identical(sess$get_sample_ids(), "B07")
  expect_warning(sess$add_samples(data1_path()), "already exists")
  expect_identical(sess$get_child_gate_ids("Polygon1"), list(list(gate_name = "ParAnd2", gate_path = c("root", "Polygon1"))))
  expect_error(Session$new(1), "must be a GatingStrategy")
  expect_identical(length(Session$new()$get_gate_ids()), 0L)
})

test_that("session analysis, reports and gate events", {
  sess <- Session$new(par_gml(), data1_path())
  expect_error(sess$get_gating_results("B07"), "analyze_samples")
  sess$analyze_samples(use_mp = FALSE)
  rpt <- sess$get_analysis_report()
  expect_identical(dim(rpt), c(4L, 10L))
  ev <- sess$get_gate_events("B07", gate_name = "ParAnd2")
  expect_identical(nrow(ev), 12L)
  expect_identical(nrow(sess$get_gate_events("B07")), 13367L)
  ev2 <- sess$get_gate_events("B07", "ParAnd2", transform = LogicleTransform$new(1024, 0.5, 4.5, 0))
  expect_identical(nrow(ev2), 12L)
  expect_identical(sum(sess$get_gate_membership("B07", "ParAnd2")), 12L)
  gates <- sess$get_sample_gates("B07")
  expect_setequal(vapply(gates, function(z) z$gate_name, ""), c("Range1", "Polygon1", "ParAnd2", "Ellipse1"))
})

test_that("session gate edits are applied to its strategy", {
  sess <- Session$new(par_gml(), data1_path())
  sess$rename_gate("ParAnd2", "ParAnd2_new")
  sess$analyze_samples(use_mp = FALSE)
  expect_identical(sess$get_gating_results("B07")$get_gate_count("ParAnd2_new"), 12L)
  g <- make_range1_gate()
  g$gate_name <- "Range_new"
  sess$add_gate(g, "root")
  g$gate_name <- "changed"
  expect_identical(sess$get_gate("Range_new")$gate_name, "Range_new")
})

test_that("multicore analysis matches serial analysis", {
  skip_on_os("windows")
  samples <- list(Sample$new(data1_path(), sample_id = "a"), Sample$new(data1_path(), sample_id = "b"))
  sess <- Session$new(fk_data("gate_ref", "gml", "gml_all_gates.xml"), samples)
  sess$analyze_samples(use_mp = TRUE)
  r1 <- sess$get_analysis_report()
  sess$analyze_samples(use_mp = FALSE)
  expect_identical(sess$get_analysis_report()$count, r1$count)
})

test_that("session exports to FlowJo and re-imports", {
  wsp_path <- fk_data("simple_line_example", "simple_poly_and_rect_v2_poly50.wsp")
  fcs_path <- fk_data("simple_line_example", "data_set_simple_line_100.fcs")
  sid <- "data_set_simple_line_100.fcs"
  wsp <- Workspace$new(wsp_path, fcs_samples = fcs_path)
  sess <- Session$new(wsp$get_gating_strategy(sid), fcs_path)
  f <- tempfile(fileext = ".wsp")
  sess$export_wsp(f, "my_group")
  wsp2 <- Workspace$new(f, fcs_samples = fcs_path)
  wsp$analyze_samples(sample_id = sid, use_mp = FALSE)
  wsp2$analyze_samples(sample_id = sid, use_mp = FALSE)
  expect_length(wsp$get_gate_ids(sid), 2L)
  for (w in list(wsp, wsp2)) {
    res <- w$get_gating_results(sid)
    expect_identical(res$get_gate_count("rect1"), 0L)
    expect_identical(res$get_gate_count("poly1"), 50L)
  }

  wsp_path <- fk_data("simple_diamond_example", "test_data_diamond_biex_rect.wsp")
  fcs_path <- fk_data("simple_diamond_example", "test_data_diamond_01.fcs")
  sid <- "test_data_diamond_01.fcs"
  wsp <- Workspace$new(wsp_path, fcs_samples = fcs_path)
  sess <- Session$new(wsp$get_gating_strategy(sid), fcs_path)
  f <- tempfile(fileext = ".wsp")
  sess$export_wsp(f, "my_group")
  wsp2 <- Workspace$new(f, fcs_samples = fcs_path)
  wsp2$analyze_samples(sample_id = sid, use_mp = FALSE)
  expect_identical(wsp2$get_gating_results(sid)$get_gate_count("upper_right"), 50605L)
})

test_that("exporting quadrant gates to FlowJo is not supported", {
  sess <- Session$new(fcs_samples = data1_path())
  sess$add_gate(make_quad1_gate(), "root")
  expect_error(sess$export_wsp(tempfile(), "All Samples"), "not yet implemented")
})

test_that("sessions export Gating-ML with custom gates", {
  sess <- Session$new(par_gml(), data1_path())
  g <- sess$get_gate("Range1")$clone(deep = TRUE)
  d <- g$get_dimension("FSC-H")
  d$min <- 500
  sess$add_gate(g, "root", sample_id = "B07")
  f <- tempfile(fileext = ".xml")
  sess$export_gml(f, sample_id = "B07")
  gs <- parse_gating_xml(f)
  expect_equal(gs$get_gate("Range1")$get_dimension("FSC-H")$min, 500)
})
