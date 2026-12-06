diamond <- function(f) fk_data("simple_diamond_example", f)
diamond_fcs <- function() diamond("test_data_diamond_01.fcs")

test_that("FlowJo quadrant gates are analyzed", {
  wsp <- Workspace$new(diamond("simple_diamond_example_quad_gate.wsp"), fcs_samples = diamond_fcs())
  expect_output(print(wsp), "Workspace\\(1 samples loaded, 1 sample groups\\)")
  wsp$analyze_samples(use_mp = FALSE)
  res <- wsp$get_gating_results("test_data_diamond_01.fcs")
  expect_identical(res$get_gate_count("Q1: channel_A- , channel_B+"), 49671L)
  expect_identical(res$get_gate_count("Q2: channel_A+ , channel_B+"), 50596L)
  expect_identical(res$get_gate_count("Q3: channel_A+ , channel_B-"), 50330L)
  expect_identical(res$get_gate_count("Q4: channel_A- , channel_B-"), 49403L)
})

test_that("FlowJo biex and asinh rectangle gates are analyzed", {
  counts <- c(test_data_diamond_biex_rect.wsp = 50605L, test_data_diamond_asinh_rect.wsp = 50559L, test_data_diamond_asinh_rect2.wsp = 50699L)
  for (f in names(counts)) {
    wsp <- Workspace$new(diamond(f), fcs_samples = diamond_fcs())
    wsp$analyze_samples(use_mp = FALSE)
    expect_identical(wsp$get_gating_results("test_data_diamond_01.fcs")$get_gate_count("upper_right"), counts[[f]], info = f)
  }
})

test_that("FlowJo polygon and ellipse gates are analyzed", {
  fcs <- fk_data("simple_line_example", "data_set_simple_line_100.fcs")
  wsp <- Workspace$new(fk_data("simple_line_example", "simple_poly_and_rect.wsp"), fcs_samples = fcs)
  wsp$analyze_samples(use_mp = FALSE)
  rpt <- wsp$get_analysis_report()
  expect_identical(nrow(rpt), 2L)
  wsp <- Workspace$new(fk_data("simple_line_example", "single_ellipse_51_events.wsp"), fcs_samples = fcs)
  wsp$analyze_samples(use_mp = FALSE)
  expect_identical(wsp$get_analysis_report()$count, 51L)
})

test_that("workspaces load without FCS files", {
  wsp_path <- fk_data("8_color_data_set", "8_color_ICS.wsp")
  w <- testthat::capture_warnings(Workspace$new(wsp_path))
  expect_length(w, 3L)
  expect_match(w, "not loaded")
  wsp <- Workspace$new(wsp_path, load_missing_file_data = TRUE)
  summ <- wsp$summary()
  expect_identical(summ["DEN", "max_gate_depth"], 6L)
  expect_identical(summ["DEN", "samples"], 3L)
  expect_identical(summ["DEN", "loaded_samples"], 0L)
  ids <- wsp$get_sample_ids("DEN", loaded_only = FALSE)
  expect_length(ids, 3L)
  expect_length(wsp$get_transforms(ids[1L]), 23L)
  expect_length(wsp$find_matching_gate_paths(ids[1L], "IFNg+"), 2L)
  expect_error(wsp$get_child_gate_ids(ids[1L], "IFNg+"), class = "GateReferenceError")
  expect_length(wsp$get_child_gate_ids(ids[1L], "CD3+"), 2L)
  expect_s3_class(wsp$get_comp_matrix(ids[1L]), "Matrix")
  expect_true(length(wsp$get_keywords(ids[1L])) > 0L)
  expect_identical(wsp$get_sample_groups(), c("All Samples", "DEN", "GEN", "G69", "Lyo Cells"))
  expect_error(Workspace$new(fk_data("8_color_data_set", "8_color_ICS_dot_gate_name.wsp"), load_missing_file_data = TRUE), "Gate name '\\.' is incompatible")
})

test_that("extract_wsp_sample_data and parse_wsp", {
  d <- extract_wsp_sample_data(fk_data("8_color_data_set", "8_color_ICS.wsp"))
  expect_length(d, 3L)
  expect_named(d[[1L]], c("keywords", "comp", "transforms"))
  p <- parse_wsp(fk_data("8_color_data_set", "8_color_ICS.wsp"))
  expect_named(p, c("groups", "samples"))
  expect_s3_class(p$samples[[1L]]$gating_strategy, "GatingStrategy")
})

wsp_8c <- function(wsp_file, ...) {
  fcs <- fk_ext_data("8_color_data_set", "fcs_files")
  Workspace$new(fk_data("8_color_data_set", wsp_file), fcs_samples = fcs, ...)
}
sid_008 <- "101_DEN084Y5_15_E01_008_clean.fcs"

test_that("8-color workspace with Boolean gates matches FlowJo", {
  wsp <- wsp_8c("8_color_ICS_boolean_gate_testing.wsp", load_missing_file_data = TRUE)
  wsp$analyze_samples(sample_id = sid_008, use_mp = FALSE)
  res <- wsp$get_gating_results(sid_008)
  cd4 <- c("root", "Time", "Singlets", "aAmine-", "CD3+", "CD4+")
  cd8 <- c("root", "Time", "Singlets", "aAmine-", "CD3+", "CD8+")
  expect_identical(res$get_gate_count("CD107a+ & IFNg+", cd4), 0L)
  expect_identical(res$get_gate_count("CD107a+ or IFNg+", cd4), 72L)
  expect_identical(res$get_gate_count("IL2+-", cd4), 82478L)
  expect_identical(res$get_gate_count("TNFa+-", cd4), 82463L)
  expect_identical(res$get_gate_count("TNFa+-", cd8), 47157L)
  expect_identical(res$get_gate_count("CD107a+", c(cd8, "TNFa+-")), 70L)
})

test_that("8-color workspace with an ellipse gate", {
  wsp <- wsp_8c("8_color_ICS_with_ellipse.wsp", load_missing_file_data = TRUE)
  wsp$analyze_samples(sample_id = sid_008, use_mp = FALSE)
  m <- wsp$get_gate_membership(sid_008, "ellipse1", c("root", "Time", "Singlets", "aAmine-", "CD3+"))
  expect_identical(sum(m), 7023L)
})

test_that("8-color workspace gate events, ambiguity and groups", {
  wsp <- wsp_8c("8_color_ICS.wsp")
  wsp$analyze_samples(group_name = "DEN", use_mp = FALSE)
  m <- wsp$get_gate_membership(sid_008, "TNFa+", c("root", "Time", "Singlets", "aAmine-", "CD3+", "CD4+"))
  expect_identical(sum(m), 21L)
  ev <- wsp$get_gate_events(sid_008, "CD3+")
  expect_identical(nrow(ev), 133670L)
  expect_identical(names(ev)[1L], "sample_id")
  rpt <- wsp$get_analysis_report("DEN")
  expect_identical(length(unique(rpt$sample_id)), 3L)
  p <- wsp$plot_gate(sid_008, "CD3+")
  expect_s3_class(p, "ggplot")
})

test_that("reused quadrant gates with children", {
  wsp <- wsp_8c("reused_quad_gate_with_child.wsp", load_missing_file_data = TRUE)
  wsp$analyze_samples(group_name = "All Samples", sample_id = sid_008, use_mp = FALSE)
  res <- wsp$get_gating_results(sid_008)
  expect_error(res$get_gate_count("some_child_gate"), "ambiguous")
  expect_identical(res$get_gate_count("some_child_gate", c("root", "good cells", "cd4+", "Q2: CD107a+, IL2+")), 558L)
  p2 <- c("root", "good cells", "cd8+", "Q2: CD107a+, IL2+")
  expect_equal(res$get_gate_relative_percent("some_child_gate", p2), 21.58845, tolerance = 1e-6)
  expect_equal(res$get_gate_absolute_percent("some_child_gate", p2), 0.10304, tolerance = 1e-4)
})

test_that("workspace results archive", {
  wsp <- wsp_8c("8_color_ICS_simple.wsp")
  wsp$analyze_samples(use_mp = FALSE)
  out <- tempfile()
  meta <- data.frame(
    stim = c("Unstim", "CMV", "CEF"),
    row.names = c("101_DEN084Y5_15_E01_008_clean.fcs", "101_DEN084Y5_15_E03_009_clean.fcs", "101_DEN084Y5_15_E05_010_clean.fcs")
  )
  paths <- wsp$archive_results("DEN", out, output_prefix = "8c_simple", df_sample_metadata = meta, format = "rds")
  expect_identical(sort(list.files(out)), c(
    "8c_simple_all_events.rds", "8c_simple_gate_id_lut.rds", "8c_simple_gate_membership.rds",
    "8c_simple_gate_tree.txt", "8c_simple_gating_report.rds", "8c_simple_panel.csv"
  ))
  expect_identical(dim(readRDS(paths$events)), c(859431L, 17L))
  expect_identical(dim(readRDS(paths$report)), c(12L, 11L))
  expect_identical(dim(readRDS(paths$lut)), c(4L, 3L))
  expect_identical(dim(readRDS(paths$membership)), c(859431L, 6L))
  expect_identical(dim(utils::read.csv(paths$panel)), c(15L, 3L))
  expect_error(wsp$archive_results("DEN", out, output_prefix = "8c_simple", format = "rds"), "already exists")
})
