test_that("FCS files are read with metadata and channels", {
  fd <- FlowData$new(fk_data("test_data_2d_01.fcs"))
  expect_s3_class(fd, "FlowData")
  expect_equal(fd$channel_count, 2L)
  expect_length(fd$text, 20L)
  expect_identical(fd$text[["p1n"]], "channel_A")
  s <- Sample$new(fd)
  expect_identical(s$id, "test_data_2d_01.fcs")
})

test_that("keywords are lowercase without '$' and backslash delimiters work", {
  meta <- extract_fcs_metadata(data1_path())
  expect_identical(meta[["cyt"]], "FACSCalibur")
  expect_true("&13analysis doc." %in% names(meta))
  expect_false(any(grepl("$", names(meta), fixed = TRUE)))
})

test_that("integer data is preprocessed with gain and log scaling", {
  orig <- Sample$new(data1_path(), preprocess = FALSE)
  pre <- Sample$new(data1_path())
  raw <- orig$get_events("raw")
  expect_equal(pre$get_events("raw")[, 1], raw[, 1]/3.67)
  expect_equal(pre$get_events("raw")[, 3], 10^(4*raw[, 3]/1024))
  expect_equal(pre$time_index, 8L)
})

test_that("offset discrepancies and off-by-1 offsets raise classed errors", {
  expect_error(Sample$new(fk_data("noncompliant", "data_start_offset_discrepancy_example.fcs")), class = "DataOffsetDiscrepancyError")
  expect_error(Sample$new(fk_data("noncompliant", "data_stop_offset_discrepancy_example.fcs")), class = "DataOffsetDiscrepancyError")
  expect_error(Sample$new(fk_data("test_comp_example.fcs")), class = "FCSParsingError")
  expect_warning(s <- Sample$new(fk_data("test_comp_example.fcs"), ignore_offset_error = TRUE))
  expect_identical(s$id, "PBMC_LRS005_IL10.fcs")
})

test_that("multiple data sets are read", {
  expect_error(Sample$new(fk_data("multi_dataset_fcs", "coulter.lmd")), class = "MultipleDataSetsError")
  samples <- suppressWarnings(read_multi_dataset_fcs(fk_data("multi_dataset_fcs", "coulter.lmd"), ignore_offset_error = TRUE))
  expect_length(samples, 2L)
  expect_true(all(vapply(samples, inherits, logical(1), "Sample")))
  expect_equal(samples[[1L]]$event_count, 18110)
})

test_that("create_fcs round trips 32-bit float data and metadata", {
  m <- matrix(c(1.5, 2.25, -3, 4, 5, 6), ncol = 2L, byrow = TRUE)
  f <- tempfile(fileext = ".fcs")
  create_fcs(f, m, c("A", "B/C"), opt_channel_names = c("a", ""), metadata = list(`$CYT` = "test", my_key = "x/y"))
  fd <- FlowData$new(f)
  expect_identical(fd$pnn_labels, c("A", "B/C"))
  expect_identical(fd$pns_labels, c("a", ""))
  expect_identical(fd$text[["cyt"]], "test")
  expect_identical(fd$text[["my_key"]], "x/y")
  expect_equal(fd$as_array(), m)
  f2 <- tempfile(fileext = ".fcs")
  fd$write_fcs(f2)
  expect_equal(FlowData$new(f2)$as_array(), m)
})

test_that("FlowData$write_fcs converts integer data to float", {
  fd <- FlowData$new(data1_path())
  f <- tempfile(fileext = ".fcs")
  fd$write_fcs(f)
  fd2 <- FlowData$new(f)
  expect_identical(fd2$data_type, "F")
  expect_equal(fd2$as_array(), fd$as_array(), tolerance = 1e-6)
})
