detectors_8c <- c("TNFa FITC FLR-A", "CD8 PerCP-Cy55 FLR-A", "IL2 BV421 FLR-A", "Aqua Amine FLR-A", "IFNg APC FLR-A", "CD3 APC-H7 FLR-A", "CD107a PE FLR-A", "CD4 PE-Cy7 FLR-A")
fluoros_8c <- c("TNFa", "CD8", "IL2", "Aqua Amine", "IFNg", "CD3", "CD107a", "CD4")
csv_8c <- function() fk_data("8_color_data_set", "den_comp.csv")

test_that("matrices parse from FCS spill text", {
  spill <- "3,FL1-H,FL2-H,FL3-H,1,0.02,0.06,0.11,1,0.07,0.09,0.01,1"
  m <- Matrix$new(spill, c("FL1-H", "FL2-H", "FL3-H"))
  expect_equal(m$matrix, matrix(c(1, 0.02, 0.06, 0.11, 1, 0.07, 0.09, 0.01, 1), 3L, byrow = TRUE))
  expect_identical(m$fluorochromes, c("", "", ""))
  # Rows and columns are reordered to match the detector order
  m2 <- Matrix$new(spill, c("FL3-H", "FL1-H", "FL2-H"))
  expect_equal(m2$matrix[1L, ], c(1, 0.09, 0.01))
})

test_that("matrices parse from CSV files and compare by value", {
  m <- Matrix$new(csv_8c(), detectors_8c)
  expect_s3_class(m, "Matrix")
  m2 <- m$clone(deep = TRUE)
  expect_true(fk_equal(m, m2))
  m2$matrix[1L, 2L] <- m2$matrix[1L, 2L] + 0.01
  expect_false(fk_equal(m, m2))
  m3 <- Matrix$new(csv_8c(), detectors_8c, fluorochromes = fluoros_8c)
  expect_identical(names(m3$as_dataframe()), detectors_8c)
  expect_identical(names(m3$as_dataframe(fluoro_labels = TRUE)), fluoros_8c)
  expect_output(print(m3), "Matrix\\(dims: 8\\)")
})

test_that("null channels are removed from matrices", {
  null_channels <- "TNFa FITC FLR-A"
  expect_error(Matrix$new(fk_data("8_color_data_set", "den_comp_null_channel.csv"), detectors_8c), "do not match")
  m <- Matrix$new(fk_data("8_color_data_set", "den_comp_null_channel.csv"), detectors_8c, null_channels = null_channels)
  expect_identical(dim(m$matrix), c(7L, 7L))
  expect_identical(m$detectors, detectors_8c[-1L])
  f <- fk_ext_data("8_color_data_set", "fcs_files", "101_DEN084Y5_15_E01_008_clean.fcs")
  s1 <- Sample$new(f)
  s2 <- Sample$new(f, null_channel_list = null_channels)
  expect_true(is.matrix(m$apply(s1)))
  expect_true(is.matrix(m$apply(s2)))
})

test_that("compensation and its inverse round trip", {
  s <- suppressWarnings(Sample$new(fk_data("test_comp_example.fcs"), compensation = fk_data("comp_complete_example.csv"), ignore_offset_error = TRUE))
  inv <- s$compensation$inverse(s)
  expect_equal(inv, s$get_events("raw"), tolerance = 1e-9)
  expect_false(isTRUE(all.equal(s$get_events("comp"), s$get_events("raw"))))
})

spectral_all_detectors <- c(
  "B510-A", "B537-A", "B602-A", "B660-A", "B675-A", "B710-A", "B750-A", "B810-A",
  "R675-A", "R710-A", "R780-A", "UV379-A", "UV446-A", "UV515-A", "UV585-A", "UV610-A",
  "UV660-A", "UV736-A", "UV809-A", "V427-A", "V450-A", "V510-A", "V540-A", "V576-A", "V595-A",
  "V660-A", "V710-A", "V750-A", "V785-A", "YG585-A", "YG602-A", "YG730-A", "YG780-A", "B576-A",
  "R660-A", "R680-A", "R730-A", "UV540-A", "UV695-A", "V470-A", "V615-A", "V680-A",
  "V845-A", "YG660-A", "YG670-A", "YG695-A", "YG750-A", "YG825-A"
)
spectral_true_detectors <- spectral_all_detectors[1:33]
spectral_sample_labels <- c(
  "Time", "FSC-A", "FSC-W", "FSC-H", "SSC-A", "SSC-W", "SSC-H",
  "UV379-A", "UV446-A", "UV515-A", "UV540-A", "UV585-A", "UV610-A", "UV660-A", "UV695-A",
  "UV736-A", "UV809-A", "V427-A", "V450-A", "V470-A", "V510-A", "V540-A", "V576-A",
  "V595-A", "V615-A", "V660-A", "V680-A", "V710-A", "V750-A", "V785-A", "V845-A",
  "B510-A", "B537-A", "B576-A", "B602-A", "B660-A", "B675-A", "B710-A", "B750-A",
  "B810-A", "YG585-A", "YG602-A", "YG660-A", "YG670-A", "YG695-A", "YG730-A", "YG750-A",
  "YG780-A", "YG825-A", "R660-A", "R675-A", "R680-A", "R710-A", "R730-A", "R780-A"
)

test_that("spectral OLS compensation matches FlowKit truth", {
  d <- fk_ext_data("spectral_data")
  events <- read_npy(file.path(d, "spectral_raw_events.npy"))
  mat <- read_npy(file.path(d, "spectral_comp_matrix.npy"))
  truth <- read_npy(file.path(d, "truth", "spectral_comp_events.npy"))
  s <- Sample$new(events, sample_id = "spectral_sample.fcs", channel_labels = spectral_sample_labels)
  sm <- SpectralMatrix$new(mat, spectral_all_detectors, spectral_true_detectors)
  expect_true(fk_equal(sm, sm$clone(deep = TRUE)))
  sm2 <- sm$clone(deep = TRUE)
  sm2$matrix <- sm2$matrix + 0.00001
  expect_false(fk_equal(sm, sm2))
  df <- sm$as_dataframe()
  expect_identical(names(df), spectral_all_detectors)
  expect_identical(rownames(df), spectral_true_detectors)
  comp <- sm$apply(s)
  # The sample went through 32-bit float conversion, so compare approximately
  fluoro_idx <- s$fluoro_indices
  expect_lt(max(abs(comp[, fluoro_idx] - truth[, fluoro_idx])), 1e-6)
})
