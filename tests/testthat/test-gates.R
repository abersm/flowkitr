test_that("point in polygon uses the winding number rule", {
  square <- rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10))
  pts <- rbind(c(5, 5), c(15, 5), c(-1, -1), c(9.9, 0.1))
  expect_identical(points_in_polygon(square, pts), c(TRUE, FALSE, FALSE, TRUE))
  # Self-intersecting "bow tie"
  bow <- rbind(c(0, 0), c(10, 10), c(10, 0), c(0, 10))
  expect_identical(points_in_polygon(bow, rbind(c(2, 5), c(5, 2))), c(TRUE, FALSE))
})

test_that("points in ellipsoid are inclusive at the boundary", {
  expect_identical(points_in_ellipsoid(diag(2), c(0, 0), 1, rbind(c(1, 0), c(0.8, 0.8), c(0, 0))), c(TRUE, FALSE, TRUE))
})

test_that("gates validate their inputs", {
  dims <- list(Dimension$new("A"), Dimension$new("B"))
  expect_error(EllipsoidGate$new("e", dims[1L], 1, matrix(1), 1), "at least 2 dimensions")
  expect_error(EllipsoidGate$new("e", dims, c(1, 2), diag(3), 1), "Covariance")
  expect_error(BooleanGate$new("b", "xor", list()), "and', 'or', or 'not")
  expect_error(QuadrantGate$new("q", list(), list()), "at least 1 divider")
  expect_error(Quadrant$new("q", c("a", "b"), list(c(1, 2))), "min/max range")
  expect_error(Dimension$new("A", transformation_ref = 1), "text string")
})

test_that("rectangle gates use min <= x < max and support complements", {
  g <- RectangleGate$new("r", list(Dimension$new("A", range_min = 1, range_max = 3)))
  df <- data.frame(A = c(0, 1, 2, 3, NA))
  expect_identical(g$apply(df), c(FALSE, TRUE, TRUE, FALSE, FALSE))
  g$use_complement <- TRUE
  expect_identical(g$apply(df), c(TRUE, FALSE, FALSE, TRUE, TRUE))
})

test_that("polygon vertices are normalized to a matrix", {
  g <- make_poly1_gate()
  expect_identical(dim(g$vertices), c(3L, 2L))
  g$vertices <- list(c(1, 2), c(3, 4), c(5, 6), c(7, 8))
  expect_identical(dim(g$vertices), c(4L, 2L))
  expect_identical(g$get_dimension_ids(), c("FL2-H", "FL3-H"))
  expect_identical(g$get_dimension("FL3-H")$compensation_ref, "FCS")
})

test_that("quadrant gates return 1 result per quadrant", {
  g <- make_quad1_gate()
  res <- g$apply(data.frame(`FL2-H` = c(0, 20), `FL4-H` = c(20, 0), check.names = FALSE))
  expect_identical(names(res), c("FL2P-FL4P", "FL2N-FL4P", "FL2N-FL4N", "FL2P-FL4N"))
  expect_identical(res[["FL2N-FL4P"]], c(TRUE, FALSE))
  expect_identical(res[["FL2P-FL4N"]], c(FALSE, TRUE))
})
