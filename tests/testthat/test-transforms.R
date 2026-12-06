x <- c(-1000, -10, -1, 0, 0.5, 1, 10, 100, 1000, 10000, 262144)

test_that("transforms match Python FlowKit to machine precision", {
  expect_identical(
    LogicleTransform$new(10000, 0.5, 4.5, 0)$apply(x),
    c(-0.5552111897123125, -0.08827358847776162, 0.08194276228884934, 0.1111111111111111, 0.12577163752246948, 0.14027945993337287, 0.31049581069998383, 0.5521366992628653, 0.7774334119345347, 1, 1.3152694724798402)
  )
  expect_identical(
    LogicleTransform$new(262144, 1, 4.418539922, 0.5)$apply(x),
    c(0.1574600172358539, 0.30325116272165176, 0.3047968108628038, 0.304968552413429, 0.305054423198488, 0.30514029396405423, 0.3066859421052063, 0.3221158572426876, 0.45247708759100413, 0.7023413522726089, 1)
  )
  expect_identical(
    HyperlogTransform$new(10000, 1, 4.5, 0)$apply(x),
    c(-0.3269263479497604, 0.16796205625418364, 0.2164813700812903, 0.2222222222222222, 0.22510083310417, 0.22796307436315413, 0.2764823881902608, 0.511151436999418, 0.7713707923942048, 1, 1.3162076368700135)
  )
  expect_identical(
    WSPBiexTransform$new(width = -100, negative = 0)$apply(x),
    c(256.7838548732652, 919.2082562070377, 926.2208149057216, 927, 927.3895925471393, 927.7791850942784, 934.7917437929623, 1004.7990135147126, 1597.2161451267348, 2737.1714199162598, 4094.882955630048)
  )
  expect_identical(
    WSPBiexTransform$new(width = -100, negative = 1)$apply(x),
    c(961.8809452826498, 1504.6054437390274, 1510.3605361299471, 1511, 1511.3197319350265, 1511.6394638700529, 1517.3945562609726, 1574.8477859487055, 2060.11905471735, 2988.9631468734315, 4095.2854892200135)
  )
  expect_equal(
    AsinhTransform$new(10000, 4, 1)$apply(x),
    c(-0.40000008599017889, -0.00085584141953151498, 0.158202472338449, 0.2, 0.22149466353055619, 0.24179752766155096, 0.40085584141953151, 0.6000086837186287, 0.8000000859901788, 1, 1.2837079835230072)
  )
  expect_equal(
    WSPLogTransform$new(0.5, 4.5)$apply(x),
    c(0, 0, 0, 0, 0, 0.06689555459199582, 0.289117776814218, 0.5113399990364402, 0.7335622212586624, 0.9557844434808846, 1.2710155372479206)
  )
})

test_that("inverse transforms recover the input", {
  r <- seq(0, 10, length.out = 101L)
  xforms <- list(
    LinearTransform$new(10000, 0),
    AsinhTransform$new(10000, 4.5, 0),
    LogicleTransform$new(10000, 0.5, 4.5, 0),
    HyperlogTransform$new(10000, 0.5, 4.5, 0),
    WSPBiexTransform$new()
  )
  for (xf in xforms) expect_equal(xf$inverse(xf$apply(r)), r, tolerance = 1e-10)
  lt <- LogTransform$new(10000, 4.5)
  expect_equal(lt$inverse(lt$apply(r[-1L])), r[-1L], tolerance = 1e-10)
})

test_that("transforms keep matrix shape", {
  m <- matrix(1:6, 2L)
  expect_identical(dim(LogicleTransform$new(10000, 0.5, 4.5, 0)$apply(m)), c(2L, 3L))
  expect_identical(dim(WSPBiexTransform$new()$apply(m)), c(2L, 3L))
})

test_that("WSP biex matches a FlowJo-exported lookup table", {
  lut <- utils::read.csv(fk_data("flowjo_xforms", "biex_w-7.943282_n1.csv"))
  y <- lut[[1L]]
  input <- lut[[2L]]
  test_y <- WSPBiexTransform$new(negative = 1, width = -7.943282)$apply(input)
  expect_lt(100*mean(abs(test_y[-1L] - y[-1L])/y[-1L]), 0.01)
})

test_that("RatioTransform applies to a Sample only", {
  s <- Sample$new(data1_path())
  xf <- RatioTransform$new(c("FL1-H", "FL2-H"), 1, 0, 0)
  expect_length(xf$apply(s), 13367L)
  expect_error(s$apply_transform(xf), "RatioTransform cannot be applied")
  expect_error(RatioTransform$new(c("FL1-H", "FL2-H", "FL3-H"), 1, 0, 0))
})

test_that("generate_transforms creates per-channel transforms", {
  s <- Sample$new(data1_path())
  lut <- generate_transforms(s)
  expect_length(lut, length(s$pnn_labels))
  expect_s3_class(lut[[s$pnn_labels[s$fluoro_indices[1L]]]], "LogicleTransform")
  expect_equal(lut$Time$param_t, max(s$get_channel_events("Time", source = "raw")))
  for (cls in list(AsinhTransform, HyperlogTransform, LogTransform, WSPBiexTransform)) {
    lut <- generate_transforms(s, fluoro_xform_class = cls)
    expect_s3_class(lut[["FL1-H"]], cls$classname)
  }
  expect_error(generate_transforms(s, fluoro_xform_class = RatioTransform), "not yet supported")
  lut <- generate_transforms(s, scatter_xform_class = LogTransform$new(262144, 4.1))
  expect_equal(lut[["FSC-H"]]$param_m, 4.1)
  lut <- generate_transforms(s, time_xform_class = LinearTransform$new(123, 0))
  expect_equal(lut$Time$param_t, 123)
  null_s <- Sample$new(data1_path(), null_channel_list = "FL1-H")
  lut <- generate_transforms(null_s)
  expect_length(lut, length(s$pnn_labels) - 1L)
  expect_false("FL1-H" %in% names(lut))
})

test_that("transform equality compares parameters", {
  expect_true(fk_equal(LogicleTransform$new(1, 2, 3, 4), LogicleTransform$new(1, 2, 3, 4)))
  expect_false(fk_equal(LogicleTransform$new(1, 2, 3, 4), LogicleTransform$new(1, 2, 3, 5)))
  expect_false(fk_equal(LogicleTransform$new(1, 2, 3, 4), HyperlogTransform$new(1, 2, 3, 4)))
})
