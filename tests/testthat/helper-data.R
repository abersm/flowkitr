# Bundled small test data (copied from the FlowKit repository)
fk_data <- function(...) testthat::test_path("data", ...)

# Large data sets (8-color FCS files, spectral data) are not bundled. Set the
# FLOWKIT_DATA environment variable to the "data" folder of a FlowKit checkout
# to run those tests
fk_ext_data <- function(...) {
  root <- Sys.getenv("FLOWKIT_DATA")
  path <- file.path(root, ...)
  if (!nzchar(root) || !file.exists(path)) testthat::skip("FLOWKIT_DATA not set or file missing")
  path
}

read_truth <- function(gate_name) {
  as.logical(as.integer(readLines(fk_data("gate_ref", "truth", paste0("Results_", gate_name, ".txt")))))
}

data1_path <- function() fk_data("gate_ref", "data1.fcs")

# Gates used across tests (mirrors FlowKit's tests/test_config.py)
make_poly1_gate <- function() {
  dims <- list(Dimension$new("FL2-H", compensation_ref = "FCS"), Dimension$new("FL3-H", compensation_ref = "FCS"))
  PolygonGate$new("Polygon1", dims, list(c(5, 5), c(500, 5), c(500, 500)))
}

make_quad1_gate <- function() {
  divs <- list(QuadrantDivider$new("FL2", "FL2-H", "FCS", 12.14748), QuadrantDivider$new("FL4", "FL4-H", "FCS", 14.22417))
  quads <- list(
    Quadrant$new("FL2P-FL4P", c("FL2", "FL4"), list(c(12.14748, NA), c(14.22417, NA))),
    Quadrant$new("FL2N-FL4P", c("FL2", "FL4"), list(c(NA, 12.14748), c(14.22417, NA))),
    Quadrant$new("FL2N-FL4N", c("FL2", "FL4"), list(c(NA, 12.14748), c(NA, 14.22417))),
    Quadrant$new("FL2P-FL4N", c("FL2", "FL4"), list(c(12.14748, NA), c(NA, 14.22417)))
  )
  QuadrantGate$new("Quadrant1", divs, quads)
}

make_range1_gate <- function() RectangleGate$new("Range1", list(Dimension$new("FSC-H", compensation_ref = "uncompensated", range_min = 100)))

make_ellipse1_gate <- function() {
  dims <- list(Dimension$new("FL3-H", compensation_ref = "uncompensated"), Dimension$new("FL4-H", compensation_ref = "uncompensated"))
  EllipsoidGate$new("Ellipse1", dims, c(12.99701, 16.22941), matrix(c(62.5, 37.5, 37.5, 62.5), 2L), 1)
}
read_npy <- function(f) {
  con <- file(f, "rb"); on.exit(close(con))
  magic <- readBin(con, "raw", 6); ver <- readBin(con, "integer", 2, size = 1)
  hlen <- if (ver[1] == 1) readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little") else readBin(con, "integer", 1, size = 4, endian = "little")
  hdr <- rawToChar(readBin(con, "raw", hlen))
  shape <- as.integer(strsplit(gsub(".*'shape': \\(([^)]*)\\).*", "\\1", hdr), ",")[[1]])
  shape <- shape[!is.na(shape)]
  descr <- gsub(".*'descr': '([^']*)'.*", "\\1", hdr)
  fortran <- grepl("'fortran_order': True", hdr)
  size <- as.integer(substr(descr, 3, 3)); type <- substr(descr, 2, 2)
  n <- prod(shape)
  x <- if (type == "f") readBin(con, "double", n, size = size, endian = "little") else if (type == "b") as.logical(readBin(con, "integer", n, size = 1)) else readBin(con, "integer", n, size = size, endian = "little")
  if (length(shape) == 2) x <- if (fortran) matrix(x, shape[1], shape[2]) else matrix(x, shape[1], shape[2], byrow = TRUE)
  x
}
