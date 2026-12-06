# Info ----------------------------------------------------------------------

#' Required FCS 3.1 keywords (lowercase, without leading "$")
#'
#' @noRd
FCS_STANDARD_REQUIRED_KEYWORDS <- c(
  "beginanalysis",
  "begindata",
  "beginstext",
  "byteord",
  "datatype",
  "endanalysis",
  "enddata",
  "endstext",
  "mode",
  "nextdata",
  "par",
  "tot"
)

#' Optional FCS 3.1 keywords (lowercase, without leading "$")
#'
#' @noRd
FCS_STANDARD_OPTIONAL_KEYWORDS <- c(
  "abrt",
  "btim",
  "cells",
  "com",
  "csmode",
  "csvbits",
  "cyt",
  "cytsn",
  "date",
  "etim",
  "exp",
  "fil",
  "gate",
  "inst",
  "last_modified",
  "last_modifier",
  "lost",
  "op",
  "originality",
  "plateid",
  "platename",
  "proj",
  "smno",
  "spillover",
  "src",
  "sys",
  "timestep",
  "tr",
  "vol",
  "wellid"
)

FCS_STANDARD_KEYWORDS <- c(FCS_STANDARD_REQUIRED_KEYWORDS, FCS_STANDARD_OPTIONAL_KEYWORDS)

# Create --------------------------------------------------------------------

#' FlowData: low-level FCS file reader
#'
#' Reads a Flow Cytometry Standard (FCS) file (versions 2.0, 3.0 and 3.1). This is the R equivalent of the `FlowData` class from the Python package FlowIO, which FlowKit uses internally. Most users should use [Sample] instead
#'
#' Some FCS files report the last data byte incorrectly (off by 1). Set `ignore_offset_error = TRUE` to read them anyway. The DATA segment location is stored in both the HEADER and TEXT segments. By default the TEXT values are used, and a `"DataOffsetDiscrepancyError"` is raised if they disagree. Set `ignore_offset_discrepancy = TRUE` to skip that check, or `use_header_offsets = TRUE` to use the HEADER values instead
#'
#' @section Fields:
#' * `name`: File name
#' * `version`: FCS version string
#' * `header`: Named list of HEADER values
#' * `text`: Named character vector of TEXT keywords (lowercase, without `$`)
#' * `analysis`: Named character vector of ANALYSIS keywords
#' * `channels`: Data frame with columns "channel_number", "pnn", "pns", "png", "pnr", "pne_decades", "pne_log0"
#' * `pnn_labels`, `pns_labels`, `pnr_values`: Channel labels and ranges
#' * `fluoro_indices`, `scatter_indices`, `time_index`: Channel indices (1-based)
#' * `null_channels`: PnN labels of null channels
#' * `event_count`, `channel_count`, `data_type`, `file_size`
#' * `events`: Numeric vector of unprocessed event data (`NULL` if `only_text = TRUE`)
#'
#' @section Methods:
#' * `$new(fcs_file, ignore_offset_error = FALSE, ignore_offset_discrepancy = FALSE, use_header_offsets = FALSE, only_text = FALSE, nextdata_offset = NULL, null_channel_list = NULL)`: `fcs_file` is a file path or a raw vector of FCS bytes
#' * `$as_array(preprocess = TRUE)`: Event matrix (events x channels). If `preprocess = TRUE`, gain, log (PnE) and time step scaling are applied
#' * `$write_fcs(filename, metadata = NULL)`: Write a new FCS 3.1 file
#' @export
FlowData <- R6::R6Class(
  "FlowData",
  inherit = FKObject,
  public = list(
    name = NULL,
    file_size = NULL,
    header = NULL,
    version = NULL,
    text = NULL,
    analysis = NULL,
    channel_count = NULL,
    event_count = NULL,
    data_type = NULL,
    channels = NULL,
    pnn_labels = NULL,
    pns_labels = NULL,
    pnr_values = NULL,
    fluoro_indices = NULL,
    scatter_indices = NULL,
    time_index = NULL,
    null_channels = NULL,
    events = NULL,
    initialize = function(
        fcs_file,
        ignore_offset_error = FALSE,
        ignore_offset_discrepancy = FALSE,
        use_header_offsets = FALSE,
        only_text = FALSE,
        nextdata_offset = NULL,
        null_channel_list = NULL) {
      if (is.raw(fcs_file)) {
        con <- rawConnection(fcs_file, "rb")
        self$name <- "InMemoryFile"
        self$file_size <- length(fcs_file)
      } else {
        fcs_file <- path.expand(as.character(fcs_file))
        if (!file.exists(fcs_file)) Stop(sprintf("FCS file '%s' does not exist", fcs_file))
        con <- file(fcs_file, "rb")
        self$name <- basename(fcs_file)
        self$file_size <- file.size(fcs_file)
      }
      on.exit(close(con), add = TRUE)
      offset <- nextdata_offset %||% 0
      self$header <- .fcs_parse_header(con, offset)
      self$version <- self$header$version
      self$text <- .fcs_parse_text(con, offset, self$header$text_start, self$header$text_stop)
      next_data <- suppressWarnings(as.numeric(self$text["nextdata"]))
      if (!is.na(next_data) && next_data != 0 && is.null(nextdata_offset)) {
        Stop(sprintf("%s contains multiple data sets, use read_multi_dataset_fcs function", self$name), class = "MultipleDataSetsError")
      }
      self$channel_count <- as.integer(self$text[["par"]])
      self$event_count <- as.numeric(self$text[["tot"]])
      self$data_type <- self$text[["datatype"]]

      # ANALYSIS segment
      a_start <- if (is.na(self$text["beginanalysis"])) self$header$analysis_start else as.numeric(self$text[["beginanalysis"]])
      a_stop <- if (is.na(self$text["endanalysis"])) self$header$analysis_stop else as.numeric(self$text[["endanalysis"]])
      self$analysis <- if (is.na(a_start) || is.na(a_stop) || a_start == a_stop) {
        stats::setNames(character(0), character(0))
      } else {
        .fcs_parse_text(con, offset, a_start, a_stop)
      }

      # DATA segment location
      h_start <- self$header$data_start
      h_stop <- self$header$data_stop
      if (identical(self$version, "2.0") || use_header_offsets) {
        data_start <- h_start
        data_stop <- h_stop
      } else {
        data_start <- as.numeric(self$text[["begindata"]])
        data_stop <- as.numeric(self$text[["enddata"]])
        if (data_start != h_start && !(h_start == 0 && data_stop > 99999999) && !ignore_offset_discrepancy) {
          Stop(sprintf("%s has a discrepancy in the DATA start byte location: %.0f (HEADER) vs %.0f (TEXT)", self$name, h_start, data_start), class = "DataOffsetDiscrepancyError")
        }
        if (data_stop != h_stop && !(h_stop == 0 && data_stop > 99999999) && !ignore_offset_discrepancy) {
          Stop(sprintf("%s has a discrepancy in the DATA end byte location: %.0f (HEADER) vs %.0f (TEXT)", self$name, h_stop, data_stop), class = "DataOffsetDiscrepancyError")
        }
      }
      if (data_stop > self$file_size) Stop("FCS file indicates data section greater than file size", class = "FCSParsingError")
      self$null_channels <- as.character(null_channel_list %||% character(0))
      self$channels <- .fcs_channel_metadata(self$text)
      pnn <- self$channels$pnn
      self$pnn_labels <- pnn
      self$pns_labels <- self$channels$pns
      self$pnr_values <- self$channels$pnr
      prefix <- tolower(substr(pnn, 1L, 4L))
      is_null <- pnn %in% self$null_channels
      self$fluoro_indices <- which(!is_null & !(prefix %in% c("fsc-", "ssc-", "time")))
      self$scatter_indices <- which(!is_null & prefix %in% c("fsc-", "ssc-"))
      time_idx <- which(!is_null & tolower(pnn) == "time")
      self$time_index <- if (length(time_idx) > 0L) time_idx[length(time_idx)] else NULL
      # A gain on the time channel makes no sense, so force it to 1
      if (!is.null(self$time_index)) {
        self$channels$png[self$time_index] <- 1
      }
      if (!only_text) {
        self$events <- .fcs_parse_data(con, offset, data_start, data_stop, self$text, ignore_offset_error, self$name)
      }
      invisible(self)
    },
    print = function(...) {
      cat(sprintf("FlowData(%s)\n", self$name))
      invisible(self)
    },
    as_array = function(preprocess = TRUE) {
      if (is.null(self$events)) Stop("FlowData instance does not contain event data")
      n_chan <- self$channel_count
      out <- matrix(as.numeric(self$events), ncol = n_chan, byrow = TRUE)
      if (preprocess) {
        if (!is.na(self$text["timestep"]) && !is.null(self$time_index)) {
          time_step <- suppressWarnings(as.numeric(self$text[["timestep"]]))
          if (is.na(time_step)) {
            if (nzchar(trimws(self$text[["timestep"]]))) {
              Stop(sprintf("Timestep value should be a float value but found the value '%s'", self$text[["timestep"]]))
            } else {
              time_step <- 1
            }
          }
          out[, self$time_index] <- out[, self$time_index]*time_step
        }
        ch <- self$channels
        for (i in seq_len(Nrow(ch))) {
          idx <- ch$channel_number[i]
          decades <- ch$pne_decades[i]
          if (decades > 0) {
            out[, idx] <- (10^(decades*out[, idx]/ch$pnr[i]))*ch$pne_log0[i]
          }
          gain <- ch$png[i]
          if (gain != 1 && gain != 0) {
            out[, idx] <- out[, idx]/gain
          }
        }
      }
      out
    },
    write_fcs = function(filename, metadata = NULL) {
      if (is.null(self$events)) {
        Stop("FlowData instance does not contain event data. This can occur if FCS file was read with only_text = TRUE option")
      }
      if (is.null(metadata)) {
        metadata <- list()
        if (!is.na(self$text["spillover"])) {
          metadata$spillover <- self$text[["spillover"]]
        } else if (!is.na(self$text["spill"])) {
          metadata$spillover <- self$text[["spill"]]
        }
        if (!is.na(self$text["date"])) {
          metadata$date <- self$text[["date"]]
        }
        if (!is.na(self$text["cyt"])) {
          metadata$cyt <- self$text[["cyt"]]
        }
        for (i in seq_along(self$pnr_values)) {
          metadata[[sprintf("P%iR", i)]] <- .py_num(self$pnr_values[i])
        }
      }
      if (self$data_type != "F") {
        events <- self$as_array()
        metadata$datatype <- "F"
        for (i in self$channels$channel_number) {
          metadata[[sprintf("P%iE", i)]] <- "0,0"
          metadata[[sprintf("P%iG", i)]] <- "1.0"
        }
        metadata$timestep <- NULL
      } else {
        events <- matrix(self$events, ncol = self$channel_count, byrow = TRUE)
      }
      create_fcs(filename, events, self$pnn_labels, opt_channel_names = self$pns_labels, metadata = metadata)
      invisible(filename)
    }
  )
)

# Internal ------------------------------------------------------------------

Nrow <- function(df) .row_names_info(df, 2L)

.read_bytes <- function(con, offset, start, stop) {
  seek(con, offset + start, origin = "start")
  readBin(con, "raw", n = stop - start + 1)
}

.fcs_parse_header <- function(con, offset) {
  seek(con, offset, origin = "start")
  hdr <- readBin(con, "raw", n = 58L)
  if (length(hdr) < 42L) Stop("File is too small to be an FCS file", class = "FCSParsingError")
  field <- function(i, j) {
    z <- hdr[(i + 1L):min(j + 1L, length(hdr))]
    z <- z[z != as.raw(0)]
    trimws(rawToChar(z))
  }
  as_int <- function(z, default = NA_real_) {
    z <- suppressWarnings(as.numeric(z))
    if (is.na(z)) default else z
  }
  version <- field(3L, 5L)
  list(
    version = version,
    text_start = as_int(field(10L, 17L)),
    text_stop = as_int(field(18L, 25L)),
    data_start = as_int(field(26L, 33L)),
    data_stop = as_int(field(34L, 41L)),
    analysis_start = if (length(hdr) >= 50L) as_int(field(42L, 49L), -1) else -1,
    analysis_stop = if (length(hdr) >= 58L) as_int(field(50L, 57L), -1) else -1
  )
}

#' Decode a TEXT/ANALYSIS segment into a named character vector
#'
#' @noRd
.fcs_parse_text <- function(con, offset, start, stop) {
  raw_text <- .read_bytes(con, offset, start, stop)
  raw_text <- raw_text[raw_text != as.raw(0)]
  txt <- rawToChar(raw_text)
  if (validUTF8(txt)) {
    Encoding(txt) <- "UTF-8"
  } else {
    txt <- iconv(txt, from = "latin1", to = "UTF-8")
  }
  .fcs_parse_pairs(txt)
}

.fcs_parse_pairs <- function(txt) {
  if (!nzchar(txt)) return(stats::setNames(character(0), character(0)))
  delim <- substr(txt, 1L, 1L)
  body <- substr(txt, 2L, nchar(txt) - 1L)
  d <- if (grepl("[][\\\\^$.|?*+(){}]", delim)) paste0("\\", delim) else delim
  # Split on single delimiters only; doubled delimiters are escaped literals. Sentinel keeps trailing empty value (strsplit drops trailing empties)
  pieces <- strsplit(paste0(body, "\001"), sprintf("(?<=[^%s])%s(?!%s)", d, d, d), perl = TRUE)[[1L]]
  pieces[length(pieces)] <- sub("\001$", "", pieces[length(pieces)])
  dd <- paste0(delim, delim)
  pieces <- gsub(dd, delim, pieces, fixed = TRUE)
  n_pairs <- length(pieces) %/% 2L
  keys <- pieces[seq.int(from = 1L, by = 2L, length.out = n_pairs)]
  vals <- pieces[seq.int(from = 2L, by = 2L, length.out = n_pairs)]
  # Like FlowIO, keywords are lowercase with all "$" characters removed
  keys <- tolower(gsub("$", "", keys, fixed = TRUE))
  out <- vals
  names(out) <- keys
  # If keyword is repeated, last entry wins
  out[!duplicated(keys, fromLast = TRUE)]
}

.fcs_channel_metadata <- function(text) {
  keys <- names(text)
  idx <- grepl("^p[0-9]+n$", keys)
  chan_num <- as.integer(sub("^p([0-9]+)n$", "\\1", keys[idx]))
  pnn <- unname(text[idx])
  ord <- order(chan_num)
  chan_num <- chan_num[ord]
  pnn <- pnn[ord]
  n <- length(chan_num)
  pns <- character(n)
  png <- rep_len(1, n)
  pnr <- pne_decades <- pne_log0 <- numeric(n)
  for (i in seq_len(n)) {
    k <- chan_num[i]
    z <- text[sprintf("p%is", k)]
    pns[i] <- if (is.na(z)) "" else z
    z <- text[sprintf("p%ie", k)]
    if (!is.na(z)) {
      z <- as.numeric(strsplit(z, ",", fixed = TRUE)[[1L]])
      decades <- z[1L]
      log0 <- if (length(z) > 1L) z[2L] else 0
      if (log0 == 0 && decades != 0) log0 <- 1
      pne_decades[i] <- decades
      pne_log0[i] <- log0
    }
    z <- text[sprintf("p%ig", k)]
    if (!is.na(z)) {
      png[i] <- as.numeric(z)
    }
    z <- text[sprintf("p%ir", k)]
    pnr[i] <- if (is.na(z)) NA_real_ else as.numeric(z)
  }
  structure(
    list(
      channel_number = chan_num,
      pnn = pnn,
      pns = pns,
      png = png,
      pnr = pnr,
      pne_decades = pne_decades,
      pne_log0 = pne_log0
    ),
    class = "data.frame",
    row.names = c(NA_integer_, -n)
  )
}

.next_pow2 <- function(x) {
  x <- ceiling(x)
  ifelse(x <= 1, 1, 2^ceiling(log2(x)))
}

.fcs_item_count <- function(start, stop, size, ignore_offset_error, name) {
  sect_size <- stop - start + 1
  data_mod <- sect_size %% size
  if (data_mod > 0) {
    if (data_mod == 1 && ignore_offset_error) {
      warning(sprintf("FCS file %s reported incorrect data offset. Attempting to parse data section, but event data should be reviewed before trusting this file.", name), call. = FALSE)
      stop <- stop - 1
      sect_size <- sect_size - 1
    } else if (data_mod == 1) {
      Stop(sprintf("FCS file %s reports a data offset that is off by 1. Set `ignore_offset_error = TRUE` to force reading in this file.", name), class = "FCSParsingError")
    } else {
      Stop("Unable to determine the correct byte offsets for event data", class = "FCSParsingError")
    }
  }
  list(n = sect_size/size, stop = stop)
}

.read_uint <- function(con, n, size, endian) {
  if (size == 4L) {
    z <- readBin(con, "integer", n = n, size = 4L, signed = TRUE, endian = endian)
    z <- as.numeric(z)
    z[z < 0] <- z[z < 0] + 4294967296
    z
  } else {
    as.numeric(readBin(con, "integer", n = n, size = size, signed = FALSE, endian = endian))
  }
}

.fcs_parse_data <- function(con, offset, start, stop, text, ignore_offset_error, name) {
  mode <- tolower(text[["mode"]] %||% "l")
  if (mode %in% c("c", "u")) Stop(sprintf("FCS data stored as type '%s' is unsupported", mode))
  byteord <- text[["byteord"]]
  endian <- if (byteord %in% c("1,2,3,4", "1,2")) {
    "little"
  } else if (byteord %in% c("4,3,2,1", "2,1")) {
    "big"
  } else {
    warning(sprintf("unsupported byte order %s , using default @", byteord), call. = FALSE)
    .Platform$endian
  }
  n_par <- as.integer(text[["par"]])
  data_type <- tolower(text[["datatype"]])
  if (data_type == "i") {
    bit_widths <- vapply(seq_len(n_par), function(i) as.numeric(text[[sprintf("p%ib", i)]]), numeric(1))
    max_ranges <- vapply(seq_len(n_par), function(i) .next_pow2(as.numeric(text[[sprintf("p%ir", i)]])), numeric(1))
    if (!all(bit_widths %in% c(8, 16, 32))) {
      warning("Non-standard bit width for data segments", call. = FALSE)
      return(NULL)
    }
    needs_mask <- any(2^bit_widths > max_ranges)
    if (length(unique(bit_widths)) == 1L) {
      size <- as.integer(bit_widths[1L]/8)
      cnt <- .fcs_item_count(start, stop, size, ignore_offset_error, name)
      seek(con, offset + start, origin = "start")
      out <- .read_uint(con, cnt$n, size, endian)
      if (needs_mask) {
        out <- out %% rep_len(max_ranges, length(out))
      }
      return(out)
    }
    # Heterogeneous bit widths
    bytes <- .read_bytes(con, offset, start, stop)
    row_bytes <- sum(bit_widths)/8
    n_events <- length(bytes) %/% row_bytes
    bytes <- matrix(as.integer(bytes[seq_len(n_events*row_bytes)]), nrow = row_bytes)
    out <- matrix(0, nrow = n_par, ncol = n_events)
    pos <- 0L
    for (i in seq_len(n_par)) {
      nb <- as.integer(bit_widths[i]/8)
      rows <- pos + seq_len(nb)
      if (endian == "big") {
        rows <- rev(rows)
      }
      v <- numeric(n_events)
      for (k in seq_len(nb)) {
        v <- v + bytes[rows[k], ]*256^(k - 1L)
      }
      if (needs_mask) {
        v <- v %% max_ranges[i]
      }
      out[i, ] <- v
      pos <- pos + nb
    }
    return(as.vector(out))
  }
  if (data_type %in% c("f", "d")) {
    size <- if (data_type == "f") 4L else 8L
    cnt <- .fcs_item_count(start, stop, size, ignore_offset_error, name)
    seek(con, offset + start, origin = "start")
    return(readBin(con, "double", n = cnt$n, size = size, endian = endian))
  }
  if (data_type == "a") {
    bytes <- .read_bytes(con, offset, start, stop)
    txt <- rawToChar(bytes[bytes != as.raw(0)])
    widths <- vapply(seq_len(n_par), function(i) text[[sprintf("p%ib", i)]], character(1))
    if (all(widths == "*")) {
      vals <- strsplit(trimws(txt), "[[:space:],]+")[[1L]]
      return(as.numeric(vals))
    }
    widths <- as.integer(widths)
    chars <- strsplit(txt, "")[[1L]]
    row_len <- sum(widths)
    n_events <- length(chars) %/% row_len
    ends <- cumsum(rep_len(widths, n_events*n_par))
    starts <- ends - rep_len(widths, n_events*n_par) + 1L
    return(as.numeric(substring(txt, starts, ends)))
  }
  Stop(sprintf("Unsupported FCS data type '%s'", data_type), class = "FCSParsingError")
}

# Create FCS ----------------------------------------------------------------

.build_fcs_text <- function(required, delim, metadata) {
  esc <- function(z) gsub(delim, paste0(delim, delim), z, fixed = TRUE)
  out <- delim
  for (k in names(required)) {
    out <- paste0(out, "$", k, delim, esc(required[[k]]), delim)
  }
  non_std <- list()
  for (k in names(metadata)) {
    v <- as.character(metadata[[k]])
    if (k %in% FCS_STANDARD_REQUIRED_KEYWORDS) next
    if (grepl("^p[0-9]+[begrns]$", k)) next
    if (!(k %in% FCS_STANDARD_OPTIONAL_KEYWORDS) && !grepl("^p[0-9]+([dfloptv]|calibration)$", k)) {
      non_std[[k]] <- v
      next
    }
    out <- paste0(out, "$", toupper(k), delim, esc(v), delim)
  }
  for (k in names(non_std)) {
    out <- paste0(out, toupper(k), delim, esc(non_std[[k]]), delim)
  }
  enc2utf8(out)
}

#' Create new FCS file from event data
#'
#' Writes FCS 3.1 file with 32-bit float (`$DATATYPE` "F") list mode data. R equivalent of FlowIO's `create_fcs`
#' @param filename Output file path
#' @param event_data Numeric matrix of events (rows are events, columns are channels), or a numeric vector of events flattened row by row
#' @param channel_names Character vector of PnN labels
#' @param opt_channel_names Optional character vector of PnS labels. Empty strings are omitted
#' @param metadata Optional named list or named character vector of extra keywords. Keyword names are case-insensitive and a leading `$` is optional. Keywords controlling the event layout (PnB, PnE, PnN, PnS) are set internally. PnG and PnR values are taken from `metadata` if present
#' @returns `filename`, invisibly
#' @export
create_fcs <- function(
    filename,
    event_data,
    channel_names,
    opt_channel_names = NULL,
    metadata = NULL) {
  text_start <- 256
  delim <- "/"
  n_chan <- length(channel_names)
  if (!is.null(opt_channel_names) && length(opt_channel_names) != n_chan) {
    Stop("Number of PnN labels does not match the number of PnS channels")
  }
  if (is.matrix(event_data) || is.data.frame(event_data)) {
    event_data <- as.matrix(event_data)
    if (ncol(event_data) != n_chan) Stop("Number of event data columns does not match the number of channels")
    flat <- as.vector(t(event_data))
  } else {
    flat <- as.numeric(event_data)
  }
  n_points <- length(flat)
  if (n_points %% n_chan != 0) Stop("Number of data points is not a multiple of the number of channels")
  data_size <- 4*n_points
  meta <- list()
  if (!is.null(metadata)) {
    for (k in names(metadata)) {
      meta[[tolower(sub("^\\$+", "", k))]] <- as.character(metadata[[k]])
    }
  }
  if (!is.null(meta$datatype) && meta$datatype != "F") {
    Stop(sprintf("Creating FCS files with data type %s is not supported.", meta$datatype))
  }
  txt <- list(
    BEGINANALYSIS = "0",
    BEGINDATA = "",
    BEGINSTEXT = "0",
    BYTEORD = "1,2,3,4",
    DATATYPE = "F",
    ENDANALYSIS = "0",
    ENDDATA = "",
    ENDSTEXT = "0",
    MODE = "L",
    NEXTDATA = "0",
    PAR = as.character(n_chan),
    TOT = sprintf("%.0f", n_points/n_chan)
  )
  for (i in seq_len(n_chan)) {
    pne <- meta[[sprintf("p%ie", i)]]
    if (!is.null(pne)) {
      z <- as.numeric(strsplit(pne, ",", fixed = TRUE)[[1L]])
      if (any(z != 0)) warning(sprintf("Invalid $P%iE (%s) specified for floating point data, setting to 0,0", i, pne), call. = FALSE)
    }
    txt[[sprintf("P%iB", i)]] <- "32"
    txt[[sprintf("P%iE", i)]] <- "0,0"
    txt[[sprintf("P%iG", i)]] <- meta[[sprintf("p%ig", i)]] %||% "1.0"
    txt[[sprintf("P%iR", i)]] <- meta[[sprintf("p%ir", i)]] %||% "262144"
    txt[[sprintf("P%iN", i)]] <- channel_names[i]
    if (!is.null(opt_channel_names) && !is.na(opt_channel_names[i]) && nzchar(opt_channel_names[i])) {
      txt[[sprintf("P%iS", i)]] <- opt_channel_names[i]
    }
  }
  text_len <- function(z) nchar(z, type = "bytes")
  text_string <- .build_fcs_text(txt, delim, meta)
  init_begin <- text_start + text_len(text_string)
  init_end <- init_begin + data_size - 1
  begin_len <- nchar(sprintf("%.0f", init_begin))
  end_len <- nchar(sprintf("%.0f", init_end))
  begin_diff <- 10^begin_len - init_begin
  end_diff <- 10^end_len - init_end
  total_len <- begin_len + end_len
  correction <- 0
  if (begin_diff <= total_len && begin_diff != 0) {
    correction <- correction + 1
  }
  if (end_diff <= total_len && end_diff != 0) {
    correction <- correction + 1
  }
  final_begin <- init_begin + begin_len + end_len + correction
  txt$BEGINDATA <- sprintf("%.0f", final_begin)
  txt$ENDDATA <- sprintf("%.0f", final_begin + data_size - 1)
  text_string <- .build_fcs_text(txt, delim, meta)
  if (text_start + text_len(text_string) != final_begin) Stop("REPORT BUG: error calculating text offset")
  pad8 <- function(z) formatC(z, width = 8L, flag = " ")
  hdr <- paste0("FCS3.1", strrep(" ", 4L), pad8("256"), pad8(sprintf("%.0f", final_begin - 1)))
  hdr <- if (as.numeric(txt$ENDDATA) <= 99999999) {
    paste0(hdr, pad8(txt$BEGINDATA), pad8(txt$ENDDATA))
  } else {
    paste0(hdr, pad8("0"), pad8("0"))
  }
  hdr <- paste0(hdr, pad8("0"), pad8("0"))
  hdr <- paste0(hdr, strrep(" ", text_start - nchar(hdr)))
  con <- file(filename, "wb")
  on.exit(close(con), add = TRUE)
  writeBin(charToRaw(hdr), con)
  writeBin(charToRaw(text_string), con)
  writeBin(as.numeric(flat), con, size = 4L, endian = "little")
  invisible(filename)
}

#' Read all data sets from FCS file with multiple data sets
#'
#' Equivalent to FlowIO's `read_multiple_data_sets`. Follows `$NEXTDATA` offsets until a value of 0 is found
#' @param fcs_file File path to an FCS file or raw vector of FCS bytes
#' @param ignore_offset_error,ignore_offset_discrepancy,use_header_offsets,only_text See [FlowData]
#' @returns List of `FlowData` objects
#' @export
read_multiple_data_sets <- function(
    fcs_file,
    ignore_offset_error = FALSE,
    ignore_offset_discrepancy = FALSE,
    use_header_offsets = FALSE,
    only_text = FALSE) {
  out <- list()
  offset <- 0
  seen <- numeric(0)
  repeat {
    fd <- FlowData$new(
      fcs_file,
      ignore_offset_error = ignore_offset_error,
      ignore_offset_discrepancy = ignore_offset_discrepancy,
      use_header_offsets = use_header_offsets,
      only_text = only_text,
      nextdata_offset = offset
    )
    out[[length(out) + 1L]] <- fd
    next_data <- as.numeric(fd$text[["nextdata"]] %||% "0")
    if (is.na(next_data) || next_data == 0) return(out)
    if (next_data < 0) Stop("Input file contains invalid negative byte offset to next data set", class = "MultipleDataSetsError")
    offset <- offset + next_data
    if (offset %in% seen) return(out)
    seen <- c(seen, offset)
  }
}
