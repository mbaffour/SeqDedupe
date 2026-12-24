# =============================================================================
# SeqDedupe v0.2.1
# Lightweight sequence deduplication & preprocessing for wet-lab biologists
#
# Supports: FASTA / FASTQ
# Pipeline: Filter (length, GC, ambiguous bases) → Deduplicate (hash-based)
# Outputs:  Clean sequences, audit trail, cluster report, run report
#
# No Bioconductor dependency. Pure base R + digest + ggplot2.
# =============================================================================

APP_VERSION <- "0.2.1"

# --- Dependencies ------------------------------------------------------------
# Check for required CRAN packages without mutating the user's library.
# Auto-installing at load time hangs or fails in non-interactive contexts
# (Shiny Server, Docker, CI) and changes the library without consent, so we
# only report what is missing and let the user install it themselves.
.required_pkgs <- c("shiny", "DT", "digest", "ggplot2")
.missing_pkgs <- .required_pkgs[
  !vapply(.required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(.missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ",
    paste(.missing_pkgs, collapse = ", "),
    ".\nInstall them with:\n  install.packages(c(",
    paste(sprintf('"%s"', .missing_pkgs), collapse = ", "),
    "))",
    call. = FALSE
  )
}

library(shiny)
library(DT)
library(digest)
library(ggplot2)

# =============================================================================
# CORE ENGINE
# =============================================================================

read_seq_lines <- function(filepath) {
  # readLines() splits on LF, CRLF and CR and gunzips transparently.
  lines <- readLines(filepath, warn = FALSE)
  if (length(lines) > 0) lines[1] <- sub("^\ufeff", "", lines[1])
  lines
}

is_blank <- function(x) !grepl("[^[:space:]]", x, useBytes = TRUE)

parse_fasta <- function(filepath, source_name = "file") {
  lines <- read_seq_lines(filepath)
  lines <- lines[!is_blank(lines)]

  # An indented ">" line is still a header; merging it into the previous
  # sequence produced records such as "ACGT>bGGGG".
  is_header <- grepl("^[[:space:]]*>", lines, useBytes = TRUE)
  header_idx <- which(is_header)
  if (length(header_idx) == 0) return(NULL)

  n_before <- header_idx[1] - 1L
  if (n_before > 0) {
    warning(sprintf("'%s': ignored %d line(s) before the first FASTA header.",
                    source_name, n_before), call. = FALSE)
  }
  is_comment <- !is_header & grepl("^[[:space:]]*[;#]", lines, useBytes = TRUE)
  is_comment[seq_len(n_before)] <- FALSE
  if (any(is_comment)) {
    warning(sprintf("'%s': ignored %d comment line(s) starting with ';' or '#'.",
                    source_name, sum(is_comment)), call. = FALSE)
  }

  n <- length(header_idx)
  headers <- sub("^[[:space:]]*>", "", lines[header_idx])
  record_of <- cumsum(is_header)
  keep <- !is_header & !is_comment & record_of > 0
  # SD-2: strip internal/trailing whitespace before concatenating, so stray
  # spaces cannot change seq_length, gc_content or the dedup key.
  chunks <- split(gsub("[[:space:]]", "", lines[keep]),
                  factor(record_of[keep], levels = seq_len(n)))
  sequences <- vapply(chunks, paste, character(1), collapse = "", USE.NAMES = FALSE)

  data.frame(header = headers, sequence = sequences,
             file_source = source_name, stringsAsFactors = FALSE)
}

# Line numbers of the record headers, reading one record at a time. This is the
# path that skips blank lines and names the line of a damaged record.
fastq_record_starts <- function(lines, source_name) {
  n_lines <- length(lines)
  blank <- is_blank(lines)
  starts <- integer(n_lines %/% 4L + 1L)
  k <- 0L
  i <- 1L
  last <- max(0L, which(!blank))   # last line that is not blank
  while (i <= n_lines) {
    if (blank[i]) { i <- i + 1L; next }
    # SD-5: warn and drop an incomplete final record, i.e. fewer than four lines
    # before the trailing blank lines. The exception is a zero-length read,
    # whose own sequence and quality lines are blank.
    empty_read <- i + 3L <= n_lines && blank[i + 1L] &&
      startsWith(lines[i + 2L], "+") && blank[i + 3L]
    if (i + 3L > n_lines || (i + 3L > last && !empty_read)) {
      warning(sprintf(
        "FASTQ file '%s': the last %d line(s) do not form a complete record (the file ends before its four lines are filled) and were dropped.",
        source_name, last - i + 1L), call. = FALSE)
      break
    }
    if (!startsWith(lines[i], "@")) {
      stop(sprintf(
        "'%s' line %d: expected a FASTQ header starting with '@' (record %d). Wrapped or damaged FASTQ is not read.",
        source_name, i, k + 1L), call. = FALSE)
    }
    if (!startsWith(lines[i + 2L], "+")) {
      stop(sprintf(
        "'%s' line %d: expected the '+' line of record %d ('%s'). Wrapped or damaged FASTQ is not read.",
        source_name, i + 2L, k + 1L, sub("^@", "", lines[i])), call. = FALSE)
    }
    k <- k + 1L
    starts[k] <- i
    i <- i + 4L
  }
  starts[seq_len(k)]
}

# gsub("[[:space:]]", "", x), run only on the lines that hold something other
# than printable ASCII: on every line it was most of the time taken to read reads.
strip_space <- function(x) {
  odd <- grepl("[^!-~]", x, perl = TRUE, useBytes = TRUE)
  x[odd] <- gsub("[[:space:]]", "", x[odd])
  x
}

parse_fastq <- function(filepath, source_name = "file") {
  # Records are four lines: @header / sequence / + / quality. Blank lines are
  # skipped only where a header is expected (a zero-length read has blank
  # sequence and quality lines). A record that fails any check stops the whole
  # file: guessing where the next record starts invents reads. SeqSieve's
  # fastqParser.js applies the same rules.
  lines <- read_seq_lines(filepath)
  n_lines <- length(lines)
  idx <- NULL
  # A file of complete four-line records with no stray lines needs no loop.
  if (n_lines >= 4L && n_lines %% 4L == 0L && !is_blank(lines[n_lines])) {
    first <- seq.int(1L, n_lines, by = 4L)
    if (isTRUE(all(startsWith(lines[first], "@"))) &&
        isTRUE(all(startsWith(lines[first + 2L], "+")))) idx <- first
  }
  if (is.null(idx)) idx <- fastq_record_starts(lines, source_name)
  if (length(idx) == 0L) return(NULL)

  sequence <- strip_space(lines[idx + 1L])
  quality <- strip_space(lines[idx + 3L])
  bad <- which(nchar(sequence, type = "bytes") != nchar(quality, type = "bytes"))
  if (length(bad) > 0) {
    b <- bad[1]
    stop(sprintf(
      "'%s' line %d: record %d ('%s') has %d bases but %d quality characters.",
      source_name, idx[b] + 3L, b, sub("^@", "", lines[idx[b]]),
      nchar(sequence[b]), nchar(quality[b])), call. = FALSE)
  }

  data.frame(
    header = sub("^@", "", lines[idx]),
    sequence = sequence,
    quality = quality,
    file_source = source_name,
    stringsAsFactors = FALSE
  )
}

# The first non-blank, non-comment line decides the format. When it is neither
# '>' nor '@' (text above the first record), the extension helps: a FASTA-named
# file is FASTA, and in a .txt the first '>' or '@' line decides.
detect_format <- function(filepath, filename = filepath) {
  con <- file(filepath, "r")
  on.exit(close(con))
  first <- ""
  repeat {
    chunk <- readLines(con, n = 1000, warn = FALSE)
    if (length(chunk) == 0) break
    chunk <- sub("^\ufeff", "", chunk, useBytes = TRUE)
    hit <- chunk[!is_blank(chunk) & !grepl("^[[:space:]]*[;#]", chunk, useBytes = TRUE)]
    if (length(hit) > 0) { first <- sub("^[[:space:]]+", "", hit[1], useBytes = TRUE); break }
  }
  if (startsWith(first, ">")) return("fasta")
  if (startsWith(first, "@")) return("fastq")
  ext <- tolower(tools::file_ext(sub("\\.gz$", "", filename, ignore.case = TRUE)))
  if (ext %in% c("fasta", "fa", "fna", "faa", "fas", "ffn") &&
      any(grepl("^[[:space:]]*>", read_seq_lines(filepath), useBytes = TRUE))) {
    return("fasta")
  }
  if (ext %in% c("txt", "")) {
    lines <- read_seq_lines(filepath)
    lines <- lines[!is_blank(lines) & !grepl("^[[:space:]]*[;#]", lines, useBytes = TRUE)]
    mark <- grep("^[[:space:]]*[>@]", lines, useBytes = TRUE)
    if (length(mark) > 0) {
      # A FASTQ goes to parse_fastq, which refuses the preamble with its line.
      if (grepl("^[[:space:]]*@", lines[mark[1]], useBytes = TRUE)) return("fastq")
      # Require a sequence line, so prose that happens to hold ">" is refused.
      after <- lines[-seq_len(mark[1])]
      if (any(!grepl("^[[:space:]]*>", after, useBytes = TRUE))) return("fasta")
    }
  }
  stop(sprintf("'%s' is neither FASTA (first line starts with '>') nor FASTQ (starts with '@').",
               filename), call. = FALSE)
}

# Make repeated file names distinct: "contigs.fasta", "contigs.fasta (2)".
unique_names <- function(x) {
  out <- character(length(x))
  for (i in seq_along(x)) {
    name <- x[i]
    n <- 1L
    # count up past any name already taken, a file really called "a (2)" included
    while (name %in% out) {
      n <- n + 1L
      name <- sprintf("%s (%d)", x[i], n)
    }
    out[i] <- name
  }
  out
}

# Read every uploaded file. Returns the combined records (NULL if nothing
# loaded), the names that actually loaded, and messages for the rest.
load_sequence_files <- function(paths, names) {
  shown <- unique_names(names)
  dfs <- list()
  formats <- character()
  loaded <- character()
  errors <- character()
  warns <- character()
  # R's own messages (e.g. for text that is not UTF-8) do not say which file.
  named <- function(msg) {
    said <- vapply(sprintf("'%s'", c(names[i], shown[i])), grepl, logical(1),
                   x = msg, fixed = TRUE, useBytes = TRUE)
    if (any(said)) return(msg)
    utf8 <- tryCatch(all(validUTF8(readLines(paths[i], warn = FALSE))),
                     error = function(e) TRUE)
    sprintf("Error reading '%s': %s%s", shown[i], msg,
            if (utf8) "" else " (the file is not UTF-8 text)")
  }
  for (i in seq_along(paths)) {
    tryCatch(
      withCallingHandlers({
        fmt <- detect_format(paths[i], names[i])
        df <- if (fmt == "fastq") parse_fastq(paths[i], shown[i])
              else parse_fasta(paths[i], shown[i])
        if (is.null(df) || nrow(df) == 0) {
          errors <- c(errors, sprintf("No sequences in '%s'.", shown[i]))
        } else {
          if (!"quality" %in% colnames(df)) df$quality <- NA_character_
          dfs[[length(dfs) + 1L]] <- df[, c("header", "sequence", "quality", "file_source")]
          formats <- c(formats, fmt)
          loaded <- c(loaded, shown[i])
        }
      }, warning = function(w) {
        warns <<- c(warns, named(conditionMessage(w)))
        invokeRestart("muffleWarning")
      }),
      error = function(e) errors <<- c(errors, named(conditionMessage(e)))
    )
  }
  data <- NULL
  format <- "fasta"
  if (length(dfs) > 0) {
    data <- do.call(rbind, dfs)
    rownames(data) <- NULL
    data$original_index <- seq_len(nrow(data))
    format <- if (all(formats == "fastq")) "fastq" else "fasta"
    n_empty <- sum(!nzchar(data$sequence))
    if (n_empty > 0) {
      warns <- c(warns, sprintf(
        "%d record(s) have no sequence. Deduplication by sequence treats them as duplicates of each other.",
        n_empty))
    }
  }
  list(data = data, format = format, files = loaded, errors = errors,
       warnings = warns, mixed = length(unique(formats)) > 1)
}

#' Auto-detect whether sequences are nucleotide or protein
#' Samples up to 100 sequences; if >5% of non-gap characters are
#' amino-acid-only (not ATCGU or an IUPAC nucleotide ambiguity code),
#' classify as protein.
detect_seq_type <- function(sequences, n_sample = 100) {
  sample_seqs <- toupper(utils::head(sequences, n_sample))
  combined <- paste(sample_seqs, collapse = "")
  # SD-1: in R's default (TRE) regex a backslash inside a bracket expression
  # is not an escape, so the previous class "[\\-\\.\\*NnXx]" did NOT strip
  # "-": gsub("[\\-\\.\\*NnXx]", "", "ACGTNX-.*Z") returned "ACGT-Z", leaving
  # the hyphen to count as a non-nucleotide character below and misclassify
  # ordinary gapped/aligned nucleotide FASTA as protein. Putting "-" first in
  # the class (where it is always literal) fixes this without needing an
  # escape at all.
  clean <- gsub("[-.*NnXx]", "", combined)
  total <- nchar(clean)
  if (total == 0) return("nucleotide")
  # SD-8: IUPAC nucleotide ambiguity codes (R Y S W K M B D H V) are ordinary
  # nucleotide sequence (consensus / primer-degenerate positions), not
  # evidence of protein. Counting only ATCGU as "nucleotide-like" tripped the
  # 5% protein threshold on sequences with, e.g., 10% IUPAC ambiguity.
  protein_only <- nchar(gsub("[ATCGURYSWKMBDHV]", "", clean))
  if (protein_only / total > 0.05) return("protein")
  return("nucleotide")
}

compute_metrics <- function(df, seq_type = "nucleotide") {
  df$seq_length <- nchar(df$sequence)
  
  if (seq_type == "nucleotide") {
    gc_count <- nchar(gsub("[^GCgc]", "", df$sequence))
    # SD-4: GC% denominator is now the count of unambiguous bases (A/C/G/T/U),
    # not the raw sequence length. seq_length includes gaps and Ns (and, before
    # SD-2, whitespace), so a 50%-GC contig that is 20% N used to report 40%
    # GC. This matches genomics-kitchen's convention (strip non-ACGTU before
    # dividing) rather than counting gaps/Ns in the denominator. The GC filter
    # runs pre-deduplication, so a wrong denominator silently removed records.
    unambiguous_count <- nchar(gsub("[^ACGTUacgtu]", "", df$sequence))
    df$gc_content <- ifelse(unambiguous_count > 0,
                            round(gc_count / unambiguous_count * 100, 2), NA_real_)
    # N = unknown nucleotide
    df$n_count <- nchar(gsub("[^Nn]", "", df$sequence))
    # Ambiguous = anything not standard ATCGU
    ambig_count <- nchar(gsub("[ATCGUatcgu]", "", df$sequence))
  } else {
    # Protein: GC content not applicable
    df$gc_content <- NA_real_
    # X = unknown amino acid residue
    df$n_count <- nchar(gsub("[^Xx]", "", df$sequence))
    # Ambiguous = anything not one of the 20 standard amino acids
    ambig_count <- nchar(gsub("[ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy]", "", df$sequence))
  }
  
  df$n_ambiguous <- ambig_count
  df$pct_ambiguous <- ifelse(df$seq_length > 0,
                             round(ambig_count / df$seq_length * 100, 2), 0)
  df$seq_hash <- vapply(df$sequence, function(s) digest(s, algo = "md5"),
                        character(1), USE.NAMES = FALSE)
  df
}

# An emptied numeric box arrives as NA (or NULL); it means "no filter".
num_or <- function(x, default) {
  if (is.null(x) || length(x) != 1 || is.na(x)) default else x
}

# The filter and output settings actually used, from the raw input values.
effective_settings <- function(min_len = NULL, max_len = NULL, min_gc = NULL,
                               max_gc = NULL, max_n = NULL, max_ambig = NULL,
                               line_width = NULL) {
  width <- num_or(line_width, 80)
  list(min_len = num_or(min_len, 0), max_len = num_or(max_len, Inf),
       min_gc = num_or(min_gc, 0), max_gc = num_or(max_gc, 100),
       max_n = num_or(max_n, Inf), max_ambig = num_or(max_ambig, 100),
       line_width = if (width >= 1) floor(width) else 80)
}

settings_error <- function(s) {
  if (s$min_len > s$max_len) return("Min length is larger than Max length.")
  if (s$min_gc > s$max_gc) return("Min GC% is larger than Max GC%.")
  NULL
}

apply_filters <- function(df, min_len = 0, max_len = Inf,
                          min_gc = 0, max_gc = 100,
                          max_n_count = Inf, max_ambig_pct = 100,
                          seq_type = "nucleotide") {
  s <- effective_settings(min_len, max_len, min_gc, max_gc, max_n_count, max_ambig_pct)
  min_len <- s$min_len; max_len <- s$max_len; min_gc <- s$min_gc
  max_gc <- s$max_gc; max_n_count <- s$max_n; max_ambig_pct <- s$max_ambig
  keep_len <- df$seq_length >= min_len & df$seq_length <= max_len
  # GC filter only applies to nucleotide sequences
  if (seq_type == "nucleotide") {
    # A record with no A/C/G/T/U has no GC%. It passes while the GC filter is
    # off (0-100) and is removed as soon as either bound is set.
    keep_gc <- ifelse(is.na(df$gc_content), min_gc <= 0 & max_gc >= 100,
                      df$gc_content >= min_gc & df$gc_content <= max_gc)
  } else {
    keep_gc <- rep(TRUE, nrow(df))
  }
  keep_n   <- df$n_count <= max_n_count
  keep_amb <- df$pct_ambiguous <= max_ambig_pct
  
  # Tag filter reason (sequential logic: first failing filter wins)
  unknown_label <- if (seq_type == "nucleotide") "N count" else "X count"
  df$filter_reason <- ""
  df$filter_reason[!keep_len] <- "length"
  df$filter_reason[df$filter_reason == "" & !keep_gc] <- "GC content"
  df$filter_reason[df$filter_reason == "GC content" & is.na(df$gc_content)] <- "GC content undefined"
  df$filter_reason[df$filter_reason == "" & !keep_n] <- unknown_label
  df$filter_reason[df$filter_reason == "" & !keep_amb] <- "ambiguous residues"
  
  keep <- keep_len & keep_gc & keep_n & keep_amb
  
  list(
    passed = df[keep, ],
    filtered_out = df[!keep, ],
    n_removed_length = sum(!keep_len),
    n_removed_gc = sum(keep_len & !keep_gc),
    n_removed_n = sum(keep_len & keep_gc & !keep_n),
    n_removed_ambig = sum(keep_len & keep_gc & keep_n & !keep_amb),
    n_total_removed = sum(!keep)
  )
}

deduplicate_seqs <- function(df, method = "sequence", keep = "first",
                             case_insensitive = TRUE) {
  n <- nrow(df)

  # NOTE: for exact-match dedup the MD5 hashing below is not strictly needed --
  # duplicated()/match() on the (upper-cased) sequence strings directly would
  # give identical groupings without the per-row digest() cost. Hashing is
  # kept here so keys stay short/uniform (headers can be long) and to mirror
  # the seq_hash column produced upstream; a future perf pass could drop it.
  if (case_insensitive) {
    seq_for_key <- toupper(df$sequence)
    hash_key <- vapply(seq_for_key, function(s) digest(s, algo = "md5"),
                       character(1), USE.NAMES = FALSE)
  } else {
    hash_key <- df$seq_hash
  }
  
  dedup_key <- switch(method,
    "sequence" = hash_key,
    "header"   = df$header,
    "both"     = paste(df$header, hash_key, sep = "|||")
  )
  
  key_to_cluster <- match(dedup_key, unique(dedup_key))
  df$cluster_id <- key_to_cluster
  cluster_sizes <- table(key_to_cluster)
  df$cluster_size <- as.integer(cluster_sizes[as.character(key_to_cluster)])
  
  if (keep == "first") {
    is_dup <- duplicated(dedup_key)
  } else {
    is_dup <- duplicated(dedup_key, fromLast = TRUE)
  }
  
  df$status <- ifelse(is_dup, "removed_duplicate", "retained")
  
  deduped <- df[!is_dup, ]
  removed <- df[is_dup, ]
  
  dup_cluster_ids <- unique(df$cluster_id[df$cluster_size > 1])
  compared <- if (case_insensitive) toupper(df$sequence) else df$sequence
  divergent_ids <- integer(0)
  n_removed_different <- 0L
  cluster_summary <- if (length(dup_cluster_ids) > 0) {
    # One pass over the table: looking each cluster up by scanning every row
    # made this quadratic (minutes at 100,000 reads). Cluster ids are numbered
    # by first appearance, so split() keeps the previous row order.
    in_dup <- df$cluster_size > 1
    kept <- which(in_dup & !is_dup)
    kept <- kept[match(dup_cluster_ids, df$cluster_id[kept])]
    gone <- which(in_dup & is_dup)
    differs <- compared[gone] != compared[kept[match(df$cluster_id[gone], dup_cluster_ids)]]
    divergent_ids <- unique(df$cluster_id[gone][differs])
    n_removed_different <- sum(differs)
    removed_headers <- vapply(
      split(df$header[gone], factor(df$cluster_id[gone], levels = dup_cluster_ids)),
      paste, character(1), collapse = "; ", USE.NAMES = FALSE)
    data.frame(
      cluster_id = dup_cluster_ids,
      cluster_size = df$cluster_size[kept],
      retained_header = df$header[kept],
      retained_length = df$seq_length[kept],
      removed_headers = removed_headers,
      members_share_sequence = ifelse(dup_cluster_ids %in% divergent_ids, "no", "yes"),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(cluster_id = integer(0), cluster_size = integer(0),
               retained_header = character(0), retained_length = integer(0),
               removed_headers = character(0), members_share_sequence = character(0),
               stringsAsFactors = FALSE)
  }
  
  list(
    all_annotated   = df,
    deduped         = deduped,
    removed         = removed,
    cluster_summary = cluster_summary,
    n_original      = n,
    n_kept          = nrow(deduped),
    n_removed       = nrow(removed),
    n_dup_clusters  = length(dup_cluster_ids),
    n_divergent_groups = length(divergent_ids),
    n_removed_different = n_removed_different
  )
}

write_fasta_out <- function(df, filepath, line_width = 80) {
  line_width <- effective_settings(line_width = line_width)$line_width
  con <- file(filepath, "w")
  on.exit(close(con))
  for (i in seq_len(nrow(df))) {
    writeLines(paste0(">", df$header[i]), con)
    s <- df$sequence[i]
    if (!nzchar(s)) {        # a record with no sequence: header + empty line
      writeLines("", con)
      next
    }
    starts <- seq(1, nchar(s), by = line_width)
    for (st in starts) {
      writeLines(substr(s, st, min(st + line_width - 1, nchar(s))), con)
    }
  }
}

# Which format the sequences are written in. FASTQ is only possible when every
# retained record carries its own quality string; none is ever made up.
resolve_output <- function(requested, retained, input_had_quality) {
  n <- nrow(retained)
  missing_q <- if ("quality" %in% names(retained)) sum(is.na(retained$quality)) else n
  if (requested == "fastq" && missing_q > 0) {
    return(list(format = NULL, note = "", error = sprintf(
      "FASTQ output is not available: %s of %s retained records have no quality scores (FASTA input). Choose FASTA or Auto.",
      format(missing_q, big.mark = ","), format(n, big.mark = ","))))
  }
  fmt <- if (requested == "auto") (if (missing_q == 0 && n > 0) "fastq" else "fasta") else requested
  note <- ""
  if (fmt == "fasta" && input_had_quality) {
    note <- if (requested == "auto") {
      sprintf("Output is FASTA and quality scores are dropped: %s retained record(s) have none.",
              format(missing_q, big.mark = ","))
    } else "Output is FASTA: quality scores are not written."
  }
  list(format = fmt, note = note, error = NULL)
}

write_fastq_out <- function(df, filepath) {
  if (!"quality" %in% names(df) || anyNA(df$quality)) {
    stop("FASTQ output needs a quality string for every record.", call. = FALSE)
  }
  con <- file(filepath, "w")
  on.exit(close(con))
  for (i in seq_len(nrow(df))) {
    writeLines(paste0("@", df$header[i]), con)
    writeLines(df$sequence[i], con)
    writeLines("+", con)
    writeLines(df$quality[i], con)
  }
}

# One row per input record, in input order, with why it went and what was kept.
build_audit <- function(annotated, filtered_out) {
  cols <- c("original_index", "header", "file_source", "seq_length", "gc_content",
            "n_count", "pct_ambiguous", "status", "cluster_id", "cluster_size",
            "filter_reason", "retained_header")
  kept <- annotated$status == "retained"
  annotated$filter_reason <- rep("", nrow(annotated))
  annotated$retained_header <-
    annotated$header[kept][match(annotated$cluster_id, annotated$cluster_id[kept])]
  audit <- annotated[, cols, drop = FALSE]
  if (nrow(filtered_out) > 0) {
    filtered_out$status <- "filtered"
    filtered_out$cluster_id <- NA_integer_
    filtered_out$cluster_size <- NA_integer_
    filtered_out$retained_header <- NA_character_
    audit <- rbind(audit, filtered_out[, cols, drop = FALSE])
  }
  audit <- audit[order(audit$original_index), ]
  rownames(audit) <- NULL
  audit
}

generate_run_report <- function(params, results, output = NULL) {
  divider <- "==========================================================="
  is_nuc <- (params$seq_type == "nucleotide")
  unknown_label <- if (is_nuc) "Max N count" else "Max X count"
  unit <- if (is_nuc) "bp" else "aa"
  
  lines <- c(
    divider,
    sprintf("  SeqDedupe v%s  -  Run Report", APP_VERSION),
    divider,
    sprintf("  Date:       %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("  R version:  %s", R.version.string),
    sprintf("  Platform:   %s", R.version$platform),
    "-----------------------------------------------------------",
    "  INPUT",
    sprintf("    Files:          %s", params$files),
    sprintf("    Format:         %s", toupper(params$format)),
    sprintf("    Sequence type:  %s", if (is_nuc) "Nucleotide" else "Protein"),
    sprintf("    Sequences:      %s", format(results$n_input, big.mark = ",")),
    if (length(params$load_notes) > 0) paste0("    Load warning:   ", params$load_notes),
    "-----------------------------------------------------------",
    "  FILTER PARAMETERS",
    sprintf("    Min length:     %s %s", params$min_len, unit),
    sprintf("    Max length:     %s", if (is.na(params$max_len)) "none"
            else paste(format(params$max_len, big.mark = ","), unit))
  )
  
  if (is_nuc) {
    lines <- c(lines,
      sprintf("    GC range:       %s - %s%%", params$min_gc, params$max_gc),
      # SD-4: record the GC% convention in the reproducibility report itself,
      # since it is a filter that silently determines which records pass.
      "    GC% convention: (G+C) / unambiguous bases (A/C/G/T/U); gaps/Ns excluded",
      "                    no unambiguous base: GC% undefined; removed if a GC bound is set")
  }
  
  lines <- c(lines,
    sprintf("    %-16s%s", paste0(unknown_label, ":"),
            if (is.na(params$max_n)) "none" else params$max_n),
    sprintf("    Max ambig %%:    %s%%", params$max_ambig),
    "-----------------------------------------------------------",
    "  DEDUPLICATION PARAMETERS",
    sprintf("    Method:         by %s", params$dedup_method),
    sprintf("    Keep:           %s occurrence", params$keep_which),
    sprintf("    Case-insensitive: %s", params$case_insensitive),
    "-----------------------------------------------------------",
    "  PIPELINE RESULTS",
    ""
  )
  
  st <- results$step_table
  for (i in seq_len(nrow(st))) {
    removed_str <- if (is.na(st$Removed[i]) || st$Removed[i] == 0) ""
                   else sprintf("  (-%s)", format(st$Removed[i], big.mark = ","))
    lines <- c(lines, sprintf("    %-28s %8s%s",
                               st$Step[i],
                               format(st$Sequences[i], big.mark = ","),
                               removed_str))
  }
  
  lines <- c(lines,
    "",
    "-----------------------------------------------------------",
    sprintf("  FINAL OUTPUT:     %s sequences", format(results$dedup$n_kept, big.mark = ",")),
    sprintf("  DUPLICATE GROUPS: %s", results$dedup$n_dup_clusters),
    if (isTRUE(results$dedup$n_divergent_groups > 0)) sprintf(
      "  NOTE: %s group(s) hold different sequences; %s removed record(s) differ from the one kept.",
      results$dedup$n_divergent_groups, results$dedup$n_removed_different),
    if (!is.null(output$format)) sprintf("  OUTPUT FORMAT:    %s", toupper(output$format)),
    if (!is.null(output$note) && nzchar(output$note)) paste0("  ", output$note),
    divider,
    "",
    "Citation:",
    sprintf("  SeqDedupe v%s", APP_VERSION),
    "  https://github.com/mbaffour/seqdedupe",
    ""
  )
  
  paste(lines, collapse = "\n")
}

# =============================================================================
# LENGTH HISTOGRAM AND ITS LEGEND KEY
# =============================================================================

# One colour map for the figure, the key and the legend text.
# Opaque on purpose: a translucent bar takes its colour from what lies under it,
# so the green bars over the grey ones no longer matched the key.
HIST_COLOURS <- c(input = "#7bbce8", before = "#d4d8db", after = "#64bd8b")
HIST_COLOUR_WORDS <- setNames(c("blue", "light grey", "green"), HIST_COLOURS)
# SVG needs svglite or a working cairo. capabilities("cairo") can be TRUE while
# the library fails to load (macOS without XQuartz), so the device is tried.
svg_device <- local({
  if (requireNamespace("svglite", quietly = TRUE)) {
    function(file, width, height) svglite::svglite(file, width = width, height = height)
  } else {
    works <- tryCatch({
      probe <- tempfile(fileext = ".svg")
      before <- grDevices::dev.cur()
      suppressWarnings(grDevices::svg(probe))
      opened <- grDevices::dev.cur() != before
      if (opened) grDevices::dev.off()
      unlink(probe)
      opened
    }, error = function(e) FALSE)
    if (works) function(file, width, height) grDevices::svg(file, width = width, height = height)
  }
})
FIGURE_FORMATS <- c("PNG" = "png", "PDF" = "pdf",
                    if (!is.null(svg_device)) c("SVG" = "svg"))

# `after` = NULL before a run: only the input is drawn.
histogram_spec <- function(before, after = NULL, unit = "bp") {
  series <- if (is.null(after)) {
    data.frame(label = "Input, before deduplication",
               colour = HIST_COLOURS[["input"]], stringsAsFactors = FALSE)
  } else {
    data.frame(label = c("Before deduplication, all input",
                         "After filtering and deduplication"),
               colour = HIST_COLOURS[c("before", "after")], stringsAsFactors = FALSE,
               row.names = NULL)
  }
  values <- c(list(before), if (!is.null(after)) list(after))
  data <- data.frame(length = unlist(values),
                     stage = factor(rep(series$label, lengths(values)), levels = series$label))
  list(series = series, data = data,
       x_label = sprintf("Sequence Length (%s)", unit),
       # whole-number bins starting at 0, so no bin covers a negative length
       binwidth = max(1, ceiling(max(c(data$length, 1)) / 30)))
}

build_histogram <- function(spec) {
  ggplot(spec$data, aes(x = length, fill = stage)) +
    geom_histogram(binwidth = spec$binwidth, boundary = 0,
                   position = "identity", color = "white", linewidth = 0.3,
                   show.legend = FALSE) +
    scale_fill_manual(values = setNames(spec$series$colour, spec$series$label)) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.03))) +
    theme_minimal(base_size = 13) +
    labs(x = spec$x_label, y = "Count") +
    theme(plot.background = element_rect(fill = "white", color = NA),
          panel.grid.minor = element_blank())
}

# The key is one grid object: the standalone download and the key placed on the
# figure are the same drawing.
KEY_ROW_IN <- 0.26
legend_key_size <- function(spec) {
  list(width = 0.55 + max(nchar(spec$series$label)) * 0.1,
       height = 0.12 + KEY_ROW_IN * nrow(spec$series))
}

legend_key_grob <- function(spec) {
  rows <- lapply(seq_len(nrow(spec$series)), function(i) {
    y <- grid::unit(1, "npc") - grid::unit(0.06 + (i - 0.5) * KEY_ROW_IN, "in")
    grid::gList(
      grid::rectGrob(x = grid::unit(0.12, "in"), y = y, just = c("left", "centre"),
                     width = grid::unit(0.24, "in"), height = grid::unit(0.15, "in"),
                     gp = grid::gpar(fill = spec$series$colour[i], col = NA)),
      grid::textGrob(spec$series$label[i], x = grid::unit(0.44, "in"), y = y,
                     just = c("left", "centre"),
                     gp = grid::gpar(fontsize = 11, col = "grey20")))
  })
  grid::gTree(children = do.call(grid::gList, unlist(rows, recursive = FALSE)),
              name = "legend_key")
}

draw_figure <- function(spec, place_key = TRUE) {
  plot <- build_histogram(spec)
  grid::grid.newpage()
  if (!place_key) return(print(plot, newpage = FALSE))
  # The key sits in its own strip under the plot, so it never covers a bar.
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    2, 1, heights = grid::unit.c(grid::unit(1, "null"),
                                 grid::unit(legend_key_size(spec)$height, "in")))))
  print(plot, vp = grid::viewport(layout.pos.row = 1), newpage = FALSE)
  grid::pushViewport(grid::viewport(layout.pos.row = 2))
  grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))
  grid::grid.draw(legend_key_grob(spec))
  grid::popViewport(2)
  invisible()
}

open_figure_device <- function(file, format, width, height) {
  switch(format,
         png = grDevices::png(file, width = width, height = height, units = "in", res = 300),
         pdf = grDevices::pdf(file, width = width, height = height),
         svg = svg_device(file, width, height),
         stop("Unknown figure format: ", format))
}

save_figure <- function(spec, file, format, place_key = TRUE) {
  open_figure_device(file, format, 7, 4.5)
  on.exit(grDevices::dev.off())
  draw_figure(spec, place_key)
}

save_legend_key <- function(spec, file, format) {
  size <- legend_key_size(spec)
  open_figure_device(file, format, size$width, size$height)
  on.exit(grDevices::dev.off())
  grid::grid.draw(legend_key_grob(spec))
}

legend_text <- function(spec) {
  parts <- sprintf("%s (%s bars)", spec$series$label, HIST_COLOUR_WORDS[spec$series$colour])
  parts[-1] <- paste0(tolower(substr(parts[-1], 1, 1)), substring(parts[-1], 2))
  paste0(paste(parts, collapse = "; "), ".")
}

# =============================================================================
# UI
# =============================================================================

# Shiny refuses uploads over 5 MB unless told otherwise.
max_upload_mb <- suppressWarnings(as.numeric(Sys.getenv("SEQDEDUPE_MAX_UPLOAD_MB", "500")))
if (is.na(max_upload_mb) || max_upload_mb <= 0) max_upload_mb <- 500
options(shiny.maxRequestSize = max_upload_mb * 1024^2)

ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { font-family: 'Segoe UI', system-ui, -apple-system, sans-serif; background: #f5f6fa; }
    
    .app-header {
      background: linear-gradient(135deg, #1a1a2e 0%, #16213e 50%, #0f3460 100%);
      color: white; padding: 22px 30px; margin: -15px -15px 20px;
      border-bottom: 3px solid #e94560;
    }
    .app-header h2 { margin: 0 0 4px; font-weight: 700; letter-spacing: -0.5px; }
    .app-header .subtitle { opacity: 0.75; font-size: 13px; }
    .app-header .version-badge { 
      float: right; background: rgba(233,69,96,0.85); 
      padding: 4px 14px; border-radius: 12px; font-size: 12px; 
      font-weight: 600; margin-top: 4px;
    }
    
    .stat-card {
      background: white; border-radius: 10px; padding: 14px 16px;
      text-align: center; box-shadow: 0 2px 8px rgba(0,0,0,0.06);
      border-left: 4px solid #ccc; margin-bottom: 12px;
    }
    .stat-card .val { font-size: 24px; font-weight: 700; }
    .stat-card .lab { 
      font-size: 10px; color: #7f8c8d; text-transform: uppercase; 
      letter-spacing: 0.5px; margin-top: 2px;
    }
    .s-input  { border-left-color: #3498db; } .s-input .val  { color: #2c3e50; }
    .s-filt   { border-left-color: #f39c12; } .s-filt .val   { color: #f39c12; }
    .s-dup    { border-left-color: #e74c3c; } .s-dup .val    { color: #e74c3c; }
    .s-kept   { border-left-color: #27ae60; } .s-kept .val   { color: #27ae60; }
    .s-clust  { border-left-color: #9b59b6; } .s-clust .val  { color: #9b59b6; }
    .s-pct    { border-left-color: #e74c3c; } .s-pct .val    { color: #e74c3c; }
    
    .card { 
      background: white; border-radius: 10px; padding: 20px;
      box-shadow: 0 2px 8px rgba(0,0,0,0.06); margin-bottom: 15px;
    }
    .card h4 { 
      margin-top: 0; color: #1a1a2e; 
      border-bottom: 2px solid #ecf0f1; padding-bottom: 10px; 
    }
    
    .step-table { width: 100%; border-collapse: collapse; font-size: 14px; }
    .step-table th { 
      text-align: left; padding: 10px 14px; background: #f8f9fa; 
      border-bottom: 2px solid #dee2e6; color: #495057; font-weight: 600;
    }
    .step-table td { padding: 10px 14px; border-bottom: 1px solid #eee; }
    .step-table tr:last-child td { 
      font-weight: 700; background: #eafaf1; border-bottom: 2px solid #27ae60; 
    }
    .step-delta { color: #e74c3c; font-size: 12px; }
    
    .section-label { 
      font-weight: 600; color: #1a1a2e; font-size: 12px; 
      text-transform: uppercase; letter-spacing: 0.5px;
      margin: 14px 0 6px; border-bottom: 1px solid #eee; padding-bottom: 5px;
    }
    
    #legend_text { white-space: pre-wrap; word-break: normal; }
    .btn-run {
      background: linear-gradient(135deg, #e94560, #c0392b); color: white;
      border: none; font-weight: 700; font-size: 15px; padding: 10px;
      width: 100%; border-radius: 6px; margin-top: 5px; cursor: pointer;
    }
    .btn-run:hover { background: linear-gradient(135deg, #c0392b, #e94560); color: white; }
    
    .btn-dl {
      background: #27ae60; color: white; border: none; font-weight: 600;
      width: 100%; border-radius: 6px; padding: 8px; margin-top: 4px;
      font-size: 12px;
    }
    .btn-dl:hover { background: #219a52; color: white; }
    
    .file-warning { 
      background: #fef9e7; border-left: 4px solid #f39c12; 
      padding: 10px 14px; border-radius: 4px; margin: 8px 0; font-size: 12px;
    }
    
    .repro-stamp {
      background: #f8f9fa; border: 1px solid #dee2e6; border-radius: 6px;
      padding: 14px 18px; font-family: 'Consolas', 'Fira Code', monospace;
      font-size: 12px; color: #495057; white-space: pre-wrap;
      max-height: 500px; overflow-y: auto; line-height: 1.5;
    }
    
    .nav-tabs > li > a { color: #1a1a2e; font-weight: 500; }
    hr { border-color: #ecf0f1; margin: 10px 0; }
  ")),
    tags$script(HTML("
      // bring the result cards into view when a run ends
      $(document).on('shiny:connected', function() {
        Shiny.addCustomMessageHandler('show-results', function(id) {
          setTimeout(function() {
            document.getElementById(id).scrollIntoView({behavior: 'smooth', block: 'start'});
          }, 250);
        });
      });
    "))),
  
  div(class = "app-header",
    span(class = "version-badge", paste0("v", APP_VERSION)),
    h2("SeqDedupe"),
    div(class = "subtitle",
        "Deduplicate, filter & QC your FASTA/FASTQ sequences before downstream analysis")
  ),
  
  sidebarLayout(
    sidebarPanel(width = 3,
      div(class = "card",
        h4("Upload"),
        fileInput("seq_files", "FASTA / FASTQ files",
                  multiple = TRUE,
                  accept = c(".fasta", ".fa", ".fna", ".faa", ".fas",
                             ".fastq", ".fq", ".txt", ".gz")),
        helpText(sprintf("Up to %s MB per upload.", format(max_upload_mb))),
        uiOutput("file_warning_ui"),
        actionButton("run_btn", "Run Pipeline", class = "btn-run",
                     icon = icon("play")),
        uiOutput("download_buttons_ui"),
        
        div(class = "section-label", "Sequence Type"),
        selectInput("seq_type", NULL,
          c("Auto-detect" = "auto", "Nucleotide (DNA/RNA)" = "nucleotide",
            "Protein" = "protein")),
        
        div(class = "section-label", "Length Filter"),
        fluidRow(
          column(6, numericInput("min_len", "Min", value = 0, min = 0)),
          column(6, numericInput("max_len", "Max", value = NA, min = 1))
        ),
        
        div(class = "section-label", "Composition Filter"),
        uiOutput("composition_filter_ui"),
        
        div(class = "section-label", "Deduplication"),
        selectInput("dedup_method", NULL,
          # SD-6: labeled "By full header" (not just "By header") because this
          # keys on the ENTIRE header line including the description, unlike
          # SeqSieve's "id" mode, which keys on only the first
          # whitespace-delimited token. Same underlying "header" value; label
          # only, so nothing downstream needs to change.
          c("By sequence" = "sequence",
            "By full header" = "header",
            "By both" = "both")
        ),
        fluidRow(
          column(6, radioButtons("keep_which", NULL,
            c("Keep first" = "first", "Keep last" = "last"), inline = FALSE)),
          column(6, checkboxInput("case_insensitive", "Case-insensitive", TRUE))
        ),
        
        div(class = "section-label", "Output"),
        fluidRow(
          column(6, selectInput("output_format", NULL,
            c("Auto" = "auto", "FASTA" = "fasta", "FASTQ" = "fastq"))),
          column(6, numericInput("line_width", "Width", 80, min = 10, max = 200))
        ),
      )
    ),
    
    mainPanel(width = 9,
      uiOutput("stats_ui"),
      
      tabsetPanel(id = "tabs", type = "tabs",
        tabPanel("Pipeline Summary",
          div(class = "card", style = "margin-top: 15px;",
            h4("Stepwise Processing Summary"),
            uiOutput("step_table_ui")
          ),
          fluidRow(
            column(6,
              div(class = "card",
                h4("Input Summary"),
                verbatimTextOutput("input_summary")
              )
            ),
            column(6,
              div(class = "card",
                h4("Length Distribution"),
                plotOutput("length_hist", height = "300px"),
                # nothing to download before a file is loaded
                conditionalPanel("output.has_data == 'yes'",
                  checkboxInput("place_key", "Place key on figure", TRUE),
                  fluidRow(
                    column(4, selectInput("fig_format", NULL, FIGURE_FORMATS)),
                    column(4, downloadButton("dl_figure", "Figure")),
                    column(4, downloadButton("dl_key", "Legend key"))
                  ),
                  tags$label("Legend text"),
                  verbatimTextOutput("legend_text")
                )
              )
            )
          )
        ),
        tabPanel("Duplicate Clusters",
          div(class = "card", style = "margin-top: 15px;",
            h4("Duplicate Cluster Detail"),
            uiOutput("cluster_caption"),
            DTOutput("cluster_table")
          )
        ),
        tabPanel("Filtered Out",
          div(class = "card", style = "margin-top: 15px;",
            h4("Sequences Removed by Filters"),
            DTOutput("filter_table")
          )
        ),
        tabPanel("Full Audit",
          div(class = "card", style = "margin-top: 15px;",
            h4("Complete Audit Trail"),
            p("Every input sequence tagged with its final disposition."),
            DTOutput("audit_table")
          )
        ),
        tabPanel("Run Report",
          div(class = "card", style = "margin-top: 15px;",
            h4("Reproducibility Report"),
            p("Parameters, versions, and results. Include in supplementary materials or lab notebooks."),
            div(class = "repro-stamp", textOutput("run_report_text"))
          )
        ),
        tabPanel("Preview",
          div(class = "card", style = "margin-top: 15px;",
            h4("Output Preview (first 100)"),
            verbatimTextOutput("output_preview")
          )
        )
      )
    )
  )
)

# =============================================================================
# SERVER
# =============================================================================

server <- function(input, output, session) {
  
  raw_data      <- reactiveVal(NULL)
  input_format  <- reactiveVal("fasta")
  pipeline_out  <- reactiveVal(NULL)
  run_params    <- reactiveVal(NULL)
  load_info     <- reactiveVal(NULL)   # what loaded, and what did not
  
  # Resolved sequence type: auto-detect or manual override
  seq_type_resolved <- reactive({
    if (input$seq_type != "auto") return(input$seq_type)
    rd <- raw_data()
    if (is.null(rd)) return("nucleotide")
    detect_seq_type(rd$sequence)
  })
  
  # --- Dynamic composition filter UI ----------------------------------------
  output$composition_filter_ui <- renderUI({
    st <- seq_type_resolved()
    is_nuc <- (st == "nucleotide")
    unknown_label <- if (is_nuc) "Max N count" else "Max X count"
    
    tagList(
      if (is_nuc) {
        tagList(
          fluidRow(
            column(6, numericInput("min_gc", "Min GC%", value = 0, min = 0, max = 100)),
            column(6, numericInput("max_gc", "Max GC%", value = 100, min = 0, max = 100))
          ),
          # SD-4: document the GC% convention where the user sets the filter,
          # since it silently determines which records pass.
          helpText("GC% = (G+C) / unambiguous bases (A/C/G/T/U); gaps and Ns are excluded from the denominator. A sequence with no unambiguous base has no GC% (NA) and is removed if a GC bound is set.")
        )
      },
      fluidRow(
        column(6, numericInput("max_n_count", unknown_label, value = NA, min = 0)),
        column(6, numericInput("max_ambig", "Max ambig %", value = 100, min = 0, max = 100))
      ),
      helpText(if (is_nuc) {
        "Ambiguous = any character other than A/C/G/T/U, including gaps."
      } else {
        "Ambiguous = any character other than the 20 amino acids, including X, * and gaps."
      })
    )
  })
  
  # --- Upload ----------------------------------------------------------------
  observeEvent(input$seq_files, {
    req(input$seq_files)
    # Drop everything from the previous upload first: a file that fails to load
    # must never leave the old records behind under its name.
    pipeline_out(NULL)
    run_params(NULL)
    raw_data(NULL)
    load_info(NULL)

    loaded <- withProgress(message = "Reading files...", value = 0.3, {
      load_sequence_files(input$seq_files$datapath, input$seq_files$name)
    })
    load_info(loaded[c("files", "errors", "warnings", "mixed")])

    for (msg in loaded$errors) {
      showNotification(msg, type = "error", duration = 15)
    }
    for (msg in loaded$warnings) {
      showNotification(msg, type = "warning", duration = 15)
    }
    if (!is.null(loaded$data)) {
      input_format(loaded$format)
      raw_data(loaded$data)
      showNotification(
        sprintf("Loaded %s sequences from %d file(s)",
                format(nrow(loaded$data), big.mark = ","), length(loaded$files)),
        type = "message", duration = 4)
    }
  })
  
  # --- File size warning -----------------------------------------------------
  output$file_warning_ui <- renderUI({
    req(input$seq_files)
    total_mb <- sum(input$seq_files$size) / 1e6
    if (total_mb > 50) {
      div(class = "file-warning", icon("triangle-exclamation"),
          sprintf(" Large upload (%.0f MB). For >500 MB consider seqkit rmdup.", total_mb))
    } else if (total_mb > 10) {
      div(class = "file-warning", icon("circle-info"),
          sprintf(" %.0f MB uploaded. Should process fine.", total_mb))
    }
  })
  
  # --- Input summary ---------------------------------------------------------
  output$input_summary <- renderText({
    rd <- raw_data()
    info <- load_info()
    notes <- c(info$errors, info$warnings)
    if (is.null(rd)) {
      if (length(info$errors) == 0) return("Upload files to begin.")
      return(paste(c("Nothing was loaded.", notes), collapse = "\n"))
    }
    st <- seq_type_resolved()
    unit <- if (st == "nucleotide") "bp" else "aa"
    sl <- nchar(rd$sequence)
    sources <- table(rd$file_source)
    file_lines <- paste(sprintf("  %s : %s seqs", names(sources),
                                format(sources, big.mark = ",")), collapse = "\n")
    paste(sep = "\n",
      sprintf("Format: %s", toupper(input_format())),
      sprintf("Type:   %s", if (st == "nucleotide") "Nucleotide" else "Protein"),
      sprintf("Files:  %d", length(sources)),
      file_lines, "",
      sprintf("Total: %s sequences", format(nrow(rd), big.mark = ",")),
      sprintf("Unique headers: %s", format(length(unique(rd$header)), big.mark = ",")),
      "",
      sprintf("Length: %s - %s %s (median %s)",
              format(min(sl), big.mark = ","),
              format(max(sl), big.mark = ","),
              unit,
              format(median(sl), big.mark = ",")),
      if (length(notes) > 0) paste(c("", "Warnings:", notes), collapse = "\n") else "")
  })
  
  # --- Run pipeline ----------------------------------------------------------
  observeEvent(input$run_btn, {
    rd <- raw_data()
    if (is.null(rd)) {
      showNotification("Upload a file first.", type = "warning", duration = 5)
      return()
    }

    is_nucleotide <- seq_type_resolved() == "nucleotide"
    set <- effective_settings(
      input$min_len, input$max_len,
      if (is_nucleotide) input$min_gc, if (is_nucleotide) input$max_gc,
      input$max_n_count, input$max_ambig)
    bad <- settings_error(set)
    if (!is.null(bad)) {
      pipeline_out(NULL)
      showNotification(bad, type = "error", duration = 8)
      return()
    }
    
    params <- list(
      files = paste(load_info()$files, collapse = ", "),
      load_notes = c(load_info()$errors, load_info()$warnings),
      format = input_format(),
      seq_type = seq_type_resolved(),
      min_len = set$min_len,
      max_len = if (is.finite(set$max_len)) set$max_len else NA,
      min_gc = set$min_gc,
      max_gc = set$max_gc,
      max_n = if (is.finite(set$max_n)) set$max_n else NA,
      max_ambig = set$max_ambig,
      dedup_method = input$dedup_method,
      keep_which = input$keep_which,
      case_insensitive = input$case_insensitive
    )
    run_params(params)
    
    results <- list()
    st <- seq_type_resolved()
    is_nuc <- (st == "nucleotide")
    
    withProgress(message = "Running pipeline...", value = 0, {
      
      incProgress(0.1, detail = "Computing sequence metrics...")
      df <- compute_metrics(rd, seq_type = st)
      results$n_input <- nrow(df)
      results$input_had_quality <- any(!is.na(rd$quality))
      results$input_lengths <- df$seq_length
      
      incProgress(0.25, detail = "Applying filters...")
      filt <- apply_filters(df,
        min_len = set$min_len, max_len = set$max_len,
        min_gc = set$min_gc, max_gc = set$max_gc,
        max_n_count = set$max_n, max_ambig_pct = set$max_ambig,
        seq_type = st)
      
      results$filter <- filt
      n_after_filter <- nrow(filt$passed)
      
      if (n_after_filter == 0) {
        showNotification("All sequences filtered out! Adjust settings.",
                         type = "error")
        pipeline_out(NULL)
        return()
      }
      
      incProgress(0.5, detail = sprintf("Deduplicating %s sequences...",
                                        format(n_after_filter, big.mark = ",")))
      dedup <- deduplicate_seqs(filt$passed,
        method = input$dedup_method, keep = input$keep_which,
        case_insensitive = input$case_insensitive)
      
      results$dedup <- dedup
      results$output_lengths <- dedup$deduped$seq_length
      
      incProgress(0.85, detail = "Building reports...")
      
      # Stepwise summary table
      n_after_len <- results$n_input - filt$n_removed_length
      n_after_gc  <- n_after_len - filt$n_removed_gc
      n_after_n   <- n_after_gc - filt$n_removed_n - filt$n_removed_ambig
      
      unknown_label <- if (is_nuc) "N" else "X"
      
      if (is_nuc) {
        results$step_table <- data.frame(
          Step = c("Input",
                   "After length filter",
                   "After GC filter",
                   sprintf("After %s/ambiguous filter", unknown_label),
                   "After deduplication"),
          Sequences = c(results$n_input, n_after_len, n_after_gc,
                        n_after_n, dedup$n_kept),
          Removed = c(NA, filt$n_removed_length, filt$n_removed_gc,
                      filt$n_removed_n + filt$n_removed_ambig, dedup$n_removed),
          stringsAsFactors = FALSE
        )
      } else {
        results$step_table <- data.frame(
          Step = c("Input",
                   "After length filter",
                   sprintf("After %s/ambiguous filter", unknown_label),
                   "After deduplication"),
          Sequences = c(results$n_input, n_after_len,
                        n_after_n, dedup$n_kept),
          Removed = c(NA, filt$n_removed_length,
                      filt$n_removed_n + filt$n_removed_ambig, dedup$n_removed),
          stringsAsFactors = FALSE
        )
      }
      
      results$audit <- build_audit(dedup$all_annotated, filt$filtered_out)
      
      incProgress(1, detail = "Done!")
    })

    # return() inside withProgress() leaves only that block, not this observer.
    if (is.null(results$dedup)) return()

    pipeline_out(results)
    session$sendCustomMessage("show-results", "stats_ui")

    if (results$dedup$n_divergent_groups > 0) {
      showNotification(sprintf(
        "%s group(s) share a header but not a sequence: %s record(s) removed although their sequence differs from the one kept.",
        results$dedup$n_divergent_groups, results$dedup$n_removed_different),
        type = "warning", duration = 15)
    }
    
    showNotification(
      sprintf("Done: %s input -> %s output",
              format(results$n_input, big.mark = ","),
              format(results$dedup$n_kept, big.mark = ",")),
      type = "message", duration = 5)
  })
  
  # --- Stats cards -----------------------------------------------------------
  output$stats_ui <- renderUI({
    res <- pipeline_out()
    if (is.null(res)) return(NULL)
    
    n_filt <- res$filter$n_total_removed
    n_dup <- res$dedup$n_removed
    pct <- if (res$n_input > 0) round((n_filt + n_dup) / res$n_input * 100, 1) else 0
    
    fluidRow(
      column(2, div(class = "stat-card s-input",
        div(class = "val", format(res$n_input, big.mark = ",")),
        div(class = "lab", "Input"))),
      column(2, div(class = "stat-card s-filt",
        div(class = "val", format(n_filt, big.mark = ",")),
        div(class = "lab", "Filtered"))),
      column(2, div(class = "stat-card s-dup",
        div(class = "val", format(n_dup, big.mark = ",")),
        div(class = "lab", "Duplicates"))),
      column(2, div(class = "stat-card s-kept",
        div(class = "val", format(res$dedup$n_kept, big.mark = ",")),
        div(class = "lab", "Output"))),
      column(2, div(class = "stat-card s-clust",
        div(class = "val", format(res$dedup$n_dup_clusters, big.mark = ",")),
        div(class = "lab", "Dup Clusters"))),
      column(2, div(class = "stat-card s-pct",
        div(class = "val", paste0(pct, "%")),
        div(class = "lab", "Removed")))
    )
  })
  
  # --- Stepwise summary table ------------------------------------------------
  output$step_table_ui <- renderUI({
    res <- pipeline_out()
    if (is.null(res)) return(p("Run the pipeline to see results."))
    
    st <- res$step_table
    rows <- lapply(seq_len(nrow(st)), function(i) {
      delta <- if (is.na(st$Removed[i]) || st$Removed[i] == 0) ""
               else sprintf('<span class="step-delta">\u2212%s</span>',
                            format(st$Removed[i], big.mark = ","))
      tags$tr(
        tags$td(st$Step[i]),
        tags$td(style = "text-align:right;", format(st$Sequences[i], big.mark = ",")),
        tags$td(style = "text-align:right;", HTML(delta))
      )
    })
    
    tags$table(class = "step-table",
      tags$thead(tags$tr(
        tags$th("Pipeline Step"),
        tags$th(style = "text-align:right;", "Sequences"),
        tags$th(style = "text-align:right;", "Removed")
      )),
      tags$tbody(rows)
    )
  })
  
  # --- Before/After histogram ------------------------------------------------
  output$has_data <- renderText(if (is.null(raw_data())) "no" else "yes")
  outputOptions(output, "has_data", suspendWhenHidden = FALSE)

  hist_spec <- reactive({
    rd <- raw_data()
    req(rd)
    res <- pipeline_out()
    unit <- if (seq_type_resolved() == "nucleotide") "bp" else "aa"
    if (is.null(res)) histogram_spec(nchar(rd$sequence), unit = unit)
    else histogram_spec(res$input_lengths, res$output_lengths, unit = unit)
  })

  output$length_hist <- renderPlot(draw_figure(hist_spec(), isTRUE(input$place_key)))
  output$legend_text <- renderText(legend_text(hist_spec()))

  output$dl_figure <- downloadHandler(
    filename = function() paste0(output_base(), "_length_histogram.", input$fig_format),
    content = function(file) {
      save_figure(hist_spec(), file, input$fig_format, isTRUE(input$place_key))
    }
  )
  output$dl_key <- downloadHandler(
    filename = function() paste0(output_base(), "_legend_key.", input$fig_format),
    content = function(file) save_legend_key(hist_spec(), file, input$fig_format)
  )
  
  output$cluster_caption <- renderUI({
    method <- if (is.null(pipeline_out())) input$dedup_method else run_params()$dedup_method
    p(switch(method,
             header = "Each row groups records with the same full header; their sequences may differ (Same Sequence = no). ",
             both = "Each row groups records with the same full header and the same sequence. ",
             "Each row groups identical sequences. "),
      tags$b("Retained Header"), " = kept. ",
      tags$b("Removed Headers"), " = dropped.")
  })

  # --- Cluster table ---------------------------------------------------------
  output$cluster_table <- renderDT({
    res <- pipeline_out()
    if (is.null(res) || nrow(res$dedup$cluster_summary) == 0) {
      return(datatable(data.frame(Message = "No duplicate clusters found."),
                       options = list(dom = "t"), rownames = FALSE))
    }
    cs <- res$dedup$cluster_summary
    st <- seq_type_resolved()
    len_unit <- if (st == "nucleotide") "bp" else "aa"
    names(cs) <- c("Cluster", "Size", "Retained Header",
                    paste0("Retained Length (", len_unit, ")"), "Removed Headers",
                    "Same Sequence")
    datatable(cs, options = list(pageLength = 20, scrollX = TRUE,
                                  order = list(list(1, "desc"))),
              rownames = FALSE, filter = "top")
  })
  
  # --- Filter table ----------------------------------------------------------
  output$filter_table <- renderDT({
    res <- pipeline_out()
    if (is.null(res) || nrow(res$filter$filtered_out) == 0) {
      return(datatable(data.frame(Message = "No sequences filtered out."),
                       options = list(dom = "t"), rownames = FALSE))
    }
    fo <- res$filter$filtered_out[, c("original_index", "header", "file_source",
                                       "seq_length", "gc_content", "n_count",
                                       "pct_ambiguous", "filter_reason")]
    st <- seq_type_resolved()
    unknown_col <- if (st == "nucleotide") "N Count" else "X Count"
    gc_col <- if (st == "nucleotide") "GC%" else "GC% (n/a)"
    names(fo) <- c("Index", "Header", "Source", "Length", gc_col,
                    unknown_col, "Ambig%", "Reason")
    datatable(fo, options = list(pageLength = 20, scrollX = TRUE),
              rownames = FALSE, filter = "top")
  })
  
  # --- Audit table -----------------------------------------------------------
  output$audit_table <- renderDT({
    res <- pipeline_out()
    if (is.null(res)) {
      return(datatable(data.frame(Message = "Run the pipeline first."),
                       options = list(dom = "t"), rownames = FALSE))
    }
    a <- res$audit
    st <- seq_type_resolved()
    unknown_col <- if (st == "nucleotide") "N Count" else "X Count"
    gc_col <- if (st == "nucleotide") "GC%" else "GC% (n/a)"
    names(a) <- c("Index", "Header", "Source", "Length", gc_col,
                   unknown_col, "Ambig%", "Status", "Cluster", "Cluster Size",
                   "Filter Reason", "Retained Header")
    datatable(a, options = list(pageLength = 25, scrollX = TRUE),
              rownames = FALSE, filter = "top") |>
      formatStyle("Status", backgroundColor = styleEqual(
        c("retained", "removed_duplicate", "filtered"),
        c("#eafaf1", "#fdedec", "#fef9e7")
      ), fontWeight = styleEqual("retained", "bold"))
  })
  
  # --- Run report ------------------------------------------------------------
  output$run_report_text <- renderText({
    res <- pipeline_out()
    params <- run_params()
    if (is.null(res) || is.null(params)) return("Run the pipeline to generate a report.")
    generate_run_report(params, res, out_format())
  })
  
  # --- Output preview --------------------------------------------------------
  output$output_preview <- renderText({
    res <- pipeline_out()
    if (is.null(res)) return("Run the pipeline to preview output.")
    deduped <- res$dedup$deduped
    n_show <- min(100, nrow(deduped))
    lines <- character()
    for (i in seq_len(n_show)) {
      lines <- c(lines, paste0(">", deduped$header[i]))
      s <- deduped$sequence[i]
      if (nchar(s) > 200) {
        lines <- c(lines, paste0(substr(s, 1, 200), "... [", nchar(s), " bp]"))
      } else {
        lines <- c(lines, s)
      }
    }
    if (nrow(deduped) > n_show) {
      lines <- c(lines, "", sprintf("... and %s more",
                                    format(nrow(deduped) - n_show, big.mark = ",")))
    }
    paste(lines, collapse = "\n")
  })
  
  # --- Downloads -------------------------------------------------------------
  output$download_buttons_ui <- renderUI({
    res <- pipeline_out()
    if (is.null(res)) return(NULL)
    out <- out_format()
    tagList(
      div(class = "section-label", "Downloads"),
      if (is.null(out$error)) {
        downloadButton("dl_seqs", paste0("Sequences (", toupper(out$format), ")"), class = "btn-dl")
      } else {
        div(class = "file-warning", out$error)
      },
      if (nzchar(out$note)) div(class = "file-warning", out$note),
      br(), br(),
      downloadButton("dl_audit", "Audit CSV", class = "btn-dl"),
      br(), br(),
      downloadButton("dl_clusters", "Clusters CSV", class = "btn-dl"),
      br(), br(),
      downloadButton("dl_report", "Run Report", class = "btn-dl")
    )
  })
  
  out_format <- reactive({
    res <- pipeline_out()
    req(res)
    resolve_output(input$output_format, res$dedup$deduped, res$input_had_quality)
  })

  # File names come from the first file that actually loaded.
  output_base <- function() {
    name <- load_info()$files[1]
    tools::file_path_sans_ext(sub("\\.gz( \\(\\d+\\))?$", "", name, ignore.case = TRUE))
  }

  output$dl_seqs <- downloadHandler(
    filename = function() {
      paste0(output_base(), "_deduped.",
             if (identical(out_format()$format, "fastq")) "fastq" else "fasta")
    },
    content = function(file) {
      res <- pipeline_out(); req(res)
      fmt <- out_format()$format
      req(fmt)
      if (fmt == "fastq") write_fastq_out(res$dedup$deduped, file)
      else write_fasta_out(res$dedup$deduped, file, line_width = input$line_width)
    }
  )
  
  output$dl_audit <- downloadHandler(
    filename = function() {
      paste0(output_base(), "_audit.csv")
    },
    content = function(file) {
      res <- pipeline_out(); req(res)
      write.csv(res$audit, file, row.names = FALSE)
    }
  )
  
  output$dl_clusters <- downloadHandler(
    filename = function() {
      paste0(output_base(), "_clusters.csv")
    },
    content = function(file) {
      res <- pipeline_out(); req(res)
      cs <- res$dedup$cluster_summary
      if (nrow(cs) > 0) write.csv(cs, file, row.names = FALSE)
      else write.csv(data.frame(Message = "No duplicates"), file, row.names = FALSE)
    }
  )
  
  output$dl_report <- downloadHandler(
    filename = function() {
      paste0(output_base(), "_seqdedupe_report.txt")
    },
    content = function(file) {
      res <- pipeline_out(); params <- run_params(); req(res, params)
      writeLines(generate_run_report(params, res, out_format()), file)
    }
  )
}

# =============================================================================
shinyApp(ui = ui, server = server)
