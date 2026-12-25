#!/usr/bin/env Rscript
# tests/run_tests.R -- runnable regression tests for the audit-2026-09 fixes
# (SD-1, SD-2, SD-3, SD-4, SD-5, SD-8; SD-6/SD-7 are documentation/UI-label
# only, noted in AUDIT-2026-09.md).
#
# This app has no test infrastructure and its whole engine lives in App.R
# alongside a Shiny `ui`/`server`. We evaluate ONLY the engine-function
# portion of App.R (everything before the `ui <- fluidPage(...)` line) in a
# fresh environment, the same technique the original read-only audit used --
# no app is started. (The SEQ-V1-01 test near
# the end evaluates the whole file to drive the server function.)
#
# Run: Rscript tests/run_tests.R

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(file_arg) == 1) return(dirname(normalizePath(file_arg)))
  getwd()
}

repo_root <- normalizePath(file.path(get_script_dir(), ".."))
app_path <- file.path(repo_root, "App.R")

lines <- readLines(app_path, warn = FALSE)
ui_line <- which(grepl("^ui <-", lines))[1]
if (is.na(ui_line)) stop("Could not find 'ui <-' boundary in App.R")
engine_lines <- lines[seq_len(ui_line - 1)]

engine_env <- new.env(parent = globalenv())
eval(parse(text = paste(engine_lines, collapse = "\n")), envir = engine_env)

pass_count <- 0L
fail_count <- 0L

check <- function(name, ok, detail = "") {
  if (isTRUE(ok)) {
    pass_count <<- pass_count + 1L
    cat("PASS ", name, "\n")
  } else {
    fail_count <<- fail_count + 1L
    cat("FAIL ", name, "\n      ", detail, "\n")
  }
}

with_engine <- function(fn) fn(engine_env)

tmp_file <- function(content) {
  f <- tempfile()
  writeLines(content, f)
  f
}

# -----------------------------------------------------------------------
# SD-1: detect_seq_type's character class must strip "-" (and the rest)
# correctly, so gapped/aligned nucleotide FASTA is not misclassified.
# -----------------------------------------------------------------------
with_engine(function(env) {
  # NB: this is a hand-check of R's own regex behavior (TRE bracket-expression
  # semantics), not of app code, so it uses base gsub directly rather than
  # env$gsub -- `$` on an environment does an exact, non-inherited lookup, and
  # gsub is only reachable inside engine_env's functions via lexical scoping,
  # not as a direct binding, so env$gsub would be NULL.
  clean <- gsub("[-.*NnXx]", "", "ACGTNX-.*Z")
  check("SD-1: hand-check the fixed character class strips - . * N n X x",
        identical(clean, "ACGTZ"),
        sprintf("got %s, expected 'ACGTZ'", clean))

  gapped <- rep("AC-GTAC-GTAC-GTACGTACGTACGTACGTACGT", 5)
  result <- env$detect_seq_type(gapped)
  check("SD-1: gapped nucleotide FASTA is classified as nucleotide, not protein",
        identical(result, "nucleotide"),
        sprintf("got %s", result))
})

# -----------------------------------------------------------------------
# SD-2: sequence lines must be whitespace-stripped before concatenation, in
# both parse_fasta and parse_fastq.
# -----------------------------------------------------------------------
with_engine(function(env) {
  fasta_path <- tmp_file(c(">a", "AC GT", ">b", "ACGT"))
  df <- env$parse_fasta(fasta_path, "test")
  check("SD-2 (FASTA): internal whitespace is stripped from the sequence",
        identical(df$sequence[df$header == "a"], "ACGT"),
        sprintf("got %s", df$sequence[df$header == "a"]))

  fasta_path2 <- tmp_file(c(">c", "ACGT "))
  df2 <- env$parse_fasta(fasta_path2, "test")
  check("SD-2 (FASTA): trailing whitespace is stripped from the sequence",
        identical(df2$sequence[1], "ACGT"),
        sprintf("got %s (nchar=%d)", df2$sequence[1], nchar(df2$sequence[1])))

  # End-to-end: "AC GT" and "ACGT" must now collapse to 1 unique record,
  # matching SeqSieve's default behavior (removeWhitespace = TRUE).
  metrics <- env$compute_metrics(df, seq_type = "nucleotide")
  dedup <- env$deduplicate_seqs(metrics, method = "sequence", keep = "first", case_insensitive = TRUE)
  check("SD-2: 'AC GT' and 'ACGT' collapse to 1 unique record end-to-end",
        dedup$n_kept == 1,
        sprintf("got n_kept=%d", dedup$n_kept))

  fastq_path <- tmp_file(c("@r1", "AC GT", "+", "IIII"))
  fq <- env$parse_fastq(fastq_path, "test")
  check("SD-2 (FASTQ): internal whitespace is stripped from the sequence",
        identical(fq$sequence[1], "ACGT"),
        sprintf("got %s", fq$sequence[1]))
})

# -----------------------------------------------------------------------
# SD-3: LICENSE must be the verbatim AGPL-3.0 text, not the placeholder
# stub. Diffed byte-for-byte against the canonical FSF text.
# -----------------------------------------------------------------------
{
  license_path <- file.path(repo_root, "LICENSE")
  reference_path <- Sys.getenv(
    "AGPL_REFERENCE_TEXT",
    "/private/tmp/claude-501/-Users-michaelawuah-Documents-Anthropic-Job/c01c0987-3d54-4faa-9f23-062591144a32/scratchpad/AGPL-3.0.txt"
  )
  if (file.exists(reference_path)) {
    license_lines <- readLines(license_path, warn = FALSE)
    reference_lines <- readLines(reference_path, warn = FALSE)
    check("SD-3: LICENSE is byte-for-byte identical to the canonical AGPL-3.0 text",
          identical(license_lines, reference_lines),
          sprintf("license has %d lines, reference has %d lines", length(license_lines), length(reference_lines)))
  } else {
    license_lines <- readLines(license_path, warn = FALSE)
    check("SD-3: LICENSE is the full AGPL-3.0 text (line-count sanity check; reference file unavailable)",
          length(license_lines) > 600 && any(grepl("END OF TERMS AND CONDITIONS", license_lines)) && !any(grepl("Sections 2.17 follow exactly", license_lines)),
          sprintf("LICENSE has %d lines", length(license_lines)))
  }
}

# -----------------------------------------------------------------------
# SD-4: GC% must be computed over unambiguous bases only, not the raw
# (gap/N-inclusive) sequence length.
# -----------------------------------------------------------------------
with_engine(function(env) {
  df <- data.frame(header = "x", sequence = "GCGCNN", stringsAsFactors = FALSE)
  metrics <- env$compute_metrics(df, seq_type = "nucleotide")
  # 4 unambiguous bases (GCGC), all G/C -> 100%, not 4/6*100 = 66.67%.
  check("SD-4: GC% denominator is unambiguous bases only (GCGCNN -> 100%, not 66.67%)",
        isTRUE(all.equal(metrics$gc_content[1], 100)),
        sprintf("got %s", metrics$gc_content[1]))
})

# -----------------------------------------------------------------------
# SD-5: a truncated final FASTQ record (line count not a multiple of 4)
# must be dropped with a warning, not turned into an NA-filled record.
# -----------------------------------------------------------------------
with_engine(function(env) {
  # Two complete records (8 lines) + 2 trailing lines of a 3rd, incomplete
  # record (header + sequence, no '+'/quality) = 10 lines total.
  fastq_path <- tmp_file(c(
    "@r1", "ACGT", "+", "IIII",
    "@r2", "TTTT", "+", "JJJJ",
    "@r3", "GGGG"
  ))
  warned <- FALSE
  warning_msg <- ""
  df <- withCallingHandlers(
    env$parse_fastq(fastq_path, "test"),
    warning = function(w) {
      warned <<- TRUE
      warning_msg <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )
  check("SD-5: a truncated FASTQ file emits a warning",
        warned && grepl("do not form a complete record", warning_msg),
        sprintf("warned=%s, msg=%s", warned, warning_msg))
  check("SD-5: the truncated trailing record is dropped, not read as NA",
        nrow(df) == 2 && !anyNA(df$sequence) && !anyNA(df$quality),
        sprintf("nrow=%d, sequence=%s", nrow(df), paste(df$sequence, collapse = ",")))
})

# -----------------------------------------------------------------------
# SD-8: ordinary IUPAC nucleotide ambiguity codes must not trip the
# protein-classification threshold.
# -----------------------------------------------------------------------
with_engine(function(env) {
  # 90% ACGT / 10% RYKM, repeated to give detect_seq_type enough sample.
  base_unit <- c(rep("A", 9), "R")
  seq_str <- paste(rep(base_unit, 20), collapse = "")
  result <- env$detect_seq_type(rep(seq_str, 3))
  check("SD-8: 90% ACGT / 10% IUPAC-ambiguity sequence classifies as nucleotide",
        identical(result, "nucleotide"),
        sprintf("got %s", result))
})

# -----------------------------------------------------------------------
# Cross-reference: README mentions SeqSieve (SD-7 / "see also").
# -----------------------------------------------------------------------
{
  readme <- paste(readLines(file.path(repo_root, "README.md"), warn = FALSE), collapse = "\n")
  check("Cross-reference: README mentions SeqSieve",
        grepl("SeqSieve", readme),
        "README.md does not mention SeqSieve")
}

# -----------------------------------------------------------------------
# December 2026 loop: upload handling (SEQ-R1-01, 04, 09, 10, 21).
# -----------------------------------------------------------------------
load_named <- function(env, ...) {
  files <- list(...)
  paths <- vapply(files, tmp_file, character(1))
  env$load_sequence_files(unname(paths), names(files))
}
err_of <- function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))

with_engine(function(env) {
  bad <- load_named(env, "bad.fasta" = "not sequences")
  check("SEQ-R1-01: an unreadable upload yields no data and no file name",
        is.null(bad$data) && length(bad$files) == 0 && grepl("bad.fasta", bad$errors))
  both <- load_named(env, "bad.fasta" = "nothing", "good.fasta" = c(">a", "ACGT"))
  check("SEQ-R1-01: only files that loaded are named",
        identical(both$files, "good.fasta") && length(both$errors) == 1)

  fq <- c("@r1", "ACGT", "+", ">II>", "@r2", "TTTT", "+", "IIII")
  txt <- load_named(env, "reads.txt" = fq)
  check("SEQ-R1-04: FASTQ named .txt is read as FASTQ",
        identical(txt$format, "fastq") && identical(txt$data$sequence, c("ACGT", "TTTT")),
        paste(txt$data$sequence, collapse = ","))
  gz <- tempfile(); con <- gzfile(gz, "w"); writeLines(fq, con); close(con)
  z <- env$load_sequence_files(gz, "reads.fastq.gz")
  check("SEQ-R1-04: gzipped FASTQ is read as FASTQ",
        identical(z$format, "fastq") && nrow(z$data) == 2)
  other <- load_named(env, "notes.txt" = c("hello", ">not really"))
  check("SEQ-R1-04: a .txt that is neither format is refused by name",
        is.null(other$data) && grepl("notes.txt", other$errors))

  same <- load_named(env, "contigs.fasta" = c(">a", "AC", ">b", "GT"),
                     "contigs.fasta" = c(">c", "TT"))
  check("SEQ-R1-09: two files with one name are both kept and told apart",
        nrow(same$data) == 3 &&
          identical(unique(same$data$file_source), c("contigs.fasta", "contigs.fasta (2)")))

  blank <- load_named(env, "a.fastq" = c("", "@r1", "ACGT", "+", "IIII", "",
                                         "@r2", "TTTT", "+", "@III", "@r3", "GGGG", "+", "@@@@"))
  check("SEQ-R1-10: blank lines between FASTQ records lose and invent nothing",
        identical(blank$data$header, c("r1", "r2", "r3")) &&
          identical(blank$data$sequence, c("ACGT", "TTTT", "GGGG")))
  zero <- load_named(env, "z.fastq" = c("@e", "", "+", "", "@r", "AC", "+", "II"))
  check("SEQ-R1-10: a zero-length read is kept", identical(zero$data$sequence, c("", "AC")))
  wrapped <- load_named(env, "w.fastq" = c("@r1", "ACGT", "ACGT", "+", "IIII", "IIII"))
  check("SEQ-R1-10: wrapped FASTQ is refused naming the line",
        is.null(wrapped$data) && grepl("line 3", wrapped$errors), wrapped$errors)
  short <- load_named(env, "s.fastq" = c("@r1", "ACGTAC", "+", "III"))
  check("SEQ-R1-10: a length mismatch is refused naming the record",
        is.null(short$data) && grepl("r1", short$errors), short$errors)
  cut <- load_named(env, "t.fastq" = c("@r1", "ACGT", "+", "IIII", "@r2", "TT"))
  check("SEQ-R1-10: a truncated tail is reported to the app, not only the console",
        nrow(cut$data) == 1 && any(grepl("dropped", cut$warnings)))

  ind <- load_named(env, "i.fasta" = c(">a", "ACGT", "  >b", ";note", "GGGG", "#x"))
  check("SEQ-R1-21: indented headers start a record; comment lines are skipped and reported",
        identical(ind$data$sequence, c("ACGT", "GGGG")) && any(grepl("2 comment", ind$warnings)),
        paste(ind$data$sequence, collapse = ","))
  cr <- tempfile(); writeBin(charToRaw(">a\rACGT\r>b\rGG\r"), cr)
  check("SeqDedupe reads CR-only line endings",
        identical(env$load_sequence_files(cr, "m.fasta")$data$sequence, c("ACGT", "GG")))
})

# SEQ-V1-03: trailing blank lines after an incomplete last record. Same inputs
# and answers as SeqSieve's validationTests.js.
with_engine(function(env) {
  read <- function(tail) {
    f <- tempfile()
    writeBin(charToRaw(paste0("@r1\nACGT\n+\nIIII\n", tail)), f)
    x <- env$load_sequence_files(f, "t.fastq")
    if (length(x$errors) > 0) return("refused")
    paste0(paste(x$data$header, x$data$sequence, sep = ":", collapse = ","),
           if (any(grepl("dropped", x$warnings))) " dropped" else "")
  }
  seen <- vapply(c("@r2\nTT\n\n\n", "@r2\nTT\n\n\n\n", "@r2\nTT\n+\n\n\n",
                   "@e\n\n+\n\n", "@e\n\n+\n\n\n\n",
                   "@r2\nTTTT\n+\nII\n\n\n"), read, character(1), USE.NAMES = FALSE)
  want <- c(rep("r1:ACGT dropped", 3), rep("r1:ACGT,e:", 2), "refused")
  check("SEQ-V1-03: trailing blank lines do not turn a truncated last record into an error",
        identical(seen, want), paste(seen, collapse = " | "))
})

# SEQ-V3-01: a .txt or extensionless file that starts with neither '>' nor '@'
# is refused. A later '>' line (a quality line, a preamble, a report) does not
# make it FASTA. cut_reads: four reads, the first header line missing.
cut_reads <- c("ACGTACGT", "+", ">1>AIIII", "@r2 b", "TTTTACGT", "+", "IIIIIIII",
               "@r3 c", "GGGGACGT", "+", ">>1AFFFF", "@r4 d", "CCCCACGT", "+", "IIIIIIII")
with_engine(function(env) {
  refused <- function(name, lines) {
    x <- do.call(load_named, c(list(env), stats::setNames(list(lines), name)))
    is.null(x$data) && length(x$errors) == 1 && grepl(name, x$errors, fixed = TRUE)
  }
  whole <- c("@r1 a", cut_reads)
  got <- c(
    cut_txt = refused("slice_seq.txt", cut_reads),
    cut_no_extension = refused("slice_seq", cut_reads),
    preamble = refused("pre_gt.txt", c("run 7", "> exported from the sequencer", whole)),
    blast = refused("blast.txt", c("BLASTN 2.16.0+", "", "Query= q1", "",
                                   ">subj1 test", "Length=500", "",
                                   "Query  1  ACGTACGT  8", "Sbjct  1  ACGTACGT  8"))
  )
  check("SEQ-V3-01: a .txt that starts with neither '>' nor '@' is not read as FASTA",
        all(got), paste(names(got)[!got], collapse = ", "))
  # Open limitation: such a .txt FASTA is refused too (0.1.1 loaded it).
  check("SEQ-V3-01: a .txt FASTA with text above its first header is refused (open)",
        refused("seqs.txt", c("Exported from the database", "", ">a", "ACGT")))
})

# SEQ-V3-02: a .fastq/.fq file that does not start with '@' is refused, even
# when it starts with '>' (cut at a quality line).
with_engine(function(env) {
  cut_qual <- cut_reads[-(1:2)]
  for (name in c("slice_qual.fastq", "slice_qual.FQ.gz")) {
    x <- do.call(load_named, c(list(env), stats::setNames(list(cut_qual), name)))
    check(sprintf("SEQ-V3-02: %s starting at a quality line is refused", name),
          is.null(x$data) && length(x$errors) == 1 &&
            grepl(name, x$errors, fixed = TRUE) && grepl("start with '@'", x$errors, fixed = TRUE),
          paste(c(x$errors, x$data$sequence), collapse = " | "))
  }
  whole <- load_named(env, "whole.fastq" = c("@r1 a", cut_reads))
  check("SEQ-V3-02: the same reads, not cut, load from a .fastq",
        identical(whole$data$sequence, c("ACGTACGT", "TTTTACGT", "GGGGACGT", "CCCCACGT")) &&
          identical(whole$format, "fastq"),
        paste(c(whole$errors, whole$data$sequence), collapse = " | "))
})

# SEQ-V1-05: a file that is not UTF-8 is named in the message.
with_engine(function(env) {
  f <- tempfile()
  writeBin(c(charToRaw(">M"), as.raw(0xfc), charToRaw("ller 1\nACGT\n")), f)
  x <- env$load_sequence_files(c(f, tmp_file("nothing")), c("lat.fasta", "bad.fasta"))
  msgs <- c(x$errors, x$warnings)
  check("SEQ-V1-05: every message about an unreadable file names it, once",
        length(msgs) > 1 && all(grepl("lat.fasta|bad.fasta", msgs, useBytes = TRUE)) &&
          any(grepl("lat.fasta.*not UTF-8", x$errors, useBytes = TRUE)) &&
          all(lengths(regmatches(msgs, gregexpr("\\.fasta", msgs, useBytes = TRUE))) == 1),
        paste(msgs, collapse = " | "))
})

# SEQ-V1-07: a made-up "name (2)" never collides with a file really called that.
with_engine(function(env) {
  a <- env$unique_names(c("a", "a", "a (2)"))
  b <- env$unique_names(c("a (2)", "a", "a"))
  check("SEQ-V1-07: repeated file names stay distinct",
        !anyDuplicated(a) && !anyDuplicated(b) && identical(a[1:2], c("a", "a (2)")) &&
          identical(env$unique_names(c("x", "x", "y", "x")), c("x", "x (2)", "y", "x (3)")),
        paste(c(a, "/", b), collapse = " | "))
})

# SEQ-V1-06: files of complete records are read without the record-by-record
# loop. A blank line at the end forces the loop, so both must give the same
# records, errors and warnings.
with_engine(function(env) {
  read <- function(lines) {
    f <- tempfile()
    writeBin(charToRaw(enc2utf8(paste0(lines, "\n", collapse = ""))), f)
    warned <- character()
    out <- tryCatch(withCallingHandlers(env$parse_fastq(f, "t"), warning = function(w) {
      warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) conditionMessage(e))
    list(out, warned)
  }
  set.seed(6)
  pick <- function(x) sample(x, 1)
  record <- function(i) {
    s <- pick(c("ACGT", "AC GT", "GG\tA", "TT\u00a0A", "AC\u2003G", "NNNN", "ACGTA"))
    c(paste0("@r", i), s, "+", pick(c(s, s, s, "II II", "III")))
  }
  same <- TRUE
  kinds <- c(data = 0L, error = 0L)
  for (trial in 1:300) {
    lines <- unlist(lapply(seq_len(pick(1:4)), record))
    if (trial %% 3L == 0L) lines[pick(seq_along(lines))] <- pick(c("", "x", "@y", "+"))
    fast <- read(lines)
    same <- same && identical(fast, read(c(lines, "")))
    k <- if (is.data.frame(fast[[1]])) "data" else "error"
    kinds[k] <- kinds[k] + 1L
  }
  check("SEQ-V1-06: the quick FASTQ read gives what the record-by-record read gives",
        same && all(kinds > 20), paste(same, paste(kinds, collapse = "/")))
  odd <- c("ACGT", "", "A C\tG T", "II II", "\u00a0A\u2003C", "caf\u00e9 x", "a\vb\fc", "!~ ")
  check("SEQ-V1-06: spaces are still stripped from the lines that hold them",
        identical(env$strip_space(odd), gsub("[[:space:]]", "", odd)),
        paste(env$strip_space(odd), collapse = "|"))
})

# SEQ-R1-03 / 08: emptied boxes and records with no sequence.
with_engine(function(env) {
  df <- env$compute_metrics(data.frame(header = c("a", "b"), sequence = c("ACGT", "GG"),
                                       stringsAsFactors = FALSE))
  r <- env$apply_filters(df, min_len = NA, max_len = NA, min_gc = NA, max_gc = NA,
                         max_n_count = NA, max_ambig_pct = NA)
  check("SEQ-R1-03: emptied filter boxes filter nothing and make no NA rows",
        nrow(r$passed) == 2 && !anyNA(r$passed$header) && r$n_total_removed == 0)
  check("SEQ-R1-03: min above max is rejected with a message",
        !is.null(env$settings_error(env$effective_settings(min_len = 10, max_len = 5))) &&
          !is.null(env$settings_error(env$effective_settings(min_gc = 60, max_gc = 40))) &&
          is.null(env$settings_error(env$effective_settings())))

  out <- tempfile()
  recs <- data.frame(header = c("a", "b", "c"), sequence = c("", "ACGTAC", ""),
                     stringsAsFactors = FALSE)
  e <- tryCatch({ env$write_fasta_out(recs, out, line_width = NA); "" },
                error = function(e) conditionMessage(e))
  check("SEQ-R1-08: records with no sequence are written as header plus empty line",
        e == "" && identical(readLines(out), c(">a", "", ">b", "ACGTAC", ">c", "")), e)
})

# SEQ-R1-06: the upload limit is raised above Shiny's 5 MB default.
check("SEQ-R1-06: shiny.maxRequestSize allows a 500 MB upload",
      identical(getOption("shiny.maxRequestSize"), 500 * 1024^2))

# SEQ-R1-07: the fast cluster summary equals the row-by-row definition.
with_engine(function(env) {
  set.seed(7)
  n <- 600
  df <- data.frame(
    header = sample(paste0("h", 1:250), n, TRUE),
    sequence = sample(c(replicate(120, paste(sample(c("A", "C", "G", "T"), 8, TRUE), collapse = "")),
                        "acgt", "ACGT"), n, TRUE),
    stringsAsFactors = FALSE)
  df <- env$compute_metrics(df)
  reference <- function(a) {
    ids <- unique(a$cluster_id[a$cluster_size > 1])
    do.call(rbind, lapply(ids, function(cid) {
      m <- a[a$cluster_id == cid, ]
      k <- m[m$status == "retained", ]
      data.frame(cluster_id = cid, cluster_size = nrow(m), retained_header = k$header[1],
                 retained_length = k$seq_length[1],
                 removed_headers = paste(m$header[m$status == "removed_duplicate"], collapse = "; "),
                 stringsAsFactors = FALSE)
    }))
  }
  same <- logical()
  for (method in c("sequence", "header", "both")) for (keep in c("first", "last")) {
    r <- env$deduplicate_seqs(df, method = method, keep = keep)
    cs <- r$cluster_summary[, c("cluster_id", "cluster_size", "retained_header",
                                "retained_length", "removed_headers")]
    same <- c(same, identical(cs, reference(r$all_annotated)))
  }
  check("SEQ-R1-07: cluster summary is identical to the reference for every method and keep",
        all(same), paste(same, collapse = " "))
})

# SEQ-R1-28: GC% of a sequence with no A/C/G/T/U.
with_engine(function(env) {
  df <- env$compute_metrics(data.frame(header = c("n", "s", "g"),
                                       sequence = c("NNNN", "SSSSWW", "GGCC"),
                                       stringsAsFactors = FALSE))
  check("SEQ-R1-28: GC% is NA without an unambiguous base, not 0",
        is.na(df$gc_content[1]) && is.na(df$gc_content[2]) && df$gc_content[3] == 100)
  off <- env$apply_filters(df)
  lo <- env$apply_filters(df, min_gc = 1)
  hi <- env$apply_filters(df, max_gc = 99)
  check("SEQ-R1-28: undefined GC passes with the filter off, is removed once a bound is set",
        nrow(off$passed) == 3 && identical(lo$passed$header, "g") && nrow(hi$passed) == 0 &&
          hi$n_removed_gc == 3 && !anyNA(lo$passed$header) &&
          identical(lo$filtered_out$filter_reason, rep("GC content undefined", 2)))
})

# SEQ-R1-11: quality scores are never made up.
with_engine(function(env) {
  mixed <- data.frame(header = c("q", "a"), sequence = c("AC", "GT"),
                      quality = c("!5", NA), stringsAsFactors = FALSE)
  asked <- env$resolve_output("fastq", mixed, TRUE)
  auto <- env$resolve_output("auto", mixed, TRUE)
  e <- tryCatch({ env$write_fastq_out(mixed, tempfile()); "" },
                error = function(e) conditionMessage(e))
  check("SEQ-R1-11: FASTQ output is refused when a retained record has no quality",
        is.null(asked$format) && grepl("1 of 2", asked$error) && nzchar(e))
  check("SEQ-R1-11: Auto on a mix writes FASTA and says qualities are dropped",
        identical(auto$format, "fasta") && grepl("dropped", auto$note))
  out <- tempfile(); env$write_fastq_out(mixed[1, ], out)
  check("SEQ-R1-11: real qualities are written unchanged",
        identical(readLines(out), c("@q", "AC", "+", "!5")) &&
          identical(env$resolve_output("auto", mixed[1, ], TRUE)$format, "fastq"))
})

# SEQ-R1-13 / 20: divergent header groups and a complete audit trail.
with_engine(function(env) {
  raw <- data.frame(header = c("s1", "short", "s1", "s2"),
                    sequence = c("AAAA", "A", "CCCC", "GGGG"), file_source = "f",
                    original_index = 1:4, stringsAsFactors = FALSE)
  m <- env$compute_metrics(raw)
  f <- env$apply_filters(m, min_len = 2)
  r <- env$deduplicate_seqs(f$passed, method = "header")
  check("SEQ-R1-13: a header group with different sequences is flagged and counted",
        identical(r$cluster_summary$members_share_sequence, "no") &&
          r$n_divergent_groups == 1 && r$n_removed_different == 1)
  s <- env$deduplicate_seqs(f$passed, method = "sequence")
  check("SEQ-R1-13: sequence groups are never flagged", s$n_divergent_groups == 0)
  a <- env$build_audit(r$all_annotated, f$filtered_out)
  check("SEQ-R1-20: audit is in input order with reason, cluster and retained header",
        identical(a$original_index, 1:4) &&
          identical(a$status, c("retained", "filtered", "removed_duplicate", "retained")) &&
          identical(a$filter_reason, c("", "length", "", "")) &&
          identical(a$retained_header, c("s1", NA, "s1", "s2")) &&
          identical(a$cluster_size, c(2L, NA, 2L, 1L)))
})

# SEQ-R1-15 / 25: figure, legend key and legend text from one colour map.
with_engine(function(env) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pre <- env$histogram_spec(c(8, 20, 61))
  post <- env$histogram_spec(c(8, 20, 61), c(20, 61))
  drawn <- function(spec) {
    b <- ggplot2::ggplot_build(env$build_histogram(spec))
    list(fill = unique(b$data[[1]]$fill), xmin = min(b$data[[1]]$xmin))
  }
  swatches <- function(spec) {
    kids <- env$legend_key_grob(spec)$children
    list(fill = unname(unlist(lapply(kids, function(g) if (inherits(g, "rect")) g$gp$fill))),
         text = unname(unlist(lapply(kids, function(g) if (inherits(g, "text")) g$label))))
  }
  same_colour <- function(a, b) setequal(toupper(substr(a, 1, 7)), toupper(substr(b, 1, 7)))
  check("SEQ-R1-15: key swatches are the bar colours, before and after a run",
        same_colour(drawn(pre)$fill, swatches(pre)$fill) &&
          same_colour(drawn(post)$fill, swatches(post)$fill) &&
          identical(swatches(post)$text, post$series$label) &&
          length(swatches(pre)$text) == 1)
  check("SEQ-R1-15: legend text names each series and its colour",
        identical(env$legend_text(post), paste0(
          "Before deduplication, all input (light grey bars); ",
          "after filtering and deduplication (green bars).")) &&
          identical(env$legend_text(pre), "Input, before deduplication (blue bars)."),
        env$legend_text(post))
  check("SEQ-R1-25: whole-number bins that start at 0 or above",
        drawn(post)$xmin >= 0 && post$binwidth == 3)

  ok <- vapply(env$FIGURE_FORMATS, function(f) {
    fig <- tempfile(); key <- tempfile()
    env$save_figure(post, fig, f, TRUE)
    env$save_legend_key(post, key, f)
    off <- tempfile()
    env$save_figure(pre, off, f, place_key = FALSE)
    file.size(fig) > 1000 && file.size(key) > 500 && file.size(off) > 1000
  }, logical(1))
  check("SEQ-R1-15: figure and key save in every offered format", all(ok))
})

# SEQ-V1-02: the colour in the key is the colour drawn in the figure, compared on
# rendered pixels (the fill settings alone do not show what translucent bars do).
with_engine(function(env) {
  # An uncompressed BMP (8, 24 or 32 bit) as a [row from top, column] matrix of
  # "#RRGGBB", so no image package is needed.
  render <- function(draw, width, height, res = 100) {
    f <- tempfile()
    grDevices::bmp(f, width = width, height = height, units = "in", res = res)
    draw()
    grDevices::dev.off()
    r <- as.integer(readBin(f, "raw", file.size(f)))
    num <- function(at, n = 4) sum(r[at + seq_len(n)] * 256^(seq_len(n) - 1))
    off <- num(10); head <- num(14); w <- num(18); h <- num(22); bpp <- num(28, 2)
    top_down <- h >= 2^31
    if (top_down) h <- 2^32 - h
    row <- 4 * ceiling(w * bpp / 32)
    at <- off + rep(seq_len(h) - 1, each = w) * row + rep(seq_len(w) - 1, h) * bpp / 8
    if (bpp == 8) at <- 14 + head + 4 * r[at + 1]
    m <- matrix(sprintf("#%02X%02X%02X", r[at + 3], r[at + 2], r[at + 1]), h, w, byrow = TRUE)
    if (top_down) m else m[h:1, , drop = FALSE]
  }
  for (spec in list(env$histogram_spec(c(8, 20, 61)),
                    env$histogram_spec(c(8, 20, 61), c(20, 61)))) {
    size <- env$legend_key_size(spec)
    fig <- render(function() env$draw_figure(spec, place_key = FALSE), 7, 4.5)
    key <- render(function() grid::grid.draw(env$legend_key_grob(spec)),
                  size$width, size$height)
    # centre of each swatch, as laid out in legend_key_grob()
    swatch <- vapply(seq_len(nrow(spec$series)), function(i)
      key[round((0.06 + (i - 0.5) * env$KEY_ROW_IN) * 100), 24], character(1))
    n <- vapply(swatch, function(col) sum(fig == col), integer(1))
    check(sprintf("SEQ-V1-02: each of the %d key swatch(es) is a colour drawn in the figure",
                  nrow(spec$series)),
          all(swatch != "#FFFFFF") && !anyDuplicated(swatch) && all(n > 1000),
          paste(swatch, n, sep = " drawn on pixels: ", collapse = "; "))
  }
})

# SEQ-V1-01: a run whose filters remove every record. Driven through the real
# server function, so the whole of App.R is evaluated here (only the final
# shinyApp() call is left out).
local({
  app <- new.env(parent = globalenv())
  suppressMessages(for (e in parse(app_path)) {
    if (!(is.call(e) && identical(e[[1]], as.name("shinyApp")))) eval(e, app)
  })
  fa <- normalizePath(file.path(repo_root, "inst", "extdata", "example.fasta"))
  seen <- list()
  crash <- tryCatch({
    shiny::testServer(app$server, {
      session$setInputs(seq_type = "auto", dedup_method = "sequence", keep_which = "first",
                        case_insensitive = TRUE, output_format = "auto", line_width = 80,
                        min_len = 0, max_len = NA, min_gc = 0, max_gc = 100,
                        max_n_count = NA, max_ambig = 100)
      session$setInputs(seq_files = data.frame(name = "example.fasta", size = file.size(fa),
                                               type = "", datapath = fa))
      session$setInputs(run_btn = 1)
      seen$first <<- nrow(pipeline_out()$dedup$deduped)
      session$setInputs(min_len = 9999)
      session$setInputs(run_btn = 2)
      seen$emptied <<- is.null(pipeline_out())
      session$setInputs(min_len = 0)
      session$setInputs(run_btn = 3)
      seen$again <<- nrow(pipeline_out()$dedup$deduped)
    })
    ""
  }, error = function(e) conditionMessage(e))
  check("SEQ-V1-01: filters that remove every record clear the results and the session goes on",
        identical(crash, "") && isTRUE(seen$emptied) && identical(seen$again, seen$first),
        crash)
})

# SEQ-V1-04: the figure and key controls exist only once data are loaded.
local({
  app <- new.env(parent = globalenv())
  suppressMessages(for (e in parse(app_path)) {
    if (!(is.call(e) && identical(e[[1]], as.name("shinyApp")))) eval(e, app)
  })
  html <- as.character(app$ui)
  gate <- regexpr('data-display-if="output.has_data', html, fixed = TRUE)
  inside <- vapply(c('id="place_key"', 'id="fig_format"', 'id="dl_figure"',
                     'id="dl_key"', 'id="legend_text"'),
                   function(id) regexpr(id, html, fixed = TRUE) > gate, logical(1))
  seen <- character()
  loaded <- function(output) tryCatch(output$has_data, error = function(e) "undefined")
  shiny::testServer(app$server, {
    session$setInputs(seq_type = "auto")
    seen <<- c(seen, loaded(output))
    f <- normalizePath(file.path(repo_root, "inst", "extdata", "example.fasta"))
    session$setInputs(seq_files = data.frame(name = "a.fasta", size = 1, type = "", datapath = f))
    seen <<- c(seen, loaded(output))
    session$setInputs(seq_files = data.frame(name = "b.fasta", size = 1, type = "",
                                             datapath = tmp_file("nothing")))
    seen <<- c(seen, loaded(output))
  })
  check("SEQ-V1-04: figure and key controls are hidden until data are loaded",
        gate > 0 && all(inside) && identical(seen, c("no", "yes", "no")),
        paste(c(gate, inside, seen), collapse = " "))
})

cat(sprintf("\n%d passed, %d failed (of %d)\n", pass_count, fail_count, pass_count + fail_count))
quit(status = if (fail_count > 0) 1 else 0)
