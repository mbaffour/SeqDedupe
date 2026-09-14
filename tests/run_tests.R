#!/usr/bin/env Rscript
# tests/run_tests.R -- runnable regression tests for the audit-2026-09 fixes
# (SD-1, SD-2, SD-3, SD-4, SD-5, SD-8; SD-6/SD-7 are documentation/UI-label
# only, noted in AUDIT-2026-09.md).
#
# This app has no test infrastructure and its whole engine lives in App.R
# alongside a Shiny `ui`/`server`. We evaluate ONLY the engine-function
# portion of App.R (everything before the `ui <- fluidPage(...)` line) in a
# fresh environment, the same technique the original read-only audit used --
# the Shiny UI is never loaded.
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
        warned && grepl("not a multiple of 4", warning_msg),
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

cat(sprintf("\n%d passed, %d failed (of %d)\n", pass_count, fail_count, pass_count + fail_count))
quit(status = if (fail_count > 0) 1 else 0)
