# Changelog

## 0.1.1 — 2026-09 audit fixes

Fixes from the September 2026 sequence-utilities audit (SD-1 through SD-8;
see `AUDIT-2026-09.md` for the full disposition of every finding):

- `detect_seq_type`'s character class `"[\\-\\.\\*NnXx]"` did not strip `-`
  (a backslash inside a bracket expression is not an escape in R's default
  TRE regex), so ordinary gapped/aligned nucleotide FASTA was misclassified
  as protein. Fixed to `"[-.*NnXx]"`. (SD-1)
- `parse_fasta` and `parse_fastq` now strip internal/trailing whitespace
  from each sequence line before concatenation, so wrapped FASTA lines
  carrying stray spaces (common after Word/Excel/copy-paste) no longer
  inflate `seq_length`, deflate `gc_content`, or change the dedup hash and
  cause an otherwise-identical duplicate to be missed. (SD-2)
- Replaced the placeholder `LICENSE` (a 64-line stub whose sections 2-17
  were a bracketed summary, not the actual terms) with the verbatim
  AGPL-3.0 text, matching the license the README has always asserted. (SD-3)
- GC% is now computed over unambiguous bases (A/C/G/T/U) rather than raw
  sequence length, so gaps and Ns no longer deflate the reported GC% and
  silently skew the pre-dedup GC filter. The convention is now documented
  in the GC filter's UI help text and in the run report. (SD-4)
- `parse_fastq` now detects a truncated final record (line count not a
  multiple of 4), warns, and drops the incomplete trailing record instead
  of silently reading it in with `NA` sequence/quality. (SD-5)
- Renamed the "By header" dedup option to "By full header" and documented
  in the README that it keys on the entire header line (not just the ID,
  unlike SeqSieve's `id` mode). No behavior change. (SD-6)
- Added a "Related Tools" section to the README cross-referencing SeqSieve
  (the JS/browser sibling tool in this collection). (SD-7)
- `detect_seq_type` no longer counts IUPAC nucleotide ambiguity codes
  (R/Y/S/W/K/M/B/D/H/V) as evidence of protein, so ordinary consensus or
  primer-degenerate nucleotide sequence with >5% ambiguity codes is no
  longer misclassified as protein. (SD-8)

Also added `tests/run_tests.R`, a runnable regression suite covering all of
the above (`Rscript tests/run_tests.R`).

## 0.1.0

Initial release.
