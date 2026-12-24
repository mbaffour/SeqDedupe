# Changelog

## 0.2.1 — December 2026 loop, round 3

- Numbers change: blank lines at the end of a FASTQ whose last record is cut off no longer matter. `@r1` / `ACGT` / `+` / `IIII` / `@r2` / `TT` followed by two blank lines gave 2 records in 0.1.1 (`TT` with no quality) and refused the file in 0.2.0; it now gives 1 record and a warning.
- Numbers change: a `.txt` or extensionless file whose first line (blank and `;` / `#` lines aside) starts with neither `>` nor `@` is refused. A four-read FASTQ in such a file, cut so that its first header line is missing, gave 2 invented records in 0.1.1. This also refuses a `.txt` FASTA with text above its first header, which 0.1.1 loaded (still open). A `.txt` file that starts with `>` is still read as FASTA, even when it is a FASTQ cut at a quality line (still open).
- Numbers change: a `.fastq` or `.fq` file (also gzipped) that does not start with `@` is refused, never read as FASTA. A four-read FASTQ cut so that it starts at the quality line `>1>AIIII` gave 2 invented records with no warning in 0.2.0; it is now refused (0.1.1 stopped with an R error). A FASTA file with a `.fastq` name is refused too: 0.2.0 loaded it, 0.1.1 did not.
- Error messages for a file that is not UTF-8 name the file again (0.2.0 showed only R's message).
- The figure, legend-key and legend-text controls appear once a file is loaded; before that the buttons gave a failed download.
- Two uploaded files can no longer end up with the same name in the audit trail (e.g. `a`, `a` and a file really called `a (2)`).
- Reading FASTQ is fast again: 400,000 reads (125 MB, no blank lines) read in 1.6 to 2.1 s, against 3.3 to 4.5 s in 0.1.1 and 4.5 to 7.9 s in 0.2.0 (three runs each, load average 50 to 80). A file with blank lines between records is still read record by record.

## 0.2.0 — December 2026 loop

- Numbers change: FASTQ output no longer invents quality scores. FASTA records used to be written with `I` (Q40) for every base; FASTQ output is now refused when a retained record has no quality, and "Auto" on a FASTA/FASTQ mix writes FASTA and says so.
- Numbers change: GC% of a sequence with no A/C/G/T/U is NA instead of 0 (`NNNN`, `SSSSWW`). With only Max GC set, such records used to pass; they are now removed, as they already were with Min GC set.
- A failed upload clears the previous data; reports and file names use the files that loaded.
- The format is read from the content (FASTQ named `.txt` or `.gz` was parsed as FASTA). FASTQ is read strictly (same rules as SeqSieve); blank lines no longer create fake reads. Parser warnings show on screen and in the run report.
- Numbers change: a blank line between FASTQ records no longer invents a read or loses real ones. For three four-line reads (`r1` `ACGT`/`IIII`; `r2` `TTTT`/`@III`; `r3` `GGGG`/`@@@@`) with one blank line after `r1`, 0.1.1 gave 2 records, `r1` and an invented `III` with sequence `@r3`; all 3 reads are now read.
- Spaces inside FASTQ quality lines are removed, as they already were from sequence lines: `II II` was written back with its space, now `IIII`.
- Numbers change: an indented header now starts a record and `;` / `#` comment lines are skipped; both used to be joined into the sequence above. For `>a` / `;note` / `ACGT` the sequence was `;noteACGT` (length 9) and is now `ACGT` (length 4). For `>a` / `ACGT` / `  >b` / `GGGG` the single record `ACGT>bGGGG` (length 10) is now two records of length 4.
- Two files with one name are both kept.
- Emptied number boxes mean "no filter"; a minimum above its maximum is rejected.
- Records with no sequence can be downloaded and are reported.
- Uploads up to 500 MB (was 5 MB).
- The duplicate-cluster summary is no longer quadratic: on this Mac, deduplication of 100,000 reads (50,000 clusters) took 94 to 297 s before, depending on machine load, and 2 to 4 s after.
- Reading FASTQ was slower in this version: records were checked one at a time, and quality lines were now searched for spaces as sequence lines already were (fixed in 0.2.1).
- A run whose filters remove every record says so and leaves no result cards (it used to add a "NULL output" message and NULL cards).
- Audit CSV gains `cluster_id`, `cluster_size`, `filter_reason`, `retained_header`, in input order. Cluster CSV gains `members_share_sequence`; header groups with different sequences are flagged.
- Length histogram: figure and legend-key downloads, legend text, place-key-on-figure switch, whole-number bins. The bars are now opaque, so the key shows exactly the colours in the figure.
- Run sits under Upload, says so when there is no file, and scrolls to the results.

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
