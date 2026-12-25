# SeqDedupe

**Lightweight sequence deduplication and preprocessing for wet-lab biologists.**

SeqDedupe is an R Shiny application that removes duplicate sequences from FASTA and FASTQ files — both nucleotide and protein — with full transparency. It shows you exactly what was kept, what was removed, and why. Designed for biologists who need clean, auditable sequence data before downstream analysis.

## Why SeqDedupe?

Most deduplication happens via command-line tools (`seqkit rmdup`, `awk`, CD-HIT). These work, but they're opaque — you get an output file with no explanation of what changed.

SeqDedupe gives you:

- A **stepwise pipeline summary** showing exactly how many sequences were removed at each stage
- **Duplicate cluster reports** identifying which sequences matched and which was retained
- A **full audit trail** tagging every input sequence as retained, filtered, or removed
- A **reproducibility report** with parameters, versions, and timestamps for your lab notebook

## Features

- **FASTA and FASTQ support** — reads `.fasta`, `.fa`, `.fna`, `.faa`, `.fas`, `.fastq`, `.fq`, `.txt` and `.gz`; the format comes from the content, except that a `.fastq` / `.fq` file must start with `@`; quality scores are preserved and never made up
- **Nucleotide and protein sequences** — auto-detects sequence type; adapts filters (GC% for DNA, X-count for protein) and labels (bp vs aa) accordingly
- **Multi-file upload** — merge and deduplicate across multiple files
- **Pre-deduplication filtering** — min/max length, GC% range (nucleotide), max N/X count, ambiguous residue threshold
- **Hash-based deduplication** — MD5 hashing for efficient O(n) comparison; deduplicate by sequence, header, or both
- **Before/after visualization** — overlaid length distribution histograms, downloadable (PNG, PDF, SVG where the R installation can write it) with a matching legend key, legend text and a place-key-on-figure switch
- **Four downloadable outputs** — deduplicated sequences, audit CSV, cluster CSV, run report
- **No Bioconductor dependency** — pure base R + three CRAN packages

## Installation

```r
# Install dependencies
install.packages(c("shiny", "DT", "digest", "ggplot2"))

# Clone and run
# git clone https://github.com/mbaffour/seqdedupe.git
# cd seqdedupe
shiny::runApp("App.R")
```

### Requirements

- R >= 4.0
- Packages: `shiny`, `DT`, `digest`, `ggplot2`

> The app checks that these packages are installed at startup and stops with a
> clear message if any are missing — it does **not** auto-install them. This
> keeps it safe to run under Shiny Server, Docker, and CI. Install the packages
> with the `install.packages(...)` command above before launching.

## Quick Start

1. Launch the app: `shiny::runApp("App.R")`
2. Upload one or more FASTA/FASTQ files (an example file is included in `inst/extdata/`)
3. Set filter thresholds (or leave defaults for deduplication only)
4. Click **Run Pipeline**
5. Review the stepwise summary, duplicate clusters, and audit trail
6. Download your cleaned sequences and reports

### Example

```r
# Try with the included test files
shiny::runApp("App.R")
# Upload inst/extdata/example.fasta (nucleotide)
#   12 sequences: 3 duplicates, 1 short junk, 1 ambiguous
# Or upload inst/extdata/example_protein.fasta (protein)
#   8 sequences: 2 duplicates, 1 ambiguous (X-rich), 1 short peptide
```

## Pipeline

```
Input sequences (nucleotide or protein)
    │
    ├── Length filter (min/max bp or aa)
    ├── GC content filter (nucleotide only)
    ├── N/X count filter (N for DNA, X for protein)
    ├── Ambiguous residue filter (max %)
    │
    └── Hash-based deduplication
            │
            ├── By sequence identity (default)
            ├── By full header identity
            └── By both
            
Output: deduplicated sequences + reports
```

> "By full header" keys on the **entire** header line, including the
> description after the ID — two records with the same ID but different
> descriptions (e.g. `>seq1 descA` vs `>seq1 descB`) are treated as distinct.
> This differs from SeqSieve's `id` mode, which keys on only the first
> whitespace-delimited token.

## Input rules

- A `.fastq` or `.fq` file (also gzipped) that does not start with `@` is refused, never read as FASTA.
- FASTQ must be four lines per record. Blank lines between records are skipped. A wrong header or `+` line, or a sequence and quality of different lengths (including wrapped FASTQ), refuses that file with the line number; an incomplete last record is dropped with a warning.
- FASTA lines starting with `;` or `#` are skipped with a warning. So is text before the first header in a FASTA-named file (`.fasta`, `.fa`, `.fna`, `.faa`, `.fas`, `.ffn`); a `.txt` or other file must start with `>` or `@`.
- FASTQ output needs a quality string for every retained record. With FASTA and FASTQ mixed, "Auto" writes FASTA and says the qualities are dropped.
- GC% is undefined (NA) for a sequence with no A/C/G/T/U. Such records pass while the GC filter is off and are removed once a GC bound is set.
- "Ambiguous" means any character other than A/C/G/T/U (nucleotide) or the 20 amino acids (protein); gaps count.

## Outputs

| File | Description |
|------|-------------|
| `*_deduped.fasta` | Clean, deduplicated sequences |
| `*_audit.csv` | Every input sequence, in input order: status (retained / removed_duplicate / filtered), cluster, filter reason and the retained header |
| `*_clusters.csv` | Duplicate groups with retained header, removed members and whether they share a sequence |
| `*_seqdedupe_report.txt` | Full reproducibility report: parameters, versions, stepwise counts |

## Use Cases

- **Phage genome curation** — clean redundant sequences from isolation campaigns
- **Amplicon preprocessing** — remove short junk and exact duplicates before analysis
- **Protein database building** — deduplicate proteome FASTA files before annotation or HMM searches
- **Database building** — deduplicate before submitting to repositories
- **Assembly QC** — filter and deduplicate contigs before annotation
- **Teaching** — visual, interactive tool for demonstrating sequence preprocessing concepts

## Limitations

- Exact-match deduplication only (no identity thresholds / clustering)
- In-memory processing; uploads are limited to 500 MB (set `SEQDEDUPE_MAX_UPLOAD_MB` to change it). For larger files use `seqkit rmdup` or CD-HIT
- Single-threaded R — large datasets (>100k sequences) may take a minute

## Related Tools

[SeqSieve](https://github.com/mbaffour/seqsieve) is the browser-based sibling of this tool. Neither supersedes the other: pick SeqDedupe for pre-deduplication QC filters and multi-file merge; pick SeqSieve for reverse-complement matching, richer provenance exports, or a no-install workflow.

## How SeqSieve and SeqDedupe compare

Checked on the same seeded inputs (400 FASTA records and 400 FASTQ reads, first occurrence, defaults): sequence grouping is identical record for record (183 FASTA groups, 115 FASTQ groups).

| | SeqSieve (browser) | SeqDedupe (R Shiny) |
|---|---|---|
| Identifier grouping | "By sequence ID": the first word of the header | "By full header": the whole header line (313 groups against SeqSieve's 203 on the FASTA test set) |
| Combined grouping | "By full record": first word + sequence | "By both": whole header + sequence |
| Reverse complement | optional, off by default | not supported |
| Letter case | ignored by default | ignored by default |
| Internal whitespace | removed by default (and not exported) | always removed |
| Gaps (`-`, `.`) | kept by default; can be removed | kept |
| U and T | different letters | different letters |
| `;` and `#` comment lines in FASTA | skipped with a warning | skipped with a warning |
| FASTQ | strict four-line records; a damaged or wrapped file is refused, an incomplete last record is dropped with a warning | same rules |
| Gzip | single-member files only | any gzip file |
| FASTA export | header plus ` count=N`, wrapped at 60 by default | header unchanged, wrapped at 80 by default |
| Representative | five rules | first or last occurrence |
| Pre-filters and multi-file merge | no | yes |

## Roadmap

- [ ] Identity-threshold deduplication (e.g., 99% similarity)
- [ ] Reverse complement awareness
- [ ] R package with CLI interface
- [ ] Shiny Server / Docker deployment
- [ ] Batch processing mode

## Citation

If you use SeqDedupe in your work, please cite:

```
SeqDedupe v0.2.1
https://github.com/mbaffour/seqdedupe
```

## License

[GNU Affero General Public License v3 (AGPL-3.0)](LICENSE)
