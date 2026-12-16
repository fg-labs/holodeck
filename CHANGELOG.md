# Changelog

All notable changes to holodeck are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `simulate --read-length` accepts two values to give R1 and R2 different lengths (e.g. `--read-length 150 100`); a single value still sets both. Each read's error-rate ramp spans its own length, the number of pairs simulated for `--coverage` accounts for both lengths, and the golden BAM soft-clips each mate's own adapter run. Two values are rejected with `--single-end`. A single value, or two equal values, produces the same output and seed as before.
- `eval-meth` scores a methylation caller's per-CpG bedGraph (MethylDackel
  `extract --mergeContext`, plain or gzipped) against the truth bedGraph from
  `simulate --cpg-truth-bedgraph`, or against the caller's own calls on the
  golden BAM to isolate the aligner. It reports truth, caller, matched, missed
  and spurious sites and calls, calls lost or gained at matched sites, the
  methylation bias, and call-weighted per-site Pearson r and RMSE, all from
  counts rather than the rounded rate.

### Changed

- In the library, `CpgTruthTally::record_mate` is replaced by
  `record_fragment`, which takes the whole fragment and the contig's
  haplotypes.

### Fixed

- `simulate --cpg-truth-bedgraph` now matches the golden BAM's `YM:Z` calls
  at every CpG, except for a read that starts inside a multi-base alternate
  allele (an insertion or a multi-base substitution), where the golden BAM's
  CIGAR aligns that read's first base to the variant's first reference
  position. It counts each fragment once per CpG where both mates cover it
  (it counted twice) and counts a bottom-strand read that starts on a CpG's
  G (it skipped it). MethylDackel on the golden BAM matches the truth at
  every CpG with no sequencing errors, full conversion and no variant at a
  CpG. The truth bedGraph for a given `--seed` changes accordingly; reads and
  the golden BAM do not.
- `methylate --vcf` no longer slows down in proportion to the number of
  variants on a contig. Each CpG's variant lookup scanned every variant on the
  contig; it now takes constant time, so run time is close to that of
  `methylate` without a VCF (on human chr22 with 42,000 variants, 87 s before
  and under 3 s after). Output is unchanged.
- `simulate` and `methylate` now tolerate VCFs that redeclare a header ID
  (e.g. `duplicate INFO ID: BREAKSIMLENGTH`). Such duplicates are common in
  files from upstream tools and are accepted by bcftools; holodeck drops the
  repeated definitions (keeping the first) instead of erroring. Compression is
  now detected from the file's magic bytes rather than its extension, so the
  variant reader also accepts plain-gzip and extension-less inputs.
- `mutate` and `methylate` now choose VCF output compression from the file
  extension: `.gz`/`.bgz` paths are BGZF-compressed, everything else is plain
  text. Previously `mutate` always wrote uncompressed text (so a `*.vcf.gz`
  output was rejected by `simulate` with an opaque BGZF error) and `methylate`
  always wrote BGZF (so a `*.vcf` output was a BGZF stream the reader treated as
  plain text). Both now round-trip through `simulate`/`methylate` regardless of
  name.
- A reference FASTA without a `.fai` index now fails with an error that names
  the missing index and the `samtools faidx` command that creates it, instead
  of `Failed to open indexed FASTA: ref.fa` followed by `No such file or
  directory`, which read as though the FASTA itself were missing. A missing
  FASTA is likewise reported by name.

## [0.3.0] - 2026-06-13

### Added

- End-to-end methylation simulation as two composable steps. The new
  `methylate` subcommand scans every CpG in the reference (after applying any
  VCF variants) and writes per-haplotype, per-strand methylation truth as
  `MT`/`MB` FORMAT fields, using a context-aware, spatially correlated model:
  CpGs are classified de novo into island / shore / open-sea (Gardiner-Garden)
  with per-context target rates and correlation lengths, walked by a two-state
  Markov chain so methylation forms realistic autocorrelated runs. Methylation
  is symmetric by default with a low sporadic hemimethylation rate, and
  per-haplotype draws yield allele-specific methylation.
- `simulate --methylation-mode` applies EM-seq/bisulfite (unmethylated C->T) or
  TAPS (methylated C->T) conversion when the input VCF carries `MT`/`MB` truth,
  including a bimodal per-molecule conversion-failure model.
- Golden BAM now emits Bismark-compatible methylation tags (`XG`/`XR`/`XM`/`NM`/`MD`)
  plus holodeck truth tags (`YM`/`YS`/`cf`), so the perfect-truth BAM drops
  straight into Bismark / MethylDackel / IGV.
- Methylation truth outputs: `--cpg-truth-bedgraph` (coverage-weighted, from the
  reads that covered each CpG) and a closed-form population-fraction bedGraph,
  both in MethylDackel `extract` format.

## [0.2.1] - 2026-05-01

### Changed

- Non-ACGT bases in the reference FASTA are now resolved to a concrete base
  (e.g. `N`->`ACGT`, `R`->`AG`) when simulating reads, in a way that keeps the
  base identifiable, rather than passed through unchecked.
- Lowered the default `simulate --max-n-frac` to `0.02`; reads or read pairs are
  rejected when any read exceeds this fraction of ambiguous bases.

### Fixed

- Use absolute URLs for logo images in the README.

## [0.2.0] - 2026-04-22

### Added

- Source fragment length is now encoded in read names.

### Changed

- The read-name field separator changed from `:` to `::` to cleanly handle
  contig names containing single colons (e.g. HLA alleles).

## [0.1.0] - 2026-04-22

### Added

- First release of holodeck, an NGS read simulator.

[unreleased]: https://github.com/fg-labs/holodeck/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/fg-labs/holodeck/compare/v0.2.1...v0.3.0
[0.2.1]: https://github.com/fg-labs/holodeck/compare/v0.2.0...v0.2.1
[0.2.0]: https://github.com/fg-labs/holodeck/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/fg-labs/holodeck/releases/tag/v0.1.0
