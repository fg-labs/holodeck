//! Per-CpG ground-truth methylation tally and bedGraph writer.
//!
//! Counts, per reference CpG site, how many simulated fragments "called"
//! the site as methylated vs unmethylated based on the simulator's
//! per-haplotype, per-strand methylation bitmap. The output has the columns
//! of [MethylDackel]'s `extract` CpG `.bedGraph`:
//!
//! ```text
//! track type="bedGraph" description="..."
//! chrom  start  end  rate(0-100)  n_methylated  n_unmethylated
//! ```
//!
//! with one row per CpG, one base wide at its top-strand C. MethylDackel's
//! `--mergeContext` rows span both bases of the CpG and its per-strand rows
//! key bottom-strand calls at the G, so compare against MethylDackel output
//! by CpG start, not by whole row.
//!
//! [MethylDackel]: https://github.com/dpryan79/MethylDackel
//!
//! # Counting model
//!
//! Each simulated fragment contributes at most one call per CpG:
//!
//! - For every reference CpG (top-strand `CG` dinucleotide at top positions
//!   `(p, p+1)`) whose strand-specific C either mate covers:
//!     - **CT (top-strand-derived) fragments** carry top-strand chemistry;
//!       the call is `top[hap_pos_for(p)]`.
//!     - **GA (bottom-strand-derived) fragments** carry bottom-strand
//!       chemistry; the call is `bottom[hap_pos_for(p+1)]`.
//! - The call increments `n_methylated` (bit set) or `n_unmethylated` (bit
//!   clear).
//!
//! Both R1 and R2 of a directional pair derive from the same source-strand
//! chemistry, so where both mates cover a CpG they make the same call, and
//! it is counted once. MethylDackel's own overlap handling also counts such a
//! fragment once when the mates agree; where they disagree at equal base
//! quality (a sequencing error in one mate) it drops both.
//!
//! The truth makes the same call at every CpG as the golden BAM's `YM:Z`,
//! including where a variant changes a CpG on the fragment's haplotype: a
//! reference CpG whose C a variant replaced has no methylation bit set, so it
//! is called unmethylated, and one whose C is deleted gets no call. Without
//! sequencing errors, with full conversion and with no variant at a CpG,
//! MethylDackel on the golden BAM matches the truth at every CpG.
//!
//! Calls are made against the per-haplotype methylation bitmap, not the
//! post-conversion sequenced base. So the truth reflects the simulator's
//! biological intent and is unaffected by `--methylation-conversion-rate`
//! (chemistry inefficiency) or sequencing errors — useful precisely because
//! it lets a downstream evaluator measure how much of the alignment-tool
//! disagreement is due to chemistry/error noise vs alignment failure.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};

use crate::fragment::Fragment;
use crate::haplotype::Haplotype;
use crate::meth::ContigMethylation;
use crate::read::mate_genomic_range;
use crate::sequence_dict::SequenceDictionary;

/// Per-(contig, top-C reference position) tally of methylated vs unmethylated
/// calls. Indexed by `(contig_index, ref_pos_of_top_C)`; the implied bedGraph
/// `end` is `ref_pos + 1` (matches MethylDackel).
#[derive(Debug, Default)]
pub struct CpgTruthTally {
    counts: HashMap<(usize, u32), (u32, u32)>,
}

impl CpgTruthTally {
    /// Empty tally.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of distinct CpG sites with at least one call. Test-only.
    #[cfg(test)]
    #[must_use]
    pub(crate) fn len(&self) -> usize {
        self.counts.len()
    }

    /// Look up the (n_methylated, n_unmethylated) tuple for a given site.
    /// Test-only.
    #[cfg(test)]
    #[must_use]
    pub(crate) fn get(&self, contig_idx: usize, ref_pos: u32) -> Option<(u32, u32)> {
        self.counts.get(&(contig_idx, ref_pos)).copied()
    }

    /// Record one fragment's contribution: each CpG whose strand-specific C
    /// either mate covers is counted once.
    ///
    /// `r1_length` and `r2_length` are the mates' read lengths; each mate's
    /// genomic bases are found as [`crate::read::mate_genomic_range`] finds
    /// them. Pass `None` for `r2_length` when the fragment has a single mate.
    /// `ref_cpgs` is the sorted list of top-C reference CpG positions for the
    /// contig, and `haplotypes` the contig's haplotypes, of which the
    /// fragment's `haplotype_index` is the one it was sampled from. The
    /// fragment's strand distinguishes CT (top-strand-derived) from GA
    /// (bottom-strand-derived) fragments.
    ///
    /// The call is `top[hap_position_for(p)]` for CT fragments and
    /// `bottom[hap_position_for(p+1)]` for GA fragments.
    ///
    /// # Panics
    ///
    /// Panics if the fragment's `haplotype_index` is out of range for
    /// `haplotypes` or `methylation`.
    #[expect(clippy::too_many_arguments, reason = "the fragment's mates, CpGs and truth tables")]
    pub fn record_fragment(
        &mut self,
        contig_idx: usize,
        fragment: &Fragment,
        r1_length: usize,
        r2_length: Option<usize>,
        ref_cpgs: &[u32],
        methylation: &ContigMethylation,
        haplotypes: &[Haplotype],
    ) {
        let positions = &fragment.ref_positions;
        let (Some(&first), Some(&last)) = (positions.first(), positions.last()) else {
            return;
        };
        let is_forward = fragment.is_forward;
        let r1 = mate_genomic_range(positions.len(), r1_length, !is_forward);
        let r2 = r2_length.map(|len| mate_genomic_range(positions.len(), len, is_forward));
        let table = methylation.table_for(fragment.haplotype_index);
        let haplotype = &haplotypes[fragment.haplotype_index];

        // The CpGs whose strand-specific C may lie in the fragment: a CT
        // fragment calls the C at p, a GA fragment the bottom-strand C at
        // p + 1, so a GA fragment starting on a CpG's G still calls it.
        let lo = ref_cpgs.partition_point(|&p| p + 1 < first);
        let hi = ref_cpgs.partition_point(|&p| p <= last);
        for &site_p in &ref_cpgs[lo..hi] {
            let covered_pos = if is_forward { site_p } else { site_p + 1 };
            // The fragment base at the strand-specific C: absent when the C
            // lies outside the fragment or is deleted on this haplotype. A
            // multi-base alternate allele maps all its bases to the variant's
            // first position, the first of them (an insertion's anchor)
            // carrying the call.
            let idx = positions.partition_point(|&p| p < covered_pos);
            if positions.get(idx) != Some(&covered_pos) {
                continue;
            }
            // Counted once if either mate reads that base.
            if !r1.contains(&idx) && !r2.as_ref().is_some_and(|r2| r2.contains(&idx)) {
                continue;
            }
            let hap_pos = haplotype.hap_position_for(covered_pos);
            let is_meth = table.is_methylated(hap_pos, !is_forward);
            let entry = self.counts.entry((contig_idx, site_p)).or_insert((0, 0));
            if is_meth {
                entry.0 = entry.0.saturating_add(1);
            } else {
                entry.1 = entry.1.saturating_add(1);
            }
        }
    }

    /// Write the tally to `path` as a MethylDackel-format CpG bedGraph.
    ///
    /// Format (tab-separated): `chrom  start  end  rate  n_meth  n_unmeth`,
    /// preceded by a `track` header line. Sites are emitted in (contig
    /// index, reference position) order. `rate` is the integer percentage
    /// `round(100 * n_meth / (n_meth + n_unmeth))`. Sites with zero total
    /// coverage are skipped (they would not appear in MethylDackel's output
    /// either).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created, if a contig index
    /// in the tally is missing from `dict`, or if any I/O write fails.
    pub fn write_bedgraph(&self, dict: &SequenceDictionary, path: &Path) -> Result<()> {
        let file = File::create(path)
            .with_context(|| format!("creating CpG truth bedGraph: {}", path.display()))?;
        let mut w = BufWriter::new(file);
        writeln!(
            w,
            "track type=\"bedGraph\" description=\"holodeck CpG truth (per-haplotype methylation calls per simulated fragment)\""
        )?;
        let mut sorted: Vec<((usize, u32), (u32, u32))> =
            self.counts.iter().map(|(k, v)| (*k, *v)).collect();
        sorted.sort_by_key(|&(k, _)| k);
        for ((contig_idx, p), (n_meth, n_unmeth)) in sorted {
            let total = n_meth + n_unmeth;
            if total == 0 {
                continue;
            }
            let rate = ((f64::from(n_meth) / f64::from(total)) * 100.0).round();
            #[expect(clippy::cast_possible_truncation, reason = "rate is in [0, 100]")]
            #[expect(clippy::cast_sign_loss, reason = "rate is non-negative")]
            let rate = rate as u32;
            let contig_name = dict
                .get_by_index(contig_idx)
                .with_context(|| format!("missing contig index {contig_idx} in dictionary"))?
                .name();
            writeln!(w, "{contig_name}\t{p}\t{}\t{rate}\t{n_meth}\t{n_unmeth}", p + 1)?;
        }
        w.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use rand::SeedableRng;
    use rand::rngs::SmallRng;

    use super::*;
    use crate::haplotype::build_haplotypes;
    use crate::meth::{ContigMethylation, MethylationTable};

    /// Build a single-haplotype `ContigMethylation` with a manually-set
    /// bitmap, for tests that need precise control over the methylation
    /// state without depending on `from_haplotypes`'s RNG.
    fn cm_with_top(top_meth_positions: &[u32], len: usize) -> ContigMethylation {
        let mut table = MethylationTable::empty(len);
        for &p in top_meth_positions {
            table.set_top(p as usize, true);
        }
        ContigMethylation::from_tables(vec![table])
    }

    fn cm_with_bottom(bottom_meth_positions: &[u32], len: usize) -> ContigMethylation {
        let mut table = MethylationTable::empty(len);
        for &p in bottom_meth_positions {
            table.set_bottom(p as usize, true);
        }
        ContigMethylation::from_tables(vec![table])
    }

    /// All-reference haplotype (no variants) so haplotype coords == reference coords.
    fn ref_haplotype() -> crate::haplotype::Haplotype {
        let haps = build_haplotypes(&[], 1, &mut SmallRng::seed_from_u64(0));
        haps.into_iter().next().unwrap()
    }

    /// Reference with CpGs at 1, 5 and 9.
    const REF: &[u8] = b"ACGTACGTACGT";

    /// A fragment of [`REF`] over reference positions `start..end`, sampled
    /// from haplotype 0 on the given strand.
    fn fragment(start: u32, end: u32, is_forward: bool) -> Fragment {
        Fragment {
            bases: REF[start as usize..end as usize].to_vec(),
            ref_positions: (start..end).collect(),
            ref_start: start,
            hap_start: start,
            is_forward,
            haplotype_index: 0,
        }
    }

    #[test]
    fn test_record_single_mate_ct_fragment_methylated_top() {
        // Mate covers [0, 6]. CT fragment: tally top[hap_pos] at sites 1 and 5.
        // Bitmap: top[1]=true, top[5]=false.
        let cm = cm_with_top(&[1], 7);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(0, 7, true),
            7,
            None,
            &[1, 5],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)), "site 1 → 1 meth");
        assert_eq!(tally.get(0, 5), Some((0, 1)), "site 5 → 1 unmeth");
        assert_eq!(tally.len(), 2);
    }

    #[test]
    fn test_record_single_mate_ga_fragment_methylated_bottom() {
        // GA fragment: queries bottom[site_p + 1].
        // Bitmap: bottom[2]=true (covers site_p=1), bottom[6]=false (covers site_p=5).
        let cm = cm_with_bottom(&[2], 7);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(0, 7, false),
            7,
            None,
            &[1, 5],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)), "site 1 (GA) → 1 meth");
        assert_eq!(tally.get(0, 5), Some((0, 1)), "site 5 (GA) → 1 unmeth");
    }

    #[test]
    fn test_record_single_mate_only_counts_cpgs_in_span() {
        // Mate covers [3, 6] only: CpG 1 is out of range, CpG 5 in range.
        let cm = cm_with_top(&[5], 10);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(3, 7, true),
            4,
            None,
            &[1, 5],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), None, "out-of-span CpG must not be tallied");
        assert_eq!(tally.get(0, 5), Some((1, 0)));
    }

    #[test]
    fn test_record_single_mate_ga_excludes_site_when_bottom_c_falls_outside_span() {
        // GA fragment: site_p=5 has its bottom-C at top-pos 6. The mate spans
        // [3, 5], so the bottom-C is not covered.
        let cm = cm_with_bottom(&[6], 10);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(3, 6, false),
            3,
            None,
            &[5],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 5), None);
    }

    #[test]
    fn test_record_single_mate_ga_counts_site_when_mate_starts_on_the_g() {
        // CpG at 1 (C) / 2 (G). The GA mate starts at 2, so it carries the
        // bottom-strand call at the G even though the top-strand C is outside.
        let cm = cm_with_bottom(&[2], 7);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(2, 7, false),
            5,
            None,
            &[1, 5],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)));
        assert_eq!(tally.get(0, 5), Some((0, 1)));
    }

    #[test]
    fn test_record_single_mate_ct_skips_site_when_mate_starts_on_the_g() {
        // A CT mate starting at the G does not cover the top-strand C.
        let cm = cm_with_top(&[1], 7);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(2, 7, true),
            5,
            None,
            &[1, 5],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), None);
        assert_eq!(tally.get(0, 5), Some((0, 1)));
    }

    #[test]
    fn test_record_single_mate_aggregates_multiple_calls_at_same_site() {
        let cm = cm_with_top(&[1], 7);
        let hap = ref_haplotype();
        let frag = fragment(0, 7, true);
        let mut tally = CpgTruthTally::new();
        for _ in 0..3 {
            tally.record_fragment(0, &frag, 7, None, &[1], &cm, std::slice::from_ref(&hap));
        }

        assert_eq!(tally.get(0, 1), Some((3, 0)), "three meth calls aggregate to 3/0");
    }

    #[test]
    fn test_record_fragment_counts_overlapping_mates_once() {
        // R1 covers [0, 6] and R2 [4, 10]: both cover CpG 5; only R1 covers
        // CpG 1 and only R2 covers 9.
        let cm = cm_with_top(&[1, 5, 9], 11);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(0, 11, true),
            7,
            Some(7),
            &[1, 5, 9],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)));
        assert_eq!(tally.get(0, 5), Some((1, 0)), "overlap must be counted once");
        assert_eq!(tally.get(0, 9), Some((1, 0)));
    }

    #[test]
    fn test_record_fragment_fully_overlapping_mates_count_once() {
        // A fragment no longer than the read length: both mates span it all.
        let cm = cm_with_bottom(&[2], 7);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(0, 7, false),
            150,
            Some(150),
            &[1, 5],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)));
        assert_eq!(tally.get(0, 5), Some((0, 1)));
    }

    #[test]
    fn test_record_fragment_counts_disjoint_mates_separately() {
        // R1 covers [0, 3] and R2 [8, 11]; CpG 5 lies in the gap between them.
        let cm = cm_with_top(&[1], 12);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(0, 12, true),
            4,
            Some(4),
            &[1, 5, 9],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)));
        assert_eq!(tally.get(0, 5), None, "no mate reads the gap");
        assert_eq!(tally.get(0, 9), Some((0, 1)));
    }

    #[test]
    fn test_record_fragment_ct_mates_of_unequal_length_take_their_own_ends() {
        // CT fragment: R1 reads the left 3 bases [0, 2], R2 the right 6 [6, 11].
        // CpG 1 is R1's, 9 is R2's and 5 (C at 5) neither's.
        let cm = cm_with_top(&[1, 9], 12);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(0, 12, true),
            3,
            Some(6),
            &[1, 5, 9],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)));
        assert_eq!(tally.get(0, 5), None);
        assert_eq!(tally.get(0, 9), Some((1, 0)));
    }

    #[test]
    fn test_record_fragment_ga_mates_of_unequal_length_take_their_own_ends() {
        // GA fragment: R1 reads the right 3 bases [9, 11], R2 the left 6
        // [0, 5]. The bottom-strand calls sit on the Gs at 2, 6 and 10: 2 is
        // R2's, 10 is R1's and 6 neither's.
        let cm = cm_with_bottom(&[2, 10], 12);
        let hap = ref_haplotype();
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(
            0,
            &fragment(0, 12, false),
            3,
            Some(6),
            &[1, 5, 9],
            &cm,
            std::slice::from_ref(&hap),
        );

        assert_eq!(tally.get(0, 1), Some((1, 0)));
        assert_eq!(tally.get(0, 5), None);
        assert_eq!(tally.get(0, 9), Some((1, 0)));
    }

    #[test]
    fn test_record_calls_the_anchor_not_an_inserted_base() {
        // An insertion after the C at 1, as below; the mate reads only the
        // first two fragment bases, the A at 0 and the anchor C. The call is
        // the anchor's, so the mate makes it.
        let cm = cm_with_top(&[1], 8);
        let hap = ref_haplotype();
        let frag = Fragment {
            bases: b"ACAGTACG".to_vec(),
            ref_positions: vec![0, 1, 1, 2, 3, 4, 5, 6],
            ref_start: 0,
            hap_start: 0,
            is_forward: true,
            haplotype_index: 0,
        };
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(0, &frag, 2, None, &[1, 5], &cm, std::slice::from_ref(&hap));

        assert_eq!(tally.get(0, 1), Some((1, 0)));
        assert_eq!(tally.get(0, 5), None);
    }

    #[test]
    fn test_record_reads_the_anchor_base_of_an_insertion() {
        // An insertion after the C at 1: the anchor C maps to 1 first, then
        // the inserted A also maps to 1.
        let cm = cm_with_top(&[1], 8);
        let hap = ref_haplotype();
        let frag = Fragment {
            bases: b"ACAGTACG".to_vec(),
            ref_positions: vec![0, 1, 1, 2, 3, 4, 5, 6],
            ref_start: 0,
            hap_start: 0,
            is_forward: true,
            haplotype_index: 0,
        };
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(0, &frag, 8, None, &[1, 5], &cm, std::slice::from_ref(&hap));

        assert_eq!(tally.get(0, 1), Some((1, 0)));
    }

    #[test]
    fn test_record_skips_the_anchor_for_a_mate_starting_inside_its_insertion() {
        // CT fragment with two bases inserted after the C at 1. R1 reads only
        // base 0; R2 starts on the first inserted base, so neither reads the
        // anchor C, as in the golden BAM's leading insertion.
        let cm = cm_with_top(&[1, 5], 9);
        let hap = ref_haplotype();
        let frag = Fragment {
            bases: b"ACAAGTACG".to_vec(),
            ref_positions: vec![0, 1, 1, 1, 2, 3, 4, 5, 6],
            ref_start: 0,
            hap_start: 0,
            is_forward: true,
            haplotype_index: 0,
        };
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(0, &frag, 1, Some(7), &[1, 5], &cm, std::slice::from_ref(&hap));

        assert_eq!(tally.get(0, 1), None);
        assert_eq!(tally.get(0, 5), Some((1, 0)));
    }

    #[test]
    fn test_record_skips_cpg_whose_c_is_deleted() {
        // Reference position 1 is deleted on this haplotype.
        let cm = cm_with_top(&[1], 7);
        let hap = ref_haplotype();
        let frag = Fragment {
            bases: b"AGTACG".to_vec(),
            ref_positions: vec![0, 2, 3, 4, 5, 6],
            ref_start: 0,
            hap_start: 0,
            is_forward: true,
            haplotype_index: 0,
        };
        let mut tally = CpgTruthTally::new();
        tally.record_fragment(0, &frag, 6, None, &[1, 5], &cm, std::slice::from_ref(&hap));

        assert_eq!(tally.get(0, 1), None);
        assert_eq!(tally.get(0, 5), Some((0, 1)));
    }

    #[test]
    fn test_write_bedgraph_format() {
        // Build a tally with two sites and write to a temp file. Verify the
        // exact MethylDackel-format output.
        let mut tally = CpgTruthTally::new();
        tally.counts.insert((0, 1), (3, 1));
        tally.counts.insert((0, 5), (0, 4));

        let dict =
            SequenceDictionary::from_entries(vec![crate::sequence_dict::SequenceMetadata::new(
                0,
                "chr1".to_string(),
                100,
            )]);

        let tmp =
            std::env::temp_dir().join(format!("holodeck_cpgtruth_{}.bedGraph", std::process::id()));
        tally.write_bedgraph(&dict, &tmp).unwrap();

        let written = std::fs::read_to_string(&tmp).unwrap();
        std::fs::remove_file(&tmp).ok();

        let lines: Vec<&str> = written.lines().collect();
        assert_eq!(lines.len(), 3, "header + 2 data rows");
        assert!(lines[0].starts_with("track "), "first line must be a bedGraph track header");
        // Site at p=1: rate = round(100 * 3/4) = 75.
        assert_eq!(lines[1], "chr1\t1\t2\t75\t3\t1");
        // Site at p=5: rate = round(100 * 0/4) = 0.
        assert_eq!(lines[2], "chr1\t5\t6\t0\t0\t4");
    }
}
