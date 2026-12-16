//! Methylation-call evaluation command.
//!
//! `eval-meth` scores a methylation caller's per-CpG calls (for example
//! MethylDackel `extract --mergeContext` run on the aligned simulated reads)
//! against the truth bedGraph written by `simulate --cpg-truth-bedgraph`. It
//! evaluates the caller's output rather than the alignments, so it is
//! independent of the aligner's tag conventions and works for any aligner
//! whose output a caller can read.
//!
//! Both inputs are MethylDackel-format CpG bedGraphs
//! (`chrom start end rate n_methylated n_unmethylated`), plain or gzipped,
//! with one row per CpG keyed at its top-strand C. Caller rows must span both
//! bases of the CpG, as `MethylDackel extract --mergeContext` writes them; a
//! per-strand caller file is rejected. Truth rows may span the C (as
//! `simulate` writes them) or both bases, so a caller's calls on the golden
//! BAM can serve as the truth for the same caller on aligned reads. A caller
//! row matches the truth site at its start, so every count is a count of CpG
//! sites.
//!
//! Scoring compares counts, not the rounded `rate` column: each truth site's
//! level is `n_methylated / (n_methylated + n_unmethylated)`, and the caller's
//! level is computed the same way from its counts.
//!
//! `pearson_r` and `rmse` weight each site by its number of caller calls, and
//! take only sites with at least `--min-calls` calls. `bias` weights each call
//! equally over every matched site.
//!
//! Memory is about 20 bytes per covered truth CpG, plus about 10 bytes per
//! caller CpG with no truth CpG; it does not grow with read count or depth.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use clap::Parser;

use super::command::{Command, output_path};
use super::common::OutputPrefixOptions;

/// Evaluate a methylation caller's per-CpG calls against simulated truth.
///
/// Compares a caller's CpG bedGraph (MethylDackel `extract --mergeContext`
/// format, one row per CpG) against the truth bedGraph from
/// `simulate --cpg-truth-bedgraph`. Reports truth and caller sites and calls,
/// the truth sites the caller missed and the caller sites with no truth, the
/// methylated-call total against the total the truth predicts for the same
/// calls and the resulting methylation bias, and the call-weighted per-site
/// Pearson correlation and RMSE.
///
/// Run the caller at more than one minimum MAPQ (MethylDackel `-q`) and
/// evaluate each to see how a MAPQ filter changes coverage and methylation
/// bias.
#[derive(Parser, Debug)]
#[command(after_long_help = "EXAMPLES:\n  \
    MethylDackel extract --mergeContext -q 10 -o calls ref.fa aligned.sorted.bam\n  \
    holodeck eval-meth --calls calls_CpG.bedGraph \\\n    \
    --cpg-truth-bedgraph sim.cpg-truth.bedGraph -o eval_meth")]
pub struct EvalMeth {
    /// Caller's per-CpG bedGraph, one row per CpG (MethylDackel
    /// `extract --mergeContext`).
    #[arg(long, value_name = "BEDGRAPH")]
    pub calls: PathBuf,

    /// Truth bedGraph: from `simulate --cpg-truth-bedgraph`, or the same
    /// caller's merged calls on the golden BAM to measure the aligner alone.
    #[arg(long, value_name = "BEDGRAPH")]
    pub cpg_truth_bedgraph: PathBuf,

    /// Minimum caller calls at a site for it to count toward `pearson_r` and
    /// `rmse`. Every matched site still counts toward the site and call totals
    /// and `bias`.
    #[arg(long, value_name = "INT", default_value_t = 1,
          value_parser = clap::value_parser!(u32).range(1..))]
    pub min_calls: u32,

    #[command(flatten)]
    pub output: OutputPrefixOptions,
}

impl Command for EvalMeth {
    fn execute(&self) -> Result<()> {
        // Check the output directory before reading the inputs, but create the
        // file only after scoring succeeds so a failed run leaves no output.
        if let Some(parent) = self.output.output.parent()
            && !parent.as_os_str().is_empty()
            && !parent.exists()
        {
            bail!("Output directory does not exist: {}", parent.display());
        }
        let path = output_path(&self.output.output, ".eval-meth.txt");

        let mut truth = load_truth(&self.cpg_truth_bedgraph)?;
        let spurious = tally_calls(&self.calls, &mut truth)?;
        let summary = summarize(&truth, spurious, self.min_calls);
        let mut out =
            File::create(&path).with_context(|| format!("Failed to create {}", path.display()))?;
        summary.write(&mut out)?;
        log::info!(
            "{} of {} truth CpGs called ({} missed, {} caller CpGs without truth); bias={}, r={}, \
             rmse={} over {} sites",
            summary.matched_sites,
            summary.truth_sites,
            summary.missed_sites(),
            summary.spurious_sites,
            fmt_bias(summary.bias()),
            fmt_stat(summary.pearson_r),
            fmt_stat(summary.rmse),
            summary.scored_sites,
        );
        log::info!("Methylation-call results written to: {}", path.display());
        Ok(())
    }
}

/// One truth CpG and the caller's calls at it (20 bytes).
#[derive(Debug, Clone, Copy)]
struct Site {
    /// 0-based position of the top-strand C.
    pos: u32,
    /// Truth methylated count.
    truth_meth: u32,
    /// Truth unmethylated count.
    truth_unmeth: u32,
    /// Caller methylated calls at this site.
    call_meth: u32,
    /// Caller unmethylated calls at this site.
    call_unmeth: u32,
}

impl Site {
    /// Truth calls at this site.
    fn truth_calls(&self) -> u64 {
        u64::from(self.truth_meth) + u64::from(self.truth_unmeth)
    }

    /// Caller calls at this site; zero until a caller row matches it.
    fn calls(&self) -> u64 {
        u64::from(self.call_meth) + u64::from(self.call_unmeth)
    }

    /// Truth methylation level in `[0, 1]`. Summed in `f64`, which holds any
    /// two `u32` counts exactly.
    fn truth_level(&self) -> f64 {
        let meth = f64::from(self.truth_meth);
        meth / (meth + f64::from(self.truth_unmeth))
    }
}

/// Truth sites per contig, sorted by position for binary search. A
/// `BTreeMap` keeps the floating-point sums in a fixed order, so output is
/// identical run to run.
type Truth = BTreeMap<String, Vec<Site>>;

/// Caller rows whose start is not a covered truth CpG.
///
/// A read placed over a CpG that no simulated read covered produces one, as
/// does a caller row keyed off the CpG's C. A misplaced read that lands on a
/// covered truth CpG is scored as a call there instead, so these counts are a
/// lower bound on misplaced calls.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct Spurious {
    /// Caller CpGs with calls that matched no truth CpG.
    sites: u64,
    /// Calls (methylated + unmethylated) at those CpGs.
    calls: u64,
}

/// One parsed bedGraph data row, borrowing the contig name from the line.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Row<'a> {
    chrom: &'a str,
    start: u32,
    end: u32,
    meth: u32,
    unmeth: u32,
}

impl Row<'_> {
    /// Number of bases the row spans.
    fn width(&self) -> u32 {
        self.end - self.start
    }
}

/// Parse one MethylDackel bedGraph line. Returns `None` for blank lines,
/// `#` comments, and `track` / `browser` header lines (matched as the whole
/// first word, so a contig named e.g. `track_1` is still data).
///
/// # Errors
/// Returns an error if a data line has fewer than six columns, a column does
/// not parse, or the interval is empty. Each input checks its own row width.
fn parse_row(line: &str) -> Result<Option<Row<'_>>> {
    let mut fields = line.split_whitespace();
    let chrom = match fields.next() {
        None => return Ok(None),
        Some(first) if first.starts_with('#') || matches!(first, "track" | "browser") => {
            return Ok(None);
        }
        Some(first) => first,
    };
    let rest: [Option<&str>; 5] = std::array::from_fn(|_| fields.next());
    let [Some(start), Some(end), Some(_rate), Some(meth), Some(unmeth)] = rest else {
        let got = 1 + rest.iter().flatten().count();
        bail!("expected 6 columns (chrom start end rate n_meth n_unmeth), got {got}");
    };
    let start = parse_field(start, "start")?;
    let end = parse_field(end, "end")?;
    if end <= start {
        bail!("interval {start}-{end} is empty");
    }
    let meth = parse_field(meth, "n_methylated")?;
    let unmeth = parse_field(unmeth, "n_unmethylated")?;
    Ok(Some(Row { chrom, start, end, meth, unmeth }))
}

/// Parse one numeric column, naming the column and the offending value on error.
fn parse_field(value: &str, name: &str) -> Result<u32> {
    value.parse().with_context(|| format!("invalid {name} {value:?}"))
}

/// Open a plain-text or gzip-compressed file for buffered reading; gzip (and
/// BGZF) is detected from its magic bytes, not the file name.
fn open_text(path: &Path) -> std::io::Result<Box<dyn BufRead>> {
    let mut reader = BufReader::new(File::open(path)?);
    if reader.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(BufReader::new(flate2::bufread::MultiGzDecoder::new(reader))))
    } else {
        Ok(Box::new(reader))
    }
}

/// Call `f` with each data row of a plain-text or gzip bedGraph file, attaching the
/// file and line to any error from parsing or from `f`. Reuses one line
/// buffer, so reading allocates nothing per row.
fn for_each_row(path: &Path, mut f: impl FnMut(Row<'_>) -> Result<()>) -> Result<()> {
    let mut reader =
        open_text(path).with_context(|| format!("Failed to open {}", path.display()))?;
    let mut line = String::new();
    let mut line_number = 0;
    loop {
        line.clear();
        let read = reader
            .read_line(&mut line)
            .with_context(|| format!("Failed to read {}", path.display()))?;
        if read == 0 {
            return Ok(());
        }
        line_number += 1;
        let context = || format!("{} line {line_number}", path.display());
        if let Some(row) = parse_row(&line).with_context(context)? {
            f(row).with_context(context)?;
        }
    }
}

/// Load the truth bedGraph. Sites with no truth coverage carry no level and
/// are skipped.
///
/// # Errors
/// Returns an error if the file cannot be read, a row is malformed or spans
/// more than one base, a CpG appears twice, or two rows sit at adjacent
/// positions (truth is keyed at the top-strand C, so the base after a CpG can
/// never hold another; adjacent rows mean a per-strand bedGraph was passed as
/// truth).
fn load_truth(path: &Path) -> Result<Truth> {
    let mut truth: Truth = BTreeMap::new();
    for_each_row(path, |row| {
        if row.width() > 2 {
            bail!(
                "truth row {}:{}-{} spans {} bases; the truth must have one row per CpG, at its \
                 C or spanning the CpG",
                row.chrom,
                row.start,
                row.end,
                row.width()
            );
        }
        if row.meth > 0 || row.unmeth > 0 {
            let site = Site {
                pos: row.start,
                truth_meth: row.meth,
                truth_unmeth: row.unmeth,
                call_meth: 0,
                call_unmeth: 0,
            };
            match truth.get_mut(row.chrom) {
                Some(sites) => sites.push(site),
                None => {
                    truth.insert(row.chrom.to_string(), vec![site]);
                }
            }
        }
        Ok(())
    })?;
    for (contig, sites) in &mut truth {
        sites.sort_unstable_by_key(|s| s.pos);
        // Drop the slack left by the Vec's growth, up to half its capacity.
        sites.shrink_to_fit();
        if let Some(pair) = sites.windows(2).find(|w| w[0].pos == w[1].pos) {
            bail!(
                "truth CpG {contig}:{} appears more than once in {}",
                pair[0].pos,
                path.display()
            );
        }
        if let Some(pair) = sites.windows(2).find(|w| w[1].pos == w[0].pos + 1) {
            bail!(
                "truth rows at adjacent positions {contig}:{} and {} in {}: the truth must have \
                 one row per CpG keyed at its top-strand C (simulate --cpg-truth-bedgraph), \
                 not a per-strand bedGraph",
                pair[0].pos,
                pair[1].pos,
                path.display()
            );
        }
    }
    Ok(truth)
}

/// Record each caller row's calls at the truth CpG at its start. Rows with no
/// calls are ignored. Returns the calls that matched no truth CpG.
///
/// # Errors
/// Returns an error if the file cannot be read, a row is malformed or does
/// not span two bases (one base: a per-strand file), or two rows with calls
/// start at the same position, whether or not a truth CpG is there. Rows that
/// overlap without sharing a start (one keyed off its CpG) are scored
/// separately: each is a different, if wrong, CpG.
fn tally_calls(path: &Path, truth: &mut Truth) -> Result<Spurious> {
    let mut spurious = Spurious::default();
    // Starts of spurious rows, per contig, to reject a repeated row there as
    // a truth site's calls reject one at a truth CpG. Only spurious rows are
    // kept, so memory follows the number of misplaced calls, not the genome.
    let mut spurious_starts: HashMap<String, HashSet<u32>> = HashMap::new();
    // A first caller contig, kept to name in the warning if no contig matches.
    let mut first_contig: Option<String> = None;
    let mut any_contig_matched = false;
    for_each_row(path, |row| {
        match row.width() {
            2 => {}
            1 => bail!(
                "caller row {}:{}-{} spans one base; eval-meth needs one row per CpG spanning \
                 both its bases. Run MethylDackel extract with --mergeContext, or merge this \
                 file with MethylDackel mergeContext",
                row.chrom,
                row.start,
                row.end
            ),
            width => bail!(
                "caller row {}:{}-{} spans {width} bases; eval-meth needs one row per CpG \
                 spanning both its bases",
                row.chrom,
                row.start,
                row.end
            ),
        }
        if row.meth == 0 && row.unmeth == 0 {
            return Ok(());
        }
        if first_contig.is_none() {
            first_contig = Some(row.chrom.to_string());
        }
        let sites = truth.get_mut(row.chrom);
        any_contig_matched |= sites.is_some();
        let site = sites.and_then(|sites| {
            let idx = sites.binary_search_by_key(&row.start, |s| s.pos).ok()?;
            Some(&mut sites[idx])
        });
        if let Some(site) = site {
            if site.calls() > 0 {
                bail!("calls for CpG {}:{} are given by more than one row", row.chrom, site.pos);
            }
            site.call_meth = row.meth;
            site.call_unmeth = row.unmeth;
        } else {
            let starts = match spurious_starts.get_mut(row.chrom) {
                Some(starts) => starts,
                None => spurious_starts.entry(row.chrom.to_string()).or_default(),
            };
            if !starts.insert(row.start) {
                bail!("calls at {}:{} are given by more than one row", row.chrom, row.start);
            }
            spurious.sites += 1;
            spurious.calls += u64::from(row.meth) + u64::from(row.unmeth);
        }
        Ok(())
    })?;
    if let (Some(contig), false) = (&first_contig, any_contig_matched) {
        log::warn!(
            "no contig in {} appears in the truth (e.g. {contig:?}); check that both use the \
             same contig names",
            path.display(),
        );
    }
    Ok(spurious)
}

/// Counts and per-site statistics written to `<prefix>.eval-meth.txt`.
#[derive(Debug, Clone, PartialEq)]
struct Summary {
    /// Truth CpGs with truth coverage.
    truth_sites: u64,
    /// Truth calls at those sites.
    truth_calls: u64,
    /// Truth CpGs the caller reported.
    matched_sites: u64,
    /// Caller calls at those sites.
    matched_calls: u64,
    /// Truth calls the caller lacks at matched sites, net per site: the sum
    /// of `truth - caller` calls where the truth has more.
    lost_calls: u64,
    /// Caller calls beyond the truth's at matched sites, net per site: the
    /// sum of `caller - truth` calls where the caller has more, such as
    /// reads misplaced onto a covered CpG.
    extra_calls: u64,
    /// Truth calls at the truth CpGs with no caller call.
    missed_calls: u64,
    /// Caller CpGs with calls that matched no truth CpG.
    spurious_sites: u64,
    /// Caller calls at those CpGs.
    spurious_calls: u64,
    /// Methylated caller calls at matched sites.
    matched_methylated_calls: u64,
    /// Methylated calls the truth levels predict for the same calls:
    /// the sum over matched sites of `calls * truth level`.
    expected_methylated_calls: f64,
    /// Matched sites with at least `--min-calls` calls, over which
    /// `pearson_r` and `rmse` are computed.
    scored_sites: u64,
    /// Call-weighted Pearson correlation of caller vs truth level.
    pearson_r: f64,
    /// Call-weighted root-mean-square difference of caller vs truth level.
    rmse: f64,
}

impl Summary {
    /// Truth CpGs the caller did not report.
    fn missed_sites(&self) -> u64 {
        self.truth_sites - self.matched_sites
    }

    /// CpGs the caller reported, matched or not.
    fn caller_sites(&self) -> u64 {
        self.matched_sites + self.spurious_sites
    }

    /// Calls the caller reported, matched or not.
    fn caller_calls(&self) -> u64 {
        self.matched_calls + self.spurious_calls
    }

    /// Methylation bias: `(matched_methylated_calls - expected_methylated_calls) /
    /// matched_calls`, the fraction of calls the caller over-calls as
    /// methylated (negative when it under-calls). `NaN` when there are no
    /// calls.
    fn bias(&self) -> f64 {
        if self.matched_calls == 0 {
            return f64::NAN;
        }
        #[expect(clippy::cast_precision_loss, reason = "call counts are far below 2^52")]
        let (methylated, calls) = (self.matched_methylated_calls as f64, self.matched_calls as f64);
        (methylated - self.expected_methylated_calls) / calls
    }

    /// Write the header and the single data row.
    fn write(&self, out: &mut impl Write) -> Result<()> {
        writeln!(
            out,
            "truth_sites\ttruth_calls\tcaller_sites\tcaller_calls\tmatched_sites\tmatched_calls\t\
             lost_calls\textra_calls\tmissed_sites\tmissed_calls\tspurious_sites\tspurious_calls\t\
             matched_methylated_calls\texpected_methylated_calls\tbias\tscored_sites\tpearson_r\trmse"
        )?;
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}",
            self.truth_sites,
            self.truth_calls,
            self.caller_sites(),
            self.caller_calls(),
            self.matched_sites,
            self.matched_calls,
            self.lost_calls,
            self.extra_calls,
            self.missed_sites(),
            self.missed_calls,
            self.spurious_sites,
            self.spurious_calls,
            self.matched_methylated_calls,
            self.expected_methylated_calls,
            fmt_bias(self.bias()),
            self.scored_sites,
            fmt_stat(self.pearson_r),
            fmt_stat(self.rmse),
        )?;
        Ok(())
    }
}

/// Reduce the truth sites and their calls to the summary. Sites with fewer
/// than `min_calls` caller calls are left out of `pearson_r` and `rmse` only.
fn summarize(truth: &Truth, spurious: Spurious, min_calls: u32) -> Summary {
    let mut summary = Summary {
        truth_sites: 0,
        truth_calls: 0,
        matched_sites: 0,
        matched_calls: 0,
        lost_calls: 0,
        extra_calls: 0,
        missed_calls: 0,
        spurious_sites: spurious.sites,
        spurious_calls: spurious.calls,
        matched_methylated_calls: 0,
        expected_methylated_calls: 0.0,
        scored_sites: 0,
        pearson_r: f64::NAN,
        rmse: f64::NAN,
    };
    for site in truth.values().flatten() {
        summary.truth_sites += 1;
        summary.truth_calls += site.truth_calls();
        let calls = site.calls();
        if calls == 0 {
            summary.missed_calls += site.truth_calls();
            continue;
        }
        summary.matched_sites += 1;
        summary.matched_calls += calls;
        summary.lost_calls += site.truth_calls().saturating_sub(calls);
        summary.extra_calls += calls.saturating_sub(site.truth_calls());
        summary.matched_methylated_calls += u64::from(site.call_meth);
        #[expect(clippy::cast_precision_loss, reason = "per-site call counts are far below 2^52")]
        let calls_f = calls as f64;
        summary.expected_methylated_calls += calls_f * site.truth_level();
    }
    (summary.scored_sites, summary.pearson_r, summary.rmse) = weighted_stats(truth, min_calls);
    summary
}

/// Call-weighted Pearson correlation and RMSE of caller level against truth
/// level over the sites with at least `min_calls` caller calls. Returns the
/// number of such sites, `r` (`NaN` with fewer than two sites or when either
/// level is the same at every site) and the RMSE (`NaN` with no sites).
fn weighted_stats(truth: &Truth, min_calls: u32) -> (u64, f64, f64) {
    debug_assert!(min_calls >= 1, "a site with no calls has no level");
    // (caller level, truth level, weight) per scored site.
    let pairs = || {
        truth.values().flatten().filter(|s| s.calls() >= u64::from(min_calls)).map(|s| {
            #[expect(
                clippy::cast_precision_loss,
                reason = "per-site call counts are far below 2^52"
            )]
            let calls = s.calls() as f64;
            (f64::from(s.call_meth) / calls, s.truth_level(), calls)
        })
    };
    let (mut n, mut weight, mut sum_x, mut sum_y, mut sse) = (0u64, 0.0, 0.0, 0.0, 0.0);
    let (mut x_range, mut y_range) = ((f64::MAX, f64::MIN), (f64::MAX, f64::MIN));
    for (x, y, w) in pairs() {
        n += 1;
        weight += w;
        sum_x += w * x;
        sum_y += w * y;
        sse += w * (x - y) * (x - y);
        x_range = (x_range.0.min(x), x_range.1.max(x));
        y_range = (y_range.0.min(y), y_range.1.max(y));
    }
    if n == 0 {
        return (0, f64::NAN, f64::NAN);
    }
    let rmse = (sse / weight).sqrt();
    #[expect(clippy::float_cmp, reason = "testing for an exactly constant series")]
    let constant = x_range.0 == x_range.1 || y_range.0 == y_range.1;
    if n < 2 || constant {
        return (n, f64::NAN, rmse);
    }
    let (mean_x, mean_y) = (sum_x / weight, sum_y / weight);
    let (mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0);
    for (x, y, w) in pairs() {
        sxx += w * (x - mean_x) * (x - mean_x);
        syy += w * (y - mean_y) * (y - mean_y);
        sxy += w * (x - mean_x) * (y - mean_y);
    }
    (n, sxy / (sxx * syy).sqrt(), rmse)
}

/// Format a statistic to four decimals, or `NA` when undefined.
fn fmt_stat(value: f64) -> String {
    if value.is_nan() { "NA".to_string() } else { format!("{value:.4}") }
}

/// Format the bias to six decimals (differences between runs can be
/// 0.00005), or `NA` when undefined. A value that rounds to zero is written
/// as `0.000000`, never `-0.000000`.
fn fmt_bias(value: f64) -> String {
    if value.is_nan() {
        return "NA".to_string();
    }
    let text = format!("{value:.6}");
    if text == "-0.000000" { "0.000000".to_string() } else { text }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Write `contents` to a temporary bedGraph and return its handle.
    fn bedgraph(contents: &str) -> tempfile::NamedTempFile {
        let mut file = tempfile::NamedTempFile::new().unwrap();
        file.write_all(contents.as_bytes()).unwrap();
        file
    }

    /// Load `truth` and tally `calls`, returning the summary.
    fn score(truth: &str, calls: &str) -> Summary {
        score_min_calls(truth, calls, 1)
    }

    /// Score with a `--min-calls` threshold.
    fn score_min_calls(truth: &str, calls: &str, min_calls: u32) -> Summary {
        try_score(truth, calls, min_calls).unwrap()
    }

    /// Load `truth` and tally `calls`, returning any error.
    fn try_score(truth: &str, calls: &str, min_calls: u32) -> Result<Summary> {
        let truth_file = bedgraph(truth);
        let calls_file = bedgraph(calls);
        let mut truth = load_truth(truth_file.path())?;
        let spurious = tally_calls(calls_file.path(), &mut truth)?;
        Ok(summarize(&truth, spurious, min_calls))
    }

    /// The error message from scoring `calls` against [`TRUTH`].
    fn score_error(calls: &str) -> String {
        format!("{:#}", try_score(TRUTH, calls, 1).unwrap_err())
    }

    /// Three CpGs at truth levels 1.0, 0.0 and 0.5.
    const TRUTH: &str = "track type=bedGraph\n\
        chr1\t100\t101\t100\t10\t0\n\
        chr1\t200\t201\t0\t0\t10\n\
        chr1\t300\t301\t50\t5\t5\n";

    /// [`TRUTH`]'s counts as merged caller rows.
    const TRUTH_AS_CALLS: &str = "chr1\t100\t102\t100\t10\t0\n\
        chr1\t200\t202\t0\t0\t10\n\
        chr1\t300\t302\t50\t5\t5\n";

    #[test]
    fn test_parse_row_skips_headers_comments_and_blank_lines() {
        assert_eq!(parse_row("track type=bedGraph").unwrap(), None);
        assert_eq!(parse_row("browser position chr1:1-100").unwrap(), None);
        assert_eq!(parse_row("# comment").unwrap(), None);
        assert_eq!(parse_row("   ").unwrap(), None);
    }

    #[test]
    fn test_parse_row_keeps_contig_whose_name_starts_with_track() {
        let row = parse_row("track_1\t10\t11\t25\t1\t3").unwrap().unwrap();
        assert_eq!(row.chrom, "track_1");
    }

    #[test]
    fn test_parse_row_reads_counts() {
        let row = parse_row("chr2\t10\t12\t25\t1\t3\n").unwrap().unwrap();
        assert_eq!(row, Row { chrom: "chr2", start: 10, end: 12, meth: 1, unmeth: 3 });
    }

    #[test]
    fn test_caller_row_wider_than_a_cpg_is_rejected() {
        let err = score_error("chr1\t100\t103\t100\t1\t0\n");
        assert!(err.contains("spans 3 bases"), "{err}");
    }

    #[test]
    fn test_truth_row_wider_than_a_cpg_is_rejected() {
        let file = bedgraph("chr1\t100\t103\t100\t1\t0\n");
        let err = format!("{:#}", load_truth(file.path()).unwrap_err());
        assert!(err.contains("spans 3 bases"), "{err}");
    }

    #[test]
    fn test_parse_row_rejects_empty_interval() {
        let err = parse_row("chr2\t10\t10\t25\t1\t3").unwrap_err();
        assert!(err.to_string().contains("is empty"), "{err}");
    }

    #[test]
    fn test_parse_row_rejects_short_row() {
        let err = parse_row("chr2\t10\t11\t25").unwrap_err();
        assert!(err.to_string().contains("expected 6 columns"), "{err}");
        assert!(err.to_string().contains("got 4"), "{err}");
    }

    #[test]
    fn test_parse_row_names_the_bad_column_and_value() {
        let err = parse_row("chr2\t10\t11\t25\tmany\t3").unwrap_err();
        assert!(err.to_string().contains("invalid n_methylated \"many\""), "{err}");
    }

    #[test]
    fn test_load_truth_rejects_duplicate_cpg() {
        let file = bedgraph("chr1\t100\t101\t100\t1\t0\nchr1\t100\t101\t0\t0\t1\n");
        let err = load_truth(file.path()).unwrap_err();
        assert!(err.to_string().contains("appears more than once"), "{err}");
    }

    #[test]
    fn test_load_truth_rejects_per_strand_bedgraph() {
        let file = bedgraph("chr1\t100\t101\t100\t1\t0\nchr1\t101\t102\t100\t1\t0\n");
        let err = load_truth(file.path()).unwrap_err();
        assert!(err.to_string().contains("adjacent positions"), "{err}");
    }

    #[test]
    fn test_merged_truth_scores_like_one_base_truth() {
        assert_eq!(score(TRUTH_AS_CALLS, TRUTH_AS_CALLS), score(TRUTH, TRUTH_AS_CALLS));
    }

    #[test]
    fn test_gzipped_inputs_are_read() {
        use flate2::{Compression, write::GzEncoder};
        let gzip = |text: &str| {
            let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
            encoder.write_all(text.as_bytes()).unwrap();
            let mut file = tempfile::NamedTempFile::new().unwrap();
            file.write_all(&encoder.finish().unwrap()).unwrap();
            file
        };
        let (truth_file, calls_file) = (gzip(TRUTH), gzip(TRUTH_AS_CALLS));
        let mut truth = load_truth(truth_file.path()).unwrap();
        let spurious = tally_calls(calls_file.path(), &mut truth).unwrap();
        assert_eq!(summarize(&truth, spurious, 1), score(TRUTH, TRUTH_AS_CALLS));
    }

    #[test]
    fn test_lost_and_extra_calls_at_matched_sites() {
        // Truth has 10 calls at 100 and at 200; the caller has 7 and 12.
        let s = score(TRUTH, "chr1\t100\t102\t100\t7\t0\nchr1\t200\t202\t0\t0\t12\n");
        assert_eq!(s.lost_calls, 3);
        assert_eq!(s.extra_calls, 2);
        assert_eq!(s.missed_calls, 10, "the site at 300 is missed, not lost");
    }

    #[test]
    fn test_caller_totals_include_spurious_sites() {
        let s = score(TRUTH, "chr1\t100\t102\t100\t2\t0\nchr1\t500\t502\t100\t3\t0\n");
        assert_eq!((s.matched_sites, s.matched_calls), (1, 2));
        assert_eq!((s.spurious_sites, s.spurious_calls), (1, 3));
        assert_eq!((s.caller_sites(), s.caller_calls()), (2, 5));
    }

    #[test]
    fn test_load_truth_accepts_cpgs_two_bases_apart() {
        // CGCG: CpGs at 100 and 102 are not adjacent rows.
        let file = bedgraph("chr1\t100\t101\t100\t1\t0\nchr1\t102\t103\t100\t1\t0\n");
        let truth = load_truth(file.path()).unwrap();
        assert_eq!(truth["chr1"].len(), 2);
    }

    #[test]
    fn test_load_truth_accepts_unsorted_rows() {
        let s = score(
            "chr1\t300\t301\t0\t0\t4\nchr1\t100\t101\t100\t4\t0\n",
            "chr1\t100\t102\t100\t2\t0\n",
        );
        assert_eq!(s.truth_sites, 2);
        assert_eq!(s.matched_sites, 1);
        assert_eq!(s.matched_methylated_calls, 2);
    }

    #[test]
    fn test_load_truth_large_counts_do_not_overflow() {
        let s = score("chr1\t100\t101\t100\t4294967295\t1\n", "chr1\t100\t102\t100\t1\t0\n");
        assert_eq!(s.truth_sites, 1);
        assert_eq!(s.truth_calls, 4_294_967_296);
        assert!((s.expected_methylated_calls - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_calls_equal_to_truth_score_perfectly() {
        let s = score(TRUTH, TRUTH_AS_CALLS);
        assert_eq!(s.truth_sites, 3);
        assert_eq!(s.truth_calls, 30);
        assert_eq!(s.matched_sites, 3);
        assert_eq!(s.matched_calls, 30);
        assert_eq!(s.missed_sites(), 0);
        assert_eq!(s.missed_calls, 0);
        assert_eq!(s.spurious_sites, 0);
        assert_eq!(s.matched_methylated_calls, 15);
        assert!((s.expected_methylated_calls - 15.0).abs() < 1e-9);
        assert_eq!(s.scored_sites, 3);
        assert!((s.pearson_r - 1.0).abs() < 1e-12);
        assert!(s.rmse.abs() < 1e-12);
    }

    #[test]
    fn test_per_strand_call_row_is_rejected() {
        let err = score_error("chr1\t100\t101\t100\t1\t0\n");
        assert!(err.contains("--mergeContext"), "{err}");
        assert!(err.contains("MethylDackel mergeContext"), "{err}");
        assert!(err.contains("line 1"), "{err}");
    }

    #[test]
    fn test_per_strand_call_row_without_calls_is_rejected() {
        let err = score_error("chr1\t100\t102\t100\t1\t0\nchr1\t500\t501\t0\t0\t0\n");
        assert!(err.contains("--mergeContext"), "{err}");
        assert!(err.contains("line 2"), "{err}");
    }

    #[test]
    fn test_pearson_and_rmse_match_hand_computed_values() {
        // Caller levels 0.75, 0.25, 0.75 against truth 1.0, 0.0, 0.5, four
        // calls each, so the weights are equal:
        // r = 0.25 / sqrt(1/6 * 1/2) = 0.866025..., rmse = sqrt(3 * 0.0625 / 3) = 0.25.
        let calls =
            "chr1\t100\t102\t75\t3\t1\nchr1\t200\t202\t25\t1\t3\nchr1\t300\t302\t75\t3\t1\n";
        let s = score(TRUTH, calls);
        assert!((s.pearson_r - 0.866_025_403_784).abs() < 1e-9, "{}", s.pearson_r);
        assert!((s.rmse - 0.25).abs() < 1e-12, "{}", s.rmse);
    }

    #[test]
    fn test_rmse_weights_sites_by_calls() {
        // Level 0 at both sites: off by 1.0 at 100 (one call), exact at 200
        // (three calls). Weighted: sqrt((1 * 1 + 3 * 0) / 4) = 0.5; unweighted
        // it would be sqrt(0.5).
        let s = score(TRUTH, "chr1\t100\t102\t0\t0\t1\nchr1\t200\t202\t0\t0\t3\n");
        assert!((s.rmse - 0.5).abs() < 1e-12, "{}", s.rmse);
    }

    #[test]
    fn test_pearson_weights_sites_by_calls() {
        // Weighted means: x = (1*1 + 0*1 + 1*2) / 4 = 0.75, y = (1 + 0 + 2*0.5) / 4 = 0.5.
        // sxy = 1*0.25*0.5 + 1*(-0.75)*(-0.5) + 2*0.25*0 = 0.5
        // sxx = 0.0625 + 0.5625 + 2*0.0625 = 0.75, syy = 0.25 + 0.25 + 0 = 0.5
        // r = 0.5 / sqrt(0.375) = 0.816496...
        let calls =
            "chr1\t100\t102\t100\t1\t0\nchr1\t200\t202\t0\t0\t1\nchr1\t300\t302\t100\t2\t0\n";
        let s = score(TRUTH, calls);
        assert!((s.pearson_r - 0.816_496_580_928).abs() < 1e-9, "{}", s.pearson_r);
    }

    #[test]
    fn test_min_calls_drops_low_depth_sites_from_statistics_only() {
        // Site 100 has one call (wrong); site 200 has three (right).
        let calls = "chr1\t100\t102\t0\t0\t1\nchr1\t200\t202\t0\t0\t3\n";
        let s = score_min_calls(TRUTH, calls, 2);
        assert_eq!(s.matched_sites, 2);
        assert_eq!(s.matched_calls, 4);
        assert_eq!(s.scored_sites, 1);
        assert!(s.rmse.abs() < 1e-12, "{}", s.rmse);
        assert!(s.pearson_r.is_nan());
        // Bias still counts the excluded site: (0 - 1) / 4.
        assert!((s.bias() + 0.25).abs() < 1e-12, "{}", s.bias());
    }

    #[test]
    fn test_pearson_is_na_when_truth_levels_are_constant() {
        let truth = "chr1\t100\t101\t100\t4\t0\nchr1\t200\t201\t100\t4\t0\n";
        let s = score(truth, "chr1\t100\t102\t50\t1\t1\nchr1\t200\t202\t100\t2\t0\n");
        assert!(s.pearson_r.is_nan());
        assert!(!s.rmse.is_nan());
    }

    #[test]
    fn test_pearson_is_na_when_caller_levels_are_constant() {
        let s = score(TRUTH, "chr1\t100\t102\t50\t1\t1\nchr1\t200\t202\t50\t3\t3\n");
        assert!(s.pearson_r.is_nan());
    }

    #[test]
    fn test_missed_calls_are_the_truth_calls_at_missed_sites() {
        let s = score(TRUTH, "chr1\t300\t302\t50\t1\t1\n");
        assert_eq!(s.missed_sites(), 2);
        assert_eq!(s.missed_calls, 20);
        assert_eq!(s.matched_calls, 2);
    }

    #[test]
    fn test_merged_row_shifted_to_the_g_is_spurious() {
        let s = score(TRUTH, "chr1\t101\t103\t100\t7\t0\n");
        assert_eq!(s.matched_sites, 0);
        assert_eq!(s.spurious_sites, 1);
        assert_eq!(s.spurious_calls, 7);
    }

    #[test]
    fn test_repeated_call_row_is_rejected() {
        let err = score_error("chr1\t100\t102\t100\t1\t0\nchr1\t100\t102\t100\t1\t0\n");
        assert!(err.contains("more than one row"), "{err}");
        assert!(err.contains("line 2"), "{err}");
    }

    #[test]
    fn test_repeated_spurious_row_is_rejected() {
        let err = score_error("chr1\t500\t502\t100\t1\t0\nchr1\t500\t502\t100\t1\t0\n");
        assert!(err.contains("more than one row"), "{err}");
    }

    #[test]
    fn test_overlapping_spurious_rows_are_separate_sites() {
        let s = score(TRUTH, "chr1\t500\t502\t100\t1\t0\nchr1\t501\t503\t100\t1\t0\n");
        assert_eq!(s.spurious_sites, 2);
    }

    #[test]
    fn test_row_overlapping_a_called_cpg_is_spurious() {
        // The second row is keyed off the C of the CpG the first row called.
        let s = score(TRUTH, "chr1\t100\t102\t100\t1\t0\nchr1\t101\t103\t100\t1\t0\n");
        assert_eq!(s.matched_sites, 1);
        assert_eq!(s.spurious_sites, 1);
        assert_eq!(s.spurious_calls, 1);
    }

    #[test]
    fn test_adjacent_spurious_cpgs_are_accepted() {
        // CGCG at 500..504: two CpGs whose rows touch but do not overlap.
        let s = score(TRUTH, "chr1\t500\t502\t100\t1\t0\nchr1\t502\t504\t100\t1\t0\n");
        assert_eq!(s.spurious_sites, 2);
        assert_eq!(s.spurious_calls, 2);
    }

    #[test]
    fn test_same_spurious_position_on_two_contigs_is_accepted() {
        let s = score(TRUTH, "chr2\t500\t502\t100\t1\t0\nchr3\t500\t502\t100\t1\t0\n");
        assert_eq!(s.spurious_sites, 2);
    }

    #[test]
    fn test_bias_is_methylated_minus_expected_over_calls() {
        // Truth is 50% at 300; the caller sees 3 of 4 methylated: (3 - 2) / 4.
        let s = score(TRUTH, "chr1\t300\t302\t75\t3\t1\n");
        assert_eq!(s.matched_methylated_calls, 3);
        assert!((s.expected_methylated_calls - 2.0).abs() < 1e-9);
        assert!((s.bias() - 0.25).abs() < 1e-12, "{}", s.bias());
    }

    #[test]
    fn test_bias_is_negative_when_under_called() {
        // Truth is 100% at 100; the caller sees 1 of 4 methylated: (1 - 4) / 4.
        let s = score(TRUTH, "chr1\t100\t102\t25\t1\t3\n");
        assert!((s.bias() + 0.75).abs() < 1e-12, "{}", s.bias());
    }

    #[test]
    fn test_fmt_bias_writes_negative_zero_as_zero() {
        assert_eq!(fmt_bias(-1e-12), "0.000000");
        assert_eq!(fmt_bias(1e-12), "0.000000");
        assert_eq!(fmt_bias(-0.0025), "-0.002500");
        assert_eq!(fmt_bias(f64::NAN), "NA");
    }

    #[test]
    fn test_bias_is_zero_for_perfect_calls() {
        assert!(score(TRUTH, TRUTH_AS_CALLS).bias().abs() < 1e-12);
    }

    #[test]
    fn test_rows_without_calls_are_ignored() {
        let s = score(TRUTH, "chr1\t100\t102\t0\t0\t0\nchr1\t500\t502\t0\t0\t0\n");
        assert_eq!(s.matched_sites, 0);
        assert_eq!(s.spurious_sites, 0);
    }

    #[test]
    fn test_call_without_truth_is_spurious() {
        let s = score(TRUTH, "chr1\t500\t502\t100\t3\t1\nchr2\t100\t102\t0\t0\t2\n");
        assert_eq!(s.matched_sites, 0);
        assert_eq!(s.missed_sites(), 3);
        assert_eq!(s.spurious_sites, 2);
        assert_eq!(s.spurious_calls, 6);
    }

    #[test]
    fn test_truth_sites_without_coverage_are_ignored() {
        let s = score("chr1\t100\t101\t0\t0\t0\nchr1\t200\t201\t100\t1\t0\n", "");
        assert_eq!(s.truth_sites, 1);
        assert_eq!(s.missed_sites(), 1);
    }

    #[test]
    fn test_statistics_are_na_without_calls() {
        let s = score(TRUTH, "");
        assert!(s.bias().is_nan());
        assert_eq!(s.scored_sites, 0);
        assert!(s.pearson_r.is_nan());
        assert!(s.rmse.is_nan());
        assert_eq!(fmt_stat(s.pearson_r), "NA");
    }

    /// Parse `eval-meth` arguments, with the two required inputs filled in.
    fn parse_args(extra: &[&str]) -> Result<EvalMeth, clap::Error> {
        let mut args = vec!["eval-meth", "--calls", "c", "--cpg-truth-bedgraph", "t", "-o", "out"];
        args.extend_from_slice(extra);
        EvalMeth::try_parse_from(args)
    }

    #[test]
    fn test_min_calls_defaults_to_one() {
        assert_eq!(parse_args(&[]).unwrap().min_calls, 1);
    }

    #[test]
    fn test_min_calls_zero_is_a_validation_error() {
        let err = parse_args(&["--min-calls", "0"]).unwrap_err();
        assert_eq!(err.kind(), clap::error::ErrorKind::ValueValidation);
    }

    #[test]
    fn test_min_calls_one_parses() {
        assert_eq!(parse_args(&["--min-calls", "1"]).unwrap().min_calls, 1);
    }

    #[test]
    fn test_write_emits_header_and_one_row_in_column_order() {
        let s = Summary {
            truth_sites: 9,
            truth_calls: 90,
            matched_sites: 7,
            matched_calls: 60,
            lost_calls: 8,
            extra_calls: 3,
            missed_calls: 12,
            spurious_sites: 4,
            spurious_calls: 5,
            matched_methylated_calls: 31,
            expected_methylated_calls: 29.5,
            scored_sites: 6,
            pearson_r: 0.875,
            rmse: 0.125,
        };
        let mut out = Vec::new();
        s.write(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(
            lines,
            vec![
                "truth_sites\ttruth_calls\tcaller_sites\tcaller_calls\tmatched_sites\t\
                 matched_calls\tlost_calls\textra_calls\tmissed_sites\tmissed_calls\t\
                 spurious_sites\tspurious_calls\tmatched_methylated_calls\t\
                 expected_methylated_calls\tbias\tscored_sites\tpearson_r\trmse",
                "9\t90\t11\t65\t7\t60\t8\t3\t2\t12\t4\t5\t31\t29.500\t0.025000\t6\t0.8750\t0.1250",
            ]
        );
    }
}
