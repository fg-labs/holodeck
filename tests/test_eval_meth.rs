//! End-to-end tests for `holodeck eval-meth` against a simulated cpg-truth bedGraph.

mod helpers;

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use helpers::{
    TestEnv, golden_bam_cpg_calls, methylate_to_vcf, non_repetitive_seq, run_eval_meth,
    run_simulate,
};

/// Simulate EM-seq reads over a mixed-methylation contig and return the
/// cpg-truth bedGraph path.
fn simulate_cpg_truth(env: &TestEnv) -> PathBuf {
    let vcf = methylate_to_vcf(env, &env.fasta_path, 0.5, 7, "meth.vcf.gz");
    let bedgraph = env.dir.path().join("truth.bedGraph");
    let (ok, _, stderr) = run_simulate(&[
        "simulate",
        "-r",
        env.fasta_path.to_str().unwrap(),
        "-v",
        vcf.to_str().unwrap(),
        "-o",
        env.output_prefix().to_str().unwrap(),
        "--coverage",
        "20",
        "--read-length",
        "50",
        "--fragment-mean",
        "150",
        "--fragment-stddev",
        "20",
        "--methylation-mode",
        "em-seq",
        "--cpg-truth-bedgraph",
        bedgraph.to_str().unwrap(),
        "--seed",
        "42",
        "--threads",
        "1",
    ]);
    assert!(ok, "simulate failed: {stderr}");
    bedgraph
}

/// One truth CpG: its top-strand C and its methylated and unmethylated counts.
#[derive(Debug, Clone, Copy)]
struct TruthSite {
    start: u32,
    meth: u32,
    unmeth: u32,
}

/// Read the sites of a cpg-truth bedGraph.
fn read_truth(truth: &Path) -> Vec<TruthSite> {
    std::fs::read_to_string(truth)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with("track"))
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            TruthSite {
                start: f[1].parse().unwrap(),
                meth: f[4].parse().unwrap(),
                unmeth: f[5].parse().unwrap(),
            }
        })
        .collect()
}

/// Write `sites` as merged caller rows (MethylDackel `--mergeContext`, two
/// bases per CpG) on `contig`, and return the file's path.
fn write_calls(env: &TestEnv, name: &str, contig: &str, sites: &[TruthSite]) -> PathBuf {
    let mut text = String::new();
    for site in sites {
        let rate = 100 * site.meth / (site.meth + site.unmeth).max(1);
        writeln!(
            text,
            "{contig}\t{}\t{}\t{rate}\t{}\t{}",
            site.start,
            site.start + 2,
            site.meth,
            site.unmeth
        )
        .unwrap();
    }
    let path = env.dir.path().join(name);
    std::fs::write(&path, text).unwrap();
    path
}

/// Total calls at `sites`.
fn total_calls(sites: &[TruthSite]) -> u64 {
    sites.iter().map(|s| u64::from(s.meth) + u64::from(s.unmeth)).sum()
}

/// Run `eval-meth` and return `(success, stderr, header, data row)`; the
/// header and row are empty when the run fails.
fn try_eval_meth(
    env: &TestEnv,
    calls: &Path,
    truth: &Path,
    extra: &[&str],
) -> (bool, String, Vec<String>, Vec<String>) {
    let prefix = env.dir.path().join("eval_meth");
    let mut args = vec![
        "eval-meth",
        "--calls",
        calls.to_str().unwrap(),
        "--cpg-truth-bedgraph",
        truth.to_str().unwrap(),
        "-o",
        prefix.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    let (ok, _, stderr) = run_eval_meth(&args);
    if !ok {
        return (false, stderr, Vec::new(), Vec::new());
    }
    let text = std::fs::read_to_string(format!("{}.eval-meth.txt", prefix.display())).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').map(str::to_string).collect::<Vec<_>>());
    let header = lines.next().expect("header");
    let row = lines.next().expect("data row");
    assert!(lines.next().is_none(), "expected exactly one data row");
    (true, stderr, header, row)
}

/// Run `eval-meth`, which must succeed, and return the header and data row.
fn eval_meth(env: &TestEnv, calls: &Path, truth: &Path) -> (Vec<String>, Vec<String>) {
    let (ok, stderr, header, row) = try_eval_meth(env, calls, truth, &[]);
    assert!(ok, "eval-meth failed: {stderr}");
    (header, row)
}

/// Look up a column of the data row by header name.
fn column<'a>(header: &[String], row: &'a [String], name: &str) -> &'a str {
    let idx = header.iter().position(|h| h == name).unwrap_or_else(|| panic!("no {name}"));
    &row[idx]
}

/// Look up a numeric column of the data row by header name.
fn number(header: &[String], row: &[String], name: &str) -> f64 {
    column(header, row, name).parse().unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// The truth's own counts, as merged caller rows, cover every site with no bias.
#[test]
fn test_eval_meth_truth_as_calls_is_perfect() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let sites = read_truth(&truth);
    assert!(sites.len() > 10, "simulation produced too few covered CpGs");
    let calls = write_calls(&env, "calls.bedGraph", "chr1", &sites);
    let (ok, stderr, header, row) = try_eval_meth(&env, &calls, &truth, &[]);
    assert!(ok, "eval-meth failed: {stderr}");
    assert!(!stderr.contains("no contig in"), "unexpected contig warning: {stderr}");

    assert_eq!(column(&header, &row, "truth_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "matched_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "truth_calls"), total_calls(&sites).to_string());
    assert_eq!(column(&header, &row, "matched_calls"), total_calls(&sites).to_string());
    assert_eq!(column(&header, &row, "missed_sites"), "0");
    assert_eq!(column(&header, &row, "missed_calls"), "0");
    assert_eq!(column(&header, &row, "spurious_sites"), "0");
    assert_eq!(column(&header, &row, "bias"), "0.000000");
    assert_eq!(column(&header, &row, "scored_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "pearson_r"), "1.0000");
    assert_eq!(column(&header, &row, "rmse"), "0.0000");
}

/// A per-strand bedGraph (here the truth itself, one base per row) is
/// rejected with a pointer to `--mergeContext`.
#[test]
fn test_eval_meth_per_strand_calls_are_rejected() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let (ok, stderr, _, _) = try_eval_meth(&env, &truth, &truth, &[]);
    assert!(!ok, "eval-meth should reject one-base caller rows");
    assert!(stderr.contains("--mergeContext"), "{stderr}");
}

/// Dropping sites from the calls counts exactly those sites and their truth
/// calls as missed, and leaves the remaining sites unbiased.
#[test]
fn test_eval_meth_dropped_sites_are_missed() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let sites = read_truth(&truth);
    let (kept, dropped): (Vec<_>, Vec<_>) = sites.iter().enumerate().partition(|(i, _)| i % 3 != 0);
    let kept: Vec<TruthSite> = kept.into_iter().map(|(_, s)| *s).collect();
    let dropped: Vec<TruthSite> = dropped.into_iter().map(|(_, s)| *s).collect();
    let calls = write_calls(&env, "calls.bedGraph", "chr1", &kept);
    let (header, row) = eval_meth(&env, &calls, &truth);

    assert_eq!(column(&header, &row, "matched_sites"), kept.len().to_string());
    assert_eq!(column(&header, &row, "missed_sites"), dropped.len().to_string());
    assert_eq!(column(&header, &row, "missed_calls"), total_calls(&dropped).to_string());
    assert_eq!(column(&header, &row, "matched_calls"), total_calls(&kept).to_string());
    assert_eq!(column(&header, &row, "spurious_sites"), "0");
    assert_eq!(column(&header, &row, "bias"), "0.000000");
    assert_eq!(column(&header, &row, "rmse"), "0.0000");
}

/// Calls shifted one base off their CpG match no truth site: each is both a
/// missed truth site and a spurious caller site.
#[test]
fn test_eval_meth_shifted_sites_are_missed_and_spurious() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let sites = read_truth(&truth);
    // A CpG's G can never start another CpG, so start + 1 is never a truth site.
    let mut shifted = Vec::new();
    let calls: Vec<TruthSite> = sites
        .iter()
        .enumerate()
        .map(|(i, s)| {
            if i % 5 == 0 {
                shifted.push(*s);
                TruthSite { start: s.start + 1, ..*s }
            } else {
                *s
            }
        })
        .collect();
    let calls = write_calls(&env, "calls.bedGraph", "chr1", &calls);
    let (header, row) = eval_meth(&env, &calls, &truth);

    assert_eq!(column(&header, &row, "missed_sites"), shifted.len().to_string());
    assert_eq!(column(&header, &row, "spurious_sites"), shifted.len().to_string());
    assert_eq!(column(&header, &row, "spurious_calls"), total_calls(&shifted).to_string());
    assert_eq!(column(&header, &row, "missed_calls"), total_calls(&shifted).to_string());
}

/// Turning one unmethylated call per site into a methylated one raises
/// `matched_methylated_calls` by exactly that many over the expected count, and the
/// bias by that fraction of the calls.
#[test]
fn test_eval_meth_over_called_methylation_is_a_positive_bias() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let sites = read_truth(&truth);
    let mut flipped = 0u32;
    let calls: Vec<TruthSite> = sites
        .iter()
        .map(|s| {
            if s.unmeth > 0 {
                flipped += 1;
                TruthSite { start: s.start, meth: s.meth + 1, unmeth: s.unmeth - 1 }
            } else {
                *s
            }
        })
        .collect();
    assert!(flipped > 0, "no site had an unmethylated call to flip");
    let calls = write_calls(&env, "calls.bedGraph", "chr1", &calls);
    let (header, row) = eval_meth(&env, &calls, &truth);

    let methylated = number(&header, &row, "matched_methylated_calls");
    let expected = number(&header, &row, "expected_methylated_calls");
    assert!((methylated - expected - f64::from(flipped)).abs() < 1e-2, "{methylated} {expected}");
    #[expect(clippy::cast_precision_loss, reason = "test call counts are small")]
    let want = f64::from(flipped) / total_calls(&sites) as f64;
    let bias = number(&header, &row, "bias");
    assert!((bias - want).abs() < 1e-6, "bias {bias}, want {want}");
    assert!(number(&header, &row, "rmse") > 0.0);
    assert_eq!(column(&header, &row, "missed_sites"), "0");
}

/// `--min-calls` above every site's depth leaves no site to score, without
/// changing the counts or the bias.
#[test]
fn test_eval_meth_min_calls_limits_scored_sites() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let sites = read_truth(&truth);
    let calls = write_calls(&env, "calls.bedGraph", "chr1", &sites);
    let (ok, stderr, header, row) =
        try_eval_meth(&env, &calls, &truth, &["--min-calls", "1000000"]);
    assert!(ok, "eval-meth failed: {stderr}");
    assert_eq!(column(&header, &row, "matched_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "scored_sites"), "0");
    assert_eq!(column(&header, &row, "pearson_r"), "NA");
    assert_eq!(column(&header, &row, "rmse"), "NA");
    assert_eq!(column(&header, &row, "bias"), "0.000000");
}

/// `--min-calls 0` is rejected: every called site has at least one call.
#[test]
fn test_eval_meth_min_calls_zero_is_rejected() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(1_000))]);
    let (ok, _, stderr) = run_eval_meth(&[
        "eval-meth",
        "--calls",
        "unused.bedGraph",
        "--cpg-truth-bedgraph",
        "unused.bedGraph",
        "--min-calls",
        "0",
        "-o",
        env.dir.path().join("out").to_str().unwrap(),
    ]);
    assert!(!ok, "eval-meth should reject --min-calls 0");
    assert!(stderr.contains("--min-calls"), "{stderr}");
}

/// Calls on a contig the truth does not name (`1` for `chr1`) are all
/// spurious, and the run warns about the contig names.
#[test]
fn test_eval_meth_contig_name_mismatch_warns() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let sites = read_truth(&truth);
    let calls = write_calls(&env, "calls.bedGraph", "1", &sites);
    let (ok, stderr, header, row) = try_eval_meth(&env, &calls, &truth, &[]);
    assert!(ok, "eval-meth failed: {stderr}");
    assert!(stderr.contains("no contig in") && stderr.contains("\"1\""), "{stderr}");
    assert_eq!(column(&header, &row, "matched_sites"), "0");
    assert_eq!(column(&header, &row, "spurious_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "missed_sites"), sites.len().to_string());
}

/// A missing calls file is reported with its path.
#[test]
fn test_eval_meth_missing_calls_names_the_file() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(1_000))]);
    let truth = env.dir.path().join("truth.bedGraph");
    std::fs::write(&truth, "chr1\t100\t101\t100\t1\t0\n").unwrap();
    let missing = env.dir.path().join("absent.bedGraph");
    let (ok, _, stderr) = run_eval_meth(&[
        "eval-meth",
        "--calls",
        missing.to_str().unwrap(),
        "--cpg-truth-bedgraph",
        truth.to_str().unwrap(),
        "-o",
        env.dir.path().join("out").to_str().unwrap(),
    ]);
    assert!(!ok, "eval-meth should fail on a missing calls file");
    assert!(stderr.contains("absent.bedGraph"), "{stderr}");
}

/// A run that fails on its input leaves no output file behind.
#[test]
fn test_eval_meth_failure_writes_no_output() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(1_000))]);
    let truth = env.dir.path().join("truth.bedGraph");
    std::fs::write(&truth, "chr1\t100\t101\t100\t1\t0\n").unwrap();
    let calls = env.dir.path().join("calls.bedGraph");
    std::fs::write(&calls, "chr1\t100\t102\t100\tmany\t0\n").unwrap();
    let prefix = env.dir.path().join("out");
    let (ok, _, stderr) = run_eval_meth(&[
        "eval-meth",
        "--calls",
        calls.to_str().unwrap(),
        "--cpg-truth-bedgraph",
        truth.to_str().unwrap(),
        "-o",
        prefix.to_str().unwrap(),
    ]);
    assert!(!ok, "eval-meth should fail on a malformed calls file");
    assert!(stderr.contains("invalid n_methylated"), "{stderr}");
    assert!(!env.dir.path().join("out.eval-meth.txt").exists(), "failed run left an output file");
}

/// A missing output directory is reported before any input is read.
#[test]
fn test_eval_meth_missing_output_directory_is_reported() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(1_000))]);
    let prefix = env.dir.path().join("no_such_dir").join("out");
    let (ok, _, stderr) = run_eval_meth(&[
        "eval-meth",
        "--calls",
        "unused.bedGraph",
        "--cpg-truth-bedgraph",
        "unused.bedGraph",
        "-o",
        prefix.to_str().unwrap(),
    ]);
    assert!(!ok, "eval-meth should fail on a missing output directory");
    assert!(stderr.contains("Output directory does not exist"), "{stderr}");
}

/// Calls on a contig the truth lacks, next to calls on one it has, are
/// spurious without the all-contigs warning.
#[test]
fn test_eval_meth_extra_caller_contig_is_spurious_without_warning() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let truth = simulate_cpg_truth(&env);
    let sites = read_truth(&truth);
    let matched = write_calls(&env, "matched.bedGraph", "chr1", &sites);
    let extra = write_calls(&env, "extra.bedGraph", "chr2", &sites[..3]);
    let calls = env.dir.path().join("calls.bedGraph");
    let text =
        std::fs::read_to_string(&matched).unwrap() + &std::fs::read_to_string(&extra).unwrap();
    std::fs::write(&calls, text).unwrap();
    let (ok, stderr, header, row) = try_eval_meth(&env, &calls, &truth, &[]);
    assert!(ok, "eval-meth failed: {stderr}");
    assert!(!stderr.contains("no contig in"), "unexpected contig warning: {stderr}");
    assert_eq!(column(&header, &row, "matched_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "spurious_sites"), "3");
    assert_eq!(column(&header, &row, "spurious_calls"), total_calls(&sites[..3]).to_string());
}

/// Calls rebuilt from the golden BAM's own `YM:Z` tags, with overlapping mates
/// of one fragment counted once, score exactly against the truth.
#[test]
fn test_eval_meth_golden_bam_calls_are_perfect() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let vcf = methylate_to_vcf(&env, &env.fasta_path, 0.5, 7, "meth.vcf.gz");
    let truth = env.dir.path().join("truth.bedGraph");
    // 2 x 100 bases of ~150-base fragments: most mates overlap.
    let (ok, _, stderr) = run_simulate(&[
        "simulate",
        "-r",
        env.fasta_path.to_str().unwrap(),
        "-v",
        vcf.to_str().unwrap(),
        "-o",
        env.output_prefix().to_str().unwrap(),
        "--coverage",
        "20",
        "--read-length",
        "100",
        "--fragment-mean",
        "150",
        "--fragment-stddev",
        "20",
        "--methylation-mode",
        "em-seq",
        "--methylation-conversion-rate",
        "1.0",
        "--methylation-failure-rate",
        "0.0",
        "--cpg-truth-bedgraph",
        truth.to_str().unwrap(),
        "--golden-bam",
        "--seed",
        "42",
        "--threads",
        "1",
    ]);
    assert!(ok, "simulate failed: {stderr}");
    let golden = golden_bam_cpg_calls(&env.output_prefix().with_extension("golden.bam"));
    let mut sites: Vec<TruthSite> = golden
        .into_iter()
        .map(|(start, (meth, unmeth))| TruthSite { start, meth, unmeth })
        .collect();
    sites.sort_unstable_by_key(|s| s.start);
    let calls = write_calls(&env, "golden.bedGraph", "chr1", &sites);
    let (header, row) = eval_meth(&env, &calls, &truth);

    assert_eq!(column(&header, &row, "truth_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "missed_sites"), "0");
    assert_eq!(column(&header, &row, "spurious_sites"), "0");
    assert_eq!(column(&header, &row, "bias"), "0.000000");
    assert_eq!(column(&header, &row, "rmse"), "0.0000");
}

/// A caller's merged calls serve as the truth for the same caller: calls
/// scored against themselves are perfect, and a perturbed copy is scored
/// against the original.
#[test]
fn test_eval_meth_accepts_merged_rows_as_truth() {
    let env = TestEnv::new(&[("chr1", &non_repetitive_seq(4_000))]);
    let sites = read_truth(&simulate_cpg_truth(&env));
    let baseline = write_calls(&env, "baseline.bedGraph", "chr1", &sites);
    let kept: Vec<TruthSite> = sites.iter().copied().skip(1).collect();
    let calls = write_calls(&env, "calls.bedGraph", "chr1", &kept);
    let (header, row) = eval_meth(&env, &calls, &baseline);

    assert_eq!(column(&header, &row, "truth_sites"), sites.len().to_string());
    assert_eq!(column(&header, &row, "matched_sites"), kept.len().to_string());
    assert_eq!(column(&header, &row, "missed_sites"), "1");
    assert_eq!(column(&header, &row, "bias"), "0.000000");
}
