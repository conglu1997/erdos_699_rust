use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashSet};
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{
    atomic::{AtomicBool, Ordering},
    Arc,
};
use std::thread;
use std::time::Instant;

use chrono::Local;
use clap::{Parser, ValueEnum};
use crossbeam_channel::{unbounded, Receiver, Sender};
use scanner_core::{
    scan_row, NearMissMode, PairRecord, PrimeTables, RowDiagnostics, RowResult, ScanConfig,
    StageTimings, Strategy,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, ValueEnum)]
enum ModeArg {
    None,
    Count,
    All,
}

impl From<ModeArg> for NearMissMode {
    fn from(value: ModeArg) -> Self {
        match value {
            ModeArg::None => NearMissMode::None,
            ModeArg::Count => NearMissMode::Count,
            ModeArg::All => NearMissMode::All,
        }
    }
}

#[derive(Clone, Debug, ValueEnum)]
enum StrategyArg {
    Lucas,
    Legendre,
}

#[derive(Clone, Debug, ValueEnum)]
enum FamilyArg {
    I2,
    I3,
    Both,
}

impl From<StrategyArg> for Strategy {
    fn from(value: StrategyArg) -> Self {
        match value {
            StrategyArg::Lucas => Strategy::Lucas,
            StrategyArg::Legendre => Strategy::Legendre,
        }
    }
}

#[derive(Parser, Debug)]
#[command(
    author,
    version,
    about = "Pure Rust scanner for Erdős Problem 699 (weak vs strong)"
)]
struct Args {
    /// Start of n range (inclusive).
    #[arg(long, default_value_t = 4)]
    n_min: u32,

    /// End of n range (inclusive). Optional when --unbounded is provided.
    #[arg(long)]
    n_max: Option<u32>,

    /// Run until interrupted (requires --unbounded).
    #[arg(long)]
    unbounded: bool,

    /// Output JSONL path (appends/resumes).
    #[arg(long, default_value = "logs/scan.jsonl")]
    output: PathBuf,

    /// Root folder for run artifacts (defaults to logs/run-<timestamp> or the parent of --output when provided).
    #[arg(long)]
    run_dir: Option<PathBuf>,

    /// Near-miss collection mode.
    #[arg(long, value_enum, default_value = "all")]
    near_miss_mode: ModeArg,

    /// Skip near-miss collection and shared prime materialization.
    #[arg(long)]
    fast: bool,

    /// Log near-miss counts/sample to stdout.
    #[arg(long)]
    log_near_misses: bool,

    /// Log min/max shared prime per row.
    #[arg(long)]
    log_shared_extremes: bool,

    /// Largest prime stored as a bitmap; larger primes use interval representations.
    #[arg(long, default_value_t = 2_000)]
    max_bitmap_prime: u32,

    /// Divisibility strategy (Lucas digit test or Legendre valuations).
    #[arg(long, value_enum, default_value = "lucas")]
    strategy: StrategyArg,

    /// Only write rows that contain anomalies (weak counterexamples or near misses).
    #[arg(long)]
    anomalies_only: bool,

    /// Optional JSON progress log that records the max n seen and row counts as scanning advances.
    #[arg(long)]
    progress_json: Option<PathBuf>,

    /// Worker count (values > 1 enable threading).
    #[arg(long, default_value_t = 1)]
    workers: usize,

    /// Chunk size for task dispatch (number of n values per task).
    #[arg(long, default_value_t = 50)]
    chunk_size: u32,

    /// Emit per-row timing (microseconds) into output JSONL and print a summary.
    #[arg(long)]
    profile: bool,

    /// Optional JSONL path for profiling samples; written only when --profile is set.
    #[arg(long)]
    profile_jsonl: Option<PathBuf>,

    /// Optional JSONL path for detailed per-row profiling (includes config context); written only when --profile is set.
    #[arg(long)]
    profile_detail_jsonl: Option<PathBuf>,

    /// Optional JSON path for aggregated profiling summary (averages/maxima); written only when --profile is set.
    #[arg(long)]
    profile_summary_json: Option<PathBuf>,

    /// Optional targeted family scan (skips full n-range).
    #[arg(long, value_enum)]
    family: Option<FamilyArg>,

    /// Exponent bounds for i=2 family (n = 2^k).
    #[arg(long, default_value_t = 2)]
    k_min: u32,
    #[arg(long, default_value_t = 32)]
    k_max: u32,

    /// Exponent bounds for i=3 family (n = 3^m + 1).
    #[arg(long, default_value_t = 2)]
    m_min: u32,
    #[arg(long, default_value_t = 20)]
    m_max: u32,
}

#[derive(Serialize, Clone)]
struct RowEnvelope {
    n: u32,
    strategy: String,
    weak_counterexample: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    counterexample: Option<PairRecord>,
    #[serde(skip_serializing_if = "Option::is_none")]
    near_miss_count: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    near_misses: Option<Vec<PairRecord>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    min_shared_prime: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    max_shared_prime: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    profile_micros: Option<u64>,
}

#[derive(Clone)]
struct RowOutput {
    n: u32,
    envelope: RowEnvelope,
    stage_timings: Option<StageTimings>,
    diagnostics: Option<RowDiagnostics>,
}

const SLOW_ROW_LIMIT: usize = 100;

#[derive(Clone, Debug, Serialize, PartialEq, Eq)]
struct SlowRowRecord {
    n: u32,
    micros: u64,
    gap: u32,
    i_limit: u32,
    primes_in_play: usize,
    bitmap_supports: usize,
    interval_supports: usize,
    or_words_touched: u64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct SlowRowEntry {
    micros: u64,
    record: SlowRowRecord,
}

impl Ord for SlowRowEntry {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.micros
            .cmp(&other.micros)
            .then_with(|| self.record.n.cmp(&other.record.n))
    }
}

impl PartialOrd for SlowRowEntry {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

fn powers_of_two_in_range(k_min: u32, k_max: u32) -> Vec<u32> {
    let mut ns = Vec::new();
    for k in k_min..=k_max {
        if k >= 32 {
            break;
        }
        let n = 1u32.checked_shl(k).unwrap_or(0);
        if n == 0 {
            break;
        }
        ns.push(n);
    }
    ns
}

fn powers_of_three_plus_one(m_min: u32, m_max: u32) -> Vec<u32> {
    let mut ns = Vec::new();
    for m in m_min..=m_max {
        let mut pow: u128 = 1;
        for _ in 0..m {
            pow = pow.saturating_mul(3);
            if pow > u32::MAX as u128 {
                break;
            }
        }
        let n = pow.saturating_add(1);
        if n > u32::MAX as u128 {
            break;
        }
        ns.push(n as u32);
    }
    ns
}

fn dedup_sorted(ns: &mut Vec<u32>) {
    ns.sort_unstable();
    ns.dedup();
}

fn ranges_from_list(ns: &[u32], chunk_size: u32) -> Vec<(u32, u32)> {
    if ns.is_empty() {
        return Vec::new();
    }
    let mut ranges = Vec::new();
    let mut start = ns[0];
    let mut prev = ns[0];
    let mut count: u32 = 1;
    for &n in ns.iter().skip(1) {
        let contiguous = n == prev.saturating_add(1);
        let full = count >= chunk_size;
        if !contiguous || full {
            ranges.push((start, prev));
            start = n;
            count = 1;
        } else {
            count += 1;
        }
        prev = n;
    }
    ranges.push((start, prev));
    ranges
}

fn record_slowest_rows(heap: &mut BinaryHeap<Reverse<SlowRowEntry>>, record: SlowRowRecord) {
    let entry = SlowRowEntry {
        micros: record.micros,
        record,
    };
    if heap.len() < SLOW_ROW_LIMIT {
        heap.push(Reverse(entry));
        return;
    }
    if let Some(mut min_entry) = heap.peek_mut() {
        if entry > min_entry.0 {
            *min_entry = Reverse(entry);
        }
    }
}

fn collect_slowest_rows(heap: &BinaryHeap<Reverse<SlowRowEntry>>) -> Vec<SlowRowRecord> {
    let mut rows: Vec<SlowRowRecord> = heap.iter().map(|entry| entry.0.record.clone()).collect();
    rows.sort_unstable_by(|a, b| b.micros.cmp(&a.micros).then_with(|| b.n.cmp(&a.n)));
    rows
}

#[derive(Debug, Deserialize)]
#[allow(dead_code)]
struct ProgressSnapshot {
    n_min: u32,
    n_max: Option<u32>,
    rows_seen: u64,
    rows_written: u64,
    anomalies_written: u64,
    max_seen: Option<u32>,
    stopped_early: bool,
}

#[derive(Default)]
struct ProfileStats {
    rows: u64,
    total_micros: u64,
    max_micros: u64,
    slowest_n: Option<u32>,
    samples: Vec<(u64, u32)>,
}

impl ProfileStats {
    fn record(&mut self, n: u32, micros: u64) {
        self.rows += 1;
        self.total_micros += micros;
        if micros > self.max_micros {
            self.max_micros = micros;
            self.slowest_n = Some(n);
        }
        self.samples.push((micros, n));
    }
}

#[derive(Default)]
struct StageStats {
    rows: u64,
    support_total: u64,
    support_max: u64,
    weak_total: u64,
    weak_max: u64,
    near_total: u64,
    near_max: u64,
    support_samples: Vec<u64>,
    weak_samples: Vec<u64>,
    near_samples: Vec<u64>,
}

impl StageStats {
    fn record(&mut self, timings: &StageTimings) {
        self.rows += 1;
        self.support_total += timings.support_build_micros;
        self.support_max = self.support_max.max(timings.support_build_micros);
        self.weak_total += timings.weak_scan_micros;
        self.weak_max = self.weak_max.max(timings.weak_scan_micros);
        self.near_total += timings.near_miss_micros;
        self.near_max = self.near_max.max(timings.near_miss_micros);
        self.support_samples.push(timings.support_build_micros);
        self.weak_samples.push(timings.weak_scan_micros);
        self.near_samples.push(timings.near_miss_micros);
    }
}

#[derive(Clone)]
struct ProfileContext {
    near_miss_mode: &'static str,
    collect_shared: bool,
    max_bitmap_prime: u32,
    chunk_size: u32,
    worker_count: usize,
    fast: bool,
}

fn percentile(values: &mut [u64], pct: f64) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_unstable();
    let rank = pct.clamp(0.0, 100.0) / 100.0 * (values.len() as f64 - 1.0);
    let lower = rank.floor() as usize;
    let upper = rank.ceil() as usize;
    if lower == upper {
        Some(values[lower] as f64)
    } else {
        let weight = rank - lower as f64;
        Some(values[lower] as f64 * (1.0 - weight) + values[upper] as f64 * weight)
    }
}

fn load_seen_ns(path: &PathBuf) -> std::io::Result<HashSet<u32>> {
    if !path.exists() {
        return Ok(HashSet::new());
    }
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut seen = HashSet::new();
    for (idx, line) in reader.lines().enumerate() {
        let line_no = idx + 1;
        let text = line?;
        if text.trim().is_empty() {
            continue;
        }
        let value = serde_json::from_str::<serde_json::Value>(&text).map_err(|err| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!(
                    "invalid JSON in {} at line {}: {err}",
                    path.display(),
                    line_no
                ),
            )
        })?;
        let n_val = value.get("n").and_then(|v| v.as_u64()).ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!(
                    "missing numeric field `n` in {} at line {}",
                    path.display(),
                    line_no
                ),
            )
        })?;
        seen.insert(n_val as u32);
    }
    Ok(seen)
}

fn summarize_row(
    row: &RowResult,
    mode: NearMissMode,
    strategy: Strategy,
    profile_micros: Option<u64>,
) -> RowEnvelope {
    let near_misses_full = if mode == NearMissMode::All {
        Some(row.near_misses.clone())
    } else {
        None
    };
    RowEnvelope {
        n: row.n,
        strategy: strategy.as_str().to_string(),
        weak_counterexample: row.weak_counterexample.is_some(),
        counterexample: row.weak_counterexample.clone(),
        near_miss_count: if mode == NearMissMode::None {
            None
        } else {
            Some(row.near_miss_count)
        },
        near_misses: near_misses_full,
        min_shared_prime: row.min_shared_prime,
        max_shared_prime: row.max_shared_prime,
        profile_micros,
    }
}

fn write_progress_snapshot(
    path: &Path,
    n_min: u32,
    n_max: Option<u32>,
    rows_seen: u64,
    rows_written: u64,
    anomalies_written: u64,
    max_seen: Option<u32>,
    stopped_early: bool,
) -> std::io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let payload = serde_json::json!({
        "n_min": n_min,
        "n_max": n_max,
        "rows_seen": rows_seen,
        "rows_written": rows_written,
        "anomalies_written": anomalies_written,
        "max_seen": max_seen,
        "stopped_early": stopped_early,
    });
    std::fs::write(path, serde_json::to_vec_pretty(&payload)?)?;
    Ok(())
}

fn default_run_dir() -> PathBuf {
    let now = Local::now();
    let name = format!("run-{}", now.format("%Y%m%d-%H%M%S"));
    PathBuf::from("logs").join(name)
}

fn load_progress_snapshot(path: &Path) -> Option<ProgressSnapshot> {
    let data = std::fs::read_to_string(path).ok()?;
    serde_json::from_str::<ProgressSnapshot>(&data).ok()
}

fn write_command_meta(run_dir: &Path) -> std::io::Result<()> {
    let cmdline = std::env::args().collect::<Vec<_>>().join(" ");
    let started_at = Local::now().to_rfc3339();
    let cwd = std::env::current_dir().unwrap_or_default();
    let meta = format!(
        "started_at: {started_at}\ncwd: {}\ncmd: {cmdline}\n",
        cwd.display()
    );
    let path = run_dir.join("command.txt");
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    std::fs::write(path, meta)?;
    Ok(())
}

fn write_profile_summary_file(
    path: &Path,
    stats: &ProfileStats,
    stage_stats: &StageStats,
    slow_rows: &[SlowRowRecord],
) -> std::io::Result<()> {
    let rows = stats.rows.max(1);
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let support_avg = if stage_stats.rows > 0 {
        stage_stats.support_total as f64 / stage_stats.rows as f64
    } else {
        0.0
    };
    let weak_avg = if stage_stats.rows > 0 {
        stage_stats.weak_total as f64 / stage_stats.rows as f64
    } else {
        0.0
    };
    let near_avg = if stage_stats.rows > 0 {
        stage_stats.near_total as f64 / stage_stats.rows as f64
    } else {
        0.0
    };

    let mut total_samples: Vec<u64> = stats.samples.iter().map(|(m, _)| *m).collect();
    let mut support_samples = stage_stats.support_samples.clone();
    let mut weak_samples = stage_stats.weak_samples.clone();
    let mut near_samples = stage_stats.near_samples.clone();

    let total_median = percentile(&mut total_samples, 50.0);
    let total_p95 = percentile(&mut total_samples, 95.0);
    let total_p99 = percentile(&mut total_samples, 99.0);
    let support_median = percentile(&mut support_samples, 50.0);
    let support_p95 = percentile(&mut support_samples, 95.0);
    let weak_median = percentile(&mut weak_samples, 50.0);
    let weak_p95 = percentile(&mut weak_samples, 95.0);
    let near_median = percentile(&mut near_samples, 50.0);
    let near_p95 = percentile(&mut near_samples, 95.0);

    let mut top_rows = stats.samples.clone();
    top_rows.sort_unstable_by(|a, b| b.0.cmp(&a.0));
    top_rows.truncate(5);

    let mut writer = BufWriter::new(File::create(path)?);
    let summary = serde_json::json!({
        "rows": stats.rows,
        "total": {
            "avg_micros": stats.total_micros as f64 / rows as f64,
            "max_micros": stats.max_micros,
            "slowest_n": stats.slowest_n,
            "median_micros": total_median,
            "p95_micros": total_p95,
            "p99_micros": total_p99,
            "top_rows": top_rows,
        },
        "support_build": {
            "avg_micros": support_avg,
            "max_micros": stage_stats.support_max,
            "total_micros": stage_stats.support_total,
            "median_micros": support_median,
            "p95_micros": support_p95,
        },
        "weak_scan": {
            "avg_micros": weak_avg,
            "max_micros": stage_stats.weak_max,
            "total_micros": stage_stats.weak_total,
            "median_micros": weak_median,
            "p95_micros": weak_p95,
        },
        "near_miss": {
            "avg_micros": near_avg,
            "max_micros": stage_stats.near_max,
            "total_micros": stage_stats.near_total,
            "median_micros": near_median,
            "p95_micros": near_p95,
        },
        "slowest_rows": slow_rows,
    });
    writeln!(writer, "{summary}")?;
    writer.flush()?;
    Ok(())
}

fn writer_loop(
    output_path: PathBuf,
    n_min: u32,
    n_max: Option<u32>,
    log_near_misses: bool,
    log_shared_extremes: bool,
    profile_path: Option<PathBuf>,
    profile_detail: Option<(PathBuf, ProfileContext)>,
    profile_summary: Option<PathBuf>,
    progress_json: Option<PathBuf>,
    anomalies_only: bool,
    initial_progress: Option<ProgressSnapshot>,
    result_rx: Receiver<RowOutput>,
    stop: Arc<AtomicBool>,
    initial_seen: HashSet<u32>,
) -> std::io::Result<ProfileStats> {
    let mut seen = initial_seen;
    let mut out = BufWriter::new(
        OpenOptions::new()
            .create(true)
            .append(true)
            .open(&output_path)?,
    );
    let mut profile_writer = if let Some(path) = profile_path {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        Some(BufWriter::new(
            OpenOptions::new().create(true).append(true).open(path)?,
        ))
    } else {
        None
    };
    let mut profile_detail_writer = if let Some((path, ctx)) = profile_detail {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        Some((
            BufWriter::new(OpenOptions::new().create(true).append(true).open(path)?),
            ctx,
        ))
    } else {
        None
    };

    let mut stats = ProfileStats::default();
    let mut stage_stats = StageStats::default();
    let mut slow_rows: BinaryHeap<Reverse<SlowRowEntry>> = BinaryHeap::new();
    let mut rows_seen: u64 = initial_progress.as_ref().map(|p| p.rows_seen).unwrap_or(0);
    let mut rows_written: u64 = initial_progress
        .as_ref()
        .map(|p| p.rows_written)
        .unwrap_or(0);
    let mut anomalies_written: u64 = initial_progress
        .as_ref()
        .map(|p| p.anomalies_written)
        .unwrap_or(0);
    let mut max_seen: Option<u32> = initial_progress.as_ref().and_then(|p| p.max_seen);
    let progress_interval: u64 = 1_000;
    let mut last_progress_write = rows_seen;

    while let Ok(row_out) = result_rx.recv() {
        let has_near_miss = row_out.envelope.near_miss_count.unwrap_or(0) > 0;
        let has_anomaly = row_out.envelope.weak_counterexample || has_near_miss;
        let should_write = !anomalies_only || has_anomaly;

        if seen.insert(row_out.n) {
            rows_seen += 1;
            max_seen = Some(max_seen.map_or(row_out.n, |m| m.max(row_out.n)));

            if should_write {
                rows_written += 1;
                if has_anomaly {
                    anomalies_written += 1;
                }
                let line = serde_json::to_string(&row_out.envelope)
                    .expect("row serialization should succeed");
                writeln!(out, "{line}")?;
                out.flush()?;

                if log_near_misses {
                    if let Some(count) = row_out.envelope.near_miss_count {
                        if count > 0 {
                            println!("[near-miss] n={}, count={}", row_out.n, count);
                        }
                    }
                }
                if log_shared_extremes {
                    if row_out.envelope.min_shared_prime.is_some()
                        || row_out.envelope.max_shared_prime.is_some()
                    {
                        println!(
                            "[shared-extremes] n={}, min_shared={:?}, max_shared={:?}",
                            row_out.n,
                            row_out.envelope.min_shared_prime,
                            row_out.envelope.max_shared_prime
                        );
                    }
                }
            }

            if let Some(micros) = row_out.envelope.profile_micros {
                stats.record(row_out.n, micros);
                if let Some(writer) = profile_writer.as_mut() {
                    let payload = serde_json::json!({
                        "n": row_out.n,
                        "micros": micros,
                    });
                    writeln!(writer, "{payload}")?;
                }
                if let Some((writer, ctx)) = profile_detail_writer.as_mut() {
                    let payload = serde_json::json!({
                        "n": row_out.n,
                        "micros": micros,
                        "near_miss_mode": ctx.near_miss_mode,
                        "strategy": row_out.envelope.strategy,
                        "collect_shared": ctx.collect_shared,
                        "max_bitmap_prime": ctx.max_bitmap_prime,
                        "chunk_size": ctx.chunk_size,
                        "worker_count": ctx.worker_count,
                        "fast": ctx.fast,
                        "weak_counterexample": row_out.envelope.weak_counterexample,
                        "near_miss_count": row_out.envelope.near_miss_count,
                        "near_misses": row_out.envelope.near_misses.clone(),
                        "min_shared_prime": row_out.envelope.min_shared_prime,
                        "max_shared_prime": row_out.envelope.max_shared_prime,
                        "stage_timings": row_out.stage_timings,
                    });
                    writeln!(writer, "{payload}")?;
                }
                if let Some(timings) = row_out.stage_timings.as_ref() {
                    stage_stats.record(timings);
                }
                if let Some(diag) = row_out.diagnostics.as_ref() {
                    let record = SlowRowRecord {
                        n: row_out.n,
                        micros,
                        gap: diag.gap,
                        i_limit: diag.i_limit,
                        primes_in_play: diag.primes_in_play,
                        bitmap_supports: diag.bitmap_supports,
                        interval_supports: diag.interval_supports,
                        or_words_touched: diag.or_words_touched,
                    };
                    record_slowest_rows(&mut slow_rows, record);
                }
                if let Some(path) = profile_summary.as_ref() {
                    if stats.rows % 500 == 0 {
                        let slow_snapshot = collect_slowest_rows(&slow_rows);
                        write_profile_summary_file(path, &stats, &stage_stats, &slow_snapshot)?;
                    }
                }
            }
            if let Some(path) = progress_json.as_ref() {
                if rows_seen == 1
                    || rows_seen.saturating_sub(last_progress_write) >= progress_interval
                {
                    write_progress_snapshot(
                        path,
                        n_min,
                        n_max,
                        rows_seen,
                        rows_written,
                        anomalies_written,
                        max_seen,
                        stop.load(Ordering::SeqCst),
                    )?;
                    last_progress_write = rows_seen;
                }
            }

            if row_out.envelope.weak_counterexample {
                stop.store(true, Ordering::SeqCst);
            }
        }
    }
    out.flush()?;
    if let Some(writer) = profile_writer.as_mut() {
        writer.flush()?;
    }
    if let Some((writer, _)) = profile_detail_writer.as_mut() {
        writer.flush()?;
    }
    if let Some(path) = progress_json.as_ref() {
        write_progress_snapshot(
            path,
            n_min,
            n_max,
            rows_seen,
            rows_written,
            anomalies_written,
            max_seen,
            stop.load(Ordering::SeqCst),
        )?;
    }
    if let Some(path) = profile_summary {
        let slow_snapshot = collect_slowest_rows(&slow_rows);
        write_profile_summary_file(&path, &stats, &stage_stats, &slow_snapshot)?;
    }
    Ok(stats)
}

fn worker_loop(
    task_rx: Receiver<Option<(u32, u32)>>,
    result_tx: Sender<RowOutput>,
    stop: Arc<AtomicBool>,
    config: ScanConfig,
    profile: bool,
    shared_tables: Option<Arc<PrimeTables>>,
) {
    let mut cached_tables: Option<Arc<PrimeTables>> = shared_tables;
    let mut cached_limit = cached_tables.as_ref().map(|t| t.limit()).unwrap_or(0);
    loop {
        let task = task_rx.recv().ok();
        let Some(task) = task else { break };
        let Some((start, end)) = task else { break };
        if stop.load(Ordering::SeqCst) {
            break;
        }
        let chunk_max = end;
        if chunk_max > cached_limit {
            cached_tables = Some(Arc::new(PrimeTables::up_to(chunk_max)));
            cached_limit = chunk_max;
        }
        let tables = cached_tables.as_ref().expect("prime tables should exist");
        for n in start..=end {
            if stop.load(Ordering::SeqCst) {
                break;
            }
            let t0 = profile.then_some(Instant::now());
            let row = scan_row(n, tables, &config);
            let duration = t0.map(|t| t.elapsed().as_micros() as u64);
            let envelope = summarize_row(&row, config.near_miss_mode, config.strategy, duration);
            let _ = result_tx.send(RowOutput {
                n,
                envelope,
                stage_timings: row.stage_timings.clone(),
                diagnostics: row.diagnostics.clone(),
            });
            if row.weak_counterexample.is_some() {
                stop.store(true, Ordering::SeqCst);
                break;
            }
        }
    }
}

fn compute_missing_and_start(
    n_min: u32,
    n_max: Option<u32>,
    seen: &HashSet<u32>,
    anomalies_only: bool,
    progress: Option<&ProgressSnapshot>,
) -> (Vec<u32>, u32) {
    if anomalies_only {
        let progress_max = progress.and_then(|p| p.max_seen);
        let seen_max = seen.iter().copied().max();
        let max_seen = progress_max.or(seen_max);
        let start = max_seen
            .map(|m| std::cmp::max(n_min, m.saturating_add(1)))
            .unwrap_or(n_min);
        return (Vec::new(), start);
    }

    if seen.is_empty() {
        return (Vec::new(), n_min);
    }
    let max_seen = *seen.iter().max().unwrap();
    let expected_max = n_max.map(|m| m.min(max_seen)).unwrap_or(max_seen);
    let mut missing: Vec<u32> = (n_min..=expected_max)
        .filter(|v| !seen.contains(v))
        .collect();
    missing.sort_unstable();
    let start = std::cmp::max(n_min, max_seen.saturating_add(1));
    (missing, start)
}

fn near_miss_mode_str(mode: NearMissMode) -> &'static str {
    match mode {
        NearMissMode::None => "none",
        NearMissMode::Count => "count",
        NearMissMode::All => "all",
    }
}

fn main() -> std::io::Result<()> {
    let args = Args::parse();

    if args.family.is_none() && !args.unbounded && args.n_max.is_none() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "Provide --n-max or use --unbounded for an open-ended scan",
        ));
    }
    if let Some(n_max) = args.n_max {
        if args.n_min < 1 || args.n_min > n_max {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "Require 1 <= n_min <= n_max",
            ));
        }
    }
    if args.chunk_size == 0 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "Chunk size must be positive",
        ));
    }

    let default_output = PathBuf::from("logs/scan.jsonl");
    let inferred_run_dir = if let Some(run_dir) = args.run_dir.clone() {
        Some(run_dir)
    } else if args.output == default_output {
        Some(default_run_dir())
    } else {
        None
    };
    if let Some(run_dir) = inferred_run_dir.as_ref() {
        std::fs::create_dir_all(run_dir)?;
        write_command_meta(run_dir)?;
    }

    let output_path = if args.output == default_output {
        inferred_run_dir
            .as_ref()
            .map(|dir| dir.join("scan.jsonl"))
            .unwrap_or_else(|| default_output.clone())
    } else {
        args.output.clone()
    };

    let family_ns = if let Some(family) = args.family.clone() {
        let mut ns = Vec::new();
        match family {
            FamilyArg::I2 => {
                ns.extend(powers_of_two_in_range(args.k_min, args.k_max));
            }
            FamilyArg::I3 => {
                ns.extend(powers_of_three_plus_one(args.m_min, args.m_max));
            }
            FamilyArg::Both => {
                ns.extend(powers_of_two_in_range(args.k_min, args.k_max));
                ns.extend(powers_of_three_plus_one(args.m_min, args.m_max));
            }
        }
        let mut ns = ns;
        dedup_sorted(&mut ns);
        if ns.is_empty() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "Family scan produced no n values; adjust exponent bounds",
            ));
        }
        Some(ns)
    } else {
        None
    };

    let profile_enabled = args.profile;
    let near_miss_mode = args.near_miss_mode.into();
    let requires_shared = args.log_near_misses
        || args.log_shared_extremes
        || matches!(near_miss_mode, NearMissMode::All);
    let mut collect_shared = requires_shared;
    if args.fast {
        if requires_shared {
            eprintln!(
                "[warn] --fast requested but shared prime/gcd logging is enabled; keeping shared primes"
            );
        } else {
            collect_shared = false;
        }
    }
    let config = ScanConfig {
        near_miss_mode,
        collect_shared,
        max_bitmap_prime: args.max_bitmap_prime,
        strategy: args.strategy.into(),
        profile_stages: profile_enabled,
        collect_row_metrics: profile_enabled,
    };
    let requested_workers = args.workers.max(1);
    let worker_count = requested_workers;
    let profile_context = if profile_enabled {
        Some(ProfileContext {
            near_miss_mode: near_miss_mode_str(near_miss_mode),
            collect_shared,
            max_bitmap_prime: config.max_bitmap_prime,
            chunk_size: args.chunk_size,
            worker_count,
            fast: args.fast,
        })
    } else {
        None
    };

    if let Some(parent) = args.output.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    if let Some(parent) = output_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    // Touch output early to surface path errors before spawning threads.
    OpenOptions::new()
        .create(true)
        .append(true)
        .open(&output_path)?;

    let resume_enabled = !profile_enabled;
    let anomalies_only = args.anomalies_only;
    let progress_path = if anomalies_only {
        args.progress_json.clone().or_else(|| {
            inferred_run_dir
                .as_ref()
                .map(|dir| dir.join("progress.json"))
        })
    } else {
        args.progress_json.clone()
    };
    let progress_snapshot = progress_path
        .as_ref()
        .and_then(|p| load_progress_snapshot(p));
    let seen = if resume_enabled {
        load_seen_ns(&output_path)?
    } else {
        HashSet::new()
    };
    let mut scan_ns = family_ns.clone();
    if let Some(ns) = scan_ns.as_mut() {
        ns.retain(|n| !seen.contains(n));
    }
    let (missing, mut next_n) = if scan_ns.is_none() && resume_enabled {
        compute_missing_and_start(
            args.n_min,
            args.n_max,
            &seen,
            anomalies_only,
            progress_snapshot.as_ref(),
        )
    } else {
        (Vec::new(), args.n_min)
    };

    let log_near_misses = args.log_near_misses;
    let log_shared_extremes = args.log_shared_extremes;
    let stop = Arc::new(AtomicBool::new(false));
    let (task_tx, task_rx) = unbounded::<Option<(u32, u32)>>();
    let (result_tx, result_rx) = unbounded::<RowOutput>();

    let writer_stop = stop.clone();
    let writer_output = output_path.clone();
    let writer_profile_path: Option<PathBuf> = None;
    let writer_profile_detail = if profile_enabled {
        args.profile_detail_jsonl.clone().or_else(|| {
            args.profile_jsonl.clone().or_else(|| {
                inferred_run_dir
                    .as_ref()
                    .map(|dir| dir.join("profile_detail.jsonl"))
            })
        })
    } else {
        None
    };
    let writer_profile_summary = if profile_enabled {
        args.profile_summary_json.clone().or_else(|| {
            inferred_run_dir
                .as_ref()
                .map(|dir| dir.join("profile_summary.json"))
        })
    } else {
        None
    };
    let writer_progress_json = progress_path.clone();
    let anomalies_only = args.anomalies_only;
    let n_min = scan_ns
        .as_ref()
        .and_then(|v| v.first().copied())
        .unwrap_or(args.n_min);
    let n_max = scan_ns
        .as_ref()
        .and_then(|v| v.last().copied())
        .or(args.n_max);
    let writer_handle = thread::spawn(move || {
        writer_loop(
            writer_output,
            n_min,
            n_max,
            log_near_misses,
            log_shared_extremes,
            writer_profile_path,
            writer_profile_detail.zip(profile_context),
            writer_profile_summary,
            writer_progress_json,
            anomalies_only,
            progress_snapshot,
            result_rx,
            writer_stop,
            seen,
        )
    });

    let max_table_n = scan_ns
        .as_ref()
        .and_then(|v| v.last().copied())
        .or(args.n_max);
    let shared_tables = max_table_n.map(|limit| Arc::new(PrimeTables::up_to(limit)));
    let mut worker_handles = Vec::with_capacity(worker_count);
    for _ in 0..worker_count {
        let rx = task_rx.clone();
        let tx = result_tx.clone();
        let stop_flag = stop.clone();
        let worker_config = config.clone();
        let profile = profile_enabled;
        let tables = shared_tables.as_ref().map(Arc::clone);
        worker_handles.push(thread::spawn(move || {
            worker_loop(rx, tx, stop_flag, worker_config, profile, tables);
        }));
    }
    drop(result_tx); // main thread does not send results

    if let Some(ns) = scan_ns {
        let ranges = ranges_from_list(&ns, args.chunk_size);
        for (start, end) in ranges {
            if stop.load(Ordering::SeqCst) {
                break;
            }
            let _ = task_tx.send(Some((start, end)));
        }
    } else {
        // Seed missing gaps first to fill any holes in the log.
        for n in missing {
            let _ = task_tx.send(Some((n, n)));
        }

        // Stream new work until bounds are hit or a counterexample is found.
        loop {
            if stop.load(Ordering::SeqCst) {
                break;
            }
            if let Some(limit) = args.n_max {
                if next_n > limit {
                    break;
                }
            }
            let end = if let Some(limit) = args.n_max {
                std::cmp::min(limit, next_n.saturating_add(args.chunk_size - 1))
            } else {
                next_n.saturating_add(args.chunk_size - 1)
            };
            let _ = task_tx.send(Some((next_n, end)));
            next_n = end.saturating_add(1);
        }
    }

    // Signal workers to stop and wait for completion.
    for _ in 0..worker_count {
        let _ = task_tx.send(None);
    }
    drop(task_tx);
    for handle in worker_handles {
        let _ = handle.join();
    }
    // Closing all senders will eventually terminate the writer loop.
    drop(task_rx);

    let stats = writer_handle
        .join()
        .expect("writer thread panicked")
        .expect("writer failed");

    if profile_enabled && stats.rows > 0 {
        let avg = stats.total_micros as f64 / stats.rows as f64;
        println!(
            "[profile] rows={}, avg_us={:.2}, max_us={} (n={})",
            stats.rows,
            avg,
            stats.max_micros,
            stats.slowest_n.unwrap_or(0)
        );
    }

    Ok(())
}
