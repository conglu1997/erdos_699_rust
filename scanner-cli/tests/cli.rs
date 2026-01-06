use std::fs;
use std::path::Path;

use assert_cmd::cargo::cargo_bin_cmd;
use serde_json::{json, Value};
use tempfile::tempdir;

fn read_json_lines(path: &Path) -> Vec<Value> {
    let data = fs::read_to_string(path).expect("read jsonl");
    data.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|line| serde_json::from_str::<Value>(line).expect("valid json"))
        .collect()
}

#[test]
fn cli_writes_and_resumes() {
    let dir = tempdir().expect("tempdir");
    let output = dir.path().join("scan.jsonl");

    // First run: bounded, fast mode, single thread.
    let mut cmd = cargo_bin_cmd!("scanner-cli");
    cmd.args([
        "--n-min",
        "4",
        "--n-max",
        "6",
        "--fast",
        "--output",
        output.to_str().unwrap(),
    ]);
    cmd.assert().success();

    let lines1 = read_json_lines(&output);
    assert_eq!(lines1.len(), 3, "expected n=4,5,6");
    assert_eq!(lines1.first().unwrap()["n"], 4);

    // Second run resumes without duplicating existing n and appends next value.
    let mut cmd2 = cargo_bin_cmd!("scanner-cli");
    cmd2.args([
        "--n-min",
        "4",
        "--n-max",
        "7",
        "--fast",
        "--output",
        output.to_str().unwrap(),
    ]);
    cmd2.assert().success();

    let lines2 = read_json_lines(&output);
    assert_eq!(lines2.len(), 4, "expected append of n=7 only");
    assert_eq!(lines2.last().unwrap()["n"], 7);
}

#[test]
fn cli_collects_near_miss_and_profiles_multithreaded() {
    let dir = tempdir().expect("tempdir");
    let output = dir.path().join("scan_profile.jsonl");

    let mut cmd = cargo_bin_cmd!("scanner-cli");
    cmd.args([
        "--n-min",
        "4",
        "--n-max",
        "32",
        "--near-miss-mode",
        "all",
        "--output",
        output.to_str().unwrap(),
        "--workers",
        "2",
        "--chunk-size",
        "4",
        "--profile",
    ]);
    cmd.assert().success();

    let lines = read_json_lines(&output);
    assert_eq!(lines.len(), 29, "n=4..32 inclusive");

    let row_28 = lines
        .iter()
        .find(|v| v["n"] == 28)
        .expect("row for n=28 present");
    assert_eq!(row_28["near_miss_count"].as_u64(), Some(2));
    let misses = row_28["near_misses"]
        .as_array()
        .expect("near_misses array present");
    let miss_3_14 = misses
        .iter()
        .find(|m| m["i"] == 3 && m["j"] == 14)
        .expect("miss (3,14)");
    assert_eq!(
        miss_3_14["gcd_factorization"],
        json!([{"p": 2, "exp": 2}, {"p": 3, "exp": 2}])
    );
    let miss_5_14 = misses
        .iter()
        .find(|m| m["i"] == 5 && m["j"] == 14)
        .expect("miss (5,14)");
    assert_eq!(
        miss_5_14["gcd_factorization"],
        json!([{"p": 2, "exp": 3}, {"p": 3, "exp": 3}, {"p": 5, "exp": 1}])
    );
    assert!(
        row_28
            .get("profile_micros")
            .and_then(|v| v.as_u64())
            .is_some(),
        "profile_micros should be present when profiling is enabled"
    );
}

#[test]
fn anomalies_only_with_progress_log() {
    let dir = tempdir().expect("tempdir");
    let output = dir.path().join("scan_anomalies.jsonl");
    let progress = dir.path().join("progress.json");

    let mut cmd = cargo_bin_cmd!("scanner-cli");
    cmd.args([
        "--n-min",
        "24",
        "--n-max",
        "30",
        "--near-miss-mode",
        "count",
        "--anomalies-only",
        "--progress-json",
        progress.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
    ]);
    cmd.assert().success();

    let lines = read_json_lines(&output);
    assert!(
        !lines.is_empty(),
        "anomalies-only run should emit near-miss rows in this range"
    );
    assert!(
        lines.iter().any(|v| v["n"] == 28),
        "expected near-miss entry for n=28"
    );

    let progress_val: Value =
        serde_json::from_str(&fs::read_to_string(&progress).expect("progress exists"))
            .expect("valid json");
    assert_eq!(progress_val["rows_seen"].as_u64(), Some(7));
    assert_eq!(progress_val["max_seen"].as_u64(), Some(30));
    let written = lines.len() as u64;
    assert_eq!(progress_val["rows_written"].as_u64(), Some(written));
    assert_eq!(progress_val["anomalies_written"].as_u64(), Some(written));

    // Resume should skip already-seen n and start at 31.
    let mut cmd2 = cargo_bin_cmd!("scanner-cli");
    cmd2.args([
        "--n-min",
        "24",
        "--n-max",
        "32",
        "--near-miss-mode",
        "count",
        "--anomalies-only",
        "--progress-json",
        progress.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
    ]);
    cmd2.assert().success();

    let lines2 = read_json_lines(&output);
    assert!(
        lines2.len() >= lines.len(),
        "resume should not remove previous anomaly rows"
    );

    let progress_val2: Value =
        serde_json::from_str(&fs::read_to_string(&progress).expect("progress exists"))
            .expect("valid json");
    assert_eq!(progress_val2["max_seen"].as_u64(), Some(32));
    assert_eq!(progress_val2["rows_seen"].as_u64(), Some(9));
}
