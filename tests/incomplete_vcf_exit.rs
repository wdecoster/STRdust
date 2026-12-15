//! A run that leaves loci out of the VCF because their reads could not be read must not
//! exit 0: an incomplete VCF would otherwise pass for a finished one in a workflow.

use std::path::PathBuf;
use std::process::Command;

const LOCI: &str =
    "chr7\t153857297\t153857390\nchr7\t154408768\t154408805\nchr7\t154654403\t154654432\n";

fn setup(name: &str, corrupt: bool) -> (PathBuf, PathBuf) {
    let dir = std::env::temp_dir().join(format!("strdust_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam = dir.join("reads.bam");
    let mut data = std::fs::read("test_data/small-test-phased.bam").unwrap();
    if corrupt {
        // overwrite a stretch of BGZF blocks holding reads of the last two loci
        let start = data.len() * 40 / 100;
        let end = start + data.len() / 25;
        data[start..end].fill(0xFF);
    }
    std::fs::write(&bam, data).unwrap();
    std::fs::copy("test_data/small-test-phased.bam.bai", dir.join("reads.bam.bai")).unwrap();
    let bed = dir.join("loci.bed");
    std::fs::write(&bed, LOCI).unwrap();
    (bam, bed)
}

fn run(bam: &PathBuf, bed: &PathBuf, threads: &str) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_STRdust"))
        // the corruption is permanent: retry without the pauses meant for remote files
        .env("STRDUST_RETRY_DELAY_MS", "1")
        .args(["-t", threads, "-R"])
        .arg(bed)
        .arg("test_data/chr7.fa.gz")
        .arg(bam)
        .output()
        .unwrap()
}

fn records(out: &std::process::Output) -> usize {
    String::from_utf8_lossy(&out.stdout)
        .lines()
        .filter(|l| !l.starts_with('#'))
        .count()
}

#[test]
fn unreadable_reads_make_the_run_fail() {
    let (bam, bed) = setup("corrupt", true);
    for threads in ["1", "3"] {
        let out = run(&bam, &bed, threads);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "-t {threads}: exit 0 with loci missing");
        assert!(records(&out) < 3, "-t {threads}: the corruption should hit some loci");
        assert!(stderr.contains("could not be genotyped"), "-t {threads}: {stderr}");
        assert!(stderr.contains("retry 3 of 3"), "-t {threads}: failed batches are retried");
    }
    let _ = std::fs::remove_dir_all(bam.parent().unwrap());
}

#[test]
fn a_complete_run_exits_0() {
    let (bam, bed) = setup("clean", false);
    let out = run(&bam, &bed, "3");
    assert!(out.status.success());
    assert_eq!(records(&out), 3);
    let _ = std::fs::remove_dir_all(bam.parent().unwrap());
}
