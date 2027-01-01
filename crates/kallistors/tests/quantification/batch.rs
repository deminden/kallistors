use crate::helpers::{
    build_synthetic_index, synthetic_transcripts, write_fasta, write_fastq_pairs,
};
use serde_json::Value;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

fn quant(index: &Path, out: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_kallistors"));
    command
        .args(["quant", "-t", "2", "-i"])
        .arg(index)
        .arg("-o")
        .arg(out);
    command
}

fn success(command: &mut Command) -> Output {
    let output = command.output().expect("run kallistors quant");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn compare_samples(batch: &Path, separate: &Path) {
    assert_eq!(
        fs::read(batch.join("abundance.tsv")).unwrap(),
        fs::read(separate.join("abundance.tsv")).unwrap(),
    );
    let stats = |dir: &Path| -> Value {
        let mut info: Value =
            serde_json::from_slice(&fs::read(dir.join("run_info.json")).unwrap()).unwrap();
        let stats = info.as_object_mut().unwrap();
        stats.remove("start_time");
        stats.remove("call");
        info
    };
    assert_eq!(stats(batch), stats(separate));
    let batch = hdf5_pure::File::open(batch.join("abundance.h5")).unwrap();
    let separate = hdf5_pure::File::open(separate.join("abundance.h5")).unwrap();
    for name in [
        "est_counts",
        "aux/eff_lengths",
        "bootstrap/bs0",
        "bootstrap/bs1",
    ] {
        assert_eq!(
            batch.dataset(name).unwrap().read::<f64>().unwrap(),
            separate.dataset(name).unwrap().read::<f64>().unwrap(),
            "{name}"
        );
    }
    let histogram = batch.dataset("aux/fld").unwrap().read::<i32>().unwrap();
    assert_eq!(
        histogram,
        separate.dataset("aux/fld").unwrap().read::<i32>().unwrap()
    );
}

#[test]
fn quant_batch_matches_independent_samples_and_loads_index_once() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let fasta = root.join("reference.fa");
    let index = root.join("reference.idx");
    let transcripts = synthetic_transcripts();
    write_fasta(&fasta, &transcripts).unwrap();
    kallistors::index::build_index(&index, std::slice::from_ref(&fasta), Default::default())
        .unwrap();

    let manifest = root.join("samples.tsv");
    let batch = root.join("batch");
    let mut paired_rows = "# reads are relative to this manifest\n\n".to_string();
    let mut single_rows = String::new();
    for (id, fragment, reads) in [("alpha", 90, 24), ("beta", 110, 31)] {
        let left = format!("{id} R1.fq");
        let right = format!("{id} R2.fq");
        write_fastq_pairs(
            &root.join(&left),
            &root.join(&right),
            &transcripts,
            50,
            fragment,
            reads,
        )
        .unwrap();
        paired_rows.push_str(&format!("{id}\t{left}\t{right}\r\n"));
        single_rows.push_str(&format!("{id}\t{left}\n"));
    }
    for (mode, rows) in [("paired", paired_rows), ("single", single_rows)] {
        let options: &[&str] = if mode == "paired" {
            &[]
        } else {
            &["--single", "-l", "100", "-s", "10", "--bias"]
        };
        fs::write(&manifest, rows).unwrap();
        let batch = batch.join(mode);
        let prepare = |out: &Path| {
            let mut command = quant(&index, out);
            command
                .args(options)
                .args(["-b", "2", "--transcripts"])
                .arg(&fasta);
            command
        };
        let output = success(
            prepare(&batch)
                .arg("--timings")
                .arg("--batch")
                .arg(&manifest),
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(stderr.matches("[quant-stage] index_begin").count(), 1);
        assert_eq!(stderr.matches("[quant-stage] reads_begin").count(), 2);
        assert!(
            stderr.find("[quant] sample alpha").unwrap()
                < stderr.find("[quant] sample beta").unwrap()
        );
        for id in ["alpha", "beta"] {
            let separate = root.join(format!("{mode}-{id}"));
            let mut command = prepare(&separate);
            command.arg(root.join(format!("{id} R1.fq")));
            if mode == "paired" {
                command.arg(root.join(format!("{id} R2.fq")));
            }
            success(&mut command);
            compare_samples(&batch.join(id), &separate);
        }
    }
}

#[test]
fn quant_batch_rejects_bad_manifests_before_index_loading() {
    let dir = tempfile::tempdir().unwrap();
    let index = dir.path().join("missing.idx");
    let manifest = dir.path().join("samples.tsv");
    let out = dir.path().join("out");
    fs::write(dir.path().join("reads.fq"), "").unwrap();
    for (rows, message) in [
        ("# No samples\n", "contains no samples"),
        ("alpha\treads.fq\n", "requires 3 tab-separated fields"),
        ("../alpha\treads.fq\treads.fq\n", "invalid sample ID"),
        (
            "alpha\treads.fq\treads.fq\nALPHA\treads.fq\treads.fq\n",
            "duplicate sample ID",
        ),
        ("alpha\treads.fq\tmissing.fq\n", "not found"),
        ("alpha\treads.fq\t-\n", "requires a FASTQ file path"),
    ] {
        fs::write(&manifest, rows).unwrap();
        let execution = quant(&index, &out)
            .arg("--batch")
            .arg(&manifest)
            .output()
            .unwrap();
        assert!(!execution.status.success());
        let stderr = String::from_utf8_lossy(&execution.stderr);
        assert!(stderr.contains(message), "{stderr}");
        assert!(!out.exists());
    }
    let execution = quant(&index, &out)
        .arg("--batch")
        .arg(&manifest)
        .arg("reads.fq")
        .output()
        .unwrap();
    assert!(!execution.status.success());
    assert!(String::from_utf8_lossy(&execution.stderr).contains("cannot be used with"));
}

#[test]
fn quant_batch_stops_at_a_failed_sample() {
    let fixture = build_synthetic_index();
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    write_fastq_pairs(
        &root.join("left.fq"),
        &root.join("right.fq"),
        &synthetic_transcripts(),
        50,
        90,
        24,
    )
    .unwrap();
    fs::write(root.join("broken.fq"), "@truncated\n").unwrap();
    let manifest = root.join("samples.tsv");
    fs::write(
        &manifest,
        "first\tleft.fq\tright.fq\nbroken\tbroken.fq\tright.fq\nlast\tleft.fq\tright.fq\n",
    )
    .unwrap();

    let out = root.join("batch");
    let execution = quant(&fixture.index_path, &out)
        .arg("--batch")
        .arg(&manifest)
        .output()
        .unwrap();
    assert!(!execution.status.success());
    assert!(String::from_utf8_lossy(&execution.stderr).contains("quant batch sample \"broken\""));
    assert!(out.join("first/run_info.json").is_file());
    assert!(!out.join("broken").exists());
    assert!(!out.join("last").exists());
}
