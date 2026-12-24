use crate::helpers::{synthetic_transcripts, write_fasta, write_fastq_pairs};
use std::fs;
use std::path::Path;
use std::process::Command;

fn run(args: &[&str], paths: &[&Path]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_kallistors"))
        .args(args)
        .args(paths)
        .output()
        .expect("run kallistors");
    let log = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{log}");
    log
}

#[test]
fn quant_with_index_tables_matches_a_plain_load_and_ignores_stale_tables() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name);
    let (fasta, index) = (path("reference.fa"), path("reference.idx"));
    let transcripts = synthetic_transcripts();
    write_fasta(&fasta, &transcripts).unwrap();
    kallistors::index::build_index(&index, std::slice::from_ref(&fasta), Default::default())
        .unwrap();
    let (left, right) = (path("1.fq"), path("2.fq"));
    write_fastq_pairs(&left, &right, &transcripts, 75, 120, 200).unwrap();

    let modes: [&[&str]; 4] = [
        &[],
        &["--rf-stranded"],
        &["--fr-stranded"],
        &["--single", "-l", "120", "-s", "10"],
    ];
    let quantify = |mode: &[&str], threads: &str| {
        let out = path("out");
        let mut args = vec!["quant", "--fast", "-t", threads, "--plaintext"];
        args.extend(mode);
        args.extend(["-i", index.to_str().unwrap(), "-o", out.to_str().unwrap()]);
        let mut reads = vec![left.as_path(), right.as_path()];
        reads.truncate(if mode.contains(&"--single") { 1 } else { 2 });
        let log = run(&args, &reads);
        (fs::read(out.join("abundance.tsv")).unwrap(), log)
    };
    let all = || -> Vec<_> {
        modes
            .iter()
            .flat_map(|mode| ["1", "3"].map(|threads| quantify(mode, threads).0))
            .collect()
    };
    let plain = all();
    run(&["index-tables", "-t", "2", "-i"], &[&index]);
    let tables = kallistors::pseudoalign::fast_tables_path(&index);
    assert!(tables.exists());
    assert_eq!(all(), plain);

    // Another index under the same name.
    let mut shorter = transcripts.clone();
    shorter.pop();
    write_fasta(&fasta, &shorter).unwrap();
    kallistors::index::build_index(&index, std::slice::from_ref(&fasta), Default::default())
        .unwrap();
    let (with_stale, log) = quantify(&[], "2");
    assert!(log.contains("is not used"), "{log}");
    fs::remove_file(&tables).unwrap();
    assert_eq!(quantify(&[], "2").0, with_stale);

    // A file that was cut short is an error, not a wrong answer.
    run(&["index-tables", "-i"], &[&index]);
    let bytes = fs::read(&tables).unwrap();
    fs::write(&tables, &bytes[..bytes.len() - 8]).unwrap();
    assert!(
        kallistors::pseudoalign::load_with_fast_tables(&index, None, Default::default(), 2)
            .is_err()
    );
}
