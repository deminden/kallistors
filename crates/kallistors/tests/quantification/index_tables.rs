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
        let mut args = vec!["quant", "-t", threads, "--plaintext"];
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
    let tables = kallistors::pseudoalign::index_tables_path(&index);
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
        kallistors::pseudoalign::load_with_tables(&index, None, Default::default(), 2).is_err()
    );
}

#[test]
fn index_writes_tables_unless_told_not_to_and_quant_picks_its_engine() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name);
    let transcripts = synthetic_transcripts();
    let (fasta, index) = (path("reference.fa"), path("reference.idx"));
    write_fasta(&fasta, &transcripts).unwrap();
    let (left, right) = (path("1.fq"), path("2.fq"));
    write_fastq_pairs(&left, &right, &transcripts, 75, 120, 200).unwrap();
    let tables = kallistors::pseudoalign::index_tables_path(&index);
    let target = ["-i", index.to_str().unwrap()];

    run(
        &[&["index", "--no-tables"], &target[..]].concat(),
        &[&fasta],
    );
    let bare = fs::read(&index).unwrap();
    assert!(!tables.exists());
    let out = path("out");
    let quantify = |options: &[&str]| {
        let out = ["-t", "2", "-o", out.to_str().unwrap()];
        run(
            &[&["quant"], &target[..], &out, options].concat(),
            &[&left, &right],
        )
    };
    assert!(quantify(&[]).contains("index-tables"));

    let log = run(&[&["index"], &target[..]].concat(), &[&fasta]);
    assert!(log.contains("lookup tables"), "{log}");
    assert!(tables.exists());
    assert_eq!(fs::read(&index).unwrap(), bare);

    let counts = || -> Vec<f64> {
        let table = fs::read_to_string(out.join("abundance.tsv")).unwrap();
        let rows = table.lines().skip(1);
        rows.map(|row| row.split('\t').nth(3).unwrap().parse().unwrap())
            .collect()
    };
    let log = quantify(&[]);
    assert!(!log.contains("index-tables") && !log.contains("classic"));
    let default = counts();
    let log = quantify(&["--classic"]);
    assert!(!log.contains("index-tables") && !log.contains("classic"));
    for (a, b) in counts().iter().zip(&default) {
        assert!((a - b).abs() < 1e-6, "{a} {b}");
    }
    // Bootstraps run with either engine; bias correction only with the classic.
    assert!(!quantify(&["-b", "2"]).contains("classic engine"));
    let bias = ["--bias", "--transcripts", fasta.to_str().unwrap()];
    assert!(quantify(&bias).contains("classic engine"));

    // An index is usable when its tables cannot be written.
    fs::remove_file(&tables).unwrap();
    let blocked = tables.with_extension("tables.partial");
    fs::create_dir(&blocked).unwrap();
    let log = run(&[&["index"], &target[..]].concat(), &[&fasta]);
    assert!(log.contains("the index is complete"), "{log}");
    assert!(!tables.exists());
    assert_eq!(fs::read(&index).unwrap(), bare);
    fs::remove_dir(&blocked).unwrap();

    // An index that cannot have tables is still built and used.
    let log = run(&[&["index", "-k", "21"], &target[..]].concat(), &[&fasta]);
    assert!(log.contains("builds its lookup tables"), "{log}");
    assert!(!tables.exists());
    assert!(!quantify(&[]).contains("index-tables"));
}

#[test]
fn bus_with_index_tables_writes_the_same_files() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name);
    let transcripts = synthetic_transcripts();
    let (fasta, index) = (path("reference.fa"), path("reference.idx"));
    write_fasta(&fasta, &transcripts).unwrap();
    kallistors::index::build_index(&index, std::slice::from_ref(&fasta), Default::default())
        .unwrap();
    let (tags, cdna, other) = (path("tags.fq"), path("cdna.fq"), path("other.fq"));
    write_fastq_pairs(&cdna, &other, &transcripts, 75, 120, 200).unwrap();
    // Reads from the other strand as well.
    let mut reads = fs::read_to_string(&cdna).unwrap();
    reads.push_str(&fs::read_to_string(&other).unwrap());
    fs::write(&cdna, &reads).unwrap();
    let mut state = 5u64;
    let tag_reads: String = (0..reads.lines().count() / 4)
        .map(|read| {
            let tag: String = (0..28)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    char::from(b"ACGT"[(state >> 33) as usize % 4])
                })
                .collect();
            format!("@{read}\n{tag}\n+\n{}\n", "I".repeat(28))
        })
        .collect();
    fs::write(&tags, tag_reads).unwrap();

    let modes: [&[&str]; 5] = [
        &[],
        &["--unstranded"],
        &["--fr-stranded"],
        &["--rf-stranded"],
        &["--num"],
    ];
    let count = |mode: &[&str], threads: &str| {
        let out = path("bus");
        let fixed = ["-x", "10XV3", "-t", threads];
        let target = ["-i", index.to_str().unwrap(), "-o", out.to_str().unwrap()];
        let log = run(
            &[&["bus"], &fixed[..], mode, &target].concat(),
            &[&tags, &cdna],
        );
        let read = |name: &str| fs::read(out.join(name)).unwrap();
        ([read("output.bus"), read("matrix.ec")], log)
    };
    let all = || -> Vec<_> {
        modes
            .iter()
            .flat_map(|mode| ["1", "3"].map(|threads| count(mode, threads)))
            .collect()
    };
    let plain = all();
    run(&["index-tables", "-i"], &[&index]);
    let with_tables = all();
    for ((files, log), (expected, plain_log)) in with_tables.iter().zip(&plain) {
        assert!(plain_log.contains("index-tables"), "{plain_log}");
        assert!(!log.contains("index-tables"), "{log}");
        assert!(expected[0].len() > 1000 && !expected[1].is_empty());
        assert_eq!(files, expected);
    }
}
