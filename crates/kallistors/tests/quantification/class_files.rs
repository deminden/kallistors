//! Class files on the command line: a sample is the same from its reads and
//! from its classes.

use crate::helpers::{build_synthetic_index, revcomp, synthetic_transcripts, write_fastq_pairs};
use serde_json::Value;
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct Fixture {
    index: crate::helpers::SyntheticIndex,
    dir: tempfile::TempDir,
}

impl Fixture {
    fn new() -> Self {
        Self {
            index: build_synthetic_index(),
            dir: tempfile::tempdir().unwrap(),
        }
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    /// Read pairs, every third one in the other orientation.
    fn reads(&self, name: &str, pairs: usize) -> [PathBuf; 2] {
        let paths = [1, 2].map(|mate| self.path(&format!("{name}_{mate}.fq")));
        let transcripts = synthetic_transcripts();
        write_fastq_pairs(&paths[0], &paths[1], &transcripts, 50, 90, pairs).unwrap();
        let [first, second] = paths
            .each_ref()
            .map(|path| fs::read_to_string(path).unwrap());
        let records = |text: &str| -> Vec<String> {
            let lines: Vec<&str> = text.lines().collect();
            lines.chunks(4).map(|r| r.join("\n") + "\n").collect()
        };
        let (mut first, mut second) = (records(&first), records(&second));
        for (a, b) in first.iter_mut().zip(&mut second).step_by(3) {
            std::mem::swap(a, b);
        }
        fs::write(&paths[0], first.concat()).unwrap();
        fs::write(&paths[1], second.concat()).unwrap();
        paths
    }

    fn run<const N: usize>(&self, args: [&dyn AsRef<std::ffi::OsStr>; N]) -> Output {
        let args: Vec<OsString> = args.iter().map(|arg| arg.as_ref().into()).collect();
        Command::new(env!("CARGO_BIN_EXE_kallistors"))
            .args(args)
            .current_dir(self.dir.path())
            .output()
            .unwrap()
    }

    fn quant(&self, out: &str, with: &str) -> Output {
        let mut args: Vec<OsString> = vec!["quant".into(), "-o".into(), out.into()];
        args.extend(with.split_whitespace().map(|word| match word {
            "INDEX" => self.index.index_path.clone().into(),
            word => word.into(),
        }));
        Command::new(env!("CARGO_BIN_EXE_kallistors"))
            .args(args)
            .current_dir(self.dir.path())
            .output()
            .unwrap()
    }
}

#[track_caller]
fn success(output: Output) -> String {
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{error}");
    String::from_utf8(output.stdout).unwrap()
}

#[track_caller]
fn failure(output: Output, reason: &str) {
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(error.contains(reason), "{error}");
}

fn run_info(dir: &Path) -> Value {
    serde_json::from_slice(&fs::read(dir.join("run_info.json")).unwrap()).unwrap()
}

#[track_caller]
fn same(a: &Path, b: &Path, draws: usize) {
    let table = |dir: &Path| fs::read_to_string(dir.join("abundance.tsv")).unwrap();
    assert_eq!(table(a), table(b));
    let [first, second] = [a, b].map(|d| hdf5_pure::File::open(d.join("abundance.h5")).unwrap());
    let values =
        |file: &hdf5_pure::File, name: &str| file.dataset(name).unwrap().read::<f64>().unwrap();
    let mut names = vec!["est_counts".to_owned(), "aux/eff_lengths".to_owned()];
    names.extend((0..draws).map(|draw| format!("bootstrap/bs{draw}")));
    for name in names {
        assert_eq!(values(&first, &name), values(&second, &name), "{name}");
    }
    let (first, second) = (run_info(a), run_info(b));
    for key in [
        "n_targets",
        "n_bootstraps",
        "n_processed",
        "n_pseudoaligned",
        "n_unique",
        "index_version",
        "k-mer length",
        "fragment_lengths",
    ] {
        assert_eq!(first[key], second[key], "{key}");
    }
}

#[test]
fn paired_samples_are_the_same_from_their_classes() {
    let files = Fixture::new();
    files.reads("a", 60);
    let direct = "-i INDEX -t 2 -b 3 a_1.fq a_2.fq";
    success(files.quant("direct", direct));
    success(files.quant(
        "saved",
        &format!("--save-classes --sample-name first {direct}"),
    ));
    same(&files.path("direct"), &files.path("saved"), 3);
    success(files.quant(
        "again",
        "-i INDEX -t 1 -b 3 --from-classes saved/classes.kec",
    ));
    same(&files.path("direct"), &files.path("again"), 3);

    let info = success(files.run([&"classes", &"info", &"saved/classes.kec"]));
    assert!(
        info.contains("sample\tfirst\t60\tunstranded\tpaired, "),
        "{info}"
    );
    assert!(info.contains("fragment_length_threads=2"), "{info}");
    failure(
        files.quant("none", "--from-classes saved/classes.kec"),
        "give the index with -i",
    );
    failure(
        files.quant(
            "none",
            "-i INDEX --rf-stranded --from-classes saved/classes.kec",
        ),
        "only the counts for unstranded reads are stored",
    );
}

#[test]
fn classes_can_be_all_that_is_written() {
    let files = Fixture::new();
    files.reads("a", 60);
    fs::write(files.path("manifest.tsv"), "x\ta_1.fq\ta_2.fq\n").unwrap();
    success(files.quant("both", "-i INDEX --save-classes a_1.fq a_2.fq"));
    let printed = success(files.quant("only", "-i INDEX --classes-only a_1.fq a_2.fq"));
    assert!(printed.starts_with("processed: 60, aligned: "), "{printed}");
    let batch = "-i INDEX --classes-only --all-strands --batch manifest.tsv";
    success(files.quant("batch", batch));
    for out in ["only", "batch/x"] {
        let written = fs::read_dir(files.path(out)).unwrap();
        let written: Vec<_> = written.map(|entry| entry.unwrap().file_name()).collect();
        assert_eq!(written, ["classes.kec"]);
        let from = format!("-i INDEX --from-classes {out}/classes.kec");
        success(files.quant("later", &from));
        same(&files.path("both"), &files.path("later"), 0);
    }
    failure(
        files.quant("none", "-i INDEX --classes-only -b 2 a_1.fq a_2.fq"),
        "cannot be used with",
    );
    failure(
        files.quant("none", "-i INDEX --all-strands a_1.fq a_2.fq"),
        "required arguments were not provided",
    );
}

#[test]
fn all_strands_can_be_chosen_later() {
    let files = Fixture::new();
    let [reads, _] = files.reads("a", 90);
    // Single reads of both orientations.
    let text = fs::read_to_string(&reads).unwrap();
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    for record in lines.chunks_mut(4).step_by(2) {
        record[1] = String::from_utf8(revcomp(record[1].as_bytes())).unwrap();
    }
    fs::write(files.path("s.fq"), lines.join("\n") + "\n").unwrap();
    let strands = [
        ("--unstranded", ""),
        ("--fr-stranded", "--fr-stranded"),
        ("--rf-stranded", "--rf-stranded"),
    ];
    // All fragments are sampled: those of a strand differ otherwise.
    for (name, reads) in [("pe", "a_1.fq a_2.fq"), ("se", "--single -l 90 -s 10 s.fq")] {
        for (own, (_, filter)) in strands.iter().enumerate() {
            let saved = format!("{name}{own}");
            let options = format!("-i INDEX -t 2 {filter} {reads}");
            success(files.quant(&saved, &format!("--save-classes --all-strands {options}")));
            let direct = format!("{saved}direct");
            success(files.quant(&direct, &options));
            same(&files.path(&saved), &files.path(&direct), 0);
            for (later, (choice, _)) in strands.iter().enumerate() {
                let out = format!("{saved}to{later}");
                let from = format!("-i INDEX {choice} --from-classes {saved}/classes.kec");
                success(files.quant(&out, &from));
                let (got, want) = (run_info(&files.path(&out)), format!("{name}{later}"));
                if later <= own {
                    let want = run_info(&files.path(&want));
                    for key in ["n_pseudoaligned", "n_unique"] {
                        assert_eq!(got[key], want[key], "{out} {key}");
                    }
                }
                if later == own || (name == "se" && later < own) {
                    same(&files.path(&out), &files.path(&want), 0);
                }
            }
        }
    }
}

#[test]
fn any_number_of_samples_can_be_merged() {
    let files = Fixture::new();
    let mut manifest = String::new();
    for sample in 0..5 {
        files.reads(&format!("r{sample}"), 40 + 9 * sample);
        manifest += &format!("s{sample}\tr{sample}_1.fq\tr{sample}_2.fq\n");
    }
    fs::write(files.path("manifest.tsv"), manifest).unwrap();
    let batch = "-i INDEX -t 2 -b 2 --batch manifest.tsv --save-classes";
    success(files.quant("batch", batch));
    // A directory, a dictionary from some files, and files that use it.
    let made = success(files.run([
        &"classes",
        &"dictionary",
        &"-o",
        &"some.kec",
        &"-i",
        &files.index.index_path,
        &"batch/s0/classes.kec",
        &"batch/s1",
    ]));
    assert!(made.starts_with("classes: "), "{made}");
    success(files.quant("small", &format!("{batch} --class-dictionary some.kec")));
    success(files.run([
        &"classes",
        &"merge",
        &"-t",
        &"2",
        &"-i",
        &files.index.index_path,
        &"-o",
        &"all.kec",
        &"batch",
    ]));
    // The dictionary has the names, and a list names files.
    let list: String = (0..3)
        .map(|s| format!("small/s{s}/classes.kec\n"))
        .collect();
    fs::write(files.path("list"), list).unwrap();
    success(files.run([
        &"classes",
        &"merge",
        &"-o",
        &"three.kec",
        &"--class-dictionary",
        &"some.kec",
        &"@list",
    ]));
    let added = success(files.run([
        &"classes",
        &"merge",
        &"--append",
        &"-o",
        &"three.kec",
        &"--class-dictionary",
        &"some.kec",
        &"small/s3",
        &"batch/s4",
    ]));
    assert!(added.starts_with("samples: 5, "), "{added}");
    success(files.quant("all", "-b 2 --from-classes all.kec"));
    success(files.quant("three", "-b 2 -t 3 --from-classes three.kec"));
    success(files.quant(
        "dict",
        "-b 2 --class-dictionary some.kec --from-classes small",
    ));
    for sample in 0..5 {
        let name = format!("s{sample}");
        let direct = files.path("batch").join(&name);
        for from in ["all", "three", "dict", "small"] {
            same(&direct, &files.path(from).join(&name), 2);
        }
    }
    success(files.quant("two", "--from-classes all.kec --samples s4,s1"));
    assert!(files.path("two/s4").is_dir() && files.path("two/s1").is_dir());
    assert!(!files.path("two/s0").exists());

    failure(
        files.quant("none", "--from-classes all.kec three.kec"),
        "two samples have the name",
    );
    failure(
        files.run([&"classes", &"merge", &"-o", &"all.kec", &"all.kec"]),
        "is also among the files to merge",
    );
    failure(
        files.quant("none", "--from-classes all.kec --samples other"),
        "no file has a sample",
    );
    failure(
        files.quant("none", "--from-classes small"),
        "give it with --class-dictionary",
    );
    failure(
        files.run([
            &"classes",
            &"merge",
            &"--append",
            &"-o",
            &"all.kec",
            &"batch/s0",
        ]),
        "two samples with the name",
    );
}

#[test]
fn exported_classes_are_those_of_pseudoalign() {
    let files = Fixture::new();
    files.reads("a", 50);
    success(files.quant("a", "-i INDEX --save-classes a_1.fq a_2.fq"));
    success(files.run([&"classes", &"export", &"-o", &"a.tsv", &"a/classes.kec"]));
    success(files.run([
        &"pseudoalign",
        &"--index",
        &files.index.index_path,
        &"--reads",
        &"a_1.fq",
        &"--reads2",
        &"a_2.fq",
        &"--out",
        &"b.tsv",
    ]));
    let rows = |name: &str| {
        let text = fs::read_to_string(files.path(name)).unwrap();
        let lines = text.lines().filter(|line| !line.starts_with('#'));
        let mut rows: Vec<String> = lines
            .map(|line| line.split_once('\t').unwrap().1.to_owned())
            .collect();
        rows.sort();
        rows
    };
    assert_eq!(rows("a.tsv"), rows("b.tsv"));
}

#[test]
fn the_fragment_sample_can_be_that_of_another_thread_count() {
    let files = Fixture::new();
    files.reads("a", 120);
    let options = "-i INDEX --fragment-length-samples 7 a_1.fq a_2.fq";
    let sampled = |out: &str| run_info(&files.path(out))["fragment_lengths"].clone();
    success(files.quant("three", &format!("-t 3 {options}")));
    for threads in [1, 2, 5] {
        let out = format!("as3on{threads}");
        success(files.quant(
            &out,
            &format!("-t {threads} --fragment-length-threads 3 {options}"),
        ));
        same(&files.path("three"), &files.path(&out), 0);
    }
    let three = sampled("three");
    assert_eq!(three["requested_samples"], 7);
    assert_eq!(three["sampling_threads"], 3);
    success(files.quant(
        "one",
        &format!("-t 4 --fragment-length-threads 1 {options}"),
    ));
    assert_eq!(sampled("one")["sampled"], 7);
}

#[test]
fn a_matrix_has_the_bootstrap_samples_of_expressed_transcripts() {
    let files = Fixture::new();
    files.reads("a", 60);
    let options = "-i INDEX -b 4 a_1.fq a_2.fq";
    success(files.quant("vectors", options));
    success(files.quant("matrix", &format!("--bootstrap-matrix {options}")));
    let [vectors, matrix] = ["vectors", "matrix"]
        .map(|out| hdf5_pure::File::open(files.path(out).join("abundance.h5")).unwrap());
    assert!(matrix.dataset("bootstrap/bs0").is_err());
    let rows = matrix.dataset("bootstrap_matrix/transcripts").unwrap();
    let rows = rows.read::<i32>().unwrap();
    let counts = matrix.dataset("bootstrap_matrix/est_counts").unwrap();
    assert_eq!(counts.shape().unwrap(), [rows.len() as u64, 4]);
    let counts = counts.read::<f32>().unwrap();
    for draw in 0..4 {
        let vector = vectors.dataset(&format!("bootstrap/bs{draw}")).unwrap();
        for (transcript, &value) in vector.read::<f64>().unwrap().iter().enumerate() {
            let row = rows.iter().position(|&row| row as usize == transcript);
            let stored = row.map_or(0.0, |row| f64::from(counts[row * 4 + draw]));
            assert!((stored - value).abs() <= 1e-5 * value, "{stored} {value}");
        }
    }
}
