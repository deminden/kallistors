use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

const CASES: [&str; 2] = ["plain", "repeats"];

struct Case {
    dir: tempfile::TempDir,
    name: &'static str,
}

impl Case {
    fn new(name: &'static str) -> Self {
        let dir = tempfile::tempdir().unwrap();
        for width in [8, 16] {
            let from = fixture(&format!("{name}.{width}.fixture"));
            fs::copy(from, dir.path().join(format!("{name}.{width}.idx"))).unwrap();
        }
        for mate in [1, 2] {
            let mut reads = Vec::new();
            let packed = fs::File::open(fixture(&format!("{name}_{mate}.reads.fixture"))).unwrap();
            flate2::read::GzDecoder::new(packed)
                .read_to_end(&mut reads)
                .unwrap();
            fs::write(dir.path().join(format!("{mate}.fq")), reads).unwrap();
        }
        Self { dir, name }
    }

    fn index(&self, width: u32) -> String {
        format!("{}.{width}.idx", self.name)
    }

    fn run(&self, args: &[&str]) -> (String, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_kallistors"))
            .args(args)
            .current_dir(self.dir.path())
            .output()
            .unwrap();
        let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
        assert!(output.status.success(), "{}", text(&output.stderr));
        (text(&output.stdout), text(&output.stderr))
    }

    fn quant(&self, width: u32, more: &[&str]) -> (String, String) {
        let index = self.index(width);
        let mut args = vec!["quant", "--plaintext", "-i", &index, "-o", "out"];
        args.extend(more);
        args.extend(["1.fq", "2.fq"]);
        let (_, log) = self.run(&args);
        let table = fs::read_to_string(self.dir.path().join("out/abundance.tsv")).unwrap();
        (table, log)
    }
}

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/record_width")
        .join(name)
}

fn counts(table: &str) -> Vec<(String, f64)> {
    let row = |line: &str| {
        let fields: Vec<_> = line.split('\t').collect();
        (fields[0].to_owned(), fields[3].parse().unwrap())
    };
    table.lines().skip(1).map(row).collect()
}

#[test]
fn both_record_widths_give_the_counts_of_kallisto() {
    for name in CASES {
        let case = Case::new(name);
        let expected =
            counts(&fs::read_to_string(fixture(&format!("{name}.abundance.fixture"))).unwrap());
        for mode in [&["-t", "1"][..], &["-t", "3"], &["--fr-stranded"]] {
            let (eight, _) = case.quant(8, mode);
            let (sixteen, _) = case.quant(16, mode);
            assert_eq!(eight, sixteen, "{name} {mode:?}");
            if mode[0] != "-t" {
                continue;
            }
            for (got, expected) in counts(&sixteen).iter().zip(&expected) {
                assert_eq!(got.0, expected.0);
                assert!((got.1 - expected.1).abs() < 0.02, "{got:?} {expected:?}");
            }
        }
        for width in [8, 16] {
            let index = case.index(width);
            let (info, _) = case.run(&["index-info", "--index", &index]);
            assert!(info.contains(&format!("kmer_record_bytes: {width}\n")));
        }
    }
}

#[test]
fn both_record_widths_give_the_same_classes_and_records() {
    for name in CASES {
        let case = Case::new(name);
        let output = |width: u32| {
            let index = case.index(width);
            let out = "classes.txt";
            let reads = ["--reads", "1.fq", "--reads2", "2.fq", "--out", out];
            case.run(&[&["pseudoalign", "--index", &index][..], &reads].concat());
            let bus = ["bus", "-x", "bulk", "-i", &index, "-o", "bus"];
            case.run(&[&bus[..], &["1.fq", "2.fq"]].concat());
            [out, "bus/output.bus", "bus/matrix.ec"]
                .map(|file| fs::read(case.dir.path().join(file)).unwrap())
        };
        assert!(output(8) == output(16), "{name}");
    }
}

#[test]
fn tables_of_wide_records_are_told_from_those_of_earlier_versions() {
    for name in CASES {
        let case = Case::new(name);
        let index = case.index(16);
        let tables = case.dir.path().join(format!("{index}.tables"));
        let (expected, _) = case.quant(16, &[]);
        case.run(&["index-tables", "-i", &index]);
        let (with_tables, log) = case.quant(16, &[]);
        assert_eq!(with_tables, expected);
        assert!(!log.contains("not used"), "{log}");

        // Only a graph without one-k-mer unitigs got tables before 0.9.1.
        if name == "plain" {
            let mut bytes = fs::read(&tables).unwrap();
            bytes[..8].copy_from_slice(b"klstab07");
            fs::write(&tables, bytes).unwrap();
            let (without, log) = case.quant(16, &[]);
            assert_eq!(without, expected);
            assert!(log.contains("not used"), "{log}");
        }
    }
}

#[test]
fn damaged_indexes_are_errors() {
    use kallistors::pseudoalign::{build_bifrost_index, build_kmer_ec_index};
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("damaged.idx");
    // Loading must return, though a wrong base or length can go unnoticed.
    let load = |bytes: &[u8]| {
        fs::write(&path, bytes).unwrap();
        let _ = build_kmer_ec_index(&path);
        let _ = kallistors::index::extract_ec_list(&path);
        let _ = kallistors::index::record_bytes(&path);
        let info = kallistors::index::Index::load(&path).is_ok();
        info && build_bifrost_index(&path).is_ok()
    };
    for name in [
        "plain.16.fixture",
        "repeats.16.fixture",
        "repeats.8.fixture",
    ] {
        let bytes = fs::read(fixture(name)).unwrap();
        assert!(load(&bytes));
        for end in (0..bytes.len()).step_by(997) {
            assert!(!load(&bytes[..end]), "{name} of {end} bytes");
        }
        for value in [0, 1 << 40, u64::MAX] {
            for at in (0..bytes.len() - 8).step_by(887) {
                let mut changed = bytes.clone();
                changed[at..at + 8].copy_from_slice(&u64::to_le_bytes(value));
                load(&changed);
            }
        }
    }
}
