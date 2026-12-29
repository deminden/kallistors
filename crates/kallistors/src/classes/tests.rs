//! Files of several samples, dictionaries and damaged files.

use std::path::{Path, PathBuf};

use super::*;
use crate::pseudoalign::StrandSpecific;

const TRANSCRIPTS: u32 = 4000;

fn reference() -> Reference {
    Reference {
        names: (0..TRANSCRIPTS).map(|t| format!("ENST{t:011}.1")).collect(),
        lengths: (0..TRANSCRIPTS).map(|t| 200 + t * 7 % 5000).collect(),
        k: 31,
        index_version: 13,
    }
}

/// Classes that samples share in part, with counts.
fn sample(seed: u64) -> (SampleInfo, ClassCounts) {
    let mut common = crate::quant::test_numbers(1);
    let mut own = crate::quant::test_numbers(seed + 10);
    let mut classes: Vec<Vec<u32>> = Vec::new();
    for i in 0..20_000 {
        let next = if i % 5 == 0 { &mut own } else { &mut common };
        let first = next(TRANSCRIPTS - 12);
        let class: Vec<u32> = (0..12)
            .filter(|_| next(2) == 0)
            .map(|t| first + t)
            .collect();
        if !class.is_empty() && (i % 5 == 0 || own(3) > 0) {
            classes.push(class);
        }
    }
    classes.sort();
    classes.dedup();
    // Files do not depend on the order.
    classes.reverse();
    let counts: Vec<u32> = classes.iter().map(|_| 1 + own(9) * own(60)).collect();
    let info = SampleInfo {
        name: format!("sample {seed}"),
        reads_processed: 1_000_000 + seed,
        strand: [None, Some(StrandSpecific::FR), Some(StrandSpecific::RF)][seed as usize % 3],
        fragments: if seed.is_multiple_of(2) {
            Fragments::Observed((0..1000).map(|l| l * 3 % 101).collect())
        } else {
            Fragments::Given {
                mean: 187.25,
                sd: 0.1,
            }
        },
        notes: vec![("version".into(), "0.11.0".into())],
    };
    let strands = (seed.is_multiple_of(4) || seed == 7).then(|| {
        let forward: Vec<u32> = counts.iter().map(|&n| own(n + 2)).collect();
        let reverse: Vec<u32> = counts.iter().map(|&n| own(2) * own(n + 1)).collect();
        let mut strands = StrandCounts {
            unstranded: forward
                .iter()
                .zip(&reverse)
                .map(|(f, r)| f + r + own(2))
                .collect(),
            forward,
            reverse,
        };
        match info.strand {
            None => strands.unstranded.clone_from(&counts),
            Some(StrandSpecific::FR) => strands.forward.clone_from(&counts),
            Some(StrandSpecific::RF) => strands.reverse.clone_from(&counts),
        }
        strands
    });
    let counts = ClassCounts {
        classes,
        counts,
        strands,
    };
    (info, counts)
}

/// Classes in order, with their counts.
fn sorted(counts: &ClassCounts) -> Vec<(Vec<u32>, u32, Option<[u32; 3]>)> {
    let mut rows: Vec<_> = (0..counts.classes.len())
        .map(|at| {
            let all = counts.strands.as_ref();
            let all = all.map(|s| [s.unstranded[at], s.forward[at], s.reverse[at]]);
            (counts.classes[at].clone(), counts.counts[at], all)
        })
        .collect();
    rows.sort();
    rows
}

fn check(file: &ClassFile, dictionary: Option<&ClassFile>, seeds: impl Iterator<Item = u64>) {
    for seed in seeds {
        let (info, counts) = sample(seed);
        let (read, found) = file.sample(&info.name, dictionary).unwrap();
        assert_eq!(read, info);
        assert_eq!(file.info(&info.name).unwrap(), info);
        assert_eq!(sorted(&found), sorted(&counts));
    }
}

struct Files(tempfile::TempDir);

impl Files {
    fn new() -> Self {
        Self(tempfile::tempdir().unwrap())
    }
    fn path(&self, name: &str) -> PathBuf {
        self.0.path().join(name)
    }
    /// A file for each sample.
    fn runs(&self, seeds: std::ops::Range<u64>, dictionary: Option<&ClassFile>) -> Vec<PathBuf> {
        seeds
            .map(|seed| {
                let path = self.path(&format!("run{seed}{}", dictionary.is_some()));
                let (info, counts) = sample(seed);
                Merger::write_sample(&path, &reference(), dictionary, info, &counts).unwrap();
                path
            })
            .collect()
    }
}

fn dictionary(files: &Files) -> ClassFile {
    let path = files.path("dictionary");
    let mut merger = Merger::create(&path, &reference(), None, Keep::Lists).unwrap();
    for run in files.runs(20..24, None) {
        merger
            .add_file(&ClassFile::open(&run).unwrap(), None, None)
            .unwrap();
    }
    merger.finish().unwrap()
}

fn size(path: &Path) -> u64 {
    std::fs::metadata(path).unwrap().len()
}

#[test]
fn runs_are_read_back_alone_merged_and_with_a_dictionary() {
    let files = Files::new();
    let runs = files.runs(0..9, None);
    for (seed, run) in (0..).zip(&runs) {
        let run = ClassFile::open(run).unwrap();
        assert!(run.reference().unwrap().is_none());
        run.check_reference(&reference()).unwrap();
        check(&run, None, seed..=seed);
    }
    let shared = dictionary(&files);
    assert_eq!(shared.sample_names().len(), 0);
    assert_eq!(shared.reference().unwrap().unwrap(), reference());
    let small = files.runs(0..9, Some(&shared));
    for (seed, (run, alone)) in (0..).zip(small.iter().zip(&runs)) {
        assert!(size(run) < size(alone));
        let run = ClassFile::open(run).unwrap();
        assert!(run.sample("sample 0", None).is_err());
        let other = ClassFile::open(alone).unwrap();
        assert!(run.sample("sample 0", Some(&other)).is_err());
        check(&run, Some(&shared), seed..=seed);
    }
    // Both kinds, with and without the dictionary for the result.
    for with in [None, Some(&shared)] {
        let path = files.path("all");
        let mut merger = Merger::create(&path, &reference(), with, Keep::Samples).unwrap();
        for (at, (run, alone)) in small.iter().zip(&runs).enumerate() {
            let run = ClassFile::open(if at % 2 == 0 { run } else { alone }).unwrap();
            merger.add_file(&run, Some(&shared), None).unwrap();
        }
        let all = merger.finish().unwrap();
        assert_eq!(all.sample_names().len(), 9);
        assert_eq!(all.reference().unwrap().unwrap(), reference());
        assert!(size(&path) < runs.iter().map(|run| size(run)).sum());
        check(&all, with, 0..9);
        check(&ClassFile::open(&path).unwrap(), with, 0..9);
    }
}

#[test]
fn samples_are_added_to_a_file_and_taken_from_it() {
    let files = Files::new();
    let runs = files.runs(0..6, None);
    let path = files.path("all");
    Merger::create(&path, &reference(), None, Keep::Samples)
        .unwrap()
        .finish()
        .unwrap();
    for pair in runs.chunks(2) {
        let mut merger = Merger::append(&path, None).unwrap();
        for run in pair {
            merger
                .add_file(&ClassFile::open(run).unwrap(), None, None)
                .unwrap();
        }
        // The file is as before until the end. Windows does not let others
        // read it meanwhile.
        match ClassFile::open(&path) {
            Ok(before) => check(&before, None, 0..before.sample_names().len() as u64),
            Err(_) if cfg!(windows) => {}
            Err(error) => panic!("{error}"),
        }
        assert!(Merger::append(&path, None).is_err());
        merger.finish().unwrap();
    }
    let all = ClassFile::open(&path).unwrap();
    check(&all, None, 0..6);
    let mut merger = Merger::append(&path, None).unwrap();
    let first = ClassFile::open(&runs[0]).unwrap();
    assert!(merger.add_file(&first, None, None).is_err());
    drop(merger);

    let some = files.path("some");
    let mut merger = Merger::create(&some, &reference(), None, Keep::Samples).unwrap();
    let names = ["sample 4".to_owned(), "sample 1".to_owned()];
    merger.add_file(&all, None, Some(&names)).unwrap();
    let some = merger.finish().unwrap();
    assert!(some.sample_names().eq(["sample 4", "sample 1"]));
    assert!(some.own_classes() < all.own_classes());
    check(&some, None, [1, 4].into_iter());
}

#[test]
fn an_interrupted_or_damaged_file_is_noticed() {
    let files = Files::new();
    let path = files.runs(0..1, None).remove(0);
    let whole = std::fs::read(&path).unwrap();
    // More was written, but not finished.
    let mut longer = whole.clone();
    longer.extend((0..3_000_000u32).map(|i| (i * 31) as u8));
    std::fs::write(&path, &longer).unwrap();
    check(&ClassFile::open(&path).unwrap(), None, 0..1);
    let (info, counts) = sample(1);
    let mut merger = Merger::append(&path, None).unwrap();
    merger.add(info, &counts).unwrap();
    check(&merger.finish().unwrap(), None, 0..2);
    assert!(size(&path) < longer.len() as u64);

    std::fs::write(&path, &whole[..whole.len() - 1]).unwrap();
    assert!(ClassFile::open(&path).is_err());
    std::fs::write(&path, b"not one").unwrap();
    assert!(ClassFile::open(&path).is_err());
    let mut next = crate::quant::test_numbers(9);
    for _ in 0..60 {
        let mut bad = whole.clone();
        let at = next(bad.len() as u32) as usize;
        bad[at] ^= 1 << next(8);
        std::fs::write(&path, &bad).unwrap();
        let read = ClassFile::open(&path).and_then(|file| file.sample("sample 0", None));
        assert!(read.is_err(), "byte {at}");
    }
}

#[test]
fn what_does_not_fit_is_refused() {
    let files = Files::new();
    let path = files.path("file");
    let (info, counts) = sample(0);
    let bad = |classes: Vec<Vec<u32>>| {
        let counts = ClassCounts {
            counts: vec![1; classes.len()],
            classes,
            strands: None,
        };
        Merger::write_sample(&path, &reference(), None, info.clone(), &counts)
    };
    assert!(bad(vec![vec![0, 1], vec![]]).is_err());
    assert!(bad(vec![vec![3, 2]]).is_err());
    assert!(bad(vec![vec![2, 2]]).is_err());
    assert!(bad(vec![vec![TRANSCRIPTS]]).is_err());
    assert!(bad(vec![vec![TRANSCRIPTS - 1]]).is_ok());
    assert!(bad(vec![]).is_ok());

    let run = files.runs(0..1, None).remove(0);
    let run = ClassFile::open(&run).unwrap();
    let mut other = reference();
    other.lengths[7] += 1;
    assert!(run.check_reference(&other).is_err());
    let mut merger = Merger::create(&path, &other, None, Keep::Samples).unwrap();
    assert!(merger.add_file(&run, None, None).is_err());
    merger.add(info.clone(), &counts).unwrap();
    assert!(merger.add(info, &counts).is_err());
}
