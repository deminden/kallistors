use std::collections::BTreeMap;
use std::io::Cursor;

use super::super::*;
use crate::io::FastqReader;
use crate::util::reverse_complement;

struct Random(u64);

impl Random {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
        (self.0 >> 33) as usize % n
    }
    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

/// Isoforms of genes that share a locus, some of them on the other strand.
fn transcripts(random: &mut Random) -> Vec<(u32, Vec<u8>)> {
    let mut transcripts = Vec::new();
    for locus in 0..12u32 {
        let exons: Vec<_> = (0..6).map(|_| random.bases(180)).collect();
        for gene in 0..3 {
            for _ in 0..1 + random.below(4) {
                let mut sequence = Vec::new();
                for exon in &exons {
                    if random.below(3) > 0 {
                        sequence.extend_from_slice(exon);
                    }
                }
                sequence.extend(random.bases(60));
                if gene == 1 {
                    sequence = reverse_complement(&sequence);
                }
                transcripts.push((locus * 3 + gene, sequence));
            }
        }
    }
    // Contains its own reverse complement: both strands in one block.
    let half = random.bases(200);
    transcripts.push((36, [half.clone(), reverse_complement(&half)].concat()));
    transcripts
}

fn fastq(reads: &[Vec<u8>]) -> Vec<u8> {
    let mut text = Vec::new();
    for read in reads {
        text.extend_from_slice(b"@r\n");
        text.extend_from_slice(read);
        text.extend_from_slice(b"\n+\n");
        text.extend(std::iter::repeat_n(b'I', read.len()));
        text.push(b'\n');
    }
    text
}

/// Pairs from transcripts, also with errors, chimeras, wrong mate directions,
/// short and unknown mates. Many occur twice.
fn pairs(random: &mut Random, transcripts: &[(u32, Vec<u8>)]) -> [Vec<Vec<u8>>; 2] {
    let mut mates = [Vec::new(), Vec::new()];
    let pick = |random: &mut Random| {
        let (_, sequence) = &transcripts[random.below(transcripts.len())];
        let length = (100 + random.below(150)).min(sequence.len());
        let start = random.below(sequence.len() - length + 1);
        let mut fragment = sequence[start..start + length].to_vec();
        if random.below(4) == 0 {
            let at = random.below(fragment.len());
            fragment[at] = b'N';
        }
        fragment
    };
    for _ in 0..2_500 {
        let fragment = pick(random);
        let mut pair = [
            fragment[..75.min(fragment.len())].to_vec(),
            reverse_complement(&fragment[fragment.len().saturating_sub(75)..]),
        ];
        match random.below(12) {
            0 => pair[1] = reverse_complement(&pair[1]),
            1 => pair[1] = pick(random)[..70].to_vec(),
            2 => pair[random.below(2)] = random.bases(75),
            3 => pair[random.below(2)].truncate(20),
            4 => pair[0].extend_from_slice(&pick(random)[..60]),
            _ => {}
        }
        if random.below(2) == 0 {
            pair.swap(0, 1);
        }
        for _ in 0..1 + random.below(2) {
            for (mate, read) in mates.iter_mut().zip(&pair) {
                mate.push(read.clone());
            }
        }
    }
    mates
}

fn by_class<'a>(
    classes: impl Iterator<Item = &'a Vec<u32>>,
    counts: &[u32],
) -> BTreeMap<Vec<u32>, u32> {
    let classes: Vec<_> = classes.collect();
    assert_eq!(classes.len(), counts.len());
    let map: BTreeMap<_, _> = classes.into_iter().cloned().zip(counts.to_vec()).collect();
    assert_eq!(map.len(), counts.len(), "a class occurs twice");
    map.into_iter().filter(|(_, count)| *count != 0).collect()
}

#[test]
fn one_pass_equals_an_unstranded_and_two_stranded_runs() {
    let mut random = Random(77);
    let transcripts = transcripts(&mut random);
    let reads = pairs(&mut random, &transcripts);
    let input = [fastq(&reads[0]), fastq(&reads[1])];
    let dir = tempfile::tempdir().unwrap();
    let (fasta, path) = (dir.path().join("t.fa"), dir.path().join("t.idx"));
    let text: String = transcripts
        .iter()
        .enumerate()
        .map(|(i, (_, s))| format!(">t{i}\n{}\n", String::from_utf8_lossy(s)))
        .collect();
    std::fs::write(&fasta, text).unwrap();
    crate::index::build_index(&path, std::slice::from_ref(&fasta), Default::default()).unwrap();
    let groups: Vec<u32> = transcripts.iter().map(|(gene, _)| *gene).collect();
    let modes = [None, Some(StrandSpecific::FR), Some(StrandSpecific::RF)];

    let indexes = [
        build_bifrost_index_with_positions(&path, true).unwrap(),
        build_bifrost_index_positional_packed_threaded(&path, 2, false).unwrap(),
        build_bifrost_index_quant_threaded(&path, true, 2).unwrap(),
    ];
    for index in &indexes {
        for paired in [false, true] {
            let ordinary = modes.map(|strand_specific| {
                let options = PseudoalignOptions {
                    strand_specific,
                    ..Default::default()
                };
                let mut first = FastqReader::new(Cursor::new(&input[0]));
                let mut second = FastqReader::new(Cursor::new(&input[1]));
                let strand = Strand::Unstranded;
                if paired {
                    pseudoalign_paired_bifrost_with_options_threaded(
                        index,
                        &mut first,
                        &mut second,
                        strand,
                        options,
                        2,
                    )
                } else {
                    pseudoalign_single_end_bifrost_with_options_threaded(
                        index, &mut first, strand, None, options, 2,
                    )
                }
                .unwrap()
            });
            let expected = ordinary
                .each_ref()
                .map(|run| by_class(run.ec_list.iter(), &run.counts));
            assert!(expected[1].keys().any(|c| !expected[0].contains_key(c)));

            for (mode, own) in modes.iter().zip(&ordinary) {
                for (threads, reuse_repeated_reads) in [(1, false), (1, true), (4, true)] {
                    let options = PseudoalignOptions {
                        strand_specific: *mode,
                        reuse_repeated_reads,
                        ..Default::default()
                    };
                    let mut first = FastqReader::new(Cursor::new(&input[0]));
                    let mut second = FastqReader::new(Cursor::new(&input[1]));
                    let (run, sides) = if paired {
                        pseudoalign_paired_bifrost_oriented_threaded(
                            index,
                            &mut first,
                            &mut second,
                            options,
                            threads,
                        )
                    } else {
                        pseudoalign_single_end_bifrost_oriented_threaded(
                            index, &mut first, options, threads,
                        )
                    }
                    .unwrap();
                    assert_eq!(run.reads_processed, own.reads_processed);
                    assert_eq!(run.reads_aligned, own.reads_aligned);
                    assert_eq!(run.fragment_length_hist, own.fragment_length_hist);
                    assert_eq!(
                        by_class(run.ec_list.iter(), &run.counts),
                        by_class(own.ec_list.iter(), &own.counts)
                    );
                    let classes = || run.ec_list.iter().chain(&sides.extra_classes);
                    assert_eq!(by_class(classes(), &sides.forward), expected[1]);
                    assert_eq!(by_class(classes(), &sides.reverse), expected[2]);
                    assert_eq!(
                        sides.aligned(),
                        [ordinary[1].reads_aligned, ordinary[2].reads_aligned]
                    );
                    let unique = sides.unique_to_groups(&run, &groups, 37);
                    for (unique, expected) in unique.iter().zip(&expected[1..]) {
                        let mut wanted = vec![0u64; 37];
                        for (class, &count) in expected {
                            let gene = groups[class[0] as usize];
                            if class.iter().all(|&t| groups[t as usize] == gene) {
                                wanted[gene as usize] += u64::from(count);
                            }
                        }
                        assert_eq!(unique, &wanted);
                    }
                    assert!(unique.iter().all(|side| side.iter().any(|&n| n > 0)));
                }
            }
        }
    }

    let mut reader = FastqReader::new(Cursor::new(&input[0]));
    let bias = PseudoalignOptions {
        bias: true,
        ..Default::default()
    };
    let run = pseudoalign_single_end_bifrost_oriented_threaded;
    assert!(run(&indexes[0], &mut reader, bias, 1).is_err());
    let plain = build_bifrost_index(&path).unwrap();
    assert!(run(&plain, &mut reader, Default::default(), 1).is_err());
}
