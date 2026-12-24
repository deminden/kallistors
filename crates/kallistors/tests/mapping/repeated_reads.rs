use crate::helpers::{build_synthetic_index, revcomp, to_fastq, to_fastq_pairs};
use kallistors::io::FastqReader;
use kallistors::pseudoalign::{
    EcCounts, FragmentFilter, PseudoalignOptions, Strand, StrandSpecific,
    build_bifrost_index_positional_packed_threaded, build_bifrost_index_quant_packed_threaded,
    pseudoalign_paired_bifrost_with_options_threaded,
    pseudoalign_single_end_bifrost_with_options_threaded,
};
use std::collections::BTreeMap;
use std::io::Cursor;

fn classes(counts: &EcCounts) -> (u64, u64, BTreeMap<Vec<u32>, u32>) {
    let classes = counts.ec_list.iter().cloned().zip(counts.counts.iter());
    let mut sorted = BTreeMap::new();
    for (ec, &count) in classes {
        *sorted.entry(ec).or_default() += count;
    }
    (counts.reads_processed, counts.reads_aligned, sorted)
}

#[test]
fn repeated_reads_are_counted_like_their_first_occurrence() {
    let dataset = build_synthetic_index();
    let mut state = 11u64;
    let mut random = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 33) as usize % n
    };
    // A small set of mates, drawn again and again and paired in every way:
    // both strands, errors, unknown bases, lower case and too short reads.
    let mates: Vec<Vec<u8>> = (0..300)
        .map(|_| {
            let transcript = &dataset.transcripts[random(dataset.transcripts.len())];
            let len = [20, 31, 40, 47, 48, 75, 101][random(7)];
            let start = random(transcript.len() - len);
            let mut read = transcript[start..start + len].to_vec();
            if random(2) == 0 {
                read = revcomp(&read);
            }
            for _ in 0..random(3) {
                read[random(len)] = b"ACGTNa"[random(6)];
            }
            read
        })
        .collect();
    let pairs: Vec<_> = (0..40_000)
        .map(|_| (mates[random(300)].clone(), mates[random(300)].clone()))
        .collect();
    let (left, right) = to_fastq_pairs(&pairs);
    let single = to_fastq(&pairs.iter().map(|pair| pair.0.clone()).collect::<Vec<_>>());

    let path = &dataset.index_path;
    for strand_specific in [None, Some(StrandSpecific::FR), Some(StrandSpecific::RF)] {
        for positional in [false, true] {
            if strand_specific.is_some() && !positional {
                continue;
            }
            let index = if positional {
                build_bifrost_index_positional_packed_threaded(path, 2, false).unwrap()
            } else {
                build_bifrost_index_quant_packed_threaded(path, 2).unwrap()
            };
            let run = |reuse_repeated_reads| {
                let options = PseudoalignOptions {
                    strand_specific,
                    fragment_length_samples: 50,
                    reuse_repeated_reads,
                    ..Default::default()
                };
                let paired = pseudoalign_paired_bifrost_with_options_threaded(
                    &index,
                    &mut FastqReader::new(Cursor::new(&left)),
                    &mut FastqReader::new(Cursor::new(&right)),
                    Strand::Unstranded,
                    options,
                    3,
                )
                .unwrap();
                let filter = positional.then_some(FragmentFilter {
                    fragment_length: 120,
                    single_overhang: false,
                });
                let single = pseudoalign_single_end_bifrost_with_options_threaded(
                    &index,
                    &mut FastqReader::new(Cursor::new(&single)),
                    Strand::Unstranded,
                    filter,
                    options,
                    3,
                )
                .unwrap();
                (
                    classes(&paired),
                    paired.fragment_length_hist,
                    classes(&single),
                )
            };
            let (every, reused) = (run(false), run(true));
            assert!(every.0.1 > 0 && every.2.1 > 0);
            assert!(every == reused, "{strand_specific:?} {positional}");
        }
    }
}
