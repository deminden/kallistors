//! Diagnostic minimizer probes and candidate matching.

use super::super::core::{
    block_index_for_position, special_unitig_for_kmer, special_unitig_for_kmer_raw,
};
use super::super::debug::format_positions_sample;
use super::super::minimizers::{
    fill_revcomp, minhash_candidates_for_kmer, minimizer_for_kmer_strict, minimizers_for_kmer,
};
use super::super::{BifrostIndex, MinimizerDebugRow, Strand, encode_kmer_pair};

fn empty_row(read_pos: usize, kmer: String, kmer_canon: String, note: &str) -> MinimizerDebugRow {
    MinimizerDebugRow {
        read_pos,
        kmer,
        kmer_canon,
        used_revcomp: false,
        min_pos: None,
        min_seq: None,
        mphf_key: None,
        mphf_level: None,
        mphf_hash_raw: None,
        mphf_hash_domain: None,
        mphf_bucket: None,
        mphf_rank: None,
        mphf_final_hash_hit: None,
        mphf_hit: false,
        positions: None,
        sample_positions: None,
        matched: false,
        match_unitig_id: None,
        match_unitig_pos: None,
        match_block_idx: None,
        is_km: None,
        special_code: None,
        special_in_dlist: None,
        special_in_hmap: None,
        special_uid: None,
        note: note.to_owned(),
    }
}

fn record_candidate(
    out: &mut Vec<MinimizerDebugRow>,
    mut row: MinimizerDebugRow,
    note: &str,
    fallback: bool,
) {
    row.note.push_str(note);
    if fallback {
        row.note.push_str("|minhash_fallback");
    }
    out.push(row);
}

/// Debug minimizer lookups and unitig matches for specific read positions.
pub fn debug_minimizer_lookup(
    index: &BifrostIndex,
    seq: &[u8],
    strand: Strand,
    positions: &[usize],
    kallisto_bifrost_find: bool,
    kallisto_strict: bool,
    skip_overcrowded_minimizer: bool,
) -> Vec<MinimizerDebugRow> {
    let allow_forward_base = strand != Strand::Reverse;
    let allow_rev_base = strand != Strand::Forward;
    let diff = index.k.saturating_sub(index.g);
    let mut rev_buf: Vec<u8> = Vec::new();
    let mut out = Vec::new();
    let format_mphf_key = |key: &[u8; 8]| -> String {
        let mut out = String::with_capacity(16);
        for byte in key {
            use std::fmt::Write;
            let _ = write!(out, "{byte:02x}");
        }
        out
    };

    for &pos in positions {
        if pos + index.k > seq.len() {
            out.push(empty_row(pos, "-".into(), "-".into(), "out_of_range"));
            continue;
        }

        let kmer = &seq[pos..pos + index.k];
        let kmer_text = String::from_utf8_lossy(kmer).into_owned();
        if !fill_revcomp(kmer, &mut rev_buf) {
            out.push(empty_row(pos, kmer_text.clone(), kmer_text, "invalid_kmer"));
            continue;
        }

        let use_revcomp = rev_buf.as_slice() < kmer;

        let kmer_canon = if use_revcomp {
            rev_buf.as_slice()
        } else {
            kmer
        };
        let mut base = empty_row(
            pos,
            kmer_text,
            String::from_utf8_lossy(kmer_canon).into_owned(),
            "",
        );
        base.used_revcomp = use_revcomp;
        if let Some((fwd, rev)) = encode_kmer_pair(kmer) {
            let code = fwd.min(rev);
            base.special_code = Some(code);
            base.special_in_dlist = index.dlist.as_ref().map(|dlist| dlist.contains(&code));
            if let Some(map) = &index.h_kmer_map {
                base.special_uid = map.get(&code).copied();
                base.special_in_hmap = Some(base.special_uid.is_some());
            }
        }

        let candidates = if kallisto_bifrost_find {
            minhash_candidates_for_kmer(kmer_canon, index.g)
        } else if kallisto_strict {
            minimizer_for_kmer_strict(kmer_canon, index.g).map(|value| (vec![value], None))
        } else {
            minimizers_for_kmer(kmer, index.g).map(|values| (values, None))
        };
        let Some((mut min_candidates, mut fallback_min)) = candidates else {
            base.note = "no_minimizer".into();
            out.push(base);
            continue;
        };

        let mut fallback_active = false;
        'min_loop: loop {
            let mut skip_minimizer = false;
            for (min_bytes, min_pos) in min_candidates.iter().copied() {
                let min_pos_fwd = if use_revcomp {
                    diff.saturating_sub(min_pos)
                } else {
                    min_pos
                };
                let min_pos_rev = if use_revcomp {
                    min_pos
                } else {
                    diff.saturating_sub(min_pos)
                };
                let (min_idx, mphf_debug) = index.mphf.debug_lookup(&min_bytes);
                let mut row = base.clone();
                row.min_pos = Some(min_pos);
                row.min_seq = kmer_canon
                    .get(min_pos..min_pos + index.g)
                    .map(|v| String::from_utf8_lossy(v).into_owned());
                row.mphf_key = Some(format_mphf_key(&min_bytes));
                row.mphf_level = Some(mphf_debug.level);
                row.mphf_hash_raw = Some(mphf_debug.hash_raw);
                row.mphf_hash_domain = Some(mphf_debug.hash_domain);
                row.mphf_bucket = mphf_debug.bucket;
                row.mphf_rank = mphf_debug.rank;
                row.mphf_final_hash_hit = Some(mphf_debug.final_hash_hit);
                let Some(min_idx) = min_idx else {
                    record_candidate(&mut out, row, "mphf_miss", fallback_active);
                    continue;
                };

                let positions = &index.minz_positions[min_idx as usize];
                row.mphf_hit = true;
                row.positions = Some(positions.len());
                if positions.is_empty() {
                    row.sample_positions = Some("-".into());
                    record_candidate(&mut out, row, "no_positions", fallback_active);
                    continue;
                }
                row.sample_positions = Some(format_positions_sample(positions));

                let mut matched = None;
                let mut special_note: Option<&str> = None;
                for &pos_id in positions {
                    let unitig_id_raw = (pos_id >> 32) as u32;
                    if unitig_id_raw == u32::MAX {
                        if kallisto_strict {
                            special_note = Some("special_strict_skip");
                            continue;
                        }
                        let overcrowded = (pos_id & 0x8000_0000) != 0;
                        if overcrowded {
                            special_note = Some("special_overcrowded");
                            if skip_overcrowded_minimizer {
                                if kallisto_bifrost_find {
                                    skip_minimizer = true;
                                    break;
                                }
                                continue;
                            }
                        }
                        let special_uid = if kallisto_bifrost_find {
                            special_unitig_for_kmer_raw(index, kmer)
                        } else {
                            special_unitig_for_kmer(index, kmer)
                        };
                        if let Some(uid) = special_uid {
                            let used_revcomp = kmer_canon != kmer;
                            if (used_revcomp && !allow_rev_base)
                                || (!used_revcomp && !allow_forward_base)
                            {
                                special_note = Some("special_abundant_strand_skip");
                                continue;
                            }
                            let block_idx = block_index_for_position(
                                index.flat_ec.owned_ec_blocks[uid].as_ref(),
                                0,
                            );
                            matched = Some((uid, 0usize, block_idx, None, used_revcomp));
                            special_note = Some("special_abundant_match");
                            break;
                        }
                        special_note = Some("special_abundant_miss");
                        continue;
                    }
                    let (unitig_id, rel_pos, is_km) = crate::index::bifrost::decode_pos_id(pos_id);
                    if is_km {
                        let uid = unitig_id as usize;
                        if uid >= index.km_unitig_count() {
                            continue;
                        }
                        let km_pos = rel_pos as usize;
                        let Some(km_seq) = index.km_unitig_sequence(uid) else {
                            continue;
                        };
                        if km_seq.as_ref() != kmer_canon {
                            continue;
                        }
                        if !kallisto_bifrost_find && min_pos != km_pos && min_pos + km_pos != diff {
                            continue;
                        }
                        let used_revcomp = kmer_canon != kmer;
                        if (used_revcomp && !allow_rev_base)
                            || (!used_revcomp && !allow_forward_base)
                        {
                            continue;
                        }
                        let unitig_id = index.unitig_count() + uid;
                        let block_idx = block_index_for_position(
                            index.flat_ec.owned_ec_blocks[unitig_id].as_ref(),
                            0,
                        );
                        matched = Some((unitig_id, 0usize, block_idx, Some(true), used_revcomp));
                        break;
                    } else {
                        let uid = unitig_id as usize;
                        if uid >= index.unitig_count() {
                            continue;
                        }
                        let Some(unitig) = index.unitig_sequence(uid) else {
                            continue;
                        };
                        if unitig.len() < index.k {
                            continue;
                        }
                        let rel_pos = rel_pos as usize;
                        let mut found = false;

                        let start_fwd = rel_pos as isize - min_pos_fwd as isize;
                        if allow_forward_base && start_fwd >= 0 {
                            let start = start_fwd as usize;
                            if start + index.k <= unitig.len()
                                && &unitig[start..start + index.k] == kmer
                            {
                                let block_idx = block_index_for_position(
                                    index.flat_ec.owned_ec_blocks[uid].as_ref(),
                                    start,
                                );
                                matched = Some((uid, start, block_idx, Some(false), false));
                                found = true;
                            }
                        }
                        if !found {
                            let start_rev = rel_pos as isize - diff as isize + min_pos_rev as isize;
                            if allow_rev_base && start_rev >= 0 {
                                let start = start_rev as usize;
                                if start + index.k <= unitig.len()
                                    && &unitig[start..start + index.k] == rev_buf.as_slice()
                                {
                                    let block_idx = block_index_for_position(
                                        index.flat_ec.owned_ec_blocks[uid].as_ref(),
                                        start,
                                    );
                                    matched = Some((uid, start, block_idx, Some(false), true));
                                    found = true;
                                }
                            }
                        }
                        if !found {
                            let start_low = rel_pos.saturating_sub(diff);
                            let start_high = rel_pos.min(unitig.len().saturating_sub(index.k));
                            for start in start_low..=start_high {
                                if allow_forward_base && &unitig[start..start + index.k] == kmer {
                                    let block_idx = block_index_for_position(
                                        index.flat_ec.owned_ec_blocks[uid].as_ref(),
                                        start,
                                    );
                                    matched = Some((uid, start, block_idx, Some(false), false));
                                    found = true;
                                    break;
                                }
                                if allow_rev_base
                                    && &unitig[start..start + index.k] == rev_buf.as_slice()
                                {
                                    let block_idx = block_index_for_position(
                                        index.flat_ec.owned_ec_blocks[uid].as_ref(),
                                        start,
                                    );
                                    matched = Some((uid, start, block_idx, Some(false), true));
                                    found = true;
                                    break;
                                }
                            }
                        }
                        if found {
                            break;
                        }
                    }
                }

                let note = if let Some((uid, start, block_idx, is_km, match_rev)) = matched {
                    row.matched = true;
                    row.match_unitig_id = Some(uid);
                    row.match_unitig_pos = Some(start);
                    row.match_block_idx = block_idx;
                    row.is_km = is_km;
                    row.used_revcomp = match_rev;
                    "match"
                } else if skip_minimizer {
                    "special_overcrowded_skip"
                } else {
                    special_note.unwrap_or("no_match")
                };
                record_candidate(&mut out, row, note, fallback_active);
                if skip_minimizer {
                    break;
                }
            }
            if !kallisto_bifrost_find {
                break;
            }
            if skip_minimizer && let Some((bytes, pos)) = fallback_min.take() {
                min_candidates = vec![(bytes, pos)];
                fallback_active = true;
                continue 'min_loop;
            }
            break;
        }
    }
    out
}
