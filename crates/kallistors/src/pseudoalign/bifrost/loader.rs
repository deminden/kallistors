//! Index loading and metadata assembly for each mapping mode.

use super::*;
use crate::index::bifrost::{encode_minimizer_rep, read_bitcontainer};
use crate::index::layout::{self, RecordWidth, damaged, fits, read_bytes};

pub(super) fn build_bifrost_index_with_positions_threaded_impl(
    path: &Path,
    load_positional_info: bool,
    _threads: usize,
    store_ec_blocks: bool,
    packed_graph: bool,
    defer_names: bool,
    build_kmer_filter: bool,
) -> Result<BifrostIndex> {
    let _header_timing = timing::scoped(Stage::IndexHeaderParse);
    let file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);

    let header = layout::read_header(&mut reader)?;
    let (index_version, k, g) = (header.version, header.k, header.g);
    drop(_header_timing);

    let _graph_timing = timing::scoped(Stage::GraphDecode);
    if k > 32 || g > 32 {
        return Err(Error::UnsupportedFeature(
            "k/g > 32 not supported in Bifrost path".into(),
        ));
    }

    let v_unitigs_sz = read_u64_le(&mut reader)?;
    let mut left = header.graph_end.saturating_sub(reader.stream_position()?);
    let v_unitigs_sz = fits(v_unitigs_sz, 8, left, "unitigs")?;
    let mut unitigs = Vec::with_capacity(if packed_graph { 0 } else { v_unitigs_sz });
    // Every g-mer of the graph has a number.
    let mut unitig_gmers = 0;
    let mut compressed_scratch = Vec::new();
    let mut packed_values = Vec::new();
    let mut packed_offsets = Vec::with_capacity(if packed_graph { v_unitigs_sz } else { 0 });
    let mut packed_lengths = Vec::with_capacity(if packed_graph { v_unitigs_sz } else { 0 });
    for _ in 0..v_unitigs_sz {
        let len = read_u64_le(&mut reader)?;
        left = left
            .checked_sub(8)
            .and_then(|left| left.checked_sub(len.div_ceil(4)))
            .ok_or_else(|| damaged("a unitig ends after the graph"))?;
        let len = len as usize;
        unitig_gmers += minimizer_count(len, g) as u64;
        let data_sz = len.div_ceil(4);
        if packed_graph {
            packed_offsets.push(packed_values.len());
            packed_lengths.push(len);
            append_buffered_compressed(
                &mut reader,
                len,
                &mut packed_values,
                &mut compressed_scratch,
            )?;
        } else {
            compressed_scratch.resize(data_sz, 0);
            reader.read_exact(&mut compressed_scratch)?;
            unitigs.push(decode_compressed_sequence(&compressed_scratch, len));
        }
    }
    drop(compressed_scratch);
    let mut packed_bases = packed_graph.then(|| {
        packed_values.shrink_to_fit();
        EncodedBaseStore {
            metadata: SequenceMetadata::new(packed_offsets, packed_lengths),
            values: packed_values,
        }
    });
    // Only its right width makes the k-mers and what follows them fit.
    let mut width = layout::graph_width(&mut reader, header.graph_end, v_unitigs_sz as u64)?;
    let record = width.unwrap_or(RecordWidth::Eight);
    let km_unitigs_sz = read_u64_le(&mut reader)? as usize;
    let mut km_unitigs = Vec::with_capacity(if packed_graph { 0 } else { km_unitigs_sz });
    let mut packed_km_words = Vec::with_capacity(if packed_graph { km_unitigs_sz } else { 0 });
    for _ in 0..km_unitigs_sz {
        let word = record.read(&mut reader)?;
        if packed_graph {
            packed_km_words.push(word);
        } else {
            km_unitigs.push(decode_kmer(&word.to_le_bytes(), k));
        }
    }

    let h_kmers_ccov_sz = read_u64_le(&mut reader)? as usize;
    let mut h_kmers = Vec::with_capacity(if packed_graph { 0 } else { h_kmers_ccov_sz });
    let mut packed_h_words = Vec::with_capacity(if packed_graph { h_kmers_ccov_sz } else { 0 });
    let mut h_kmer_map = (h_kmers_ccov_sz > 0)
        .then(|| HashMap::with_capacity_and_hasher(h_kmers_ccov_sz, KmerHash::default()));
    for id in 0..h_kmers_ccov_sz {
        let word = record.read(&mut reader)?;
        let fwd = word.checked_shr((64 - 2 * k) as u32).unwrap_or(0);
        let rev = crate::dna::reverse_complement_word(fwd, k);
        h_kmer_map
            .as_mut()
            .expect("nonempty abundant k-mers")
            .insert(fwd.min(rev), v_unitigs_sz + km_unitigs_sz + id);
        if packed_graph {
            packed_h_words.push(word);
        } else {
            h_kmers.push(decode_kmer(&word.to_le_bytes(), k));
        }
    }

    let _bfg_header = read_u64_le(&mut reader)?;
    let _checksum = read_u64_le(&mut reader)?;
    let _v_unitigs_sz2 = read_u64_le(&mut reader)?;
    let _km_unitigs_sz2 = read_u64_le(&mut reader)?;
    let _h_kmers_sz2 = read_u64_le(&mut reader)?;
    let hmap_min_unitigs_sz = read_u64_le(&mut reader)?;

    let read_bitmaps = |reader: &mut BufReader<File>, limit: u64, compact: bool| {
        let room = |reader: &mut BufReader<File>| -> Result<u64> {
            Ok(header.graph_end.saturating_sub(reader.stream_position()?))
        };
        let count = read_u64_le(reader)?;
        let count = fits(count, 8, room(reader)?, "bitmaps")?;
        let mut bitmaps = Vec::with_capacity(count);
        for part in 0..count as u64 {
            let left = room(reader)?;
            let bitmap = BitmapPositions::new(read_bitcontainer(reader, left)?, compact);
            if !bitmap.all_below(limit.saturating_sub(part << 32)) {
                return Err(damaged("minimizer positions"));
            }
            bitmaps.push(bitmap);
        }
        Ok(bitmaps)
    };
    let kmer_gmers = minimizer_count(k, g) as u64;
    let mut bmp_unitigs = read_bitmaps(&mut reader, unitig_gmers, packed_graph)?;
    let mut bmp_km = read_bitmaps(&mut reader, km_unitigs_sz as u64 * kmer_gmers, false)?;
    let mut special_minz =
        layout::read_special_minimizers(&mut reader, header.graph_end, &mut width)?;
    reader.seek(SeekFrom::Start(header.graph_end))?;

    let mphf_size = read_u64_le(&mut reader)?;
    let left = header.file_end.saturating_sub(reader.stream_position()?);
    let mut mphf_buf = vec![0u8; fits(mphf_size, 1, left, "bytes of the hash function")?];
    reader.read_exact(&mut mphf_buf)?;
    let mut mphf = BooPhf::load_section(&mut mphf_buf.as_slice(), mphf_size, &mut width)?;
    if mphf.size() > hmap_min_unitigs_sz {
        return Err(damaged("the number of its minimizers"));
    }
    // Each bucket belongs to a minimizer of the graph.
    let hmap_min_unitigs_sz = fits(
        hmap_min_unitigs_sz,
        1,
        unitig_gmers + (km_unitigs_sz + h_kmers_ccov_sz) as u64 * kmer_gmers,
        "minimizers",
    )?;
    if packed_graph || (!store_ec_blocks && !load_positional_info) {
        mphf.release_redundant_rank_storage();
    }
    crate::index::scratch_pages::retire(mphf_buf);

    let dlist_size = read_u64_le(&mut reader)?;
    let _dlist_overhang = read_u64_le(&mut reader)?;
    let nodes = (v_unitigs_sz + km_unitigs_sz + h_kmers_ccov_sz) as u64;
    layout::dlist_width(&mut reader, header.file_end, dlist_size, nodes, &mut width)?;
    let sample = sample_minimizers(&bmp_unitigs, packed_bases.as_ref(), &unitigs, g);
    let record = layout::settle_hash(&mut mphf, width, &sample)?;
    let mut dlist = if dlist_size > 0 {
        HashSet::with_capacity_and_hasher(dlist_size as usize, KmerHash::default())
    } else {
        HashSet::default()
    };
    for _ in 0..dlist_size {
        let seq = decode_kmer(&record.read(&mut reader)?.to_le_bytes(), k);
        if let Some((fwd, rev)) = encode_kmer_pair(&seq) {
            dlist.insert(fwd.min(rev));
        }
    }
    let dlist = if dlist.is_empty() { None } else { Some(dlist) };

    let load_threads = _threads.max(1);
    let rayon_pool = if load_threads > 1 {
        Some(
            ThreadPoolBuilder::new()
                .num_threads(load_threads)
                .build()
                .map_err(|e| Error::InvalidFormat(format!("failed to build rayon pool: {e}")))?,
        )
    } else {
        None
    };
    let node_count = read_u64_le(&mut reader)? as usize;
    let mut ec_blocks = EcBlocksBuilder::new(if store_ec_blocks { node_count } else { 0 });
    let mut flat_ec = FlatEcIndex::new(if store_ec_blocks { 0 } else { node_count });
    if packed_graph && !store_ec_blocks && load_positional_info {
        flat_ec.strands = Some(BlockStrands::default());
    }
    // Only huge packed native references pay the bounded1MiB load-only hint.
    // Existing full-format and smaller-reference construction remain unchanged.
    if packed_graph && !store_ec_blocks && hmap_min_unitigs_sz >= (1 << 28) {
        flat_ec.ec_intern_cache = vec![0..0; 1 << 16];
    }
    let mut node_buf = Vec::new();
    let abundant_base = v_unitigs_sz + km_unitigs_sz;
    if node_count != abundant_base + h_kmers_ccov_sz {
        return Err(Error::InvalidFormat(
            "unitig and node counts mismatch".into(),
        ));
    }
    let mut node_kmer = vec![0; k];
    // Packed one-pass loads build the minimizer table from the unitig bases,
    // MPHF and position bitmaps, none of which the EC node records below touch.
    // Run that parallel build concurrently with the serial node decode.
    let mut early_encoded = None;
    let mut early_one_pass = None;
    if packed_graph
        && let Some(pool) = rayon_pool.as_ref()
        && let Some(unitig_bases) = packed_bases.take()
    {
        let encoded = EncodedUnitigs {
            unitig_bases,
            km_bases: EncodedBaseStore::from_fixed_words(std::mem::take(&mut packed_km_words), k),
            g,
        };
        let ctx = one_pass::Context {
            encoded: &encoded,
            mphf: &mphf,
            pool,
            buckets: hmap_min_unitigs_sz,
            k,
        };
        early_one_pass = Some(one_pass::eligible(
            &ctx,
            &bmp_unitigs,
            &bmp_km,
            special_minz.len(),
        ));
        early_encoded = Some(encoded);
    }
    let overlap = early_one_pass == Some(true);
    let mut overlapped_minimizers = None;
    let mut loaded_filter = None;
    // Abundant k-mer keys do not change during node decode (only their ids).
    let abundant: Vec<u64> = if overlap {
        h_kmer_map
            .as_ref()
            .map_or_else(Vec::new, |map| map.keys().copied().collect())
    } else {
        Vec::new()
    };
    let mut decode_nodes = || -> Result<()> {
        let prefix = if packed_graph
            && store_ec_blocks
            && load_positional_info
            && node_count >= (1 << 20)
            && abundant_base != 0
            && let Some(pool) = rayon_pool.as_ref()
        {
            super::positional_parallel::read_prefix(
                &mut reader,
                abundant_base,
                k,
                pool,
                &mut ec_blocks,
            )?;
            abundant_base
        } else {
            0
        };
        for node_row in prefix..node_count {
            if node_row < abundant_base {
                // Vector-backed graph entries retain their serialized order.
                reader.seek_relative(k as i64)?;
            } else {
                // Bifrost reinserts abundant k-mers into a hash table when loading
                // the graph. Its iteration order can differ from the graph file's
                // order. Node records carry the authoritative k-mer/EC association.
                reader.read_exact(&mut node_kmer)?;
                if packed_graph {
                    associate_abundant_word(
                        &mut packed_h_words,
                        h_kmer_map.as_mut().expect("nonempty abundant k-mers"),
                        abundant_base,
                        node_row,
                        &node_kmer,
                    )?;
                } else {
                    associate_abundant_node(
                        &mut h_kmers,
                        h_kmer_map.as_mut().expect("nonempty abundant k-mers"),
                        abundant_base,
                        node_row,
                        &node_kmer,
                    )?;
                }
            }
            let node_size = read_u32_le(&mut reader)? as usize;
            if !store_ec_blocks && !load_positional_info {
                flat_ec.push_buffered_node(&mut reader, node_size, &mut node_buf)?;
                continue;
            }
            if store_ec_blocks {
                with_buffered_node(&mut reader, node_size, &mut node_buf, |bytes| {
                    ec_blocks.append_payload(bytes, load_positional_info)
                })?;
            } else {
                let blocks = read_buffered_blocks(
                    &mut reader,
                    node_size,
                    &mut node_buf,
                    load_positional_info,
                )?;
                flat_ec.push_unitig_blocks(&blocks);
            }
        }
        Ok(())
    };
    if overlap {
        let encoded = early_encoded.as_ref().expect("encoded before overlap");
        let pool = rayon_pool.as_ref().expect("eligible pool");
        let (bitmaps, km_bitmaps, special) = (
            std::mem::take(&mut bmp_unitigs),
            std::mem::take(&mut bmp_km),
            std::mem::take(&mut special_minz),
        );
        let filter_threads = (load_threads / 2).max(1);
        let (decoded, built, filter) = std::thread::scope(|scope| {
            // The node decode leaves cores idle beside the minimizer build;
            // the read-mapping k-mer filter needs only the graph sequences.
            let filter = (build_kmer_filter
                && std::env::var_os("KALLISTORS_NO_KMER_FILTER").is_none())
            .then(|| {
                let abundant = &abundant;
                scope.spawn(move || {
                    super::super::core::KmerFilter::build_from(encoded, abundant, k, filter_threads)
                })
            });
            let mphf = &mphf;
            let builder = scope.spawn(move || {
                one_pass::build(
                    one_pass::Context {
                        encoded,
                        mphf,
                        pool,
                        buckets: hmap_min_unitigs_sz,
                        k,
                    },
                    bitmaps,
                    km_bitmaps,
                    special,
                )
            });
            let decoded = decode_nodes();
            let filter = filter
                .and_then(|handle| handle.join().ok())
                .flatten()
                .map(std::sync::Arc::new);
            (decoded, builder.join(), filter)
        });
        decoded?;
        loaded_filter = filter;
        overlapped_minimizers = Some(match built {
            Ok(result) => result,
            Err(panic) => std::panic::resume_unwind(panic),
        });
    } else {
        decode_nodes()?;
    }
    flat_ec.owned_ec_blocks = ec_blocks.finish();
    crate::index::scratch_pages::retire(std::mem::take(&mut flat_ec.ec_intern_cache));
    crate::index::scratch_pages::retire(node_buf);
    let encoded_unitigs = if let Some(encoded) = early_encoded {
        encoded
    } else if let Some(unitig_bases) = packed_bases {
        EncodedUnitigs {
            unitig_bases,
            km_bases: EncodedBaseStore::from_fixed_words(packed_km_words, k),
            g,
        }
    } else {
        precompute_encoded_unitigs(&unitigs, &km_unitigs, g, rayon_pool.as_ref())
    };

    let selective_fallback_kmers = if packed_graph {
        SelectiveFallbackKmerIndex::build_packed(
            v_unitigs_sz,
            &encoded_unitigs.km_bases,
            &packed_h_words,
            k,
        )
    } else {
        SelectiveFallbackKmerIndex::build(v_unitigs_sz, &km_unitigs, &h_kmers)
    };
    crate::index::scratch_pages::retire(packed_h_words);
    drop(_graph_timing);
    let use_one_pass = early_one_pass.unwrap_or_else(|| {
        packed_graph
            && rayon_pool.as_ref().is_some_and(|pool| {
                one_pass::eligible(
                    &one_pass::Context {
                        encoded: &encoded_unitigs,
                        mphf: &mphf,
                        pool,
                        buckets: hmap_min_unitigs_sz,
                        k,
                    },
                    &bmp_unitigs,
                    &bmp_km,
                    special_minz.len(),
                )
            })
    });
    // Keep the existing serial fallback and small-reference dispatch intact.
    // Only the structurally eligible huge-reference attempt needs a one-worker
    // executor; no additional workers are used for a one-thread request.
    let serial_large_pool = if packed_graph && load_threads == 1 && hmap_min_unitigs_sz >= (1 << 28)
    {
        ThreadPoolBuilder::new().num_threads(1).build().ok()
    } else {
        None
    };
    let large = if packed_graph && !use_one_pass {
        if let Some(pool) = rayon_pool.as_ref().or(serial_large_pool.as_ref()) {
            let ctx = one_pass::Context {
                encoded: &encoded_unitigs,
                mphf: &mphf,
                pool,
                buckets: hmap_min_unitigs_sz,
                k,
            };
            let eligible = {
                let _selection = timing::scoped(Stage::MinimizerCountPass);
                large_one_pass::eligible(&ctx, &bmp_unitigs, &bmp_km, special_minz.len())
            };
            if eligible {
                large_one_pass::try_build(ctx, &bmp_unitigs[0])
            } else {
                None
            }
        } else {
            None
        }
    } else {
        None
    };
    let (minz_positions, minz_fingerprints) = if let Some(result) = overlapped_minimizers {
        result
    } else if let Some(result) = large {
        for bitmap in bmp_unitigs {
            bitmap.retire();
        }
        for bitmap in bmp_km {
            bitmap.retire();
        }
        crate::index::scratch_pages::retire(special_minz);
        result
    } else if use_one_pass {
        one_pass::build(
            one_pass::Context {
                encoded: &encoded_unitigs,
                mphf: &mphf,
                pool: rayon_pool.as_ref().expect("eligible pool"),
                buckets: hmap_min_unitigs_sz,
                k,
            },
            bmp_unitigs,
            bmp_km,
            special_minz,
        )
    } else {
        let _count_timing = timing::scoped(Stage::MinimizerCountPass);
        let mut minz_counts = Vec::with_capacity(hmap_min_unitigs_sz + 1);
        minz_counts.resize(hmap_min_unitigs_sz, 0);
        let mut unitig_bucket_cache = (bmp_unitigs.len() == 1
            && hmap_min_unitigs_sz < u32::MAX as usize
            && (packed_graph || (!store_ec_blocks && !load_positional_info)))
            .then(|| Vec::with_capacity(bmp_unitigs[0].len()));
        // The same conservative query filter benefits the serial scanner.
        // Its construction already supports the calling thread without a pool.
        let fingerprinting =
            k == 31 && g == 23 && unitig_bucket_cache.is_some() && bmp_km.len() <= 1;
        let minz_fingerprints: Vec<_> = if fingerprinting {
            (0..hmap_min_unitigs_sz)
                .map(|_| AtomicU16::new(0))
                .collect()
        } else {
            Vec::new()
        };
        populate_unitig_minimizer_counts(
            &mut minz_counts,
            &bmp_unitigs,
            &encoded_unitigs,
            &mphf,
            rayon_pool.as_ref(),
            unitig_bucket_cache.as_mut(),
            &minz_fingerprints,
        );

        let km_glen = k.saturating_sub(g) + 1;
        let kmer_load_ctx = KmerLoadContext {
            km_bases: &encoded_unitigs.km_bases,
            g,
            km_glen,
            mphf: &mphf,
        };
        populate_kmer_minimizer_counts(
            &mut minz_counts,
            &bmp_km,
            &kmer_load_ctx,
            rayon_pool.as_ref(),
            &minz_fingerprints,
        );

        let mut inline_escapes = Vec::new();
        for (minz, pos_id) in special_minz.iter().copied() {
            let bytes = minz.to_le_bytes();
            if let Some(idx) = mphf.lookup(&bytes) {
                minz_counts[idx as usize] += 1;
                if let Some(slot) = minz_fingerprints.get(idx as usize) {
                    slot.store(super::super::fingerprints::DISABLED, Ordering::Relaxed);
                }
                if pos_id >> 63 != 0 {
                    inline_escapes.push(idx as usize);
                }
            }
        }
        inline_escapes.sort_unstable();
        inline_escapes.dedup();
        let inline_enabled = (packed_graph || (!store_ec_blocks && !load_positional_info))
            && bmp_unitigs.len() <= 1
            && bmp_km.len() <= 1
            && encoded_unitigs.unitig_bases.metadata.len() < (1usize << 31)
            && encoded_unitigs.km_bases.metadata.len() < (1usize << 31)
            && hmap_min_unitigs_sz < u32::MAX as usize
            && (bmp_unitigs.is_empty() || unitig_bucket_cache.is_some() || rayon_pool.is_none());
        let mut minz_positions =
            MinzPositionIndex::from_counts_inline(minz_counts, &inline_escapes, inline_enabled);
        let mut minz_cursors = minz_positions.cursors();
        drop(_count_timing);
        let _fill_timing = timing::scoped(Stage::MinimizerFillPass);
        populate_unitig_minimizer_storage(
            &mut minz_positions,
            &mut minz_cursors,
            &bmp_unitigs,
            &encoded_unitigs,
            &mphf,
            rayon_pool.as_ref(),
            unitig_bucket_cache.as_deref(),
        );
        if let Some(cache) = unitig_bucket_cache {
            crate::index::scratch_pages::retire(cache);
        }
        for bitmap in bmp_unitigs {
            bitmap.retire();
        }
        populate_kmer_minimizer_storage(
            &mut minz_positions,
            &mut minz_cursors,
            &bmp_km,
            &kmer_load_ctx,
            rayon_pool.as_ref(),
        );

        for bitmap in bmp_km {
            bitmap.retire();
        }
        for (minz, pos_id) in special_minz {
            let bytes = minz.to_le_bytes();
            if let Some(idx) = mphf.lookup(&bytes) {
                minz_positions.push_at(&mut minz_cursors, idx as usize, pos_id);
            }
        }

        crate::index::scratch_pages::retire(minz_cursors);
        minz_positions.finish_inline();
        (minz_positions, minz_fingerprints)
    };
    let (onlist, deferred_names) = if defer_names {
        read_deferred_onlist(&mut reader, dlist_size)?
    } else {
        (read_onlist_with_lengths(&mut reader, dlist_size)?, None)
    };

    Ok(BifrostIndex {
        cache_id: next_cache_id(),
        index_version,
        k,
        g,
        unitigs,
        km_unitigs,
        h_kmers,
        h_kmer_map,
        kmer_filter: if onlist.use_shade {
            None
        } else {
            loaded_filter
        },
        dlist,
        encoded_unitigs,
        kmer_pos_index: None,
        kmer_index: None,
        flat_ec,
        minz_positions,
        large_candidate_cache: Vec::new(),
        candidate_cache_slots: Vec::new(),
        minz_fingerprints: minz_fingerprints
            .into_iter()
            .map(AtomicU16::into_inner)
            .collect(),
        mphf,
        selective_fallback_kmers,
        onlist: onlist.onlist,
        onlist_full: false,
        transcript_lengths: onlist.lengths,
        transcript_names: onlist.names,
        deferred_names,
        shade_to_color: onlist.shade_to_color,
        shade_sequences: onlist.shade_sequences,
        use_shade: onlist.use_shade,
    })
}

/// The first minimizers of a graph, enough to recognize how they are hashed.
fn sample_minimizers(
    bitmaps: &[BitmapPositions],
    packed: Option<&EncodedBaseStore>,
    unitigs: &[Vec<u8>],
    g: usize,
) -> Vec<[u8; 8]> {
    const SAMPLE: usize = 4096;
    let len = |id: usize| match packed {
        Some(bases) => bases.len(id),
        None => unitigs.get(id).map(Vec::len),
    };
    let (mut id, mut start) = (0, 0);
    let mut sample = Vec::new();
    for position in bitmaps.iter().take(1).flat_map(BitmapPositions::iter) {
        let position = position as usize;
        while let Some(gmers) = len(id).map(|len| minimizer_count(len, g))
            && position >= start + gmers
        {
            start += gmers;
            id += 1;
        }
        let key = match packed {
            Some(bases) => bases.minimizer_at(id, position - start, g),
            None => unitigs
                .get(id)
                .and_then(|unitig| unitig.get(position - start..position - start + g))
                .and_then(encode_minimizer_rep),
        };
        sample.extend(key);
        if sample.len() == SAMPLE {
            break;
        }
    }
    sample
}

/// Read the transcript table, leaving the names for later when nothing needs them.
pub(super) fn read_deferred_onlist(
    reader: &mut BufReader<File>,
    dlist_kmers: u64,
) -> Result<(
    super::super::onlist::OnlistData,
    Option<super::super::onlist::TranscriptNames>,
)> {
    let (data, names) = super::super::onlist::read_onlist_scanned(reader, dlist_kmers)?;
    let names = names
        .map(|(start, count)| {
            reader
                .get_ref()
                .try_clone()
                .map(|file| super::super::onlist::TranscriptNames::deferred(file, start, count))
        })
        .transpose()?;
    Ok((data, names))
}

pub(super) fn next_cache_id() -> u64 {
    loop {
        let id = NEXT_CACHE_ID.load(Ordering::Relaxed);
        let next = id
            .checked_add(1)
            .expect("index cache identity space exhausted");
        if NEXT_CACHE_ID
            .compare_exchange_weak(id, next, Ordering::Relaxed, Ordering::Relaxed)
            .is_ok()
        {
            return id;
        }
    }
}

// Own only decoded blocks. Payloads that already fit in the input buffer need
// no intermediate copy; boundary-spanning nodes retain the existing scratch.
pub(super) fn with_buffered_node<R: BufRead, T>(
    reader: &mut R,
    size: usize,
    scratch: &mut Vec<u8>,
    parse: impl FnOnce(&[u8]) -> Result<T>,
) -> Result<T> {
    let available = reader.fill_buf()?;
    if available.len() >= size {
        let result = parse(&available[..size]);
        reader.consume(size);
        result
    } else {
        read_bytes(reader, size as u64, scratch)?;
        parse(scratch)
    }
}

fn read_buffered_blocks<R: BufRead>(
    reader: &mut R,
    size: usize,
    scratch: &mut Vec<u8>,
    positional: bool,
) -> Result<Vec<crate::index::EcBlock>> {
    with_buffered_node(reader, size, scratch, |bytes| {
        let mut cursor = std::io::Cursor::new(bytes);
        let _node_id = read_u32_le(&mut cursor)?;
        if positional {
            crate::index::read_block_array_blocks_with_positions(&mut cursor)
        } else {
            read_block_array_blocks(&mut cursor)
        }
    })
}

#[cfg(test)]
mod buffered_block_tests {
    use super::*;

    #[test]
    fn buffered_positional_nodes_preserve_contents_boundaries_and_errors() {
        let bitmap = |words: &[u32]| {
            let mut bytes = vec![1];
            bytes.extend_from_slice(&(words.len() as u32).to_le_bytes());
            for word in words {
                bytes.extend_from_slice(&word.to_le_bytes());
            }
            bytes
        };
        let ids = bitmap(&[1, 7]);
        let mut node = 9u32.to_le_bytes().to_vec();
        node.push(1);
        node.extend_from_slice(&2u32.to_le_bytes());
        node.extend_from_slice(&31u32.to_le_bytes());
        node.extend_from_slice(&(ids.len() as u64).to_le_bytes());
        node.extend_from_slice(&ids);
        node.extend_from_slice(&2u64.to_le_bytes());
        for values in [&[0x8000_0003][..], &[4, 9][..]] {
            let positions = bitmap(values);
            node.extend_from_slice(&(positions.len() as u64).to_le_bytes());
            node.extend_from_slice(&positions);
        }
        for positional in [false, true] {
            for capacity in [1, 7, 17, 1024] {
                let mut payload = node.clone();
                payload.push(0x5a);
                let mut reader = BufReader::with_capacity(capacity, std::io::Cursor::new(payload));
                let mut scratch = Vec::new();
                let blocks =
                    read_buffered_blocks(&mut reader, node.len(), &mut scratch, positional)
                        .unwrap();
                assert_eq!(blocks.len(), 1);
                assert_eq!((blocks[0].lb, blocks[0].ub), (2, 31));
                assert_eq!(&*blocks[0].ec, &[1, 7]);
                assert_eq!(blocks[0].positions.is_some(), positional);
                if let Some(positions) = &blocks[0].positions {
                    let actual: Vec<Vec<u32>> = positions
                        .iter()
                        .map(|set| match set {
                            crate::index::PositionSetRef::Single(word) => vec![word],
                            crate::index::PositionSetRef::Many(words) => words.to_vec(),
                        })
                        .collect();
                    assert_eq!(actual, vec![vec![0x8000_0003], vec![4, 9]]);
                }
                let mut next = [0];
                reader.read_exact(&mut next).unwrap();
                assert_eq!(next, [0x5a]);
                assert_eq!(scratch.is_empty(), capacity >= node.len());
            }
            for cut in 0..node.len() {
                for capacity in [7, 1024] {
                    let mut reader =
                        BufReader::with_capacity(capacity, std::io::Cursor::new(&node[..cut]));
                    assert!(
                        read_buffered_blocks(&mut reader, node.len(), &mut Vec::new(), positional)
                            .is_err()
                    );
                }
            }
            for capacity in [1, 1024] {
                let mut invalid = 9u32.to_le_bytes().to_vec();
                invalid.extend_from_slice(&[3, 0x5a]);
                let mut reader = BufReader::with_capacity(capacity, std::io::Cursor::new(invalid));
                assert!(read_buffered_blocks(&mut reader, 5, &mut Vec::new(), positional).is_err());
                let mut next = [0];
                reader.read_exact(&mut next).unwrap();
                assert_eq!(next, [0x5a]);
            }
        }
    }
}
