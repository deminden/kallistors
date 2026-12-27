//! Ready-made lookup tables beside an index.
//!
//! Loading a kallisto index mostly means building tables that are the same
//! every time: minimizer positions, the k-mer filter and
//! the packed graph. This optional file holds them as they lie in memory, so
//! that loading is reading. It never replaces the index: the hash function,
//! transcripts and the names still come from there, and without the file
//! everything is built as usual.
//!
//! The transcript lists are packed (see `packed`) and stored once each.

use super::block_annotations::{BlockRoom, BlockRooms, MOST_ROOM, room_code};
use super::ec_storage::{CompactEcBlock, FlatEcBlocks};
use super::*;
use crate::index::layout;
use crate::pseudoalign::core::{
    FilterBlock, KmerFilter, block_rooms, graph_kmers, packed_lists_allowed,
};
use crate::pseudoalign::{PseudoalignOptions, packed};
use crate::util::memory::{Plain, zeroed};
use std::io::Write;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

const MAGIC: u64 = u64::from_le_bytes(*b"klstab07");
/// Tables of an index with records of 16 bytes. Versions before 0.9.1 could
/// write wrong tables for one, with the other mark.
const MAGIC_WIDE: u64 = u64::from_le_bytes(*b"klstab7w");
/// Ordinary nodes decoded per task when positions are needed.
const TASK: usize = 1 << 12;
const PIECE: usize = 4 << 20;
const ALIGN: u64 = 64;

// SAFETY: structs of equal integers have no padding.
unsafe impl Plain for CompactEcBlock {}
// SAFETY: four words of eight bytes, one of them two u32.
unsafe impl Plain for Node {}
// SAFETY: a u32 and two u16.
unsafe impl Plain for BlockRoom {}
// SAFETY: eight u64.
unsafe impl Plain for Sizes {}

fn bytes_of<T: Plain>(values: &[T]) -> &[u8] {
    // SAFETY: `Plain` values have no padding, so all their bytes are set.
    unsafe { std::slice::from_raw_parts(values.as_ptr().cast(), std::mem::size_of_val(values)) }
}

/// Where parts of the index lie, and sizes the arrays do not tell.
#[derive(Clone, Copy)]
#[repr(C)]
struct Sizes {
    index_size: u64,
    index_hash: u64,
    /// After the ordinary unitigs.
    km_unitigs: u64,
    unitigs: u64,
    nodes: u64,
    /// First node record of an abundant k-mer.
    abundant: u64,
    onlist: u64,
    filter_partition: u64,
    /// 1 if reads can be mapped with the packed lists, 2 if their rooms are
    /// stored as well.
    lists: u64,
}
const LAYOUT_WORDS: usize = std::mem::size_of::<Sizes>() / 8;

const ARRAYS: usize = 13;
const HEADER: usize = 1 + LAYOUT_WORDS + ARRAYS;

/// The k-mer size of indexes with tables.
const K: usize = 31;
/// Largest graph, in k-mers, that gets tables. The human mature-plus-nascent
/// graph has 1.6 billion; its tables are mapped to 9 GB of memory.
const MAX_KMERS: usize = 1 << 31;

fn unsupported() -> Error {
    Error::UnsupportedFeature("tables for this index".into())
}

impl BifrostIndex {
    /// Whether `write_index_tables` can write tables for this index.
    pub fn supports_tables(&self) -> bool {
        self.k == K
            && !self.use_shade
            && self.transcript_lengths.len() <= packed::TRANSCRIPTS
            && graph_kmers(&self.encoded_unitigs, K).is_some_and(|kmers| kmers <= MAX_KMERS)
    }
}

fn invalid(what: &str) -> Error {
    Error::InvalidFormat(format!("index tables: {what}"))
}

/// The tables' file for an index: its name with `.tables` added.
pub fn index_tables_path(index: &Path) -> PathBuf {
    let mut name = index.as_os_str().to_owned();
    name.push(".tables");
    PathBuf::from(name)
}

/// Size and a hash of samples of an index, to notice when it was replaced.
fn fingerprint(index: &mut File) -> Result<(u64, u64)> {
    const SAMPLES: u64 = 64;
    const SAMPLE: u64 = 4096;
    let size = index.seek(SeekFrom::End(0))?;
    let mut buffer = Vec::new();
    let mut hash = size;
    for i in 0..SAMPLES {
        index.seek(SeekFrom::Start(
            size.saturating_sub(SAMPLE) / (SAMPLES - 1) * i,
        ))?;
        buffer.clear();
        Read::by_ref(index).take(SAMPLE).read_to_end(&mut buffer)?;
        for chunk in buffer.chunks(8) {
            let mut word = [0; 8];
            word[..chunk.len()].copy_from_slice(chunk);
            hash = (hash ^ u64::from_le_bytes(word)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
            hash ^= hash >> 32;
        }
    }
    Ok((size, hash))
}

/// Find the parts of an index and the first node record of every task.
fn survey(path: &Path) -> Result<(Sizes, Vec<u64>)> {
    let mut file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
    let (index_size, index_hash) = fingerprint(&mut file)?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    reader.seek(SeekFrom::Start(0))?;
    let survey = Survey::read(&mut reader)?;
    if survey.k != K || survey.kmers - survey.km_unitigs - survey.abundant > MAX_KMERS as u64 {
        return Err(unsupported());
    }
    let (k, nodes) = (K as i64, survey.nodes());
    let (unitigs, km_unitigs) = (survey.unitigs, survey.km_start);
    let ordinary = unitigs + survey.km_unitigs;
    let mut tasks = Vec::new();
    let mut abundant = reader.stream_position()?;
    for node in 0..nodes {
        if node == ordinary {
            abundant = reader.stream_position()?;
        }
        if node < ordinary && node.is_multiple_of(TASK as u64) {
            tasks.push(reader.stream_position()?);
        }
        reader.seek_relative(k)?;
        let size = read_u32_le(&mut reader)?;
        reader.seek_relative(i64::from(size))?;
    }
    let onlist = reader.stream_position()?;
    if nodes <= ordinary {
        abundant = onlist;
    }
    tasks.push(abundant);
    let sizes = Sizes {
        index_size,
        index_hash,
        km_unitigs,
        unitigs,
        nodes,
        abundant,
        onlist,
        filter_partition: 0,
        lists: 0,
    };
    Ok((sizes, tasks))
}

/// Pack the lists of all blocks and store equal ones once.
fn pack_lists(blocks: &FlatEcBlocks, values: &[u32]) -> (FlatEcBlocks, Vec<u32>) {
    let mut out = Vec::new();
    let mut packed_blocks = FlatEcBlocks::new();
    let mut known: HashMap<u64, std::ops::Range<usize>, KmerHash> = HashMap::default();
    for block in (0..blocks.len()).filter_map(|i| blocks.get(i)) {
        let start = out.len();
        packed::pack(&values[block.ec_start..block.ec_end], &mut out);
        let list = &out[start..];
        let hash = list.iter().fold(list.len() as u64, |hash, &word| {
            (hash.rotate_left(5) ^ u64::from(word)).wrapping_mul(0x9e37_79b9_7f4a_7c15)
        });
        let range = match known.get(&hash) {
            Some(earlier) if out[earlier.clone()] == *list => {
                out.truncate(start);
                earlier.clone()
            }
            _ => {
                known.insert(hash, start..out.len());
                start..out.len()
            }
        };
        packed_blocks.push(block.lb, block.ub, range.start, range.end);
    }
    (packed_blocks, out)
}

/// Write the tables of an index to `index_tables_path(index)`; returns the
/// size of the file.
pub fn write_index_tables(path: &Path, threads: usize) -> Result<u64> {
    if cfg!(target_endian = "big") {
        return Err(unsupported());
    }
    // Refuses most indexes that cannot have tables before they are loaded.
    let (mut sizes, tasks) = survey(path)?;
    let mut index = build_bifrost_index_with_positions_threaded_impl(
        path,
        true,
        threads.max(2),
        false,
        true,
        false,
        true,
    )?;
    // Large graphs are loaded without a filter.
    if index.kmer_filter.is_none() {
        index.kmer_filter = KmerFilter::build_any(&index, threads.max(1)).map(Arc::new);
    }
    let (
        SequenceMetadata::Compact(metadata),
        Some(states),
        MinzOffsets::Compact(counts),
        MinzOffsets::Compact(offsets),
        Some(filter),
        Some(strands),
    ) = (
        &index.encoded_unitigs.unitig_bases.metadata,
        &index.minz_positions.inline,
        &index.minz_positions.offsets,
        &index.flat_ec.unitig_block_offsets,
        &index.kmer_filter,
        &index.flat_ec.strands,
    )
    else {
        return Err(unsupported());
    };
    if !counts.is_empty() || index.use_shade || index.transcript_lengths.len() > packed::TRANSCRIPTS
    {
        return Err(unsupported());
    }
    let (packed_blocks, lists) = pack_lists(&index.flat_ec.blocks, &index.flat_ec.ec_values);
    let FlatEcBlocks::Compact { values, overflow } = &packed_blocks else {
        return Err(unsupported());
    };
    let bases = &index.encoded_unitigs.unitig_bases.values;
    if bases.len() > i32::MAX as usize {
        return Err(unsupported());
    }
    let mut more_blocks = Vec::new();
    let nodes: Vec<Node> = offsets
        .array_windows()
        .enumerate()
        .map(|(id, &[first, end])| {
            let entry = metadata.get(id).map_or(0, |&entry| {
                let (start, len) = (entry & u64::from(u32::MAX), entry >> 32);
                match len {
                    31 => bases[start as usize] | 1,
                    _ => start << 1 | len << 32,
                }
            });
            let blocks = &values[first as usize..end as usize];
            Node::new(entry, first as usize, blocks, &mut more_blocks)
        })
        .collect();
    // Filters for off-list transcripts look at single ones.
    let all_on = index.onlist.as_deref();
    let all_on =
        all_on.is_none_or(|on| on.len() == index.transcript_lengths.len() && !on.contains(&false));
    sizes.lists = u64::from(all_on && index.dlist.is_none());
    let rooms = read_rooms(path, &index, &tasks, sizes.onlist, threads)?;
    if sizes.lists == 1 && rooms.is_some() {
        sizes.lists = 2;
    }
    let rooms = rooms.unwrap_or_default();
    let (blocks, partition) = filter.parts();
    sizes.filter_partition = partition as u64;
    let arrays: [&[u8]; ARRAYS] = [
        bytes_of(&tasks),
        bytes_of(&nodes),
        bytes_of(bases),
        bytes_of(states),
        bytes_of(&index.minz_positions.values),
        bytes_of(blocks),
        bytes_of(&more_blocks),
        bytes_of(overflow),
        bytes_of(&lists),
        bytes_of(&strands.blocks),
        bytes_of(&strands.codes),
        bytes_of(&rooms.blocks),
        bytes_of(&rooms.values),
    ];
    let target = index_tables_path(path);
    let partial = target.with_extension("tables.partial");
    let mark = match index.mphf.key_width() {
        RecordWidth::Eight => MAGIC,
        RecordWidth::Sixteen => MAGIC_WIDE,
    };
    let size = write_arrays(&partial, mark, sizes, &arrays)
        .and_then(|size| std::fs::rename(&partial, &target).map(|()| size));
    if size.is_err() {
        // For example without space for all of it.
        let _ = std::fs::remove_file(&partial);
    }
    Ok(size?)
}

/// Write the header and the arrays; returns the size of the file.
fn write_arrays(
    path: &Path,
    mark: u64,
    sizes: Sizes,
    arrays: &[&[u8]; ARRAYS],
) -> std::io::Result<u64> {
    let mut out = std::io::BufWriter::with_capacity(1 << 20, File::create(path)?);
    out.write_all(&mark.to_le_bytes())?;
    out.write_all(bytes_of(&[sizes]))?;
    for array in arrays {
        out.write_all(&(array.len() as u64).to_le_bytes())?;
    }
    let mut at = HEADER as u64 * 8;
    for array in arrays {
        let start = at.next_multiple_of(ALIGN);
        out.write_all(&[0; ALIGN as usize][..(start - at) as usize])?;
        out.write_all(array)?;
        at = start + array.len() as u64;
    }
    out.into_inner().map_err(|error| error.into_error())?;
    Ok(at)
}

/// An array's place in the file and the memory it goes to, in pieces.
type Pieces<'a> = Vec<(u64, &'a mut [u8])>;

struct Places(std::vec::IntoIter<(u64, u64)>);
impl Places {
    /// Memory for the next array, empty unless `wanted`.
    fn take<T: Plain>(&mut self, wanted: bool) -> Result<(u64, Vec<T>)> {
        let (start, len) = self.0.next().ok_or_else(|| invalid("missing array"))?;
        let len = usize::try_from(len).map_err(|_| invalid("array size"))?;
        if !len.is_multiple_of(std::mem::size_of::<T>()) {
            return Err(invalid("array size"));
        }
        let len = if wanted {
            len / std::mem::size_of::<T>()
        } else {
            0
        };
        Ok((start, zeroed(len)))
    }
}

fn split<'a, T: Plain>(pieces: &mut Pieces<'a>, (start, values): &'a mut (u64, Vec<T>)) {
    let len = std::mem::size_of_val(values.as_slice());
    // SAFETY: any bytes are valid for a `Plain` type.
    let bytes = unsafe { std::slice::from_raw_parts_mut(values.as_mut_ptr().cast::<u8>(), len) };
    let places = (*start..).step_by(PIECE);
    pieces.extend(places.zip(bytes.chunks_mut(PIECE)));
}

/// Decode one task's nodes with their positions.
fn decode_task(
    file: &mut File,
    range: [u64; 2],
    k: usize,
    raw: &mut Vec<u8>,
) -> Result<OwnedEcBlocks> {
    let len = range[1]
        .checked_sub(range[0])
        .ok_or_else(|| invalid("node offsets"))?;
    file.seek(SeekFrom::Start(range[0]))?;
    raw.clear();
    file.take(len).read_to_end(raw)?;
    let mut builder = EcBlocksBuilder::new(TASK);
    let mut rest = raw.as_slice();
    while !rest.is_empty() {
        let (size, body) = rest
            .get(k..)
            .and_then(|rest| rest.split_first_chunk())
            .ok_or_else(|| invalid("node record"))?;
        let (node, next) = body
            .split_at_checked(u32::from_le_bytes(*size) as usize)
            .ok_or_else(|| invalid("node record"))?;
        builder.append_payload(node, true)?;
        rest = next;
    }
    Ok(builder.finish_for_transfer())
}

/// The rooms of all blocks. `None` if the format cannot hold one.
fn read_rooms(
    path: &Path,
    index: &BifrostIndex,
    tasks: &[u64],
    end: u64,
    threads: usize,
) -> Result<Option<BlockRooms>> {
    // The last task ends where the nodes of abundant k-mers start.
    let mut bounds = tasks.to_vec();
    bounds.push(end);
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<(usize, Option<BlockRooms>)>> = Mutex::new(Vec::new());
    let ordinary = tasks.len() - 1;
    let work = || -> Result<()> {
        let mut file = File::open(path)?;
        let mut raw = Vec::new();
        loop {
            let task = next.fetch_add(1, Ordering::Relaxed);
            let Some(&range) = bounds.array_windows::<2>().nth(task) else {
                return Ok(());
            };
            let nodes = decode_task(&mut file, range, index.k, &mut raw)?;
            let first = if task == ordinary {
                index.unitig_count() + index.km_unitig_count()
            } else {
                task * TASK
            };
            let mut rooms = BlockRooms::default();
            let fits = (0..nodes.len()).all(|node| {
                let bases = &index.encoded_unitigs.unitig_bases;
                let len = bases.len(first + node).unwrap_or(index.k);
                let blocks = &nodes[node];
                (0..blocks.len()).all(|at| {
                    let start = rooms.values.len();
                    let all = block_rooms(blocks, at, len, index.k, &index.transcript_lengths);
                    for room in all {
                        let [Some(along), Some(against)] = room.map(room_code) else {
                            return false;
                        };
                        rooms.values.push([along, against]);
                    }
                    let least = |side: usize| {
                        let values = rooms.values[start..].iter();
                        values.map(|room| room[side]).min().unwrap_or(0)
                    };
                    let least = [least(0), least(1)];
                    rooms.blocks.push(BlockRoom {
                        start: start as u32,
                        least,
                    });
                    true
                })
            });
            done.lock()
                .map_err(|_| invalid("node reader panicked"))?
                .push((task, fits.then_some(rooms)));
        }
    };
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads.max(1)).map(|_| scope.spawn(work)).collect();
        workers.into_iter().try_for_each(|worker| {
            worker
                .join()
                .unwrap_or_else(|_| Err(invalid("node reader panicked")))
        })
    })?;
    let mut done = done
        .into_inner()
        .map_err(|_| invalid("node reader panicked"))?;
    done.sort_unstable_by_key(|(task, _)| *task);
    let mut all = BlockRooms::default();
    for (_, rooms) in done {
        let Some(rooms) = rooms else {
            return Ok(None);
        };
        let Ok(before) = u32::try_from(all.values.len()) else {
            return Ok(None);
        };
        let blocks = rooms.blocks.into_iter().map(|block| BlockRoom {
            start: before.saturating_add(block.start),
            ..block
        });
        all.blocks.extend(blocks);
        all.values.extend(rooms.values);
    }
    let count = index.flat_ec.blocks.len();
    Ok((all.blocks.len() == count && u32::try_from(all.values.len()).is_ok()).then_some(all))
}

/// Load an index for read mapping with its tables. `None` when there are none
/// for this version of the index. `fragment_length` is that of a filter for
/// single reads. Unless other `options` need more, the index only serves the
/// batched counting functions with these options and others panic.
pub fn load_with_tables(
    path: &Path,
    fragment_length: Option<u32>,
    options: PseudoalignOptions,
    threads: usize,
) -> Result<Option<BifrostIndex>> {
    let tables_path = index_tables_path(path);
    let Ok(mut tables) = File::open(&tables_path) else {
        return Ok(None);
    };
    if cfg!(target_endian = "big") || usize::BITS < 64 {
        return Ok(None);
    }
    let _timing = timing::scoped(Stage::GraphDecode);
    let mut header = [0u8; HEADER * 8];
    tables.read_exact(&mut header)?;
    let words = header.as_chunks::<8>().0;
    let word = |i: usize| u64::from_le_bytes(words[i]);
    let sizes = Sizes {
        index_size: word(1),
        index_hash: word(2),
        km_unitigs: word(3),
        unitigs: word(4),
        nodes: word(5),
        abundant: word(6),
        onlist: word(7),
        filter_partition: word(8),
        lists: word(9),
    };
    let mut file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
    let wide = word(0) == MAGIC_WIDE;
    if !(wide || word(0) == MAGIC)
        || fingerprint(&mut file)? != (sizes.index_size, sizes.index_hash)
    {
        eprintln!(
            "[index] {} was made for another index or version and is not used",
            tables_path.display()
        );
        return Ok(None);
    }
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let header = layout::read_header(&mut reader)?;
    reader.seek(SeekFrom::Start(sizes.km_unitigs))?;
    let shown = layout::graph_width(&mut reader, header.graph_end, sizes.unitigs)?;
    let record = if wide {
        RecordWidth::Sixteen
    } else {
        RecordWidth::Eight
    };
    let mut width = Some(record);
    if shown.is_some_and(|shown| shown != record) {
        return Err(invalid("k-mer records"));
    }

    let mut at = HEADER as u64 * 8;
    let places: Vec<_> = (0..ARRAYS)
        .map(|i| {
            let start = at.next_multiple_of(ALIGN);
            at = start.saturating_add(word(1 + LAYOUT_WORDS + i));
            (start, word(1 + LAYOUT_WORDS + i))
        })
        .collect();
    if tables.metadata()?.len() != at {
        return Err(invalid("incomplete file"));
    }
    let mut task_bytes = vec![0u8; places[0].1 as usize];
    tables.seek(SeekFrom::Start(places[0].0))?;
    tables.read_exact(&mut task_bytes)?;
    let tasks: Vec<u64> = task_bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|&bytes| u64::from_le_bytes(bytes))
        .collect();

    let mut places = Places(places.into_iter().skip(1).collect::<Vec<_>>().into_iter());
    let rooms = match fragment_length {
        Some(length) => sizes.lists == 2 && i64::from(length) <= MOST_ROOM,
        None => false,
    };
    let flat = packed_lists_allowed(options)
        && match fragment_length {
            Some(_) => rooms,
            None => sizes.lists != 0,
        };
    let stranded = options.strand_specific.is_some();
    let mut nodes = places.take::<Node>(true)?;
    let mut bases = places.take::<u64>(true)?;
    let mut states = places.take::<u64>(true)?;
    let mut positions = places.take::<u64>(true)?;
    let mut filter = places.take::<FilterBlock>(true)?;
    let mut values = places.take::<u64>(flat)?;
    let mut overflow = places.take::<CompactEcBlock>(flat)?;
    let mut ec_values = places.take::<u32>(flat)?;
    let mut block_strands = places.take::<u32>(flat && stranded)?;
    let mut strand_codes = places.take::<u16>(flat && stranded)?;
    let mut block_rooms = places.take::<BlockRoom>(flat && rooms)?;
    let mut room_values = places.take::<[u16; 2]>(flat && rooms)?;
    let mut pieces = Pieces::new();
    split(&mut pieces, &mut nodes);
    split(&mut pieces, &mut bases);
    split(&mut pieces, &mut states);
    split(&mut pieces, &mut positions);
    split(&mut pieces, &mut filter);
    split(&mut pieces, &mut values);
    split(&mut pieces, &mut overflow);
    split(&mut pieces, &mut ec_values);
    split(&mut pieces, &mut block_strands);
    split(&mut pieces, &mut strand_codes);
    split(&mut pieces, &mut block_rooms);
    split(&mut pieces, &mut room_values);
    let pieces = Mutex::new(pieces);

    let (index_version, k, g) = (header.version, header.k, header.g);
    if k > 32 || g > 32 {
        return Err(Error::InvalidFormat("invalid k/g".into()));
    }

    let next_task = AtomicUsize::new(0);
    let decoded: Mutex<Vec<(usize, OwnedEcBlocks)>> = Mutex::new(Vec::new());
    let work = || -> Result<()> {
        let mut tables = File::open(&tables_path)?;
        loop {
            let piece = pieces.lock().map_err(|_| invalid("reader panicked"))?.pop();
            let Some((start, target)) = piece else {
                break;
            };
            tables.seek(SeekFrom::Start(start))?;
            tables.read_exact(target)?;
        }
        if flat {
            return Ok(());
        }
        let mut index = File::open(path)?;
        let mut raw = Vec::new();
        loop {
            let task = next_task.fetch_add(1, Ordering::Relaxed);
            let Some(&range) = tasks.array_windows::<2>().nth(task) else {
                return Ok(());
            };
            let blocks = decode_task(&mut index, range, k, &mut raw)?;
            decoded
                .lock()
                .map_err(|_| invalid("node reader panicked"))?
                .push((task, blocks));
        }
    };
    type Rest = (
        Vec<u64>,
        Vec<u64>,
        BooPhf,
        u64,
        Option<HashSet<u64, KmerHash>>,
    );
    let mut rest = || -> Result<Rest> {
        reader.seek(SeekFrom::Start(sizes.km_unitigs))?;
        let km_unitigs = read_u64_le(&mut reader)?;
        let km_words = (0..km_unitigs)
            .map(|_| record.read(&mut reader))
            .collect::<Result<_>>()?;
        let abundant = read_u64_le(&mut reader)?;
        let h_words = (0..abundant)
            .map(|_| record.read(&mut reader))
            .collect::<Result<_>>()?;
        if sizes.nodes != sizes.unitigs + km_unitigs + abundant {
            return Err(invalid("node count"));
        }
        reader.seek(SeekFrom::Start(header.graph_end))?;
        let mphf_size = read_u64_le(&mut reader)?;
        let mphf_end = reader.stream_position()? + mphf_size;
        let mut mphf = BooPhf::load_section(&mut reader, mphf_size, &mut width)?;
        mphf.release_redundant_rank_storage();
        reader.seek(SeekFrom::Start(mphf_end))?;
        let dlist_size = read_u64_le(&mut reader)?;
        let _overhang = read_u64_le(&mut reader)?;
        layout::dlist_width(
            &mut reader,
            header.file_end,
            dlist_size,
            sizes.nodes,
            &mut width,
        )?;
        let mut dlist = HashSet::with_capacity_and_hasher(dlist_size as usize, KmerHash::default());
        for _ in 0..dlist_size {
            let bytes = record.read(&mut reader)?.to_le_bytes();
            if let Some((forward, reverse)) = encode_kmer_pair(&decode_kmer(&bytes, k)) {
                dlist.insert(forward.min(reverse));
            }
        }
        Ok((
            km_words,
            h_words,
            mphf,
            dlist_size,
            (!dlist.is_empty()).then_some(dlist),
        ))
    };
    let (read, rest) = std::thread::scope(|scope| {
        let workers: Vec<_> = (1..threads.max(1)).map(|_| scope.spawn(work)).collect();
        let rest = rest();
        let mut read = work();
        for worker in workers {
            read = read.and(
                worker
                    .join()
                    .unwrap_or_else(|_| Err(invalid("reader panicked"))),
            );
        }
        (read, rest)
    });
    read?;
    let (km_words, mut h_words, mut mphf, dlist_size, dlist) = rest?;
    // Without k-mers to show their width, earlier versions took 16 bytes for 8
    // and lost some minimizers.
    if !wide && shown.is_none() {
        if crate::index::unshown_width(path, &mut mphf)? != record {
            eprintln!(
                "[index] {} was made by a version that misread this index and is not used",
                tables_path.display()
            );
            return Ok(None);
        }
        mphf.set_key_width(record);
    }
    let abundant_base = sizes.nodes as usize - h_words.len();
    let mut h_kmer_map = (!h_words.is_empty())
        .then(|| HashMap::with_capacity_and_hasher(h_words.len(), KmerHash::default()));
    if let Some(map) = &mut h_kmer_map {
        for (id, &word) in h_words.iter().enumerate() {
            let forward = word.checked_shr((64 - 2 * k) as u32).unwrap_or(0);
            let reverse = crate::dna::reverse_complement_word(forward, k);
            map.insert(forward.min(reverse), abundant_base + id);
        }
    }
    let mut decoded = decoded
        .into_inner()
        .map_err(|_| invalid("node reader panicked"))?;
    decoded.sort_unstable_by_key(|(task, _)| *task);
    let mut blocks = EcBlocksBuilder::new(if flat { 0 } else { sizes.nodes as usize });
    for (_, part) in decoded {
        blocks.append_finished(part)?;
    }
    if let Some(map) = &mut h_kmer_map {
        reader.seek(SeekFrom::Start(sizes.abundant))?;
        let (mut kmer, mut scratch) = (vec![0; k], Vec::new());
        for node in abundant_base..sizes.nodes as usize {
            reader.read_exact(&mut kmer)?;
            associate_abundant_word(&mut h_words, map, abundant_base, node, &kmer)?;
            let size = read_u32_le(&mut reader)? as usize;
            if flat {
                reader.seek_relative(size as i64)?;
                continue;
            }
            loader::with_buffered_node(&mut reader, size, &mut scratch, |bytes| {
                blocks.append_payload(bytes, true)
            })?;
        }
    }
    let nodes = Arc::new(nodes.1);
    let mut flat_ec = FlatEcIndex::new(0);
    if flat {
        flat_ec.nodes = Some(Arc::clone(&nodes));
        flat_ec.blocks = FlatEcBlocks::Compact {
            values: values.1,
            overflow: overflow.1,
        };
        flat_ec.ec_values = ec_values.1;
        flat_ec.strands = stranded.then_some(BlockStrands {
            blocks: block_strands.1,
            codes: strand_codes.1,
        });
        flat_ec.rooms = rooms.then_some(BlockRooms {
            blocks: block_rooms.1,
            values: room_values.1,
        });
    } else {
        flat_ec.owned_ec_blocks = blocks.finish();
    }
    let encoded_unitigs = EncodedUnitigs {
        unitig_bases: EncodedBaseStore {
            metadata: SequenceMetadata::Nodes(nodes, sizes.unitigs as usize),
            values: bases.1,
        },
        km_bases: EncodedBaseStore::from_fixed_words(km_words, k),
        g,
    };
    let selective_fallback_kmers = SelectiveFallbackKmerIndex::build_packed(
        sizes.unitigs as usize,
        &encoded_unitigs.km_bases,
        &h_words,
        k,
    );
    reader.seek(SeekFrom::Start(sizes.onlist))?;
    let (onlist, deferred_names) = loader::read_deferred_onlist(&mut reader, dlist_size)?;
    Ok(Some(BifrostIndex {
        cache_id: loader::next_cache_id(),
        index_version,
        k,
        g,
        unitigs: Vec::new(),
        km_unitigs: Vec::new(),
        h_kmers: Vec::new(),
        h_kmer_map,
        kmer_filter: Some(Arc::new(
            KmerFilter::from_parts(filter.1, sizes.filter_partition as usize, k)
                .ok_or_else(|| invalid("filter size"))?,
        )),
        dlist,
        encoded_unitigs,
        kmer_pos_index: None,
        kmer_index: None,
        flat_ec,
        minz_positions: MinzPositionIndex {
            offsets: MinzOffsets::Compact(Vec::new()),
            values: positions.1,
            inline: Some(states.1),
            inline_building: false,
        },
        large_candidate_cache: Vec::new(),
        candidate_cache_slots: Vec::new(),
        // The k-mer filter rejects what these would.
        minz_fingerprints: Vec::new(),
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
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pseudoalign::core::filter_ec_by_fragment_cow;
    use crate::pseudoalign::{MatchInfo, packed::transcripts};
    use std::borrow::Cow;

    /// Transcripts that share exons in both directions, some of them twice.
    fn reference() -> String {
        let mut state = 23u64;
        let mut next = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 33) % n) as usize
        };
        let exons: Vec<Vec<u8>> = (0..12)
            .map(|_| (0..40 + next(150)).map(|_| b"ACGT"[next(4)]).collect())
            .collect();
        let mut fasta = String::new();
        for t in 0..60 {
            let mut sequence = Vec::new();
            for _ in 0..1 + next(6) {
                let mut exon = exons[next(12)].clone();
                if next(3) == 0 {
                    exon.reverse();
                    for base in &mut exon {
                        *base = b"TGCA"[b"ACGT".iter().position(|b| b == base).unwrap()];
                    }
                }
                let (start, cut) = (next(8), next(8));
                sequence.extend_from_slice(&exon[start..exon.len() - cut]);
            }
            let sequence = String::from_utf8(sequence).unwrap();
            fasta.push_str(&format!(">t{t}\n{sequence}\n"));
        }
        fasta
    }

    #[test]
    fn rooms_filter_fragments_as_positions_do() {
        let dir = tempfile::tempdir().unwrap();
        let (fasta, path) = (dir.path().join("t.fa"), dir.path().join("t.idx"));
        std::fs::write(&fasta, reference()).unwrap();
        crate::index::build_index(&path, &[fasta], Default::default()).unwrap();
        write_index_tables(&path, 2).unwrap();
        let load = |length: i64| {
            load_with_tables(&path, Some(length as u32), Default::default(), 2)
                .unwrap()
                .unwrap()
        };
        let (rooms, positions) = (load(100), load(MOST_ROOM + 1));
        assert!(rooms.flat_ec.has_rooms() && !positions.flat_ec.has_rooms());
        let (mut kept, mut removed) = (0, 0);
        for unitig_id in 0..rooms.unitig_count() + rooms.km_unitig_count() {
            let bases = &rooms.encoded_unitigs.unitig_bases;
            let len = if unitig_id < rooms.unitig_count() {
                bases.len(unitig_id).unwrap()
            } else {
                rooms.k
            };
            for unitig_pos in 0..=len - rooms.k {
                let found = [&rooms, &positions].map(|index| {
                    let block = index
                        .flat_ec
                        .block_index_for_position(unitig_id, unitig_pos)
                        .unwrap();
                    index.flat_ec.ec(unitig_id, block)
                });
                assert_eq!(transcripts(found[0]), found[1]);
                for (used_revcomp, read_pos) in [(false, 0), (true, 0), (false, 9), (true, 44)] {
                    let best = MatchInfo {
                        unitig_id,
                        unitig_pos,
                        read_pos,
                        used_revcomp,
                    };
                    for length in [1, 30, 45, 80, 120, 200, 350, 600, 5000] {
                        let filter = |index, ec| filter_ec_by_fragment_cow(index, ec, best, length);
                        let expected = filter(&positions, Cow::Borrowed(found[1]));
                        kept += expected.len();
                        removed += found[1].len() - expected.len();
                        let whole = filter(&rooms, Cow::Borrowed(found[0]));
                        assert_eq!(transcripts(&whole), expected.as_ref());
                        let part = Cow::Owned(found[0][..1].to_vec());
                        let part = transcripts(&filter(&rooms, part));
                        assert_eq!(part, expected[..part.len()]);
                    }
                }
            }
        }
        assert!(kept > 10_000 && removed > 10_000, "{kept} {removed}");
    }
}
