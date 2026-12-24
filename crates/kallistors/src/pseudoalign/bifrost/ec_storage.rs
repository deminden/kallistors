//! Compact EC blocks, fallback k-mers and minimizer offsets.

use super::*;

#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct CompactEcBlock {
    pub(super) lb: u32,
    pub(super) ub: u32,
    pub(super) ec_start: u32,
    pub(super) ec_end: u32,
}

#[derive(Clone, Copy)]
pub(super) struct WideEcBlock {
    pub(super) lb: u32,
    pub(super) ub: u32,
    pub(super) ec_start: usize,
    pub(super) ec_end: usize,
}

/// What mapping reads about a graph node: where its bases are and its EC
/// blocks. One cache line holds two nodes.
#[derive(Clone, Copy, Default)]
#[repr(C, align(32))]
pub(crate) struct Node {
    /// As in `SequenceMetadata::InlineShort`; zero for nodes of one k-mer.
    pub(super) bases: u64,
    /// The first block's number among all blocks.
    first: u32,
    /// The number of blocks if there are at most two, otherwise two more than
    /// the place in `FlatEcBlocks` that has their number and all but two.
    rest: u32,
    /// The first two blocks, packed as in `FlatEcBlocks`.
    blocks: [u64; 2],
}

impl Node {
    /// `values` collects blocks beyond the second.
    pub(super) fn new(bases: u64, first: usize, blocks: &[u64], values: &mut Vec<u64>) -> Self {
        let mut inline = [0; 2];
        for (inline, &block) in inline.iter_mut().zip(blocks) {
            *inline = block;
        }
        let rest = if blocks.len() <= 2 {
            blocks.len()
        } else {
            let start = values.len();
            values.push(blocks.len() as u64);
            values.extend_from_slice(&blocks[2..]);
            start + 3
        };
        let narrow = |value| u32::try_from(value).expect("block number");
        Self {
            bases,
            first: narrow(first),
            rest: narrow(rest),
            blocks: inline,
        }
    }

    #[inline]
    fn count(&self, values: &FlatEcBlocks) -> usize {
        match (self.rest, values) {
            (0..=2, _) => self.rest as usize,
            (rest, FlatEcBlocks::Compact { values, .. }) => values[rest as usize - 3] as usize,
            _ => 0,
        }
    }

    #[inline]
    fn block(&self, at: usize, all: &FlatEcBlocks) -> Option<WideEcBlock> {
        let FlatEcBlocks::Compact { values, overflow } = all else {
            return None;
        };
        let packed = match self.blocks.get(at) {
            Some(&packed) => (at < self.rest as usize).then_some(packed)?,
            None if at < self.count(all) => values[self.rest as usize - 4 + at],
            None => return None,
        };
        unpack_block(packed, overflow)
    }
}

#[inline]
fn unpack_block(packed: u64, overflow: &[CompactEcBlock]) -> Option<WideEcBlock> {
    if packed >> 63 != 0 {
        let b = overflow.get((packed & !(1u64 << 63)) as usize)?;
        return Some(WideEcBlock {
            lb: b.lb,
            ub: b.ub,
            ec_start: b.ec_start as usize,
            ec_end: b.ec_end as usize,
        });
    }
    let start = ((packed >> 24) & ((1 << 26) - 1)) as usize;
    Some(WideEcBlock {
        lb: (packed & 4095) as u32,
        ub: ((packed >> 12) & 4095) as u32,
        ec_start: start,
        ec_end: start + ((packed >> 50) & 8191) as usize,
    })
}

pub(super) enum FlatEcBlocks {
    Compact {
        values: Vec<u64>,
        overflow: Vec<CompactEcBlock>,
    },
    Wide(Vec<WideEcBlock>),
}

impl FlatEcBlocks {
    pub(super) fn retire(self) {
        match self {
            Self::Compact { values, overflow } => {
                crate::index::scratch_pages::retire(values);
                crate::index::scratch_pages::retire(overflow);
            }
            Self::Wide(v) => crate::index::scratch_pages::retire(v),
        }
    }

    pub(super) fn new() -> Self {
        Self::Compact {
            values: Vec::new(),
            overflow: Vec::new(),
        }
    }
    pub(super) fn len(&self) -> usize {
        match self {
            Self::Compact { values, .. } => values.len(),
            Self::Wide(v) => v.len(),
        }
    }
    pub(super) fn push(&mut self, lb: u32, ub: u32, ec_start: usize, ec_end: usize) {
        // A block that exceeds the bit fields spills to an exact overflow row;
        // exceeding the arena's u32 offsets promotes the whole table to Wide.
        if ec_end > u32::MAX as usize && matches!(self, Self::Compact { .. }) {
            let wide = (0..self.len())
                .map(|i| self.get(i).expect("valid EC block"))
                .collect();
            *self = Self::Wide(wide);
        }
        match self {
            Self::Compact { values, overflow } => {
                let len = ec_end - ec_start;
                let packed = if lb < 1 << 12 && ub < 1 << 12 && ec_start < 1 << 26 && len < 1 << 13
                {
                    u64::from(lb)
                        | (u64::from(ub) << 12)
                        | ((ec_start as u64) << 24)
                        | ((len as u64) << 50)
                } else {
                    let id = overflow.len() as u64;
                    overflow.push(CompactEcBlock {
                        lb,
                        ub,
                        ec_start: ec_start as u32,
                        ec_end: ec_end as u32,
                    });
                    (1u64 << 63) | id
                };
                values.push(packed);
            }
            Self::Wide(values) => values.push(WideEcBlock {
                lb,
                ub,
                ec_start,
                ec_end,
            }),
        }
    }
    #[inline]
    pub(super) fn get(&self, index: usize) -> Option<WideEcBlock> {
        match self {
            Self::Compact { values, overflow } => unpack_block(*values.get(index)?, overflow),
            Self::Wide(values) => values.get(index).copied(),
        }
    }
}

/// The strand of each transcript on the unitig, for the blocks of a flat index.
/// Strand filters need no more of the positions. The lists are packed.
#[derive(Default)]
pub(super) struct BlockStrands {
    /// Per block: one strand for all, or `MIXED` plus a start in `codes`.
    pub(super) blocks: Vec<u32>,
    /// For each group of a packed list, the transcripts that a filter for the
    /// forward strand keeps and, above them, those for the reverse strand.
    /// Transcripts without a strand pass both.
    pub(super) codes: Vec<u16>,
}
/// Of a transcript without a strand; reverse is 0 and forward 1.
const NO_STRAND: u32 = 2;
const MIXED: u32 = 2;

impl BlockStrands {
    fn push(&mut self, positions: Option<&crate::index::PositionSets>, list: &[u32]) {
        let transcripts = list.len();
        let summary = |i| {
            positions
                .and_then(|positions| positions.strand_summary_at(i))
                .map_or(NO_STRAND, u32::from)
        };
        let first = (transcripts != 0).then(|| summary(0));
        if let Some(first @ 0..=1) = first
            && (1..transcripts).all(|i| summary(i) == first)
        {
            self.blocks.push(first);
            return;
        }
        let start = u32::try_from(self.codes.len()).expect("strand code offset");
        self.blocks
            .push(start.checked_add(MIXED).expect("strand code offset"));
        let mut group = None;
        for (i, transcript) in list.iter().enumerate() {
            if group != Some(transcript / 8) {
                group = Some(transcript / 8);
                self.codes.push(0);
            }
            let lane = 1 << (transcript % 8);
            let (forward, reverse) = (summary(i) != 0, summary(i) != 1);
            *self.codes.last_mut().expect("a group") |=
                (u16::from(forward) * lane) | ((u16::from(reverse) * lane) << 8);
        }
    }
}

/// For fragment filters, how far each transcript of a block goes on behind it.
///
/// A single read is kept for a transcript if a fragment that starts with the
/// read ends inside the transcript. The end lies in the direction of the read,
/// so a block has two rooms per transcript: one for reads along the unitig,
/// from the last k-mer of the block on, and one for the others, from its first
/// k-mer on. Any other place in the block only adds the distance.
#[derive(Default)]
pub(super) struct BlockRooms {
    pub(super) blocks: Vec<BlockRoom>,
    /// `[along, against]` for each transcript, by `room_code`.
    pub(super) values: Vec<[u16; 2]>,
}

#[derive(Clone, Copy, Default)]
#[repr(C)]
pub(super) struct BlockRoom {
    /// First of `values`.
    pub(super) start: u32,
    /// The smallest of the block.
    pub(super) least: [u16; 2],
}

/// Rooms from here on are not told apart.
pub(crate) const MOST_ROOM: i64 = u16::MAX as i64 - 1;

/// Zero for a transcript without a position, else one more than the room.
pub(super) fn room_code(room: Option<i64>) -> Option<u16> {
    match room {
        None => Some(0),
        Some(..0) => None,
        Some(room) => Some(room.min(MOST_ROOM) as u16 + 1),
    }
}

/// The rooms of a block's transcripts for one direction.
#[derive(Clone, Copy)]
pub(crate) struct Rooms<'a> {
    values: &'a [[u16; 2]],
    least: u16,
    side: usize,
}

impl Rooms<'_> {
    /// Whether all transcripts have at least this room.
    #[inline]
    pub(crate) fn all(self, room: i64) -> bool {
        self.least != 0 && i64::from(self.least) > room
    }
    /// Whether transcript `i` of the block has at least this room.
    #[inline]
    pub(crate) fn enough(self, i: usize, room: i64) -> bool {
        let code = self.values[i][self.side];
        code != 0 && i64::from(code) > room
    }
}

/// The strands of one block.
#[derive(Clone, Copy)]
pub(crate) enum Strands<'a> {
    Positions(&'a crate::index::PositionSets),
    Uniform(u8),
    Packed(&'a [u16]),
}

impl Strands<'_> {
    /// The strand of all `transcripts` of the block, if it is one.
    #[inline]
    pub(crate) fn uniform(self, transcripts: usize) -> Option<u8> {
        match self {
            Self::Positions(positions) if positions.len() == transcripts => {
                positions.uniform_strand()
            }
            Self::Uniform(strand) => Some(strand),
            _ => None,
        }
    }
    /// The strand of transcript `i` of the block.
    #[inline]
    pub(crate) fn at(self, i: usize) -> Option<u8> {
        match self {
            Self::Positions(positions) => positions.strand_summary_at(i),
            Self::Uniform(strand) => Some(strand),
            Self::Packed(_) => None,
        }
    }
    /// The transcripts of group `at` of a packed list that a filter for the
    /// forward or the reverse strand keeps.
    #[inline]
    pub(crate) fn lanes(self, at: usize, forward: bool) -> u32 {
        match self {
            Self::Packed(codes) => {
                let code = codes.get(at).copied().unwrap_or(0);
                u32::from(if forward { code & 255 } else { code >> 8 })
            }
            // The other strand was dealt with before.
            _ => 255,
        }
    }
}

pub(crate) struct FlatEcIndex {
    pub(crate) owned_ec_blocks: OwnedEcBlocks,
    pub(super) unitig_block_offsets: MinzOffsets,
    pub(super) blocks: FlatEcBlocks,
    pub(super) ec_values: Vec<u32>,
    pub(super) last_ec: std::ops::Range<usize>,
    pub(super) ec_intern_cache: Vec<std::ops::Range<usize>>,
    pub(super) strands: Option<BlockStrands>,
    pub(super) rooms: Option<BlockRooms>,
    /// Replaces `unitig_block_offsets`; `blocks` then only has the blocks
    /// that do not fit.
    pub(super) nodes: Option<std::sync::Arc<Vec<Node>>>,
}

impl FlatEcIndex {
    pub(super) fn new(unitig_capacity: usize) -> Self {
        let mut offsets = Vec::with_capacity(unitig_capacity + 1);
        offsets.push(0);
        Self {
            unitig_block_offsets: MinzOffsets::Compact(offsets),
            owned_ec_blocks: OwnedEcBlocks::empty(),
            blocks: FlatEcBlocks::new(),
            ec_values: Vec::new(),
            last_ec: 0..0,
            ec_intern_cache: Vec::new(),
            strands: None,
            rooms: None,
            nodes: None,
        }
    }

    /// A block's transcripts and their strands, if the index has them.
    #[inline]
    pub(crate) fn strand_block(
        &self,
        unitig: usize,
        block: usize,
    ) -> Option<(&[u32], Strands<'_>)> {
        if !self.owned_ec_blocks.is_empty() {
            let block = self.owned_ec_blocks.get(unitig)?.get(block)?;
            return Some((&block.ec, Strands::Positions(block.positions.as_ref()?)));
        }
        let strands = self.strands.as_ref()?;
        let first = match &self.nodes {
            Some(nodes) => nodes.get(unitig)?.first as usize,
            None => self.unitig_block_offsets.value_at(unitig)?,
        };
        let at = first + block;
        let strand = match *strands.blocks.get(at)? {
            strand @ 0..MIXED => Strands::Uniform(strand as u8),
            start => Strands::Packed(strands.codes.get((start - MIXED) as usize..)?),
        };
        Some((self.ec(unitig, block), strand))
    }

    /// A block's transcripts and their rooms for reads along the unitig or
    /// against it, if the index has them.
    #[inline]
    pub(crate) fn room_block(
        &self,
        unitig: usize,
        block: usize,
        along: bool,
    ) -> Option<(&[u32], Rooms<'_>)> {
        let rooms = self.rooms.as_ref()?;
        let first = self.nodes.as_ref()?.get(unitig)?.first as usize;
        let room = rooms.blocks.get(first + block)?;
        let side = usize::from(!along);
        let found = Rooms {
            values: rooms.values.get(room.start as usize..)?,
            least: room.least[side],
            side,
        };
        Some((self.ec(unitig, block), found))
    }

    /// Whether fragments can be filtered without the positions.
    #[inline]
    pub(crate) fn has_rooms(&self) -> bool {
        self.rooms.is_some()
    }

    pub(super) fn finish_ec_block(&mut self, lb: u32, ub: u32, start: usize) {
        let end = self.ec_values.len();
        let previous = self.last_ec.clone();
        let mut same = (end - start == previous.len()
            && self.ec_values[previous.clone()] == self.ec_values[start..end])
            .then_some(previous);
        if same.is_none() && end - start >= 16 && !self.ec_intern_cache.is_empty() {
            let values = &self.ec_values[start..end];
            // A bounded hint selects one candidate range. Full value equality,
            // including duplicate multiplicity, is mandatory before sharing.
            let signature = (values.len() as u64).wrapping_mul(0x9e3779b97f4a7c15)
                ^ u64::from(values[0]).wrapping_mul(0xbf58476d1ce4e5b9)
                ^ u64::from(values[values.len() / 2]).rotate_left(21)
                ^ u64::from(values[values.len() - 1]).wrapping_mul(0x94d049bb133111eb);
            let slot =
                ((signature ^ (signature >> 32)) as usize) & (self.ec_intern_cache.len() - 1);
            let candidate = self.ec_intern_cache[slot].clone();
            if candidate.len() == values.len() && self.ec_values[candidate.clone()] == *values {
                same = Some(candidate);
            } else {
                self.ec_intern_cache[slot] = start..end;
            }
        }
        let range = if let Some(range) = same {
            // Only the newly appended tail is removed. Every retained directory
            // range precedes it; Vec reallocations cannot invalidate offsets.
            self.ec_values.truncate(start);
            range
        } else {
            start..end
        };
        self.blocks.push(lb, ub, range.start, range.end);
        self.last_ec = range;
    }

    pub(super) fn push_buffered_node<R: BufRead>(
        &mut self,
        reader: &mut R,
        size: usize,
        scratch: &mut Vec<u8>,
    ) -> Result<()> {
        let available = reader.fill_buf()?;
        if available.len() >= size {
            self.push_serialized_node(&available[..size])?;
            reader.consume(size);
        } else {
            scratch.resize(size, 0);
            reader.read_exact(scratch)?;
            self.push_serialized_node(scratch)?;
        }
        Ok(())
    }

    pub(super) fn push_serialized_node(&mut self, node: &[u8]) -> Result<()> {
        let blocks = node.get(4..).ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                "failed to fill whole buffer",
            )
        })?;
        crate::index::read_block_array_slice(blocks, |lb, ub, bitmap| {
            let start = self.ec_values.len();
            unsafe { crate::index::append_roaring_to_vec(bitmap, &mut self.ec_values) }
                .ok_or_else(|| {
                    Error::InvalidFormat("failed to deserialize roaring bitmap".into())
                })?;
            self.finish_ec_block(lb, ub, start);
            Ok(())
        })?;
        self.unitig_block_offsets.push(self.blocks.len());
        Ok(())
    }

    pub(super) fn push_unitig_blocks(&mut self, blocks: &[crate::index::EcBlock]) {
        for block in blocks {
            let start = self.ec_values.len();
            self.ec_values.extend_from_slice(&block.ec);
            self.finish_ec_block(block.lb, block.ub, start);
            if let Some(strands) = &mut self.strands {
                strands.push(block.positions.as_ref(), &block.ec);
            }
        }
        self.unitig_block_offsets.push(self.blocks.len());
    }

    pub(crate) fn block_index_for_position(&self, unitig_id: usize, pos: usize) -> Option<usize> {
        if !self.owned_ec_blocks.is_empty() {
            let blocks = self.owned_ec_blocks.get(unitig_id)?;
            let mut lo = 0;
            let mut hi = blocks.len();
            let pos = pos as u32;
            while lo < hi {
                let mid = (lo + hi) / 2;
                if pos < blocks[mid].lb {
                    hi = mid;
                } else if pos >= blocks[mid].ub {
                    lo = mid + 1;
                } else {
                    return Some(mid);
                }
            }
            return None;
        }
        let node = match &self.nodes {
            Some(nodes) => Some(nodes.get(unitig_id)?),
            None => None,
        };
        let (start, end) = match node {
            Some(node) => (0, node.count(&self.blocks)),
            None => (
                self.unitig_block_offsets.value_at(unitig_id)?,
                self.unitig_block_offsets
                    .value_at(unitig_id.checked_add(1)?)?,
            ),
        };
        let pos = pos as u32;
        let mut lo = start;
        let mut hi = end;
        while lo < hi {
            let mid = (lo + hi) / 2;
            let block = match node {
                Some(node) => node.block(mid, &self.blocks)?,
                None => self.blocks.get(mid)?,
            };
            if pos < block.lb {
                hi = mid;
            } else if pos >= block.ub {
                lo = mid + 1;
            } else {
                return Some(mid - start);
            }
        }
        None
    }

    #[inline(always)]
    pub(crate) fn ec(&self, unitig_id: usize, block_idx: usize) -> &[u32] {
        if !self.owned_ec_blocks.is_empty() {
            return &self.owned_ec_blocks[unitig_id][block_idx].ec;
        }
        let block = if let Some(nodes) = &self.nodes {
            nodes[unitig_id].block(block_idx, &self.blocks)
        } else {
            let first = self.unitig_block_offsets.value_at(unitig_id);
            self.blocks.get(first.expect("valid unitig") + block_idx)
        };
        let block = block.expect("valid EC block");
        &self.ec_values[block.ec_start..block.ec_end]
    }

    /// Request a unitig's block range.
    #[inline]
    pub(super) fn prefetch_offsets(&self, unitig_id: usize) {
        if !self.owned_ec_blocks.is_empty() {
            return self.owned_ec_blocks.prefetch_row(unitig_id);
        }
        if let Some(nodes) = &self.nodes {
            if let Some(node) = nodes.get(unitig_id) {
                crate::util::prefetch(node);
            }
            return;
        }
        if let MinzOffsets::Compact(offsets) = &self.unitig_block_offsets
            && let Some(offset) = offsets.get(unitig_id)
        {
            crate::util::prefetch(offset);
        }
    }

    /// Request one block record.
    #[inline]
    pub(crate) fn prefetch_block(&self, unitig_id: usize, block_idx: usize) {
        if !self.owned_ec_blocks.is_empty() {
            let blocks = self.owned_ec_blocks.get(unitig_id);
            if let Some(block) = blocks.and_then(|blocks| blocks.get(block_idx)) {
                crate::util::prefetch(block);
            }
            return;
        }
        if let Some(start) = self.unitig_block_offsets.value_at(unitig_id)
            && let FlatEcBlocks::Compact { values, .. } = &self.blocks
            && let Some(block) = values.get(start + block_idx)
        {
            crate::util::prefetch(block);
        }
    }

    /// Whether `prefetch_offsets` already gets a node's first blocks.
    #[inline]
    pub(crate) fn blocks_in_nodes(&self) -> bool {
        self.nodes.is_some()
    }

    /// Request a block's transcripts; returns its bounds.
    #[inline]
    pub(crate) fn prefetch_ec(&self, unitig_id: usize, block_idx: usize) -> Option<(u32, u32)> {
        if !self.owned_ec_blocks.is_empty() {
            let block = self.owned_ec_blocks.get(unitig_id)?.get(block_idx)?;
            if let Some(first) = block.ec.first() {
                crate::util::prefetch(first);
            }
            if let Some(positions) = &block.positions {
                positions.prefetch();
            }
            return Some((block.lb, block.ub));
        }
        let block = match &self.nodes {
            Some(nodes) => nodes.get(unitig_id)?.block(block_idx, &self.blocks)?,
            None => {
                let start = self.unitig_block_offsets.value_at(unitig_id)?;
                self.blocks.get(start + block_idx)?
            }
        };
        if let Some(first) = self.ec_values.get(block.ec_start) {
            crate::util::prefetch(first);
        }
        Some((block.lb, block.ub))
    }

    pub(crate) fn block_bounds(&self, unitig_id: usize, block_idx: usize) -> Option<(u32, u32)> {
        if !self.owned_ec_blocks.is_empty() {
            let block = self.owned_ec_blocks.get(unitig_id)?.get(block_idx)?;
            return Some((block.lb, block.ub));
        }
        if let Some(nodes) = &self.nodes {
            let block = nodes.get(unitig_id)?.block(block_idx, &self.blocks)?;
            return Some((block.lb, block.ub));
        }
        let start = self.unitig_block_offsets.value_at(unitig_id)?;
        let end = self
            .unitig_block_offsets
            .value_at(unitig_id.checked_add(1)?)?;
        let global_idx = start.checked_add(block_idx)?;
        if global_idx >= end {
            return None;
        }
        let block = self.blocks.get(global_idx)?;
        Some((block.lb, block.ub))
    }
}

pub(crate) struct SelectiveFallbackKmerIndex {
    pub(super) entries: HashMap<u64, (usize, u64), KmerHash>,
    pub(super) duplicates: HashMap<u64, Vec<(usize, u64)>, KmerHash>,
}

impl SelectiveFallbackKmerIndex {
    pub(super) fn from_codes(
        codes: impl Iterator<Item = (usize, u64, u64)>,
        capacity: usize,
    ) -> Self {
        let mut result = Self {
            entries: HashMap::with_capacity_and_hasher(capacity, KmerHash::default()),
            duplicates: HashMap::default(),
        };
        for (id, fwd, rev) in codes {
            let key = fwd.min(rev);
            let value = (id, fwd);
            match result.entries.entry(key) {
                std::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert(value);
                }
                std::collections::hash_map::Entry::Occupied(slot) => {
                    result
                        .duplicates
                        .entry(key)
                        .or_insert_with(|| vec![*slot.get()])
                        .push(value);
                }
            }
        }
        result
    }
    pub(super) fn build(unitigs_len: usize, km_unitigs: &[Vec<u8>], h_kmers: &[Vec<u8>]) -> Self {
        let codes = km_unitigs
            .iter()
            .chain(h_kmers)
            .enumerate()
            .filter_map(|(id, seq)| {
                encode_kmer_pair(seq).map(|(fwd, rev)| (unitigs_len + id, fwd, rev))
            });
        Self::from_codes(codes, km_unitigs.len() + h_kmers.len())
    }
    pub(super) fn build_packed(
        unitigs_len: usize,
        km: &EncodedBaseStore,
        h_words: &[u64],
        k: usize,
    ) -> Self {
        let count = km.metadata.len();
        let km_codes = (0..count).map(|id| {
            let fwd = km.encode_kmer_at(id, 0, k).expect("validated fixed k-mer");
            (
                unitigs_len + id,
                fwd,
                crate::dna::reverse_complement_word(fwd, k),
            )
        });
        let h_codes = h_words.iter().enumerate().map(|(id, &word)| {
            let fwd = word.checked_shr((64 - 2 * k) as u32).unwrap_or(0);
            (
                unitigs_len + count + id,
                fwd,
                crate::dna::reverse_complement_word(fwd, k),
            )
        });
        Self::from_codes(km_codes.chain(h_codes), count + h_words.len())
    }

    pub(crate) fn lookup(&self, code: u64) -> Option<&[(usize, u64)]> {
        let entry = self.entries.get(&code)?;
        if let Some(values) = self.duplicates.get(&code) {
            Some(values)
        } else {
            Some(std::slice::from_ref(entry))
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
pub(super) enum MinzOffsets {
    Compact(Vec<u32>),
    Wide(Vec<usize>),
}

impl MinzOffsets {
    pub(super) fn retire(self) {
        match self {
            Self::Compact(v) => crate::index::scratch_pages::retire(v),
            Self::Wide(v) => crate::index::scratch_pages::retire(v),
        }
    }

    #[inline]
    pub(super) fn value_at(&self, index: usize) -> Option<usize> {
        match self {
            Self::Compact(v) => v.get(index).map(|&x| x as usize),
            Self::Wide(v) => v.get(index).copied(),
        }
    }

    pub(super) fn push(&mut self, value: usize) {
        if let Self::Compact(values) = self {
            if value <= u32::MAX as usize {
                values.push(value as u32);
                return;
            }
            *self = Self::Wide(values.iter().map(|&x| x as usize).collect());
        }
        if let Self::Wide(values) = self {
            values.push(value);
        }
    }

    pub(super) fn from_counts(mut counts: Vec<usize>) -> (Self, usize) {
        // Compute prefixes in the original buffer before choosing a narrower layout.
        let mut total = 0usize;
        for count in &mut counts {
            let next = total + *count;
            *count = total;
            total = next;
        }
        counts.push(total);
        let offsets = if total <= u32::MAX as usize {
            let mut compact = vec![0u32; counts.len()];
            for (slot, offset) in compact.iter_mut().zip(counts) {
                *slot = offset as u32;
            }
            Self::Compact(compact)
        } else {
            Self::Wide(counts)
        };
        (offsets, total)
    }

    pub(super) fn len(&self) -> usize {
        match self {
            Self::Compact(v) => v.len(),
            Self::Wide(v) => v.len(),
        }
    }

    #[inline]
    pub(super) fn bounds(&self, idx: usize) -> (usize, usize) {
        match self {
            Self::Compact(v) => (v[idx] as usize, v[idx + 1] as usize),
            Self::Wide(v) => (v[idx], v[idx + 1]),
        }
    }

    pub(super) fn cursors(&self, buckets: usize) -> Vec<usize> {
        match self {
            Self::Compact(v) => v[..buckets].iter().map(|&p| p as usize).collect(),
            Self::Wide(v) => v[..buckets].to_vec(),
        }
    }
}

pub struct MinzPositionIndex {
    pub(super) offsets: MinzOffsets,
    pub(super) values: Vec<u64>,
    pub(super) inline: Option<Vec<u64>>,
    pub(super) inline_building: bool,
}

impl MinzPositionIndex {
    pub(super) fn retire(self) {
        self.offsets.retire();
        crate::index::scratch_pages::retire(self.values);
        if let Some(entries) = self.inline {
            crate::index::scratch_pages::retire(entries);
        }
    }

    pub(super) fn from_counts(counts: Vec<usize>) -> Self {
        let (offsets, total) = MinzOffsets::from_counts(counts);
        Self {
            offsets,
            values: vec![0; total],
            inline: None,
            inline_building: false,
        }
    }

    pub(super) fn from_counts_inline(
        mut counts: Vec<usize>,
        escapes: &[usize],
        enabled: bool,
    ) -> Self {
        if !enabled || usize::BITS != 64 {
            return Self::from_counts(counts);
        }
        let total: usize = counts.iter().sum();
        // Bit61 stores the complete special-marker predicate. Keep the
        // existing total/offset domain, falling back only for a per-bucket
        // count that cannot fit its29-bit field.
        if total > 0x3fff_ffff || counts.iter().any(|&count| count > 0x1fff_ffff) {
            return Self::from_counts(counts);
        }
        let mut overflow = 0usize;
        let mut next_escape = 0usize;
        for (bucket, count) in counts.iter_mut().enumerate() {
            while next_escape < escapes.len() && escapes[next_escape] < bucket {
                next_escape += 1;
            }
            let escaped = escapes.get(next_escape) == Some(&bucket);
            let n = *count;
            if n == 1 && !escaped {
                *count = 0;
            } else {
                *count = ((1u64 << 63) | ((n as u64) << 32) | overflow as u64) as usize;
                overflow += n;
            }
        }
        let entries = counts.into_iter().map(|x| x as u64).collect();
        Self {
            offsets: MinzOffsets::Compact(Vec::new()),
            values: vec![0; overflow],
            inline: Some(entries),
            inline_building: true,
        }
    }

    pub(super) fn len(&self) -> usize {
        self.inline
            .as_ref()
            .map_or_else(|| self.offsets.len().saturating_sub(1), Vec::len)
    }

    pub(super) fn for_each_large_bucket(
        &self,
        minimum: usize,
        mut visit: impl FnMut(usize, &[u64]),
    ) {
        if let Some(entries) = &self.inline {
            let scanned;
            #[cfg(target_arch = "aarch64")]
            {
                let mut offset_base = 0;
                // Most descriptors are small. Reject eight at once using a
                // conservative unsigned bound, then recheck every selected
                // descriptor scalarly so the overcrowded flag cannot affect
                // inclusion, ordering or the supported minimum==0 case.
                let (blocks, _) = entries.as_chunks::<8>();
                for block in blocks {
                    if inline_block_may_contain_large(block, minimum) {
                        for (offset, &entry) in block.iter().enumerate() {
                            if entry >> 63 != 0 && ((entry >> 32) & 0x1fff_ffff) as usize >= minimum
                            {
                                visit(offset_base + offset, self.get(offset_base + offset));
                            }
                        }
                    }
                    offset_base += 8;
                }
                scanned = offset_base;
            }
            #[cfg(not(target_arch = "aarch64"))]
            {
                scanned = 0;
            }
            for (bucket, &entry) in entries.iter().enumerate().skip(scanned) {
                if entry >> 63 != 0 && ((entry >> 32) & 0x1fff_ffff) as usize >= minimum {
                    visit(bucket, self.get(bucket));
                }
            }
        } else {
            for bucket in 0..self.len() {
                let positions = self.get(bucket);
                if positions.len() >= minimum {
                    visit(bucket, positions);
                }
            }
        }
    }

    pub(super) fn cursors(&self) -> Vec<usize> {
        if self.inline.is_some() {
            Vec::new()
        } else {
            self.offsets.cursors(self.len())
        }
    }

    #[inline(always)]
    pub fn get(&self, idx: usize) -> &[u64] {
        if let Some(entries) = &self.inline {
            debug_assert!(!self.inline_building);
            let entry = entries[idx];
            if entry >> 63 == 0 {
                &entries[idx..idx + 1]
            } else {
                let start = entry as u32 as usize;
                let len = ((entry >> 32) & 0x1fff_ffff) as usize;
                &self.values[start..start + len]
            }
        } else {
            let (start, end) = self.offsets.bounds(idx);
            &self.values[start..end]
        }
    }

    /// Return the existing positions and their precomputed special-marker flag.
    /// The flag occupies an unused descriptor bit; CSR indexes retain the scan.
    #[inline]
    pub(crate) fn get_with_overcrowded(&self, idx: usize) -> (&[u64], bool) {
        let positions = self.get(idx);
        let overcrowded = if let Some(entries) = &self.inline {
            let entry = entries[idx];
            entry >> 63 != 0 && entry & (1u64 << 62) != 0
        } else {
            positions
                .iter()
                .any(|&pos_id| (pos_id >> 32) as u32 == u32::MAX && (pos_id & 0x8000_0000) != 0)
        };
        (positions, overcrowded)
    }

    /// Complete special-marker predicate, including zero-count markers.
    /// Both summary bits are transient; serialized index bytes stay unchanged.
    #[inline]
    pub(crate) fn get_with_special(&self, idx: usize) -> (&[u64], bool) {
        let positions = self.get(idx);
        let special = if let Some(entries) = &self.inline {
            let entry = entries[idx];
            entry >> 63 != 0 && entry & (1u64 << 61) != 0
        } else {
            positions
                .iter()
                .any(|&position| (position >> 32) as u32 == u32::MAX)
        };
        (positions, special)
    }

    #[cfg(target_arch = "aarch64")]
    #[inline]
    pub(super) fn prefetch_inline_descriptor(&self, idx: usize) {
        if let Some(entries) = &self.inline
            && let Some(entry) = entries.get(idx)
        {
            // The descriptor stays allocated during the ordered fill. This
            // write-intent hint does not access or change any Rust value.
            unsafe {
                core::arch::asm!("prfm pstl1keep, [{address}]",
                address = in(reg) entry as *const u64,
                options(nostack, readonly, preserves_flags));
            }
        }
    }

    #[cfg(target_arch = "aarch64")]
    #[inline]
    pub(super) fn prefetch_inline_overflow(&self, idx: usize) {
        if let Some(entries) = &self.inline
            && let Some(&entry) = entries.get(idx)
            && entry >> 63 != 0
            && let Some(value) = self.values.get(entry as u32 as usize)
        {
            // A future descriptor may advance before use; prefetching an older
            // in-bounds slot is harmless. Ordered writes remain in push_at.
            unsafe {
                core::arch::asm!("prfm pstl1keep, [{address}]",
                address = in(reg) value as *const u64,
                options(nostack, readonly, preserves_flags));
            }
        }
    }

    pub(super) fn push_at(&mut self, cursors: &mut [usize], idx: usize, pos_id: u64) {
        if let Some(entries) = &mut self.inline {
            debug_assert!(self.inline_building);
            let entry = &mut entries[idx];
            if *entry >> 63 == 0 {
                debug_assert_eq!(
                    pos_id >> 63,
                    0,
                    "top-bit singleton requires overflow storage"
                );
                *entry = pos_id;
            } else {
                self.values[*entry as u32 as usize] = pos_id;
                *entry += 1;
                if (pos_id >> 32) as u32 == u32::MAX {
                    *entry |= 1u64 << 61;
                    if (pos_id & 0x8000_0000) != 0 {
                        *entry |= 1u64 << 62;
                    }
                }
            }
        } else {
            let cursor = &mut cursors[idx];
            self.values[*cursor] = pos_id;
            *cursor += 1;
        }
    }

    pub(super) fn finish_inline(&mut self) {
        if let Some(entries) = &mut self.inline {
            for entry in entries {
                if *entry >> 63 != 0 {
                    *entry -= (*entry >> 32) & 0x1fff_ffff;
                }
            }
            self.inline_building = false;
        }
    }
}

impl Index<usize> for MinzPositionIndex {
    type Output = [u64];

    fn index(&self, index: usize) -> &Self::Output {
        self.get(index)
    }
}

#[cfg(target_arch = "aarch64")]
#[inline]
fn inline_block_may_contain_large(block: &[u64], minimum: usize) -> bool {
    use std::arch::aarch64::*;
    if minimum > 0x1fff_ffff {
        return false;
    }
    debug_assert_eq!(block.len(), 8);
    // SAFETY: the caller passes a complete eight-u64 slice. All four unaligned
    // loads are in bounds; NEON is baseline on AArch64. This only skips blocks
    // with no possible match; exact descriptor checks remain in the caller.
    unsafe {
        let threshold = vdupq_n_u64((1u64 << 63) | ((minimum as u64) << 32));
        let a = vcgeq_u64(vld1q_u64(block.as_ptr()), threshold);
        let b = vcgeq_u64(vld1q_u64(block.as_ptr().add(2)), threshold);
        let c = vcgeq_u64(vld1q_u64(block.as_ptr().add(4)), threshold);
        let d = vcgeq_u64(vld1q_u64(block.as_ptr().add(6)), threshold);
        let any = vorrq_u64(vorrq_u64(a, b), vorrq_u64(c, d));
        vgetq_lane_u64::<0>(any) != 0 || vgetq_lane_u64::<1>(any) != 0
    }
}

#[cfg(test)]
mod large_bucket_tests {
    use super::*;

    #[test]
    #[cfg(target_pointer_width = "64")]
    fn large_bucket_scan_preserves_flags_boundaries_tail_and_csr_order() {
        let counts = [1usize, 2, 63, 64, 65, 1, 1, 64, 2, 1, 65];
        let mut index = MinzPositionIndex::from_counts_inline(counts.to_vec(), &[], true);
        let mut cursors = index.cursors();
        for (bucket, &count) in counts.iter().enumerate() {
            for ordinal in 0..count {
                let position = if count > 1 && ordinal == 0 && bucket % 2 == 0 {
                    (u64::from(u32::MAX) << 32) | 0x8000_0000
                } else {
                    ((bucket as u64) << 32) | ordinal as u64
                };
                index.push_at(&mut cursors, bucket, position);
            }
        }
        index.finish_inline();
        for minimum in [0, 1, 2, 63, 64, 65, 66, 0x4000_0000, usize::MAX] {
            let expected: Vec<_> = (0..index.len())
                .filter(|&bucket| {
                    let entry = index.inline.as_ref().unwrap()[bucket];
                    entry >> 63 != 0 && ((entry >> 32) & 0x1fff_ffff) as usize >= minimum
                })
                .map(|bucket| (bucket, index.get(bucket).to_vec()))
                .collect();
            let mut actual = Vec::new();
            index.for_each_large_bucket(minimum, |bucket, values| {
                actual.push((bucket, values.to_vec()))
            });
            assert_eq!(actual, expected, "minimum={minimum}");
        }
        let csr = MinzPositionIndex::from_counts(counts.to_vec());
        for minimum in [0, 1, 2, 64, 66] {
            let expected: Vec<_> = (0..csr.len())
                .filter(|&bucket| csr.get(bucket).len() >= minimum)
                .collect();
            let mut actual = Vec::new();
            csr.for_each_large_bucket(minimum, |bucket, _| actual.push(bucket));
            assert_eq!(actual, expected);
        }
    }
}

#[cfg(test)]
mod nonadjacent_intern_tests {
    use super::FlatEcIndex;
    #[test]
    fn nonadjacent_ec_interning_compares_all_values_and_preserves_every_block() {
        // One slot forces collisions; a/b also share every sampled hint value.
        let a: Vec<u32> = (0..64).collect();
        let mut b = a.clone();
        b[1] = 0;
        let inputs = [
            a.clone(),
            vec![9],
            a,
            b.clone(),
            vec![9],
            b,
            vec![],
            vec![u32::MAX; 32],
            vec![0; 32],
            vec![u32::MAX; 32],
        ];
        let mut cached = FlatEcIndex::new(inputs.len());
        cached.ec_intern_cache = vec![0..0; 1];
        let mut original = FlatEcIndex::new(inputs.len());
        for (uid, ec) in inputs.iter().enumerate() {
            let blocks = [crate::index::EcBlock {
                lb: uid as u32,
                ub: uid as u32 + 101,
                ec: ec.clone().into_boxed_slice().into(),
                positions: None,
            }];
            cached.push_unitig_blocks(&blocks);
            original.push_unitig_blocks(&blocks);
        }
        for (uid, expected) in inputs.iter().enumerate() {
            assert_eq!(cached.ec(uid, 0), expected);
            assert_eq!(cached.ec(uid, 0), original.ec(uid, 0));
            assert_eq!(cached.block_bounds(uid, 0), original.block_bounds(uid, 0));
        }
        assert_eq!(cached.ec(0, 0).as_ptr(), cached.ec(2, 0).as_ptr());
        assert_eq!(cached.ec(3, 0).as_ptr(), cached.ec(5, 0).as_ptr());
        assert_ne!(cached.ec(0, 0).as_ptr(), cached.ec(3, 0).as_ptr());
        assert!(cached.ec_values.len() < original.ec_values.len());
        // Retiring the load-only directory must not affect any runtime view.
        cached.ec_intern_cache.clear();
        for (uid, expected) in inputs.iter().enumerate() {
            assert_eq!(cached.ec(uid, 0), expected);
        }
    }
}
