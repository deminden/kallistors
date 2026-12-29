//! Compact EC blocks and fallback k-mers.

use super::block_annotations::{BlockRooms, MIXED, Rooms, Strands};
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
            None if at < self.count(all) => values[self.rest as usize + at - 4],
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

    /// Whether blocks have the strands of their transcripts.
    pub(crate) fn has_strands(&self) -> bool {
        self.strands.is_some()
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
            crate::index::layout::read_bytes(reader, size as u64, scratch)?;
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
            crate::index::append_roaring_to_vec(bitmap, &mut self.ec_values).ok_or_else(|| {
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
