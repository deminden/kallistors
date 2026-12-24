//! Strands and rooms of the transcripts in each EC block, for read filters.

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
pub(super) const MIXED: u32 = 2;

impl BlockStrands {
    pub(super) fn push(&mut self, positions: Option<&crate::index::PositionSets>, list: &[u32]) {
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
    pub(super) values: &'a [[u16; 2]],
    pub(super) least: u16,
    pub(super) side: usize,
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
