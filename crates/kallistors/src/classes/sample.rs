//! One sample: its counts and what else quantification needs.

use super::bytes::{Bytes, damaged, put, put_text};
use super::numbers::{self, fill_gaps, folded, gaps, unfolded};
use crate::Result;
use crate::pseudoalign::StrandSpecific;

/// Fragment lengths of a sample.
#[derive(Debug, Clone, PartialEq)]
pub enum Fragments {
    /// Observed in read pairs: how many fragments have each length.
    Observed(Vec<u32>),
    /// Given for single reads.
    Given { mean: f64, sd: f64 },
}

/// What is known about a sample apart from its counts.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleInfo {
    pub name: String,
    pub reads_processed: u64,
    /// The strand filter of `ClassCounts::counts`.
    pub strand: Option<StrandSpecific>,
    pub fragments: Fragments,
    /// How the reads were mapped, such as the version and options, as pairs
    /// of a name and a value.
    pub notes: Vec<(String, String)>,
}

/// Counts of each class for every strand filter.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StrandCounts {
    pub unstranded: Vec<u32>,
    /// With `StrandSpecific::FR`.
    pub forward: Vec<u32>,
    /// With `StrandSpecific::RF`.
    pub reverse: Vec<u32>,
}

impl StrandCounts {
    pub fn of(&self, strand: Option<StrandSpecific>) -> &[u32] {
        match strand {
            None => &self.unstranded,
            Some(StrandSpecific::FR) => &self.forward,
            Some(StrandSpecific::RF) => &self.reverse,
        }
    }
}

/// Classes of a sample and their counts.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ClassCounts {
    /// Rising transcript numbers of each class.
    pub classes: Vec<Vec<u32>>,
    /// Reads of each class with the sample's own strand filter.
    pub counts: Vec<u32>,
    /// Counts for all filters, if they were kept.
    pub strands: Option<StrandCounts>,
}

/// Counts by class number.
#[derive(Debug, Clone, Default)]
pub(super) struct Numbered {
    pub(super) ids: Vec<u32>,
    /// One column, or one for each of unstranded, forward and reverse.
    pub(super) columns: Vec<Vec<u32>>,
}

impl Numbered {
    /// Change every number and sort by the new ones.
    pub(super) fn renumber(&mut self, number: impl Fn(u32) -> u32) {
        self.ids.iter_mut().for_each(|id| *id = number(*id));
        if self.ids.is_sorted() {
            return;
        }
        let mut order: Vec<u32> = (0..self.ids.len() as u32).collect();
        order.sort_unstable_by_key(|&at| self.ids[at as usize]);
        for column in self.columns.iter_mut().chain([&mut self.ids]) {
            *column = order.iter().map(|&at| column[at as usize]).collect();
        }
    }
}

/// Where the sample's own filter is among three columns.
fn own_column(strand: Option<StrandSpecific>) -> usize {
    match strand {
        None => 0,
        Some(StrandSpecific::FR) => 1,
        Some(StrandSpecific::RF) => 2,
    }
}

/// Append a sample whose class numbers rise.
pub(super) fn write(out: &mut Vec<u8>, info: &SampleInfo, counts: &Numbered) {
    put_text(out, &info.name);
    put(out, info.reads_processed);
    out.push(own_column(info.strand) as u8);
    put(out, info.notes.len() as u64);
    for (name, value) in &info.notes {
        put_text(out, name);
        put_text(out, value);
    }
    match &info.fragments {
        Fragments::Observed(histogram) => {
            out.push(0);
            numbers::write(out, histogram);
        }
        Fragments::Given { mean, sd } => {
            out.push(1);
            out.extend(mean.to_le_bytes());
            out.extend(sd.to_le_bytes());
        }
    }
    out.push(counts.columns.len() as u8);
    numbers::write(out, &gaps(counts.ids.iter().copied()));
    match counts.columns.as_slice() {
        // Every class of the sample has reads.
        [column] => numbers::write(out, &column.iter().map(|n| n - 1).collect::<Vec<_>>()),
        [unstranded, forward, reverse] => {
            // Most fragments are counted without a filter and with one.
            let both = || unstranded.iter().zip(forward.iter().zip(reverse));
            let first: Vec<u32> = match info.strand {
                None => forward
                    .iter()
                    .zip(unstranded)
                    .map(|(&f, &all)| folded(i64::from(f) - i64::from(all / 2)))
                    .collect(),
                Some(StrandSpecific::FR) => reverse.clone(),
                Some(StrandSpecific::RF) => forward.clone(),
            };
            let rest: Vec<u32> = both()
                .map(|(&all, (&f, &r))| folded(i64::from(all) - i64::from(f) - i64::from(r)))
                .collect();
            numbers::write(out, &counts.columns[own_column(info.strand)]);
            numbers::write(out, &first);
            numbers::write(out, &rest);
        }
        _ => unreachable!("one column or three"),
    }
}

/// Read a sample whose class numbers are below `classes`.
pub(super) fn read(bytes: &[u8], classes: u32) -> Result<(SampleInfo, Numbered)> {
    let mut bytes = Bytes(bytes);
    let (info, columns) = read_info(&mut bytes)?;
    let mut ids = Vec::new();
    numbers::read(&mut bytes, &mut ids)?;
    fill_gaps(&mut ids, classes)?;
    let mut column = || {
        let mut values = Vec::new();
        numbers::read(&mut bytes, &mut values)?;
        let fits = values.len() == ids.len();
        fits.then_some(values).ok_or_else(|| damaged("counts"))
    };
    let out_of_range = || damaged("a count is out of range");
    let columns = if columns == 1 {
        let mut counts = column()?;
        for count in &mut counts {
            *count = count.checked_add(1).ok_or_else(out_of_range)?;
        }
        vec![counts]
    } else {
        let (own, first, rest) = (column()?, column()?, column()?);
        let mut columns: Vec<Vec<u32>> = (0..3).map(|_| Vec::with_capacity(ids.len())).collect();
        for ((&own, &first), &rest) in own.iter().zip(&first).zip(&rest) {
            let (own, rest) = (i64::from(own), unfolded(rest));
            let [all, forward, reverse] = match info.strand {
                None => {
                    let forward = unfolded(first) + own / 2;
                    [own, forward, own - forward - rest]
                }
                Some(StrandSpecific::FR) => {
                    let reverse = i64::from(first);
                    [own + reverse + rest, own, reverse]
                }
                Some(StrandSpecific::RF) => {
                    let forward = i64::from(first);
                    [own + forward + rest, forward, own]
                }
            };
            for (column, value) in columns.iter_mut().zip([all, forward, reverse]) {
                column.push(u32::try_from(value).map_err(|_| out_of_range())?);
            }
        }
        columns
    };
    if !bytes.0.is_empty() {
        return Err(damaged("counts"));
    }
    Ok((info, Numbered { ids, columns }))
}

/// Read what is before the counts, and how many columns these have.
pub(super) fn read_info(bytes: &mut Bytes<'_>) -> Result<(SampleInfo, u8)> {
    let name = bytes.text()?;
    let reads_processed = bytes.number()?;
    let strand = match bytes.array()? {
        [0] => None,
        [1] => Some(StrandSpecific::FR),
        [2] => Some(StrandSpecific::RF),
        _ => return Err(damaged("strand")),
    };
    let notes = (0..bytes.count()?)
        .map(|_| Ok((bytes.text()?, bytes.text()?)))
        .collect::<Result<_>>()?;
    let fragments = match bytes.array()? {
        [0] => {
            let mut histogram = Vec::new();
            numbers::read(bytes, &mut histogram)?;
            Fragments::Observed(histogram)
        }
        [1] => Fragments::Given {
            mean: f64::from_le_bytes(bytes.array()?),
            sd: f64::from_le_bytes(bytes.array()?),
        },
        _ => return Err(damaged("fragment lengths")),
    };
    let info = SampleInfo {
        name,
        reads_processed,
        strand,
        fragments,
        notes,
    };
    match bytes.array()? {
        [columns @ (1 | 3)] => Ok((info, columns)),
        _ => Err(damaged("counts")),
    }
}
