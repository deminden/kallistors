//! Compact files of equivalence classes and their counts.
//!
//! The counts of the classes are all that quantification needs from the
//! reads, apart from the distribution of fragment lengths. A `ClassFile`
//! keeps both for any number of samples, so that they can be quantified, also
//! with bootstrap samples, without the reads. All samples of a file share its
//! lists of transcripts. A file can also refer to the lists of another file, a
//! dictionary that stays as it is; then it only has the lists that are new.
//!
//! `Merger` makes all of these files. See `docs/class-files.md` for the
//! format.

mod bytes;
mod directory;
mod file;
mod lists;
mod merge;
mod numbers;
mod reference;
mod sample;

pub use file::ClassFile;
pub use merge::{Keep, Merger};
pub use reference::Reference;
pub use sample::{ClassCounts, Fragments, SampleInfo, StrandCounts};

#[cfg(test)]
mod tests;
