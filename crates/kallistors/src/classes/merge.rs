//! Adding samples to a class file, from the reads or from other files.
//!
//! Lists are recognized by a hash of 128 bits and kept once. New ones and the
//! samples that use them wait until there are many, then they are sorted,
//! written and forgotten, so that any number of samples can be added: only the
//! hashes of all lists stay in memory.

use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::path::Path;
use std::sync::Mutex;

use rayon::prelude::*;

use super::file::ClassFile;
use super::reference::Reference;
use super::sample::{self, ClassCounts, Numbered, SampleInfo};
use crate::{Error, Result};

/// Members of new lists, and counts of samples, that wait to be written.
const WAITING: usize = 1 << 26;

/// Numbers of lists by their hash.
type Known = HashMap<u128, u32, BuildHasherDefault<Folded>>;

/// A list that has no number yet in the new file.
const UNKNOWN: u32 = u32::MAX;

/// What a new file keeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Keep {
    /// Samples, and the names and lengths of the transcripts.
    Samples,
    /// Samples only. The index or the dictionary gives the transcripts.
    SamplesOnly,
    /// The lists of the samples that are added, for a dictionary. All of them
    /// stay in memory until the end.
    Lists,
}

/// Adds samples to a class file. Methods use the current thread pool.
pub struct Merger<'a> {
    file: ClassFile,
    dictionary: Option<&'a ClassFile>,
    keep: Keep,
    /// Numbers of all lists by their hash. Those that wait follow the ones in
    /// the file.
    known: Known,
    /// New lists, and in how many samples each is.
    lists: Vec<Box<[u32]>>,
    uses: Vec<u32>,
    members: usize,
    samples: Vec<(SampleInfo, Numbered)>,
    counts: usize,
    names: HashSet<String>,
    /// The dictionary of the file that was added last, and the numbers here of
    /// its lists, as far as they are known: most files share it.
    shared: (Option<(u32, u64)>, Vec<u32>),
}

impl<'a> Merger<'a> {
    /// Start a new file. With a `dictionary`, it refers to the lists there.
    pub fn create(
        path: &Path,
        reference: &Reference,
        dictionary: Option<&'a ClassFile>,
        keep: Keep,
    ) -> Result<Self> {
        let mut merger = Self::start(path, reference, dictionary, keep)?;
        merger.know_all()?;
        Ok(merger)
    }

    /// Add to a file that exists.
    pub fn append(path: &Path, dictionary: Option<&'a ClassFile>) -> Result<Self> {
        let file = ClassFile::open_to_add(path)?;
        let dictionary = file.needed(dictionary)?;
        let mut merger = Self::new(file, dictionary, Keep::Samples);
        merger.know_all()?;
        Ok(merger)
    }

    fn start(
        path: &Path,
        reference: &Reference,
        dictionary: Option<&'a ClassFile>,
        keep: Keep,
    ) -> Result<Self> {
        let keep_reference = keep != Keep::SamplesOnly;
        let file = ClassFile::create(path, reference, keep_reference, dictionary)?;
        Ok(Self::new(file, dictionary, keep))
    }

    fn new(file: ClassFile, dictionary: Option<&'a ClassFile>, keep: Keep) -> Self {
        Self {
            names: file.sample_names().map(str::to_owned).collect(),
            file,
            dictionary,
            keep,
            known: HashMap::default(),
            lists: Vec::new(),
            uses: Vec::new(),
            members: 0,
            samples: Vec::new(),
            counts: 0,
            shared: Default::default(),
        }
    }

    /// Write a file of one sample, which only has to know its own classes.
    pub fn write_sample(
        path: &Path,
        reference: &Reference,
        dictionary: Option<&'a ClassFile>,
        info: SampleInfo,
        counts: &ClassCounts,
    ) -> Result<()> {
        let mut merger = Self::start(path, reference, dictionary, Keep::SamplesOnly)?;
        if let Some(dictionary) = dictionary {
            let own = counts.classes.par_iter().map(|class| (hash(class), 0));
            let own: Known = own.collect::<Vec<_>>().into_iter().collect();
            let known = Mutex::new(Known::default());
            dictionary.each_block(
                |_| true,
                |first, lists| {
                    insert(&known, first, lists, |hash| own.contains_key(&hash));
                },
            )?;
            merger.known = known.into_inner().expect("known classes");
        }
        merger.add(info, counts)?;
        merger.finish().map(drop)
    }

    fn know_all(&mut self) -> Result<()> {
        let known = Mutex::new(Known::default());
        for file in self.dictionary.into_iter().chain([&self.file]) {
            file.each_block(
                |_| true,
                |first, lists| insert(&known, first, lists, |_| true),
            )?;
        }
        self.known = known.into_inner().expect("known classes");
        Ok(())
    }

    /// Add a sample with its classes.
    pub fn add(&mut self, info: SampleInfo, counts: &ClassCounts) -> Result<()> {
        let ClassCounts {
            classes,
            counts,
            strands,
        } = counts;
        let columns: Vec<&[u32]> = match strands {
            None => vec![counts],
            Some(all) => vec![&all.unstranded, &all.forward, &all.reverse],
        };
        if columns.iter().any(|column| column.len() != classes.len()) {
            return Err(Error::InvalidFormat(
                "classes and counts differ in number".into(),
            ));
        }
        let end = self.file.transcripts() as u32;
        let hashes = classes.par_iter().map(|class| {
            let rising = class.windows(2).all(|w| w[0] < w[1]);
            let fits = class.last().is_some_and(|&last| last < end);
            (rising && fits).then(|| hash(class))
        });
        let hashes: Option<Vec<u128>> = hashes.collect();
        let hashes = hashes.ok_or_else(|| {
            Error::InvalidFormat("a class is empty, unsorted or not of this index".into())
        })?;
        let mut numbered = Numbered {
            ids: Vec::new(),
            columns: vec![Vec::new(); columns.len()],
        };
        for (at, (class, hash)) in classes.iter().zip(hashes).enumerate() {
            if columns.iter().all(|column| column[at] == 0) {
                continue;
            }
            numbered.ids.push(self.number(hash, class)?);
            for (new, column) in numbered.columns.iter_mut().zip(&columns) {
                new.push(column[at]);
            }
        }
        self.queue(info, numbered)?;
        self.write_if_many()
    }

    /// Add samples of another file, all of them or those with these names.
    /// `dictionary` is the one that `other` was made with.
    pub fn add_file(
        &mut self,
        other: &ClassFile,
        dictionary: Option<&ClassFile>,
        samples: Option<&[String]>,
    ) -> Result<()> {
        let what = other.path().display().to_string();
        self.file.identity().check(other.identity(), &what)?;
        let dictionary = other.needed(dictionary)?;
        let names: Vec<String> = match samples {
            Some(names) => names.to_vec(),
            None => other.sample_names().map(str::to_owned).collect(),
        };
        // Any number of samples would not fit in memory.
        for names in names.chunks(256) {
            self.add_samples(other, dictionary, names)?;
        }
        Ok(())
    }

    fn add_samples(
        &mut self,
        other: &ClassFile,
        dictionary: Option<&ClassFile>,
        names: &[String],
    ) -> Result<()> {
        let mut used = vec![false; other.classes() as usize];
        let mut wait = Vec::with_capacity(names.len());
        for name in names {
            let sample = other.numbered(name)?;
            sample.1.ids.iter().for_each(|&id| used[id as usize] = true);
            wait.push(sample);
        }
        if self.shared.0 != other.dictionary() {
            let same = self.file.dictionary() == other.dictionary();
            let lists = 0..other.dictionary().map_or(0, |(count, _)| count);
            let numbers = lists.map(|id| if same { id } else { UNKNOWN });
            self.shared = (other.dictionary(), numbers.collect());
        }
        if let Some(dictionary) = dictionary {
            let mut numbers = std::mem::take(&mut self.shared.1);
            self.translate(dictionary, &used, &mut numbers)?;
            self.shared.1 = numbers;
        }
        let shared = self.shared.1.len();
        let mut own = vec![UNKNOWN; used.len()];
        self.translate(other, &used, &mut own)?;
        for (info, mut sample) in wait {
            sample.ids.iter_mut().for_each(|id| {
                let at = *id as usize;
                *id = if at < shared {
                    self.shared.1[at]
                } else {
                    own[at]
                };
            });
            // Writing gives waiting lists other numbers.
            self.queue(info, sample)?;
        }
        self.write_if_many()
    }

    /// Find the unknown numbers of the lists in use, by their number in `file`.
    fn translate(&mut self, file: &ClassFile, used: &[bool], numbers: &mut [u32]) -> Result<()> {
        let wanted = |id: usize| used[id] && numbers[id] == UNKNOWN;
        let found = Mutex::new(Vec::new());
        file.each_block(
            |mut ids| ids.any(wanted),
            |first, lists| {
                let lists = (first as usize..).zip(lists.iter());
                let new: Vec<_> = lists
                    .filter(|&(id, _)| wanted(id))
                    .map(|(id, list)| {
                        let hash = hash(list);
                        let new = !self.known.contains_key(&hash);
                        (id, hash, new.then(|| Box::<[u32]>::from(list)))
                    })
                    .collect();
                found.lock().expect("lists").push(new);
            },
        )?;
        let mut found = found.into_inner().expect("lists");
        found.sort_unstable_by_key(|block| block.first().map(|&(id, ..)| id));
        for (id, hash, list) in found.into_iter().flatten() {
            numbers[id] = self.number(hash, list.as_deref().unwrap_or_default())?;
        }
        Ok(())
    }

    /// The number of a list, which is kept if it is new.
    fn number(&mut self, hash: u128, list: &[u32]) -> Result<u32> {
        let waiting = self.lists.len() as u32;
        let next = self.file.classes().checked_add(waiting);
        match self.known.entry(hash) {
            Entry::Occupied(known) => Ok(*known.get()),
            Entry::Vacant(place) => {
                let next = next.filter(|&next| next < UNKNOWN);
                let next = next
                    .ok_or_else(|| Error::InvalidFormat("too many classes for one file".into()))?;
                self.lists.push(list.into());
                self.uses.push(0);
                self.members += list.len();
                Ok(*place.insert(next))
            }
        }
    }

    fn queue(&mut self, info: SampleInfo, sample: Numbered) -> Result<()> {
        if !self.names.insert(info.name.clone()) {
            return Err(Error::InvalidFormat(format!(
                "there are two samples with the name {:?}",
                info.name
            )));
        }
        let first = self.file.classes();
        for &id in sample.ids.iter().filter(|&&id| id >= first) {
            self.uses[(id - first) as usize] += 1;
        }
        if self.keep != Keep::Lists {
            self.counts += sample.ids.len() * (1 + sample.columns.len());
            self.samples.push((info, sample));
        }
        Ok(())
    }

    fn write_if_many(&mut self) -> Result<()> {
        let many = self.members.max(self.counts) > WAITING;
        if many && self.keep != Keep::Lists {
            self.write_waiting()?;
        }
        Ok(())
    }

    /// Write what waits. Lists that many samples use come first: the gaps
    /// between the numbers of a sample's lists are smallest if lists that are
    /// equally likely are beside each other.
    fn write_waiting(&mut self) -> Result<()> {
        let first = self.file.classes();
        let (lists, uses) = (
            std::mem::take(&mut self.lists),
            std::mem::take(&mut self.uses),
        );
        let rarity = |at: u32| uses[at as usize].leading_zeros();
        let mut order: Vec<u32> = (0..lists.len() as u32).collect();
        order.par_sort_unstable_by(|&a, &b| {
            let list = |at| &lists[at as usize];
            rarity(a).cmp(&rarity(b)).then_with(|| list(a).cmp(list(b)))
        });
        let mut numbers = vec![0; lists.len()];
        for (new, &old) in (first..).zip(&order) {
            numbers[old as usize] = new;
        }
        for alike in order.chunk_by(|&a, &b| rarity(a) == rarity(b)) {
            let alike: Vec<&[u32]> = alike.iter().map(|&at| &*lists[at as usize]).collect();
            self.file.add_lists(&alike)?;
        }
        for number in self.known.values_mut().chain(&mut self.shared.1) {
            if *number >= first && *number != UNKNOWN {
                *number = numbers[(*number - first) as usize];
            }
        }
        let mut samples = std::mem::take(&mut self.samples);
        let written: Vec<Vec<u8>> = samples
            .par_iter_mut()
            .map(|(info, sample)| {
                sample.renumber(|id| match id.checked_sub(first) {
                    Some(at) => numbers[at as usize],
                    None => id,
                });
                let mut out = Vec::new();
                sample::write(&mut out, info, sample);
                out
            })
            .collect();
        for ((info, _), bytes) in samples.into_iter().zip(written) {
            self.file.add_sample(info.name, &bytes)?;
        }
        (self.members, self.counts) = (0, 0);
        Ok(())
    }

    /// Write everything and return the file.
    pub fn finish(mut self) -> Result<ClassFile> {
        self.write_waiting()?;
        self.file.finish()?;
        Ok(self.file)
    }
}

fn insert(
    known: &Mutex<Known>,
    first: u32,
    lists: &super::lists::Lists,
    wanted: impl Fn(u128) -> bool,
) {
    let new = (first..)
        .zip(lists.iter())
        .map(|(id, list)| (hash(list), id));
    let new: Vec<_> = new.filter(|&(hash, _)| wanted(hash)).collect();
    known.lock().expect("known classes").extend(new);
}

/// Two hashes of 64 bits. Among a billion lists, the chance that any two have
/// the same is below 1e-20.
fn hash(list: &[u32]) -> u128 {
    let (mut a, mut b) = (0x9e37_79b9_7f4a_7c15_u64, 0xc2b2_ae3d_27d4_eb4f_u64);
    for &member in list {
        a = (a ^ u64::from(member)).wrapping_mul(0xff51_afd7_ed55_8ccd);
        a ^= a >> 32;
        b = (b.rotate_left(27) ^ u64::from(member)).wrapping_mul(0x9fb2_1c65_1e98_df25);
        b ^= b >> 29;
    }
    u128::from(a) << 64 | u128::from(b)
}

/// Keys are hashes already.
#[derive(Default)]
struct Folded(u64);

impl Hasher for Folded {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.0 = self.0.rotate_left(8) ^ u64::from(byte);
        }
    }
    fn write_u128(&mut self, value: u128) {
        self.0 = (value >> 64) as u64 ^ value as u64;
    }
}
