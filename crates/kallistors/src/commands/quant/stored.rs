//! Class counts of a sample in files: written beside its other results, and
//! read in place of its reads.

use std::borrow::Cow;
use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result, anyhow, bail};
use kallistors::classes::{
    ClassCounts, ClassFile, Fragments, Merger, Reference, SampleInfo, StrandCounts,
};
use kallistors::pseudoalign::{EcCounts, FragmentLengthStats, OrientationCounts, StrandSpecific};

use super::{MappedSample, QuantReference, QuantRun, format_start_time};

/// Name of a sample's class file among its results.
const FILE: &str = "classes.kec";

/// Counts of one class for no filter, FR and RF.
pub(super) fn all_strands(counts: &mut EcCounts, sides: OrientationCounts) -> StrandCounts {
    // Classes that the sample's own filter leaves without reads.
    counts.ec_list.extend(sides.extra_classes);
    counts.counts.resize(counts.ec_list.len(), 0);
    StrandCounts {
        unstranded: sides.unstranded,
        forward: sides.forward,
        reverse: sides.reverse,
    }
}

/// The same for counts from separate passes, without a filter, for FR and RF.
/// `own` is the one of the sample.
pub(super) fn combine_strands(mapped: Vec<EcCounts>, own: usize) -> (EcCounts, StrandCounts) {
    let mut places: HashMap<Vec<u32>, usize> = HashMap::new();
    let mut classes = Vec::new();
    let mut columns: [Vec<u32>; 3] = Default::default();
    let mut result = None;
    for (pass, mut counts) in mapped.into_iter().enumerate() {
        for (class, &count) in counts.ec_list.drain(..).zip(&counts.counts) {
            let place = *places.entry(class).or_insert_with_key(|class| {
                classes.push(class.clone());
                classes.len() - 1
            });
            for column in &mut columns {
                column.resize(classes.len(), 0);
            }
            columns[pass][place] = count;
        }
        if pass == own {
            result = Some(counts);
        }
    }
    let mut counts = result.expect("a pass for the sample's own filter");
    counts.ec_list = classes;
    counts.counts.clone_from(&columns[own]);
    let [unstranded, forward, reverse] = columns;
    let strands = StrandCounts {
        unstranded,
        forward,
        reverse,
    };
    (counts, strands)
}

impl QuantRun<'_> {
    /// Write the classes of a sample and their counts.
    pub(super) fn save_classes(
        &self,
        mapped: &MappedSample,
        names: &[String],
        reference: &QuantReference<'_>,
        out_dir: &Path,
    ) -> Result<()> {
        let counts = &mapped.counts;
        let transcripts = Reference {
            names: names.to_vec(),
            lengths: reference.lengths.to_vec(),
            k: reference.k as u32,
            index_version: reference.index_version,
        };
        let info = SampleInfo {
            name: mapped.name.clone(),
            reads_processed: counts.reads_processed,
            strand: mapped.strand,
            fragments: match mapped.given_fragments {
                Some((mean, sd)) => Fragments::Given { mean, sd },
                None => {
                    Fragments::Observed(counts.fragment_length_hist.clone().unwrap_or_default())
                }
            },
            notes: self.notes(mapped),
        };
        // The class file owns its input while it is made.
        let stored = ClassCounts {
            classes: counts.ec_list.clone(),
            counts: counts.counts.clone(),
            strands: mapped.strands.clone(),
        };
        std::fs::create_dir_all(out_dir)?;
        let dictionary = self.args.class_dictionary.as_deref();
        let dictionary = dictionary.map(ClassFile::open).transpose()?;
        let path = out_dir.join(FILE);
        self.pool()?
            .install(|| {
                Merger::write_sample(&path, &transcripts, dictionary.as_ref(), info, &stored)
            })
            .with_context(|| format!("could not write {}", path.display()))
    }

    fn notes(&self, mapped: &MappedSample) -> Vec<(String, String)> {
        let version = concat!("kallistors ", env!("CARGO_PKG_VERSION"));
        let mut notes = vec![
            ("version", version.to_owned()),
            ("call", self.call.clone()),
            ("start_time", mapped.start_time.clone()),
        ];
        if let Some(sampling) = mapped.sampling {
            notes.push(("fragment_length_samples", sampling.samples.to_string()));
            notes.push(("fragment_length_threads", sampling.threads.to_string()));
        }
        let notes = notes.into_iter();
        notes
            .map(|(name, value)| (name.to_owned(), value))
            .collect()
    }

    fn pool(&self) -> Result<rayon::ThreadPool> {
        Ok(rayon::ThreadPoolBuilder::new()
            .num_threads(self.args.threads.max(1))
            .build()?)
    }

    /// Quantify samples of class files.
    pub(super) fn run_stored(&self) -> Result<()> {
        let args = self.args;
        let dictionary = args.class_dictionary.as_deref();
        let dictionary = dictionary.map(ClassFile::open).transpose()?;
        let files: Vec<ClassFile> = super::super::classes::open_all(&args.from_classes)?;
        let index = args
            .index
            .as_deref()
            .map(Reference::from_index)
            .transpose()?;
        let wanted = |name: &str| args.samples.is_empty() || args.samples.iter().any(|s| s == name);
        let mut samples: Vec<(&ClassFile, &str)> = Vec::new();
        for file in &files {
            samples.extend(
                file.sample_names()
                    .filter(|name| wanted(name))
                    .map(|n| (file, n)),
            );
        }
        let mut names: Vec<&str> = samples.iter().map(|(_, name)| *name).collect();
        names.sort_unstable();
        if let Some(pair) = names.windows(2).find(|pair| pair[0] == pair[1]) {
            bail!(
                "two samples have the name {:?}; use --samples or merge the files",
                pair[0]
            );
        }
        let missing = args
            .samples
            .iter()
            .find(|s| names.binary_search(&s.as_str()).is_err());
        if let Some(name) = missing {
            bail!("no file has a sample {name:?}");
        }
        if samples.is_empty() {
            bail!("the class files have no samples");
        }
        // One sample alone is written as if it came from its reads.
        let alone = samples.len() == 1 && args.samples.is_empty();
        let pool = self.pool()?;
        let mut transcripts: Option<(&Path, Reference)> = None;
        for (file, name) in samples {
            kallistors::timing::reset();
            // Files of one study share their transcripts.
            if transcripts
                .as_ref()
                .is_none_or(|(path, _)| *path != file.path())
            {
                let reference = transcripts_of(file, dictionary.as_ref(), index.as_ref())?;
                transcripts = Some((file.path(), reference));
            }
            let (_, transcripts) = transcripts.as_ref().expect("transcripts of the file");
            let mapped = pool
                .install(|| self.read_sample(file, name, dictionary.as_ref()))
                .with_context(|| {
                    format!("class file {}, sample {name:?}", file.path().display())
                })?;
            let reference = QuantReference {
                lengths: &transcripts.lengths,
                sequences: None,
                index_version: transcripts.index_version,
                k: transcripts.k as usize,
            };
            let out_dir = if alone {
                args.out_dir.clone()
            } else {
                super::batch::check_id(name)?;
                eprintln!("[quant] sample {name}");
                args.out_dir.join(name)
            };
            self.quantify_and_write(mapped, &out_dir, &reference, || {
                Ok(Cow::Borrowed(transcripts.names.as_slice()))
            })?;
        }
        Ok(())
    }

    fn read_sample(
        &self,
        file: &ClassFile,
        name: &str,
        dictionary: Option<&ClassFile>,
    ) -> Result<MappedSample> {
        let args = self.args;
        let start = std::time::Instant::now();
        self.mark_phase("reads_begin");
        let (info, stored) = file.sample(name, dictionary)?;
        let asked = match (args.unstranded, self.options.strand_specific) {
            (true, _) => Some(None),
            (false, strand) => strand.map(Some),
        };
        let strand = asked.unwrap_or(info.strand);
        let counts = match &stored.strands {
            Some(all) => all.of(strand).to_vec(),
            None if strand == info.strand => stored.counts,
            None => bail!(
                "only the counts for {} are stored; other strands need --all-strands when the reads are mapped",
                strand_name(info.strand)
            ),
        };
        // With other strands kept, some classes have no reads of this one.
        let (classes, counts): (Vec<_>, Vec<_>) = stored
            .classes
            .into_iter()
            .zip(counts)
            .filter(|&(_, count)| count > 0)
            .unzip();
        let (given_fragments, histogram) = match info.fragments {
            Fragments::Given { mean, sd } => (Some((mean, sd)), None),
            Fragments::Observed(histogram) => (None, Some(histogram)),
        };
        let stats = histogram.as_ref().map(|histogram| {
            let mut stats = FragmentLengthStats::new();
            for (length, &count) in histogram.iter().enumerate() {
                (0..count).for_each(|_| stats.add(length as f64));
            }
            stats
        });
        let note = |name: &str| {
            let mut notes = info.notes.iter();
            notes
                .find(|(n, _)| n == name)
                .and_then(|(_, v)| v.parse().ok())
        };
        let sampling = note("fragment_length_samples").zip(note("fragment_length_threads"));
        self.mark_phase("reads_end");
        Ok(MappedSample {
            name: info.name.clone(),
            counts: EcCounts {
                ec_list: classes,
                reads_processed: info.reads_processed,
                reads_aligned: counts.iter().map(|&n| u64::from(n)).sum(),
                counts,
                bias: None,
                fragment_length_stats: stats,
                fragment_length_hist: histogram,
            },
            strand,
            strands: None,
            given_fragments,
            sampling: sampling.map(|(samples, threads)| super::Sampling { samples, threads }),
            start_time: format_start_time(),
            start,
        })
    }
}

fn strand_name(strand: Option<StrandSpecific>) -> &'static str {
    match strand {
        None => "unstranded reads",
        Some(StrandSpecific::FR) => "--fr-stranded",
        Some(StrandSpecific::RF) => "--rf-stranded",
    }
}

/// Names and lengths, from the file itself, its dictionary or the index.
fn transcripts_of(
    file: &ClassFile,
    dictionary: Option<&ClassFile>,
    index: Option<&Reference>,
) -> Result<Reference> {
    if dictionary.is_none() && file.dictionary_classes().is_some() {
        let path = file.path().display();
        bail!("{path} needs a dictionary; give it with --class-dictionary");
    }
    if let Some(index) = index {
        file.check_reference(index)?;
        return Ok(index.clone());
    }
    for source in [Some(file), dictionary].into_iter().flatten() {
        if let Some(reference) = source.reference()? {
            file.check_reference(&reference)?;
            return Ok(reference);
        }
    }
    Err(anyhow!(
        "{} does not have the names of the transcripts; give the index with -i",
        file.path().display()
    ))
}
