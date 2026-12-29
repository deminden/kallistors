//! `kallistors classes`: files of class counts.

use std::collections::HashSet;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use kallistors::classes::{ClassFile, Fragments, Keep, Merger, Reference};
use kallistors::pseudoalign::StrandSpecific;

#[derive(Debug, clap::Subcommand)]
pub enum Command {
    /// Put the samples of any number of class files into one file.
    Merge(MergeArgs),
    /// Collect the classes of some samples in a dictionary, which makes the
    /// files of other samples smaller.
    Dictionary(DictionaryArgs),
    /// Show what class files have.
    Info {
        #[arg(required = true)]
        files: Vec<PathBuf>,
    },
    /// Write the classes and counts of a sample as text.
    Export(ExportArgs),
}

#[derive(Debug, clap::Args)]
pub struct MergeArgs {
    /// File to write.
    #[arg(short = 'o', long)]
    output: PathBuf,
    /// Add to the output file, which exists, instead of making a new one.
    #[arg(long)]
    append: bool,
    /// Dictionary that the input files were made with. The merged file does
    /// not need it unless --keep-dictionary is given.
    #[arg(long, value_name = "FILE")]
    class_dictionary: Option<PathBuf>,
    /// Refer to the dictionary instead of copying the classes in use.
    #[arg(long, requires = "class_dictionary", conflicts_with = "append")]
    keep_dictionary: bool,
    /// Index of the samples, if no file has the names of the transcripts.
    #[arg(short = 'i', long)]
    index: Option<PathBuf>,
    /// Only take these samples; separate names with commas.
    #[arg(long, value_delimiter = ',')]
    samples: Vec<String>,
    #[arg(short = 't', long, default_value_t = 1)]
    threads: usize,
    /// Class files, directories to search for `*.kec`, or `@list` for a file
    /// with one path per line.
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
}

#[derive(Debug, clap::Args)]
pub struct DictionaryArgs {
    /// File to write.
    #[arg(short = 'o', long)]
    output: PathBuf,
    /// Index of the samples, if no file has the names of the transcripts.
    #[arg(short = 'i', long)]
    index: Option<PathBuf>,
    #[arg(short = 't', long, default_value_t = 1)]
    threads: usize,
    /// As for merge. Twenty to fifty different samples are enough.
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
}

#[derive(Debug, clap::Args)]
pub struct ExportArgs {
    /// Class file.
    file: PathBuf,
    /// Needed if the file has more than one sample.
    #[arg(long)]
    sample: Option<String>,
    /// Dictionary that the file was made with.
    #[arg(long, value_name = "FILE")]
    class_dictionary: Option<PathBuf>,
    /// Tab-separated file to write: class, count and transcript numbers, as
    /// from pseudoalign.
    #[arg(short = 'o', long)]
    output: PathBuf,
}

pub fn run(command: Command) -> Result<()> {
    match command {
        Command::Merge(args) => merge(args),
        Command::Dictionary(args) => dictionary(args),
        Command::Info { files } => info(&files),
        Command::Export(args) => export(&args),
    }
}

/// Samples of one class file.
pub(crate) struct Found {
    pub(crate) path: PathBuf,
    pub(crate) samples: Vec<String>,
}

/// The samples with the given names, or all of them, in files, directories
/// and lists of files. Files are not left open: there can be more than a
/// process may have.
pub(crate) fn find_samples(inputs: &[PathBuf], names: &[String]) -> Result<Vec<Found>> {
    let mut found = Vec::new();
    let mut seen = HashSet::new();
    for path in find(inputs)? {
        let file = ClassFile::open(&path)?;
        let samples = file.sample_names();
        let samples = samples.filter(|name| names.is_empty() || names.iter().any(|n| n == name));
        let samples: Vec<String> = samples.map(str::to_owned).collect();
        if let Some(name) = samples.iter().find(|name| !seen.insert((*name).clone())) {
            bail!(
                "two samples have the name {name:?}, one in {}",
                path.display()
            );
        }
        if !samples.is_empty() {
            found.push(Found { path, samples });
        }
    }
    if let Some(name) = names.iter().find(|name| !seen.contains(*name)) {
        bail!("no file has a sample {name:?}");
    }
    if found.is_empty() {
        bail!("the class files have no samples");
    }
    Ok(found)
}

fn find(inputs: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut paths = Vec::new();
    for input in inputs {
        let list = input.to_str().and_then(|text| text.strip_prefix('@'));
        if let Some(list) = list {
            let text = std::fs::read_to_string(list).with_context(|| format!("list {list}"))?;
            let lines = text.lines().map(str::trim).filter(|line| !line.is_empty());
            paths.extend(lines.map(PathBuf::from));
        } else if input.is_dir() {
            let before = paths.len();
            search(input, &mut paths)?;
            if paths.len() == before {
                bail!("{} has no class files (*.kec)", input.display());
            }
        } else {
            paths.push(input.clone());
        }
    }
    Ok(paths)
}

fn search(directory: &Path, found: &mut Vec<PathBuf>) -> Result<()> {
    let entries = std::fs::read_dir(directory).with_context(|| directory.display().to_string())?;
    let mut entries = entries.collect::<std::io::Result<Vec<_>>>()?;
    entries.sort_unstable_by_key(std::fs::DirEntry::file_name);
    for entry in entries {
        let path = entry.path();
        if entry.file_type()?.is_dir() {
            search(&path, found)?;
        } else if path.extension().is_some_and(|extension| extension == "kec") {
            found.push(path);
        }
    }
    Ok(())
}

fn pool(threads: usize) -> Result<rayon::ThreadPool> {
    Ok(rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()?)
}

/// The transcripts of files, from the first source that has them.
fn reference(
    index: Option<&Path>,
    dictionary: Option<&ClassFile>,
    files: &[Found],
) -> Result<Reference> {
    if let Some(index) = index {
        return Ok(Reference::from_index(index)?);
    }
    if let Some(reference) = dictionary.map(ClassFile::reference).transpose()?.flatten() {
        return Ok(reference);
    }
    let first = &files.first().context("no class files")?.path;
    ClassFile::open(first)?.reference()?.with_context(|| {
        format!(
            "{} does not have the names of the transcripts; give the index with -i",
            first.display()
        )
    })
}

fn merge(args: MergeArgs) -> Result<()> {
    let start = std::time::Instant::now();
    let files = find_samples(&args.inputs, &args.samples)?;
    if let Ok(output) = std::fs::canonicalize(&args.output) {
        let same = |file: &Found| std::fs::canonicalize(&file.path).is_ok_and(|p| p == output);
        if files.iter().any(same) {
            bail!(
                "{} is also among the files to merge; add to it with --append and the other files, or choose another name",
                args.output.display()
            );
        }
    }
    let dictionary = args.class_dictionary.as_deref();
    let dictionary = dictionary.map(ClassFile::open).transpose()?;
    let kept = dictionary.as_ref().filter(|_| args.keep_dictionary);
    let merged = pool(args.threads)?.install(|| -> Result<ClassFile> {
        let mut merger = if args.append {
            Merger::append(&args.output, dictionary.as_ref())?
        } else {
            let reference = reference(args.index.as_deref(), dictionary.as_ref(), &files)?;
            Merger::create(&args.output, &reference, kept, Keep::Samples)?
        };
        for file in &files {
            merger
                .add_file(
                    &ClassFile::open(&file.path)?,
                    dictionary.as_ref(),
                    Some(&file.samples),
                )
                .with_context(|| file.path.display().to_string())?;
        }
        Ok(merger.finish()?)
    })?;
    println!(
        "samples: {}, classes: {}, bytes: {}, time: {:.2?}",
        merged.sample_names().len(),
        merged.own_classes(),
        std::fs::metadata(&args.output)?.len(),
        start.elapsed()
    );
    Ok(())
}

fn dictionary(args: DictionaryArgs) -> Result<()> {
    let start = std::time::Instant::now();
    let files = find_samples(&args.inputs, &[])?;
    let made = pool(args.threads)?.install(|| -> Result<ClassFile> {
        let reference = reference(args.index.as_deref(), None, &files)?;
        let mut merger = Merger::create(&args.output, &reference, None, Keep::Lists)?;
        for Found { path, samples } in &files {
            merger
                .add_file(&ClassFile::open(path)?, None, Some(samples))
                .with_context(|| path.display().to_string())?;
        }
        Ok(merger.finish()?)
    })?;
    println!(
        "classes: {}, bytes: {}, time: {:.2?}",
        made.own_classes(),
        std::fs::metadata(&args.output)?.len(),
        start.elapsed()
    );
    Ok(())
}

fn info(files: &[PathBuf]) -> Result<()> {
    let mut out = BufWriter::new(std::io::stdout().lock());
    for path in files {
        let file = ClassFile::open(path)?;
        writeln!(out, "file\t{}", path.display())?;
        writeln!(out, "transcripts\t{}", file.transcripts())?;
        writeln!(out, "classes\t{}", file.own_classes())?;
        if let Some(count) = file.dictionary_classes() {
            writeln!(out, "classes in the dictionary\t{count}")?;
        }
        writeln!(out, "samples\t{}", file.sample_names().len())?;
        for name in file.sample_names() {
            let info = file.info(name)?;
            let strand = match info.strand {
                None => "unstranded",
                Some(StrandSpecific::FR) => "fr",
                Some(StrandSpecific::RF) => "rf",
            };
            let fragments = match &info.fragments {
                Fragments::Given { mean, sd } => format!("single, length {mean}, sd {sd}"),
                Fragments::Observed(lengths) => {
                    let count: u64 = lengths.iter().map(|&n| u64::from(n)).sum();
                    format!("paired, {count} lengths")
                }
            };
            write!(
                out,
                "sample\t{name}\t{}\t{strand}\t{fragments}",
                info.reads_processed
            )?;
            for (note, value) in &info.notes {
                write!(out, "\t{note}={value}")?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

fn export(args: &ExportArgs) -> Result<()> {
    let file = ClassFile::open(&args.file)?;
    let dictionary = args.class_dictionary.as_deref();
    let dictionary = dictionary.map(ClassFile::open).transpose()?;
    let mut names = file.sample_names();
    let name = match (&args.sample, names.len()) {
        (Some(name), _) => name.as_str(),
        (None, 1) => names.next().expect("one sample"),
        (None, count) => bail!("the file has {count} samples; choose one with --sample"),
    };
    let (_, sample) = file.sample(name, dictionary.as_ref())?;
    let mut out = BufWriter::new(std::fs::File::create(&args.output)?);
    write!(out, "#ec_id\tcount\ttranscripts")?;
    if sample.strands.is_some() {
        write!(out, "\tunstranded\tfr\trf")?;
    }
    writeln!(out)?;
    for (at, (class, count)) in sample.classes.iter().zip(&sample.counts).enumerate() {
        write!(out, "{at}\t{count}\t")?;
        for (i, transcript) in class.iter().enumerate() {
            let comma = if i > 0 { "," } else { "" };
            write!(out, "{comma}{transcript}")?;
        }
        if let Some(all) = &sample.strands {
            write!(
                out,
                "\t{}\t{}\t{}",
                all.unstranded[at], all.forward[at], all.reverse[at]
            )?;
        }
        writeln!(out)?;
    }
    out.flush()?;
    println!("sample: {name}, classes: {}", sample.classes.len());
    Ok(())
}
