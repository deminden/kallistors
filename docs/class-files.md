# Class files

A class file keeps all that `quant` needs from the reads of a sample, in about 3 MB instead of gigabytes. From it you can quantify the sample again,
with more bootstrap samples or another strand setting, in a second or two and without the reads. One file can hold thousands of samples.

- [What is in a file](#what-is-in-a-file)
- [First steps](#first-steps)
- [Choose how to store samples](#choose-how-to-store-samples)
- [Merge samples](#merge-samples)
- [Quantify from class files](#quantify-from-class-files)
- [Strands that are not known yet](#strands-that-are-not-known-yet)
- [Dictionaries](#dictionaries)
- [Example: a large archive on a cluster](#example-a-large-archive-on-a-cluster)
- [Look into files](#look-into-files)
- [Options](#options)
- [Messages and what to do](#messages-and-what-to-do)
- [Size and speed](#size-and-speed)
- [Safety](#safety)
- [Rust](#rust)
- [Format](#format)

## What is in a file

Pseudoalignment finds for each fragment the set of transcripts it is compatible with, its equivalence class. Abundances are estimated
from the number of fragments in each class and from the fragment lengths; which read was where does not matter. A class file
therefore has, for each sample:

- the classes and how many fragments each has, for one strand setting or for all,
- how many fragments of each length were sampled, or the mean and standard deviation given for single-end reads,
- the number of reads, the version, the command and other settings.

The results are the same as from the reads: identical abundances, effective lengths and bootstrap samples.

What happened during mapping is fixed. For another index or annotation, another k, other mapping options, or another `-l` for
single-end reads, map the reads again. `--bias` needs the sequences of the reads and does not work from class files.

## First steps

Add `--save-classes` to a normal run. It writes `classes.kec` beside the usual results and takes 3 to 4% longer:

```bash
kallistors quant -i transcripts.idx -o counts/s1 -t 8 --rf-stranded --save-classes s1_1.fq.gz s1_2.fq.gz
```

If you only need the class file, use `--classes-only`. The reads are mapped, nothing is quantified, and `classes.kec` is the only
file written:

```bash
kallistors quant -i transcripts.idx -o counts/s2 -t 8 --rf-stranded --classes-only s2_1.fq.gz s2_2.fq.gz
```

Later, quantify without the reads. All options for estimates and output work, such as `-b`, `--seed`, `--plaintext` or `--bootstrap-matrix`:

```bash
kallistors quant --from-classes counts/s1/classes.kec -i transcripts.idx -o again/s1 -t 8 -b 100
```

Both options also work with `--batch`, which writes one class file into the directory of each sample:

```bash
kallistors quant -i transcripts.idx -o counts -t 8 --rf-stranded --classes-only --batch samples.tsv
```

### Names of samples

A sample has the name of its output directory, `s1` above, or its ID in the manifest of `--batch`. `--sample-name NAME` sets another. Names
matter when samples are merged: each name can be in a file only once.

### When the index is needed

The file of one sample does not have the names and lengths of the transcripts, which would take more space than the counts. Give the index with `-i`
when you quantify or merge such files; only names and lengths are read from it. Merged files and dictionaries have the names, so that they
need no index. Classes from another index are refused.

## Choose how to store samples

| You have | Store | Per human sample | Needed to read it |
| --- | --- | ---: | --- |
| Some samples | One file each | about 3 MB | The index |
| A study or cohort | One merged file | 1.25 MB (43 samples) | Nothing else |
| Many separate files, for example from parallel jobs | One file each with a dictionary | about 1 MB | The dictionary |

Merging makes files smaller because samples share most of their classes. A dictionary does the same for files that stay separate. You can
start with separate files and merge them at any time. Counts are never changed by merging.

## Merge samples

```bash
# All class files in a directory and the directories in it
kallistors classes merge -i transcripts.idx -o study.kec -t 8 counts

# Add samples later: files, directories, merged files, in any mixture
kallistors classes merge --append -o study.kec -t 8 more_counts other_study.kec

# Paths from a text file, one per line
kallistors classes merge -i transcripts.idx -o study.kec -t 8 @paths.txt

# Only some samples
kallistors classes merge -o part.kec --samples s1,s7 study.kec
```

There is no limit on the number of files, and they are opened one after another. Memory grows with the number of different classes, not
with the number of samples; see [size and speed](#size-and-speed).

Without `--append`, a file with the name given by `-o` is replaced. `merge` stops if that file is also among the inputs. An addition writes only new parts
and leaves the rest of the file as it is.

## Quantify from class files

```bash
# Every sample of a file; results go to results/<sample>/
kallistors quant --from-classes study.kec -o results -t 8 -b 100

# Some of them
kallistors quant --from-classes study.kec -o results -t 8 --samples s1,s7

# Several files, directories or @lists
kallistors quant -i transcripts.idx --from-classes counts more/classes.kec -o results -t 8
```

If there is only one sample in all inputs and `--samples` is not given, its results go directly to the directory given with `-o`, as when quantifying
its reads. Otherwise each sample gets a directory with its name.

Samples are read one at a time, and only the parts of the file that they need. To spread a merged file over several jobs, give each job other names with
`--samples`. Any number of processes can read a file at the same time, on Linux and macOS also while samples are added to it. On Windows, wait until the
addition is done.

## Strands that are not known yet

A file has the counts for the strand setting of its run, and only these can be used later. If you do not know the setting, or want to compare, keep
the counts for all three:

```bash
kallistors quant -i transcripts.idx -o counts/s3 -t 8 --classes-only --all-strands s3_1.fq.gz s3_2.fq.gz

kallistors quant --from-classes counts/s3/classes.kec -i transcripts.idx -o fr -t 8 --fr-stranded
kallistors quant --from-classes counts/s3/classes.kec -i transcripts.idx -o rf -t 8 --rf-stranded
kallistors quant --from-classes counts/s3/classes.kec -i transcripts.idx -o un -t 8 --unstranded
```

`n_pseudoaligned` in the three `run_info.json` files shows the strand: in a stranded library, one setting keeps almost all of the reads and the other
only a few percent; in an unstranded one, each keeps about half. Without one of these options, the setting of the original run is used.

- **Size.** Files are 17 to 72% larger in 11 public libraries, and 56 to 119% with a dictionary, where they are much smaller. In a stranded
  library, it can be as little as 9%.
- **Time.** Paired-end reads are mapped once, single-end reads three times.
- **Fragment lengths of read pairs** are sampled in the original run, from fragments that fit its strand setting. A direct run with another setting samples
  some other fragments. Counts of classes are the same, but effective lengths differ a little, and so do abundances: in a
  muscle library, single transcripts differed by up to 13 reads between `--unstranded` from such a file and from the reads. Use the reads if you need exactly the result of a
  direct run. Single-end results are always identical.

## Dictionaries

Most classes of a sample also occur in others of the same species. A dictionary holds the classes of some samples. Files made with it refer to them and only
contain the classes that are new, usually with less than 1% of the reads.

```bash
# From 20 to 50 samples that are as different as those to come: tissues, read lengths, protocols
kallistors classes dictionary -i transcripts.idx -o human.kec -t 8 pilot

# Use it for new samples
kallistors quant -i transcripts.idx -o counts/s9 -t 8 --classes-only --class-dictionary human.kec s9_1.fq.gz s9_2.fq.gz

# It is needed to read them, and has the names of the transcripts: no index necessary
kallistors quant --from-classes counts/s9/classes.kec --class-dictionary human.kec -o again/s9 -t 8
```

- **Keep the dictionary.** Files made with it cannot be read without it. They know it by a hash and refuse any other.
- It never changes. Many jobs can use it at the same time, and no sample can damage others. A new dictionary does not make files of the old one unreadable, as
  long as you keep both.
- More samples in it help little: from 20 to 35 samples, files got only slightly smaller.
- It belongs to one index, like all class files.
- It saves nothing if all samples end up in one merged file, which shares classes anyway.

To merge files that use a dictionary, give it again. By default the merged file gets a copy of the classes it needs, and the dictionary is not
necessary any more. `--keep-dictionary` makes a smaller file that still refers to it:

```bash
kallistors classes merge -o study.kec -t 8 --class-dictionary human.kec counts
kallistors classes merge -o small.kec -t 8 --class-dictionary human.kec --keep-dictionary counts
```

## Example: a large archive on a cluster

Thousands of samples are mapped by parallel jobs, and quantified together afterwards. The example is for Slurm.

**1. Make a dictionary** from a pilot of 20 to 50 different samples:

```bash
kallistors quant -i transcripts.idx -o pilot -t 8 --classes-only --all-strands \
    --fragment-length-threads 4 --batch pilot.tsv
kallistors classes dictionary -i transcripts.idx -o human.kec -t 8 pilot
```

**2. Map all samples**, one array task for each line of `samples.tsv` with ID and two FASTQ files:

```bash
#!/bin/bash
#SBATCH --array=1-5000%50
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
IFS=$'\t' read -r id first second < <(sed -n "${SLURM_ARRAY_TASK_ID}p" samples.tsv)
kallistors quant -i transcripts.idx -o "counts/$id" -t "$SLURM_CPUS_PER_TASK" \
    --classes-only --all-strands --class-dictionary human.kec \
    --fragment-length-threads 4 "$first" "$second"
```

`--fragment-length-threads 4` keeps results independent of the number of threads, in case jobs get different ones; see
[fragment lengths](fragment_length_sampling.md). Leave out `--all-strands` if the strand is known.

**3. Merge** when the jobs are done, in one process:

```bash
kallistors classes merge -o archive.kec -t 8 --class-dictionary human.kec counts
```

**4. Add later samples** from another directory:

```bash
kallistors classes merge --append -o archive.kec -t 8 --class-dictionary human.kec new_counts
```

**5. Quantify** what you need, also in parallel jobs:

```bash
kallistors quant --from-classes archive.kec --samples SRR1,SRR2,SRR3 -o results -t 8 -b 100
```

Check the samples in the archive with `kallistors classes info archive.kec` before you delete anything.

## Look into files

`info` prints tab-separated lines: transcripts, classes and samples of a file, then for each sample its name, number of reads, strand setting, fragment lengths, and
how it was made.

```bash
kallistors classes info study.kec
```

```text
file	study.kec
transcripts	670670
classes	784482
samples	2
sample	muscle	4411003	rf	paired, 11775 lengths	version=kallistors 0.11.0	call=...	fragment_length_samples=10000	fragment_length_threads=8
sample	airway	...
```

`export` writes the classes of a sample as text, in the format of [`pseudoalign`](usage.md#mapping-without-abundance-inference): class, count and comma-separated numbers
of transcripts, counted from zero in the order of the index. Samples with all strands have three more columns.

```bash
kallistors classes export study.kec --sample muscle -o muscle.tsv
```

## Options

| `quant` | |
| --- | --- |
| `--save-classes` | Write `classes.kec` beside the results |
| `--classes-only` | Write only `classes.kec` and do not quantify. Not together with `-b`, `--plaintext`, `--bootstrap-matrix` or `--bias` |
| `--all-strands` | Keep the counts for all strand settings. Needs one of the two options above |
| `--sample-name NAME` | Name of the sample in the file, instead of that of the output directory |
| `--class-dictionary FILE` | Dictionary to refer to when writing, and to use when reading |
| `--from-classes INPUT...` | Quantify from class files instead of reads. `INPUT` is a file, a directory that is searched for `*.kec`, or `@list` |
| `--samples A,B` | Only these samples of the inputs |
| `--unstranded`, `--fr-stranded`, `--rf-stranded` | With `--from-classes`: which counts to use from a file with all strands |

| `classes merge` | |
| --- | --- |
| `-o FILE` | File to write |
| `--append` | Add to that file instead of replacing it |
| `-i INDEX` | Names of the transcripts, if neither the first file nor the dictionary has them |
| `--class-dictionary FILE` | Dictionary of the inputs |
| `--keep-dictionary` | Refer to it instead of copying classes. Not with `--append`, which leaves this as it is |
| `--samples A,B` | Only these samples |
| `-t N` | Threads |

`classes dictionary` has `-o`, `-i` and `-t` with the same meaning, `classes export` has `--sample`, `--class-dictionary` and `-o`, and `classes info` takes files only.

## Messages and what to do

| Message | Reason and remedy |
| --- | --- |
| `does not have the names of the transcripts` | Files of single samples need the index: add `-i` |
| `needs a dictionary` | Add `--class-dictionary` with the one the file was made with |
| `is not its dictionary` | Another dictionary, or one made again from other samples |
| `belongs to another index` | Names, lengths, order of the transcripts or k differ. Use the index the reads were mapped with, or map them again |
| `only the counts for ... are stored` | The run did not use `--all-strands`. Map the reads again with the other setting |
| `two samples have the name` | Choose with `--samples`, or make files with other names by `--sample-name` |
| `is also among the files to merge` | Use `--append` and leave this file out of the inputs, or write to another file |
| `is being written by another process` | Another `merge` adds to the same file. Wait for it |
| `a checksum differs` | The file was damaged, for example by an incomplete copy. Copy it again |
| `not a class file of this version` | Another kind of file, or one from a later version with a new format |

## Size and speed

Class tables of 43 public human libraries, most of them bulk tissue and some deep cell lines, with 766,000 classes on average.

| Storage | Per sample | Together |
| --- | ---: | ---: |
| One file per sample | 2.94 MB | 126 MB |
| One merged file | 1.25 MB | 54 MB |

A dictionary of 35 of these samples takes 23 MB. The files of the other eight then take 0.98 MB each instead of 3.00 MB.

Times on an Apple M5 with 8 threads and GENCODE v50, index loading and output included:

| Library | Read pairs | Class file | `quant` | with `--save-classes` | `--classes-only` | from the class file | the same with `-b 50` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Muscle | 4.4 million | 0.75 MB | 1.95 s | 2.02 s | 1.65 s | 0.73 s | 1.76 s |
| Airway | 22 million | 2.81 MB | 5.87 s | 6.07 s | 4.47 s | 2.09 s | 15.3 s |

Merging the 43 files takes 3 s. Merging 2,064 files that use a dictionary (the 43 tables and copies with half of their reads) took
27 s and 1.5 GB of memory. Memory grows with the number of different classes, not of samples: about 40 to 80 bytes for each. Adding one
sample to that file took 0.24 s, reading one from it 0.3 s.

## Safety

- An addition never changes what is in a file. If it is interrupted, the file still has all earlier samples, and the next addition
  continues from there. Only one process can add at a time, on file systems with locks.
- Every part has a checksum. Damaged files are refused.
- The names and lengths of all transcripts and k are compared by a hash: classes of another index are refused.

## Rust

To estimate abundances from a file and pass bootstrap samples on in memory, see
[bootstrap samples for other programs](bootstraps.md#hand-samples-to-another-program).

`kallistors::classes` reads and writes the same files. Numbers of transcripts are those of the index.

```rust,no_run
use kallistors::classes::{ClassFile, Keep, Merger, Reference};
use std::path::Path;

fn collect(index: &Path, parts: &[&Path], output: &Path) -> kallistors::Result<()> {
    let reference = Reference::from_index(index)?;
    let mut merger = Merger::create(output, &reference, None, Keep::Samples)?;
    for part in parts {
        merger.add_file(&ClassFile::open(part)?, None, None)?;
    }
    let file = merger.finish()?;
    for name in file.sample_names() {
        let (info, counts) = file.sample(name, None)?;
        println!("{name}: {} reads, {} classes", info.reads_processed, counts.classes.len());
    }
    Ok(())
}
```

`Merger::add` takes a `SampleInfo` and `ClassCounts` instead of a file, and `Merger::write_sample` writes one sample quickly.

## Format

Version 1. Numbers in the directory are variable-length integers of 7 bits per byte, hashes and checksums 8 bytes, little-endian.

1. The magic number `KALLCLS1`.
2. Sections in any order: transcript names (zlib) and lengths, blocks of lists, samples.
3. The directory: number of transcripts, k, version of the index and a hash of names and lengths; the number of lists in the dictionary
   and its hash, if there is one; and offset, length and checksum of every section.
4. A trailer of 32 bytes: offset, length and checksum of the directory, and the magic number again.

An addition appends new sections, a directory of everything and a trailer. The last whole trailer counts.

**Lists** are the transcript numbers of a class. A list has the number at which it is stored; those of the dictionary come first.
What is written together is sorted by how many samples have it, in powers of two, and then by its members, so that similar lists are
neighbors. In blocks of 8,192, each is stored as the difference from one of the eight before it.

**Samples** have a name, the number of reads, the strand, notes such as version and call, the histogram of fragment lengths or mean and
standard deviation, the gaps between the rising numbers of their lists, and the counts, in one column or three.

**Sequences of numbers** are entropy coded (rANS with 12-bit frequencies and four interleaved states) in parts of 65,536: numbers below 16
as one symbol, larger ones as a symbol for the two leading bits and the other bits as they are.
