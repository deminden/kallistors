# Class files

Quantification needs little from the reads: how many of them belong to each equivalence class, that is, to each set of
transcripts they are compatible with, and how long the fragments are. A class file keeps this for one sample or for many. From
it, `quant` computes the same abundances and bootstrap samples as from the reads, without the reads and without mapping.

Class files are an option. Without `--save-classes` or `--classes-only`, `quant` does not write them.

## Use

```bash
# Write counts/s1/classes.kec beside the usual results
kallistors quant -i transcripts.idx -o counts/s1 -t 8 --rf-stranded --save-classes s1_1.fq.gz s1_2.fq.gz

# Or only the class file, without quantification
kallistors quant -i transcripts.idx -o counts/s2 -t 8 --rf-stranded --classes-only s2_1.fq.gz s2_2.fq.gz

# Later: quantify again, here with 100 bootstrap samples
kallistors quant --from-classes counts/s1/classes.kec -i transcripts.idx -o again -t 8 -b 100

# Put any number of samples into one file, and add more later
kallistors classes merge -i transcripts.idx -o study.kec -t 8 counts
kallistors classes merge --append -o study.kec -t 8 more_counts another/classes.kec

# Quantify all samples of a file, or some; results go to results/<sample>/
kallistors quant --from-classes study.kec -o results -t 8
kallistors quant --from-classes study.kec -o results -t 8 --samples s1,s7
```

- `--save-classes` and `--classes-only` also work with `--batch`. The sample gets the name of the output directory, the ID in the manifest, or that of
  `--sample-name`. Names in a merged file have to be different.
- Inputs are class files, merged or not, directories, which are searched for `*.kec`, or `@list` for a text file with one path per
  line. There is no limit on their number.
- The file of a single sample does not have the names of the transcripts, which would be most of its size. Give the index with
  `-i`; only names and lengths are read from it. Merged files and dictionaries have the names and need no index.
- `kallistors classes info FILES` lists samples, their reads, strand and fragment lengths and how they were made.
  `kallistors classes export FILE --sample NAME -o classes.tsv` writes the table that `pseudoalign` writes.
- `--bias` needs the sequences of reads and does not work from class files.

### Strands

A file has the counts for the strand filter of its run. `--all-strands` keeps those without a filter, for `--fr-stranded` and for
`--rf-stranded`. Choose one when quantifying with `--unstranded`, `--fr-stranded` or `--rf-stranded`; the default is that of the
original run. The abundances of the original run do not change.

Files get larger: by 9% for a stranded paired-end library, and by 17 to 72% in 11 public libraries, or 56 to 119% of the much
smaller files with a dictionary. Paired reads are still mapped once, single reads three times.

The counts for each strand are those of a run with that option. The fragment lengths of read pairs are the ones sampled in the
original run, from fragments that passed its filter, whereas another run would sample some other fragments. This changes effective
lengths a little, and so the abundances. Run `quant` on the reads if you need exactly the result of a direct run.

### Dictionaries

Most classes of a sample also occur in others. A dictionary has the classes of some samples; files made with it refer to them and
only contain the classes that are new:

```bash
kallistors classes dictionary -i transcripts.idx -o human.kec -t 8 first_samples
kallistors quant -i transcripts.idx -o counts/s9 -t 8 --save-classes --class-dictionary human.kec s9_1.fq.gz s9_2.fq.gz
kallistors quant --from-classes counts/s9/classes.kec --class-dictionary human.kec -o again -t 8
```

- It never changes. Files know which dictionary they need by a hash and refuse another. **Keep it: files made with it cannot be read
  without it.**
- Twenty to fifty samples of different tissues are enough. It helps for many separate files. If the samples end up in one merged file,
  they share their classes there anyway.
- `classes merge --class-dictionary human.kec` makes a file that does not need the dictionary any more. With `--keep-dictionary`
  the merged file still refers to it.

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
| Airway | 21 million | 2.81 MB | 5.87 s | 6.07 s | 4.47 s | 2.09 s | 15.3 s |

Merging the 43 files takes 3 s. Merging 2,064 files that use a dictionary (the 43 tables and copies with half of their reads) took
27 s and 1.5 GB of memory. Memory grows with the number of different classes, not of samples: about 40 to 80 bytes for each. Adding one
sample to that file took 0.24 s, reading one from it 0.3 s.

## Safety

- An addition never changes what is in a file. If it is interrupted, the file still has all earlier samples, and the next addition
  continues from there. Only one process can add at a time, on file systems with locks.
- Every part has a checksum. Damaged files are refused.
- The names and lengths of all transcripts and k are compared by a hash: classes of another index are refused.

## Rust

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
