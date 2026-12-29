# Bootstrap samples

Reads often fit several transcripts, and how they are split between similar isoforms can be very uncertain. Bootstrap samples show how uncertain:
the reads are drawn again at random, the abundances are estimated again, and this is repeated. The more the values of a transcript vary, the
less its estimate can be trusted. Tools for differential expression of transcripts, such as edgeR and sleuth, use this.

## Request samples

```bash
kallistors quant -i transcripts.idx -o sample1 -t 8 -b 50 --seed 42 reads_1.fq.gz reads_2.fq.gz
```

- **How many:** with several replicates per group, 30 to 50 are usually enough to estimate the uncertainty of each transcript, because edgeR combines
  them over all replicates. Use 100 for quantiles or single libraries.
- **Time:** 50 samples add 1 to 15 seconds for human libraries with 8 threads on an Apple M5. Libraries in which many genes share reads take longer.
- **More later:** with a [class file](class-files.md) you can compute them without mapping the reads again.

### Same seed, same samples

A sample depends on the counts, effective lengths, seed and its number only. The number of threads for the estimates does not matter, and neither does the number of samples: the first 20 of
`-b 100` are those of `-b 20`. You can start with a few and compute more later without a change to the first.

Paired-end reads mapped with different numbers of threads can have slightly different effective lengths, which also changes bootstrap samples. Set
[`--fragment-length-threads`](fragment_length_sampling.md#choose-a-setting) if that matters.

Values are not the same as those of kallisto, of kallistors before 0.10, or, by small amounts, of 0.10. In version 0.10, a sample could
depend slightly on how many were requested.

## Output

| Option | Written | Use |
| --- | --- | --- |
| default | `/bootstrap/bs0`, `bs1`, ... in `abundance.h5`, one vector for each sample | sleuth, edgeR, tximport and other tools for kallisto output |
| `--bootstrap-matrix` | One matrix in `abundance.h5` | Your own scripts, archives |
| `--plaintext` | `bs_abundance_0.tsv`, ... and no HDF5 file | Text tools. Much larger |

### Read samples for edgeR

```r
library(edgeR)
paths <- c("sample1", "sample2", "sample3", "sample4")
s <- catchKallisto(paths)                              # reads abundance.h5 of each directory
y <- DGEList(s$counts / s$annotation$Overdispersion, genes = s$annotation)
```

Dividing by the overdispersion takes the uncertainty from the split between transcripts out of the counts. In our
[simulations](releases/0.10.0.md#differential-expression-in-simulations), 3 to 5% of the transcripts found at a false discovery rate of 5% were
false, with fewer than 5% in all six simulated data sets.

## Compact matrix

`--bootstrap-matrix` stores samples in less than half of the space:

| `abundance.h5` with `-b 100` | Vectors (default) | `--bootstrap-matrix` |
| --- | ---: | ---: |
| Airway library, 277,101 expressed transcripts | 150 MB | 64 MB |
| Muscle library | 100 MB | 44 MB |

**Tools for kallisto output do not find samples in this layout**, which is why it is not the default. Convert the file, as shown below, if you need them later.

The rest of the file is the same as without the option. Instead of `/bootstrap`, it has:

| Dataset | Type and size | Content |
| --- | --- | --- |
| `/bootstrap_matrix/est_counts` | 32-bit float, transcripts × samples | Estimated counts. Column `i` is `/bootstrap/bs<i>` of the default layout |
| `/bootstrap_matrix/transcripts` | 32-bit integer, transcripts | For each row, the place of its transcript in `/aux/ids` and `/est_counts`, counted from 0, rising |

Rows are transcripts with a count above zero in at least one sample. All others are zero in every sample. Counts are rounded to 17 significant binary digits, a relative
error below 1e-5. That is far less than the 1% at which the estimates stop to change. Compression is DEFLATE with byte shuffling, which every HDF5
library reads. The number of samples is in `/aux/num_bootstrap`, as usual.

### Python

```python
import h5py
import numpy as np

with h5py.File("sample1/abundance.h5") as f:
    names = f["aux/ids"][:].astype(str)
    rows = f["bootstrap_matrix/transcripts"][:]
    draws = f["bootstrap_matrix/est_counts"][:]        # expressed transcripts x samples

# Standard deviation of each expressed transcript
for name, sd in zip(names[rows][:5], draws.std(axis=1, ddof=1)):
    print(name, sd)

# All transcripts, if necessary
full = np.zeros((len(names), draws.shape[1]), np.float32)
full[rows] = draws
```

### R

R shows the dimensions of HDF5 files in reverse: samples are rows here.

```r
library(rhdf5)
file <- "sample1/abundance.h5"
names <- h5read(file, "aux/ids")
rows <- h5read(file, "bootstrap_matrix/transcripts") + 1   # R counts from 1
draws <- t(h5read(file, "bootstrap_matrix/est_counts"))    # expressed transcripts x samples
rownames(draws) <- names[rows]
head(apply(draws, 1, sd))
```

### Convert to the usual layout

This makes a file that sleuth, edgeR and others read:

```python
import h5py
import numpy as np

def convert(source, target):
    with h5py.File(source) as old, h5py.File(target, "w") as new:
        for name in old:
            if name != "bootstrap_matrix":
                old.copy(name, new)
        rows = old["bootstrap_matrix/transcripts"][:]
        draws = old["bootstrap_matrix/est_counts"][:]
        samples = new.require_group("bootstrap")
        for i in range(draws.shape[1]):
            values = np.zeros(old["est_counts"].size)
            values[rows] = draws[:, i]
            samples.create_dataset(f"bs{i}", data=values, compression="gzip", compression_opts=1, shuffle=True)

convert("sample1/abundance.h5", "converted/abundance.h5")
```

## Hand samples to another program

Large collections do not need stored bootstrap samples. Keep the [class files](class-files.md) and compute samples when a statistic needs them: the same
file and seed always give the same samples.

**Rust programs** get them in memory, and nothing is written. [draws_from_classes.rs](../crates/kallistors/examples/draws_from_classes.rs) is a complete example. It
opens a class file, estimates the counts and passes on 16 samples at a time:

```rust,ignore
let (info, stored) = file.sample(name, None)?;
// ... `input`, `options` and `histogram` from these two, see the example
let result = em_quantify_grouped(&input, lengths, histogram.as_deref(), options, threads)?;
for first in (0..samples).step_by(16) {
    let part = BootstrapOptions { first, samples: 16.min(samples - first), seed: 42, ..Default::default() };
    let draws = bootstrap_counts_grouped(&input, &result.eff_lengths, part, options, threads)?;
    statistic.add(&draws); // one vector of estimated counts for each sample
}
```

- `BootstrapOptions::first` is the number of the first sample to compute. Samples 16 to 31 are the same whether they are computed alone or as part of 100, so that parts can be used and
  forgotten one after another. All 100 at once take about 540 MB with GENCODE v50, 16 take 86 MB.
- Use multiples of 16: as many samples run side by side in vector registers.
- Values are identical to those that `quant --from-classes -b` writes with the same seed.
- With 8 threads on an Apple M5, the example takes 2.3 s for the muscle library with 50 samples and 15 s for airway, with 0.3 and 0.8 GiB of memory.

Methods that work on counts, such as DESeq2, do not use bootstrap samples themselves. One way to use them is to divide the counts of each transcript by its overdispersion, as shown for edgeR above.

**Python and R** programs can read a temporary file: write it with `--bootstrap-matrix`, read it, and delete it.

## How samples are computed

1. Reads are drawn from the equivalence classes in proportion to their counts, as many as in the library.
2. The EM starts from a random split of the reads. Transcripts that the reads cannot tell apart therefore vary strongly between samples, as they
   should. If it started from equal abundances, as in kallisto, they would get nearly the same split every time and look certain.
3. Several samples run side by side in vector registers, in single precision. Each group of transcripts that share reads stops when it has converged, with the
   same criterion as kallisto.

See the [0.10.0 notes](releases/0.10.0.md#how-samples-are-computed-now) for precision and simulations. `--classic` computes samples as kallistors did
before 0.10, from equal abundances and in double precision, which takes many times longer.
