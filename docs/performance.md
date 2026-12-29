# Performance

All measurements of whole commands against other tools. The [README](../README.md#performance) has a selection, the
[benchmark guide](benchmarks.md) tells how to repeat them, and the [class file guide](class-files.md#size-and-speed) has sizes and times
of class files.

- [Compared with original kallisto](#comparison-with-original-kallisto)
- [Compared with Salmon and piscem](#full-quantification-compared-with-other-tools)
- [Index construction](#index-construction)

## Comparison with original kallisto

Compared with original **kallisto 0.52.0**, using the same prepared reads and original-built
indexes. Times below are **kallistors / original** in seconds; RSS is peak memory usage.
Bulk timings cover the full quantification command, including loading and output.
PBMC includes the same downstream bustools matrix pipeline. The rows with bootstraps are from
kallistors 0.10.0 ([individual runs](bootstrap-0.10.0-results.json)), all other kallistors times from 0.8.1
([individual runs](quantification-0.8.1-results.json)). The kallisto times for GENCODE at 8 threads without bootstraps
were measured with 0.8.0, the others with 0.6.0, all on the same machine.

| Workload | 1 thread, s · current / original | 8 threads, s · current / original | 1-thread time ratio | 8-thread time ratio · original/current | 8-thread peak RSS, GiB · current / original |
| --- | --- | --- | --- | --- | --- |
| Muscle · PE | 21.86 / 101.37 | 1.94 / 41.26 | 4.64× | 21.27× | 1.72 / 2.55 |
| Muscle · SE | 12.03 / 164.56 | 1.29 / 49.14 | 13.68× | 38.09× | 1.75 / 2.51 |
| Muscle · PE · 30 bootstraps | 24.78 / 879.61 | 2.67 / 303.66 | 35.50× | 113.7× | 1.71 / 3.13 |
| Muscle · SE · 30 bootstraps | 15.77 / 934.42 | 2.07 / 313.83 | 59.25× | 151.6× | 1.74 / 3.09 |
| Airway · PE | 70.53 / 315.29 | 5.82 / 165.89 | 4.47× | 28.50× | 1.92 / 2.83 |
| Airway · SE | 41.45 / 1011.02 | 4.00 / 223.40 | 24.39× | 55.85× | 1.99 / 2.80 |
| Fibroblast · PE | 139.74 / 536.59 | 8.53 / 189.75 | 3.84× | 22.25× | 1.94 / 2.79 |
| Fibroblast · SE | 75.96 / 1267.38 | 5.05 / 243.94 | 16.68× | 48.30× | 2.00 / 2.72 |
| TT-seq · mature + nascent · PE | 112.85 / 343.07 | 9.34 / 97.17 | 3.04× | 10.40× | 8.86 / 16.09 |
| TT-seq · mature + nascent · SE | 69.45 / 344.16 | 6.43 / 96.04 | 4.96× | 14.94× | 9.70 / 16.00 |
| PBMC · FASTQ to matrix | 142.46 / 940.30 | 29.73 / 182.37 | 6.60× | 6.13× | 2.03 / 2.59 |

Counts for each transcript group (EC) match in every ordinary bulk condition. Full PBMC BUS
counts and corrected gene/UMI matrices also match exactly. Abundance estimates can still
differ because of fragment sampling and statistical models. Matching output does not establish
biological accuracy. Timings depend on the workload, hardware and build settings.

The [full original-kallisto comparison](kallisto-comparison-results.md) includes all
datasets, simulation accuracy, bootstrap modes, individual timings, CPU/RSS and numerical
agreement. Completed [sequence-bias results](kallisto-comparison-results.md#completed-sequence-bias-observations)
have their own section because the abundance estimates differ materially; their timing ratios
are excluded from the table above. See the [benchmark guide](benchmarks.md) for preparation
and methodology, and the [0.10.0 notes](releases/0.10.0.md) for release changes.

## Full quantification compared with other tools

Latest available measurements on the same Apple Silicon machine, using matched prepared
reads and reference target sets. Read results use one warmup and
the median of three runs. Ratios are **comparator time / kallistors time**; above 1 means
kallistors finished sooner. Peak RSS is shown as **kallistors / comparator** in GiB.

kallistors is **version 0.8.1** in all rows. Later versions do not change the results or speed of `quant`
without bootstraps, `bus` and `index`, so these times were not measured again. Salmon, piscem and
alevin-fry were measured earlier, with kallistors 0.6.0 on the same machine, and were not rerun.

GENCODE quantification ranges cover the muscle and fibroblast libraries; mature-plus-nascent
quantification uses TT-seq. PE means paired-end; SE uses R1 only. Each row includes the complete
quantification or FASTQ-to-matrix workflow.

| Workload | Reference | Comparator | Time ratio · 1 thread | Time ratio · 8 threads | 8-thread peak RSS, GiB · current/comparator |
| --- | --- | --- | --- | --- | --- |
| PE quantification | GENCODE v50 | Salmon 2.8.0 sketch | 3.16–3.54× | 7.88–9.72× | 1.72–1.94 / 1.03–1.39 |
| PE quantification | GENCODE v50 | Salmon 2.8.0 selective alignment | 7.18–9.74× | 19.25–20.67× | 1.72–1.94 / 2.49–2.59 |
| PE quantification | GENCODE v50 | piscem 0.23.0 + piscem-infer 0.7.0 | 2.18–2.48× | 10.26–11.82× | 1.72–1.94 / 0.76–0.79 |
| SE quantification | GENCODE v50 | Salmon 2.8.0 sketch | 3.03–4.13× | 7.88–8.93× | 1.75–2.00 / 1.00–1.09 |
| SE quantification | GENCODE v50 | Salmon 2.8.0 selective alignment | 8.61–12.21× | 20.42–23.26× | 1.75–2.00 / 2.42–2.51 |
| SE quantification | GENCODE v50 | piscem 0.23.0 + piscem-infer 0.7.0 | 2.03–2.87× | 13.15–15.19× | 1.75–2.00 / 0.75–0.77 |
| PE quantification | Mature + nascent | Salmon 2.8.0 sketch | 2.43× | 5.12× | 8.86 / 3.30 |
| PE quantification | Mature + nascent | Salmon 2.8.0 selective alignment | 7.04× | 14.08× | 8.86 / 5.61 |
| PE quantification | Mature + nascent | piscem 0.23.0 + piscem-infer 0.7.0 | 1.79× | 4.89× | 8.86 / 3.22 |
| SE quantification | Mature + nascent | Salmon 2.8.0 sketch | 2.17× | 4.22× | 9.70 / 3.26 |
| SE quantification | Mature + nascent | Salmon 2.8.0 selective alignment | 9.30× | 18.24× | 9.70 / 5.57 |
| SE quantification | Mature + nascent | piscem 0.23.0 + piscem-infer 0.7.0 | 1.60× | 5.18× | 9.70 / 3.19 |
| PBMC FASTQ to matrix | GENCODE v50 | piscem 0.23.0 + alevin-fry 0.18.3 | — | 3.62× | 2.03 / 0.76 |

Full quantification includes mapping and native abundance inference/output. Salmon selective
alignment uses the transcript-only reference without genomic decoys; piscem bulk quantification
includes piscem-infer. PBMC matrix processing includes bustools for kallistors and alevin-fry
for piscem; the complete alevin-fry pipeline was measured at eight threads only.
Mapping policies, inference models and native outputs differ across tools.

See the [full Salmon/piscem comparison](salmon-piscem-results.md#full-quantification) for
individual datasets, CPU/memory measurements, settings and reproducibility records of 0.6.0.
Mapping-only results have separate tables in the
[Fulgor/Themisto report](mapping-comparison-results.md#mapping-command-medians) and the
[Salmon/piscem report](salmon-piscem-results.md#native-mapping).

## Index construction

Direct comparison of completed index construction on the same Apple Silicon machine,
using the same transcript target sets and eight requested threads. **Build-time ratio = tool
time / kallistors time**; for example, 4× means kallistors built the index four times faster.
Every successful entry is the median of three builds after one warmup.

| Reference | Tool | Build time, s | Build-time ratio | Peak RSS, GiB | Index size, GiB |
| --- | --- | ---: | ---: | ---: | ---: |
| GENCODE v50 | kallistors 0.8.1, with lookup tables | 12.72 | 1.00× | 4.97 | 1.23 + 1.14 |
| GENCODE v50 | kallistors 0.8.1, `--no-tables` | 10.98 | 0.86× | 5.22 | 1.23 |
| GENCODE v50 | kallisto 0.52.0 | 121.49 | 9.55× | 7.69 | 1.19 |
| GENCODE v50 | Salmon 2.8.0 | 52.18 | 4.10× | 10.11 | 1.96 |
| GENCODE v50 | piscem 0.23.0 | 47.12 | 3.70× | 5.14 | 0.57 |
| GENCODE v50 | Fulgor 4.2.0 | 46.28 | 3.64× | 14.15 | 0.35 |
| GENCODE v50 | Themisto 3.2.2 | 201.08 | 15.81× | 8.97 | 0.48 |
| Mature + nascent | kallistors 0.8.1, with lookup tables | 125.31 | 1.00× | 18.80 | 5.94 + 8.34 |
| Mature + nascent | kallistors 0.8.1, `--no-tables` | 98.30 | 0.78× | 18.78 | 5.94 |
| Mature + nascent | kallisto 0.52.0 | 907.84 | 7.24× | 20.15 | 6.13 |
| Mature + nascent | Salmon 2.8.0 | 255.78 | 2.04× | 15.42 | 5.31 |
| Mature + nascent | piscem 0.23.0 | 240.47 | 1.92× | 11.94 | 3.08 |
| Mature + nascent | Fulgor 4.2.0 | Unavailable | — | — | — |
| Mature + nascent | Themisto 3.2.2 | 1504.83 | 12.01× | 12.37 | 3.23 |

The lookup tables add disk space and speed up `quant` and `bus`. The other tools were measured with
kallistors 0.6.0. Times exclude downloads, reference preparation and tool compilation; index sizes cover the
saved indexes. All completed runs are retained, including background-activity flags.
Fulgor's nascent build failed.
See the [original build details](kallisto-comparison-results.md#index-construction),
[Salmon/piscem build details](salmon-piscem-results.md#index-construction), and
[Fulgor/Themisto setup details](mapping-comparison-results.md#setup-at-eight-requested-threads).
