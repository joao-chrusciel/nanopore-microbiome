# Tests

This folder holds the data for the stub test, which checks that the eight steps of the pipeline connect, and this page records what each test covers, the situations tested by hand and the checks made on real data, so a contributor can repeat them after a change and a user can see what has and has not been verified.

## Contents

- `data/raw/test_run/`: placeholder POD5 files in MinKNOW's barcode folders.
- `data/samplesheet_test.csv`: two samples of one run, with a `group` column, so the stub run also writes the study design files.
- `data/databases/`: empty placeholder files with the names the preprocessing, profiling, mags and function steps look for (host index, Kraken2, sylph, CheckM2, GTDB-Tk, KOfam).
- `results/`: written by the stub run and ignored by git.

## Stub test

The stub test runs every step with the `test` profile and `-stub-run`, which replaces each tool with a placeholder command that writes empty or minimal files, so it needs no containers, GPU, databases or sequencing data and finishes in seconds:

```sh
nextflow lint src/
nextflow run src/main.nf -profile test -stub-run --step databases --databases_root tests/results/databases --databases dorado_models,kraken2,sylph,host,checkm2,gtdbtk,kofam
nextflow run src/main.nf -profile test -stub-run --step basecalling
nextflow run src/main.nf -profile test -stub-run --step preprocessing
nextflow run src/main.nf -profile test -stub-run --step profiling
nextflow run src/main.nf -profile test -stub-run --step study
nextflow run src/main.nf -profile test -stub-run --step mags
```

Coverage: the wiring between processes and steps, the names and folders of the published files (119 files in all), the samplesheet checks, the sample lists that profiling and study take from the read accounting, the study design files and the owner-only permission of the files written from reads before host depletion (`restrict_host_reads`). Seven reporting processes (BARCODE_REPORT, CROSS_SAMPLE_DUPLICATES, READ_ACCOUNTING, MAG_TABLES, FUNCTION_TABLES, COMMON_THRESHOLDS and METHYLATION_TABLES) have no placeholder and run their real code on the placeholder files, with the `awk`, `sort`, `join` and `python3` installed on the machine.

Limits: the stub test does not run Dorado, Hostile, Kraken2, sylph, metaMDBG or any other tool, so it says nothing about results, speed or memory.

Nextflow releases: the lint and the stub steps passed on Nextflow 26.10.7 and 26.10.8 for the first five steps and on 26.10.7 for the mags, function and methylation steps, under the strict syntax parser (the default since 26.10) and under the older parser (`NXF_SYNTAX_PARSER=v1`). Run the eight commands once as they are and once more with `NXF_SYNTAX_PARSER=v1` after a change that touches directives or closures; both runs should publish the same files under `tests/results/`.

## Situations tested by hand

These situations fall outside the stub test, so they were run by hand:

| Situation | Expected behaviour |
|---|---|
| A second databases launch with the files already present | The files are skipped and listed as `Already in <databases_root>, not downloaded again` |
| An unknown group in `--databases` | The run stops before any download |
| A samplesheet barcode without a BAM | A warning, status `missing` in `barcode_counts.tsv`, and the sample is left out if none of its barcodes has a BAM |
| A run with no barcode of the samplesheet among its BAMs | Preprocessing stops and lists the barcodes it found |
| A samplesheet with a byte order mark and Windows line breaks | Read as a plain samplesheet |
| An invalid barcode format in the samplesheet | The run stops naming the barcode |
| A clean FASTQ of a sample no longer in the read accounting table | Profiling ignores it with a warning |
| The study design check on five designs (balanced, fully confounded, a group in a single run, a single run, unbalanced but not confounded) | No warning for the balanced and the unbalanced designs, one warning for full confounding, one warning per group in a single run and per run missing a group, and a note that the check is skipped for a single run |
| `results_root` given on the command line, in a `-params-file`, in a `-c` file or left to the `test` profile, under both parsers (`-preview`, databases step) | The trace, report and timeline follow `results_root` in every case except the `-c` file, where they stay in the folder of the profile and `main.nf` warns with both folders |

## Checks on real data

The basecalling step and DEMUX were run on one batch of 100 POD5 files (5.85 GB) from an R10.4.1 rapid barcoding run (SQK-RBK114-24), chosen because the batch spans two MinKNOW runs of the same library, a first loading and a reload:

- The per-barcode BAMs written by DEMUX hold the same number of reads as the batch BAM, and the reads of the barcode folders of the live basecalling went back mostly to the same barcodes.
- Before the DEMUX header fix, six of the 24 barcode BAMs declared only the read group of the first MinKNOW run, while the reads of the second run pointed to read groups missing from the header; after the fix, every read group used by a read is declared, with the same number of reads per read group.
- Speed and memory of that run are given under [Compute resources](../README.md#compute-resources) in the README.

The mags, function and methylation steps were run on public data, a human stool sequenced by ONT (`zymo_fecal_2025.05` in the ONT open data, HAC basecalling), cut into samples of 0.5 to 1.4 Gb:

- **Assembly:** metaMDBG and myloasm on the 1.4 Gb sample, compared with the 82 near-complete genomes of the full-depth assembly ([`pipeline_notes.md`](../docs/pipeline_notes.md#assembly)).
- **Read identity filter:** 100,000 reads aligned to the same genomes, which set `mag_min_read_identity` at 90% ([`pipeline_notes.md`](../docs/pipeline_notes.md#mag_abundance)).
- **Dereplication and RNA genes:** galah grouped six genomes and one duplicate into six clusters, and barrnap and tRNAscan-SE gave the counts expected for a complete genome.
- **Mags step from end to end:** two samples with 184,348 and 240,289 reads went from the clean FASTQ files to the final tables, with two exceptions to the real configuration. CheckM2 was replaced by a small script that invents the completeness from the size of the bin, because its database could not be downloaded there, and SemiBin2 trained for 3 rounds in place of 15, to shorten the test. Hence this run checks the connections between the tools and not the quality of the genomes. The 80 bins gave 19 genomes, the contigs of `contig_to_mag.tsv` were the same as those of the genome files, the abundances of each sample added up to 100%, and SemiBin2 used 7.0 GB of memory at most.
- **Function step:** the complete step ran on 100,000 of these reads in two samples, with a small set of protein profiles in the place of KOfam. About 71% of the reads aligned to the contigs, and the 16 single-copy ribosomal proteins gave between 0.76 and 1.26 copies per genome, where 1 is expected.
- **Methylation step:** the complete step ran on 6,260 of these reads, which belong to two genomes and were split into two samples. The genome with 8x of coverage gave four motifs (`GGAAAC` and `GAAGG` with 6mA, `GCWGC` with 5mC, `AAGCTT` with 4mC), and the percentage of each motif differed by less than 1 point between the two samples, as expected for reads of the same stool. The genome with 2x gave no motif, because most of its positions do not reach the 5 readings that the search asks for.

These samples come from one person, so they do not show how the co-assembly behaves with strains of different people. None of the three steps has run yet on the samples of a study, and CheckM2, GTDB-Tk and KofamScan have been tested only for their commands and output format, not with their reference data.

A benchmark on a public mock community of known composition, sequenced on R10.4.1 flow cells, is planned and will be documented here together with its configuration and Nextflow reports.
