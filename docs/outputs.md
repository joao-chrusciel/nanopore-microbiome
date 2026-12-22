# Outputs and data dictionary

This file describes every file that `nanopore-microbiome` v0.1.0 writes, where it lands and what each column means. We wrote it as a codebook (a data dictionary for every table), so that a researcher who did not run the pipeline can open any output and interpret it using only this file. How to run the steps is in the [README](../README.md), the reasons behind each module are in [`pipeline_notes.md`](pipeline_notes.md), and the procedures are glossed one by one in [`methods_glossary.md`](methods_glossary.md).

The pipeline starts from the raw signal that an Oxford Nanopore Technologies (ONT) sequencer writes to POD5 files (ONT's raw signal format) and ends with tables of read counts per bacterial taxon for each sample. It runs in eight steps chosen with `--step` (`databases`, `basecalling`, `preprocessing`, `profiling`, `study`, `mags`, `function` and `methylation`), and the sections below follow that order, so any number in a table can be traced back to the step that produced it.

The pipeline has not yet run end to end on real data, so its tables have only been produced by the stub test, a run in which each tool is replaced by a placeholder command that writes empty files, or files with only a header and at most a few made-up rows (the three processes that build our own tables, `barcode_counts.tsv`, `cross_sample_duplicates.tsv` and `read_accounting.tsv`, are the exception, running their real code on those placeholders), and by a set of scenario tests of single checks, such as a stale FASTQ left by an earlier execution or a samplesheet barcode with no basecalling output. Hence the column lists below come from reading the code, not from real output. The few points we could not confirm this way are collected in [Facts to confirm on the first real run](#facts-to-confirm-on-the-first-real-run).

## Contents

1. [Conventions](#conventions)
1. [Files with human reads](#files-with-human-reads)
1. [Directory layout](#directory-layout)
1. [Basecalling outputs](#basecalling-outputs)
1. [Preprocessing outputs](#preprocessing-outputs)
1. [Profiling outputs](#profiling-outputs)
1. [Study outputs](#study-outputs)
1. [MAG outputs](#mag-outputs)
1. [Function outputs](#function-outputs)
1. [Methylation outputs](#methylation-outputs)
1. [Pipeline information](#pipeline-information)
1. [Database manifest](#database-manifest)
1. [Table for each analysis](#table-for-each-analysis)
1. [Reading the taxonomy: known traps](#reading-the-taxonomy-known-traps)
1. [Facts to confirm on the first real run](#facts-to-confirm-on-the-first-real-run)

## Conventions

### Placeholders in paths

| Placeholder | Meaning | Default or example |
|---|---|---|
| `<results_root>` | `--results_root` | `results/` at the repository root |
| `<databases_root>` | `--databases_root` | `databases/` at the repository root |
| `<run_id>` | `--run_id`: one library loading on one flow cell, or one flow cell with its reloads merged, as the user prefers | `run01` |
| `<project_name>` | `--project_name` | `microbiome` (the parameter files set `human_stool`, `mouse_stool` or `cell_culture`) |
| `<sample_id>` | the `sample_id` column of the samplesheet | `S001` |
| `<chunk_id>` | the name of one chunk (one basecalling batch): the folder name and the file name (without extension) of the first POD5 file in the chunk, joined by `_` | `barcode01_test_pass_barcode01_0` (from the test data) |
| `<barcode>` | the label of a barcode (the short DNA tag attached to each sample's DNA so that several samples, up to 24 with the default kit SQK-RBK114-24, can share one flow cell), as written by dorado | `barcode01` or `unclassified` |
| `<timestamp>` | date and time at which that execution started, as `yyyy-MM-dd_HH-mm-ss` | `2026-10-26_14-26-30` |

### Formats, units and missing values

Most tables are TSV files (tab-separated values: plain text, one row per line, columns separated by a tab), which open in R with `read.delim()` and in a spreadsheet as text. The first row is a header with the column names, except in three file types that have none: the per-sample metrics files, the Kraken2 report and the Kraken2 per-read table. Their columns are described by position below.

Unless a column says otherwise, read counts are whole numbers of reads, lengths and bases are in base pairs (bp), and percentages run from 0 to 100 (not from 0 to 1). The one exception is Hostile's `reads_removed_proportion`, which is a fraction. Quality scores are on the Phred scale, where Q = -10 log10(probability that a base is wrong), so Q10 means about one expected error in 10 bases and Q20 one in 100. In the metrics files and `read_accounting.tsv`, a value the pipeline could not compute (for example a percentage with a zero denominator, or a metric missing for a sample) is written as `NA`. The relative tables and `pct_reads` in `barcode_counts.tsv` write 0 instead.

Reads appear in two formats throughout, BAM wherever the methylation tags have to be kept and FASTQ for the profilers. A BAM file (Binary Alignment Map) is a compressed binary file of reads; ours are unaligned BAM files, which store each read's sequence, per-base qualities and tags (including the methylation calls) without any alignment. A FASTQ file is plain text with each read's sequence and per-base qualities only, so it cannot carry the methylation tags. We keep both because the tags matter for later methylation work, while the profilers read FASTQ.

### Samples and pseudo-samples

Every per-sample file is named after the `sample_id` in the samplesheet (columns `run_id,barcode,sample_id`, plus an optional `group` that only the study step reads). Barcode numbers repeat across flow cells, so the samplesheet identifies a sample by its run and barcode together, never by the barcode alone. Several barcodes may point to one sample, in which case their reads are merged before anything else. With `--keep_unclassified true`, the reads without a recognized barcode are processed as an extra pseudo-sample called `<run_id>_unclassified`; it then appears in every table, from read accounting to the species counts, and has to be removed before any statistics on samples.

### Publishing and reruns

Files are copied out of Nextflow's working directory (`work/`) into the folders below (`--publish_mode copy`); the `slurm` profile hard-links them instead (`link`), saving disk space. Every publish overwrites a file with the same name, but nothing deletes files that a new execution no longer produces, so an old file can stay next to the new ones (for example, the FASTQ of a sample since renamed in the samplesheet).

For this reason, the profiling and study steps do not read every file they find. They take `<run_id>/preprocessing/reports/read_accounting.tsv` as the sample manifest (the list of samples of a run), and this table is built from the outputs of the latest preprocessing execution itself, not from the published folders, so it lists exactly the samples that execution processed. A FASTQ, metrics file, seqkit, Hostile or NanoPlot file, Kraken2 report or `.sylphmpa` of any other sample is ignored, with a warning that names the samples. Two further rules follow from the manifest: a sample with `clean_reads` 0 is not profiled (also with a warning, see [Clean BAM and FASTQ](#clean-bam-and-fastq)), and a sample with clean reads but no clean FASTQ stops profiling with an error. Without the manifest, that is, before preprocessing has run for that `run_id`, both steps stop.

The manifest decides which samples are read, not whether a file is newer than the latest preprocessing execution. Hence, after rerunning preprocessing, profiling should be rerun before the study step, and the old Kraken2, sylph and NanoPlot files of a sample that now has zero clean reads should be removed by hand: no new execution rewrites them, and since the sample is still in the manifest, they are still read.

Files ending in `_mqc.tsv` are copies of the table of the same name with a few header lines starting with `#`, which MultiQC (the tool that assembles the quality report) reads as instructions. For analysis, use the plain `.tsv`.

## Files with human reads

Human stool, like any sample of human origin, carries DNA of the participant, so every file that holds read sequences from before host depletion contains human genetic data, which is personal data under data protection laws (for example the GDPR in the European Union or the LGPD in Brazil). Whether such files may be kept at all, where, for how long and by whom they may be read, and whether the optional second host pass is needed, follow the ethics approval of each study (see [Data protection](../README.md#data-protection)); the pipeline publishes the merged raw BAM only on request (`--publish_raw_bam true`), restricts the permissions of these files (below) and offers the Deacon second pass as an option.

| File | Human reads | Notes |
|---|---|---|
| POD5 input under `<data_root>/raw/<run_id>/` | **Yes** | Input, not output; listed for completeness |
| `<run_id>/basecalling/bam/*.bam` | **Yes** | Every read of the run, every barcode, before any filtering other than dorado's Q9 cut (`--qscore_thresh`) |
| `<run_id>/preprocessing/bam_raw/*.raw.bam` | **Yes** | Written only with `--publish_raw_bam true` (default `false`) |
| Nextflow `work/` folder | **Yes** | Keeps the undemultiplexed BAM of each chunk, the per-barcode chunk BAMs (which `basecalling/bam/` holds as copies or, with `link`, as hard links) and the deduplicated BAM of each sample (`<sample_id>.raw.bam`) until it is cleaned; a failed host-depletion task also leaves its temporary FASTQ of all reads there |
| `<run_id>/basecalling/summaries/*_summary.tsv` | No sequences | Read IDs, lengths, qualities and barcodes only |
| `<run_id>/preprocessing/bam_clean/*.clean.bam` | Host-depleted | Shareable read-level output, subject to the data protection plan of the study |
| `<run_id>/preprocessing/fastq_clean/*.fastq.gz` | Host-depleted | Same reads as the clean BAM |
| Everything else under `<run_id>/preprocessing/`, `<run_id>/profiling/` and `study_<project_name>/` | No sequences | Counts, statistics and read IDs computed from host-depleted reads, except `barcode_counts.tsv`, `cross_sample_duplicates.tsv` (read IDs taken before host depletion), the `metrics_1_dedup`, `metrics_2_raw` and `metrics_3_host` files, `<sample_id>.raw.seqkit.tsv`, the Hostile and Deacon JSON files and columns 2 to 16 of `read_accounting.tsv`, which describe reads from before host depletion without containing their sequences |

Host-depleted means that the reads a human reference recognized were removed, not that no human DNA is left. The paper describing Hostile (the tool that removes human reads) measured 0.038% of human ONT reads surviving this kind of depletion (in one real sample), and the UHGG (Unified Human Gastrointestinal Genome) database used for profiling has no human taxon, so the pipeline cannot measure what remains. In other words, the clean files are the only read-level outputs that can be shared, but sharing them still follows the data protection plan of the study rather than being automatic.

In every profile, `--restrict_host_reads` (default `true`) also limits who can open the files written before host depletion. The four processes that write those reads to disk (`BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION`, the last one as a temporary FASTQ of every read of the sample) run with `umask 077` (a shell setting that makes every new file private to its owner), so what they write can be read only by the user who ran the pipeline: their files in `work/` and, among the published outputs, the chunk BAMs and summaries in `basecalling/`, `bam_raw/`, the `metrics_1_dedup` and `metrics_3_host` files and the Hostile and Deacon JSON files. The published files keep that mode with either publish mode: with `link` (the default of the `slurm` profile) they are the same files, and with `copy` the copies keep the mode, as the stub run shows (`-rw-------`). The processes that compute the read statistics before filtering (`READ_STATS_RAW`) and write the clean reads (`FILTER_READS`) also read the deduplicated BAM, but they write only statistics and host-depleted reads, so they run without this setting and their files, the clean BAM and FASTQ among them, keep the account's default permissions. The staged POD5 files, which the pipeline only reads, and the `databases` step are not affected either. Where the ethics approval of a study lets other accounts read these files, `--restrict_host_reads false` turns the restriction off.

## Directory layout

### Per-run results

Each run writes to its own folder, one subfolder per step. Folders marked as optional appear only when the parameter in parentheses is on.

```txt
<results_root>/
  <run_id>/
    basecalling/
      bam/<chunk_id>__<barcode>.bam                 per-barcode reads of each chunk (human reads)
      summaries/<chunk_id>_summary.tsv              one row per read of each chunk
    preprocessing/
      reports/
        barcode_counts.tsv
        barcode_counts_mqc.tsv
        cross_sample_duplicates.tsv
        read_accounting.tsv                         metrics 1 to 4
        read_accounting_mqc.tsv
      metrics/
        <sample_id>.metrics_1_dedup.tsv
        <sample_id>.metrics_2_raw.tsv
        <sample_id>.metrics_3_host.tsv
        <sample_id>.metrics_4_clean.tsv
      read_stats/
        <sample_id>.raw.seqkit.tsv
        <sample_id>.clean.seqkit.tsv
      host_depletion/
        <sample_id>.hostile.json
        <sample_id>.deacon.json                     optional (--host_deacon_name or --host_deacon_index set)
      bam_raw/<sample_id>.raw.bam                   optional (--publish_raw_bam true), human reads
      bam_clean/<sample_id>.clean.bam               host-depleted
      fastq_clean/<sample_id>.fastq.gz              host-depleted, none for a sample with 0 clean reads
      nanoplot/                                     optional (--enable_nanoplot true, the default)
        <sample_id>_NanoPlot-report.html
        <sample_id>_NanoStats.txt
    profiling/
      kraken2/
        <sample_id>.kreport
        <sample_id>.kraken2.tsv.gz
      metrics/<sample_id>.metrics_5_kraken2.tsv
      sylph/                                        optional (--enable_sylph true, the default)
        <sample_id>.sylph.tsv
        <sample_id>.sylphmpa
      tables/
        kraken2_all_ranks_counts_long.tsv           needs at least two samples
        kraken2_species_counts.tsv                  needs at least two samples
        kraken2_genus_counts.tsv                    needs at least two samples
        kraken2_family_counts.tsv                   needs at least two samples
        kraken2_species_relative_pct.tsv            needs at least two samples
        kraken2_genus_relative_pct.tsv              needs at least two samples
        kraken2_family_relative_pct.tsv             needs at least two samples
        kraken2_species_counts.biom                 needs at least two samples
        tables.log
        sylph_taxonomic_abundance.tsv               optional (--enable_sylph true)
        sylph_sequence_abundance.tsv                optional (--enable_sylph true)
      reports/
        read_accounting.tsv                         metrics 1 to 5
        read_accounting_mqc.tsv
      multiqc/
        multiqc_report.html
        multiqc_report_data/
```

Several intermediate products are never published and stay in `work/` until it is cleaned: the undemultiplexed BAM of each chunk, the merged and deduplicated BAM of each sample (unless `--publish_raw_bam true`), the list of all read IDs of each sample (`<sample_id>_read_ids.txt`, used for the cross-sample check) and the list of read IDs kept after host depletion (`<sample_id>.keep_ids.txt`). No host-depleted BAM is written between host depletion and the length and quality filter, because the clean BAM is cut from the deduplicated BAM in one pass (see [Clean BAM and FASTQ](#clean-bam-and-fastq)).

### Study results

The `study` step merges the per-run tables of the runs listed in `--study_runs` into one folder and, when it gets `--samplesheet`, records the study design next to them. It copies no per-sample file; those stay in each run folder.

```txt
<results_root>/
  study_<project_name>/
    tables/                                         same file names as <run_id>/profiling/tables/
      kraken2_all_ranks_counts_long.tsv
      kraken2_{species,genus,family}_counts.tsv
      kraken2_{species,genus,family}_relative_pct.tsv
      kraken2_species_counts.biom
      tables.log
      sylph_taxonomic_abundance.tsv                 optional (--enable_sylph true)
      sylph_sequence_abundance.tsv                  optional (--enable_sylph true)
    reports/
      read_accounting.tsv                           metrics 1 to 5, every manifest sample of every run
      read_accounting_mqc.tsv
    design/                                         only with --samplesheet
      samples.tsv
      design_table.tsv                              only with a group column in the samplesheet
      design_check.txt                              only with a group column in the samplesheet
```

The `mags` step reads the clean FASTQ files of the same runs and writes its own subfolder of the study, so the count tables above are never touched by it. The columns of each file are described under [MAG outputs](#mag-outputs).

```txt
<results_root>/
  study_<project_name>/
    mags/
      assembly/
        <sample_id>.contigs.fasta.gz                contigs of one sample
        <sample_id>.contigs.tsv                     length, coverage and circularity of each contig
        coassembly.contigs.{fasta.gz,tsv}           optional (--enable_coassembly true)
      genomes/<mag>.fa                              one representative genome per species
      taxonomy/
        gtdbtk_summary.tsv                          optional (--enable_gtdbtk true)
        gtdbtk.log                                  optional (--enable_gtdbtk true)
      tables/
        mags.tsv
        bins.tsv
        contig_to_mag.tsv
        mag_read_counts.tsv
        mag_relative_abundance_pct.tsv
        mag_mean_coverage.tsv
        mag_covered_fraction.tsv
      reports/
        assembly_summary.tsv
        mapping_summary.tsv
```

### Run records

Every execution of any step, `databases` included, adds three files named after the step and its start time, so nothing here is ever overwritten.

```txt
<results_root>/
  pipeline_info/
    <step>_report_<timestamp>.html
    <step>_timeline_<timestamp>.html
    <step>_trace_<timestamp>.txt
```

These three paths are set when the configuration is read, after the profile has been applied, so they follow `--results_root` wherever it is set: on the command line, in a `-params-file` or inside a profile. Hence the stub test (`-profile test`) writes them to `tests/results/pipeline_info/`, next to its other outputs.

### Databases

The `databases` step writes to `<databases_root>`, outside the results folder, because the same references serve every run. Names in angle brackets are parameters; with the defaults they are `human-gut_v3.0`, `gtdb-r232-c200-dbv2`, `GTDB_r232` and `human-t2t-hla-argos985`.

```txt
<databases_root>/
  db_manifest_<timestamp>.tsv                       one per execution that downloaded files
  dorado_models/
    <basecall_model>/                               e.g. dna_r10.4.1_e8.2_400bps_hac@v6.1.0
    <basecall_model>_<mod>/                         e.g. dna_r10.4.1_e8.2_400bps_hac@v6.1.0_6mA@v1
  kraken2/<kraken2_db_name>/
    hash.k2d
    opts.k2d
    taxo.k2d
    seqid2taxid.map
    taxonomy/names.dmp
    taxonomy/nodes.dmp
  sylph/<sylph_db_name>/<sylph_db_name>.syl2db
  sylph_taxonomy/<sylph_taxonomy>/gtdb_r232_metadata.tsv.gz
  host/<host_name>.fa.gz
  host/<host_name>.mmi
  deacon/<host_deacon_name>/<host_deacon_name>.k31w15.idx   optional (--host_deacon_name set)
```

A Kraken2 database distributed as one archive (catalog kind `kraken2_tar`, such as `pluspf_16_20260626`) is unpacked into `kraken2/<name>/` with whatever files the archive holds. The `.mmi` file is the minimap2 index that the pipeline builds locally from the host FASTA (`minimap2 -x map-ont`); it is not downloaded.

## Basecalling outputs

Basecalling turns the raw electrical signal into DNA letters on the GPU (graphics processing unit), with dorado 2.2.0 in batches of `--pod5_batch_size` POD5 files (100 by default), each batch being one chunk. The default model is HAC (high-accuracy) v6.1.0 with the modified-base models `4mC_5mC@v1` and `6mA@v1` (which call N4-methylcytosine, 5-methylcytosine and N6-methyladenine, the methylated forms of cytosine and adenine); SUP (super-accuracy) v5.2.0 remains an option (`--basecall_model`) at a higher GPU cost. Because dorado writes to standard output, it discards reads whose mean quality is below `--qscore_thresh` (Q9 by default) instead of keeping them in a "fail" folder, and with `--trim all` it cuts adapters, primers and barcodes off the read ends.

### Per-barcode chunk BAMs

**Path:** `<run_id>/basecalling/bam/<chunk_id>__<barcode>.bam` | **Contains human reads**

After basecalling, `dorado demux --no-classify` sorts each chunk's reads by the barcode that dorado assigned during basecalling, producing one BAM per barcode per chunk. The double underscore separates the chunk name from the barcode label, which is either `barcodeNN` or `unclassified` (reads whose barcode could not be recognized). A chunk has a file only for the barcodes that occurred in it. The label is taken from the name of the folder in which `dorado demux` wrote each file, never from other parts of its path, because the MinKNOW experiment and sample names in that path are free text and could themselves contain `barcode` or `unclassified`. The task stops with an error if one of those folders has any other name, or if demux wrote no BAM at all for the chunk (which can happen, for example, when no read of the chunk passed the Q9 cut).

Each file is an unaligned BAM with one record per read: the read ID, the sequence, the per-base qualities and dorado's tags. Two tags matter downstream: `qs`, the read's mean quality, which the length and quality filter uses later, and the `MM`/`ML` pair, which records which bases carry a modification (4mC, 5mC or 6mA) and with what probability. The `@RG` header lines name the basecalling and modified-base models, so every file keeps a record of how it was basecalled. Dorado 2.2.0 writes the read-group ID of these lines as `<MinKNOW run ID>_<model>_<barcode>`, or `<MinKNOW run ID>_<model>` for unclassified reads, and no step of the pipeline parses it. Each file's header carries the `@RG` lines of all the files `dorado demux` wrote for its barcode in the chunk, so a chunk that spans two MinKNOW runs keeps both read groups.

The same read can sit in more than one chunk, for instance when a `pod5_recovered` folder repeats reads or when the same POD5 files are staged twice with a different chunk layout. We leave these copies in place here and remove them in preprocessing. Basecalling can be run several times for the same `run_id` on different subsets of POD5 files (to save disk), and the chunks accumulate in this folder; preprocessing then merges everything it finds. Because each file name starts with the chunk name, two chunks with the same name would overwrite each other's BAMs. The basecalling step stops before starting when two chunks of the same execution would share a name, but it cannot see the chunks of an earlier execution, so a manual check of the POD5 file names is still needed before staging a second part (described under [`basecall`](pipeline_notes.md#basecall) in the pipeline notes).

### Basecalling summaries

**Path:** `<run_id>/basecalling/summaries/<chunk_id>_summary.tsv`. No sequences.

`dorado summary` writes one row per read of the chunk, before demultiplexing, with a header row. dorado writes more columns than the five below. The pipeline reads only three of them (`barcode_arrangement`, `sequence_length_template` and `mean_qscore_template`, used for `barcode_counts.tsv`); `filename` and `read_id` are listed so a read can be traced.

| Column | Meaning | Unit |
|---|---|---|
| `filename` | Source file recorded for the read (whether this is the POD5 file or the chunk BAM is still to be confirmed on a real run) | text |
| `read_id` | ONT's unique identifier of the read | text |
| `barcode_arrangement` | Barcode assigned by dorado, or a value without a barcode number for unclassified reads (this column was always `unclassified` before dorado 2.1.2) | text |
| `sequence_length_template` | Length of the read as stored in the BAM | bases |
| `mean_qscore_template` | Mean quality of the read | Phred |

## Preprocessing outputs

Preprocessing takes the chunk BAMs of one run and the samplesheet, merges the chunks of each sample, removes repeated reads and human reads, filters by length and quality, and records how many reads each stage kept.

### barcode_counts.tsv

**Path:** `<run_id>/preprocessing/reports/barcode_counts.tsv`.

This table counts the reads each barcode received across the run and checks the barcodes against those the samplesheet lists for that run. It is built from all basecalling summaries of the run, so its counts come before deduplication and before any filter other than dorado's own Q9 cut. Reads repeated across chunks are therefore counted more than once here.

| Column | Meaning | Unit |
|---|---|---|
| `barcode` | `barcodeNN` taken from `barcode_arrangement`, or `unclassified` for every read without a barcode number | text |
| `sample_id` | Sample that the samplesheet assigns to this barcode in this run; `none` for `unexpected` and `unclassified` rows | text |
| `status` | One of the four values below | text |
| `reads` | Reads with this barcode across all summaries of the run | reads |
| `bases` | Sum of `sequence_length_template` over those reads | bp |
| `mean_qscore` | Arithmetic mean of the reads' `mean_qscore_template`, 2 decimals | Phred |
| `pct_reads` | 100 × `reads` / all reads of the run (unclassified included), 4 decimals | % |

| `status` | Meaning | Action |
|---|---|---|
| `expected` | Barcode listed in the samplesheet for this run, with reads | Nothing; compare `reads` across samples to see the depth imbalance |
| `missing` | Barcode listed in the samplesheet, with no read at all; `reads`, `bases` and `mean_qscore` are filled with 0 (a placeholder, not a real quality of 0) | Check the samplesheet and the library |
| `unexpected` | Reads found for a barcode that no sample of this run uses | Points to carryover from a previous library on the same flow cell, or to wrong barcode assignment; inspect before analysis |
| `unclassified` | Reads without a recognized barcode | Expected in every run; its `pct_reads` is worth comparing across runs |

Preprocessing makes a similar comparison before it starts, using the files in `basecalling/bam/`. A samplesheet barcode with no BAM there gives a warning, and its sample is left out of every later file (in this table it appears as `missing`); when no barcode of the run in the samplesheet has a BAM, the step stops with an error that lists the barcodes it found.

When one sample uses two barcodes, each barcode keeps its own row with the same `sample_id`. The code sets no numeric cut-off for flagging an unexpected barcode; any `unexpected` row with reads deserves a look.

### cross_sample_duplicates.tsv

**Path:** `<run_id>/preprocessing/reports/cross_sample_duplicates.tsv`.

A read has a unique ID, so the same ID should never appear in two samples. This table lists every read ID found in more than one sample of the run, after each sample's own duplicates were removed. We expect it to hold only its header row.

| Column | Meaning |
|---|---|
| `read_id` | Read ID present in more than one sample |
| `samples` | The samples that contain it, comma-separated |

The pipeline only reports these reads; it does not remove them, so both copies stay in their samples. Any row is worth tracing back (to a samplesheet error, or to the same POD5 data staged twice with a different barcode call) before the samples go into analysis.

### Per-sample metrics files

**Paths:** `<run_id>/preprocessing/metrics/<sample_id>.metrics_<n>_<stage>.tsv` and `<run_id>/profiling/metrics/<sample_id>.metrics_5_kraken2.tsv`.

Each processing stage writes a small long-format file per sample: no header, three columns (sample ID, metric name, value), one row per metric. The number in the file name gives the order of the stages, and the [read accounting table](#read_accountingtsv) is built by stacking all of these files and turning each metric into a column, so the meaning of every metric is listed there.

| File | Stage | Metrics |
|---|---|---|
| `metrics_1_dedup.tsv` | Merging and deduplication | `run_id`, `barcodes`, `basecalling_chunks`, `reads_merged`, `duplicates_removed` |
| `metrics_2_raw.tsv` | Statistics before host depletion and filtering | `raw_reads`, `raw_bases`, `raw_mean_length`, `raw_n50`, `raw_mean_qscore` |
| `metrics_3_host.tsv` | Host depletion | `host_index`, `host_reads_removed_hostile`, `host_reads_removed_deacon`, `host_pct`, `host_free_reads` |
| `metrics_4_clean.tsv` | Statistics after host depletion and filtering | `clean_reads`, `clean_bases`, `clean_mean_length`, `clean_n50`, `clean_mean_qscore` |
| `metrics_5_kraken2.tsv` | Kraken2 classification (profiling step) | `kraken2_reads`, `kraken2_classified`, `kraken2_unclassified`, `kraken2_classified_pct`, `kraken2_reads_at_species`, `kraken2_reads_at_family` |

### read_accounting.tsv

**Paths:** `<run_id>/preprocessing/reports/read_accounting.tsv` (metrics 1 to 4), `<run_id>/profiling/reports/read_accounting.tsv` (metrics 1 to 5) and `study_<project_name>/reports/read_accounting.tsv` (metrics 1 to 5, every run).

This is the table most people need for quality control: one row per sample, following its reads through every stage. Rows are sorted by `sample_id` (in byte order, so upper-case letters come before lower-case ones). Columns appear in the order below, which follows the order of the stages; a sample that lacks a metric gets `NA`.

| # | Column | Stage | Meaning | Unit |
|---|---|---|---|---|
| 1 | `sample_id` | | Sample ID from the samplesheet | text |
| 2 | `run_id` | 1 | Run the sample belongs to (one library loading on one flow cell, or one flow cell with its reloads merged); in the study table it is the flow-cell batch column when each run is one flow cell (see [Study outputs](#study-outputs)) | text |
| 3 | `barcodes` | 1 | Barcodes merged into the sample, comma-separated | text |
| 4 | `basecalling_chunks` | 1 | Number of chunk BAMs merged (one per barcode per chunk that had reads of that barcode) | files |
| 5 | `reads_merged` | 1 | Reads after merging all chunks, before removing duplicates | reads |
| 6 | `duplicates_removed` | 1 | Extra copies of a read ID that were dropped (the first copy is kept) | reads |
| 7 | `raw_reads` | 2 | Reads after deduplication, before host depletion and filtering | reads |
| 8 | `raw_bases` | 2 | Total bases in those reads | bp |
| 9 | `raw_mean_length` | 2 | Mean read length (seqkit `avg_len`) | bp |
| 10 | `raw_n50` | 2 | Read N50: half of all bases sit in reads at least this long (seqkit `N50`) | bp |
| 11 | `raw_mean_qscore` | 2 | seqkit's average quality (`AvgQual`), descriptive only | Phred |
| 12 | `host_index` | 3 | File name of the minimap2 index used for host depletion | text |
| 13 | `host_reads_removed_hostile` | 3 | Reads that Hostile removed as human | reads |
| 14 | `host_reads_removed_deacon` | 3 | Further reads removed by the Deacon second pass; 0 when that pass is off | reads |
| 15 | `host_pct` | 3 | Share of reads removed by both host passes: 100 × (reads in - `host_free_reads`) / reads in, where reads in are the primary records of the deduplicated BAM (one record per read; secondary or supplementary records that an aligner can add for the same read are not counted), 4 decimals | % |
| 16 | `host_free_reads` | 3 | Reads kept after host depletion | reads |
| 17 | `clean_reads` | 4 | Reads after host depletion and the length and quality filter | reads |
| 18 | `clean_bases` | 4 | Total bases in those reads | bp |
| 19 | `clean_mean_length` | 4 | Mean read length | bp |
| 20 | `clean_n50` | 4 | Read N50 | bp |
| 21 | `clean_mean_qscore` | 4 | seqkit's average quality, descriptive only | Phred |
| 22 | `kraken2_reads` | 5 | Reads given to Kraken2 (classified plus unclassified) | reads |
| 23 | `kraken2_classified` | 5 | Reads assigned to any taxon (the clade count of the root in the Kraken2 report, meaning the reads at the root or at any taxon below it) | reads |
| 24 | `kraken2_unclassified` | 5 | Reads Kraken2 could not assign | reads |
| 25 | `kraken2_classified_pct` | 5 | 100 × `kraken2_classified` / `kraken2_reads`, 2 decimals | % |
| 26 | `kraken2_reads_at_species` | 5 | Reads placed on a species (sum of the clade counts of all species rows) | reads |
| 27 | `kraken2_reads_at_family` | 5 | Reads placed on a family or on any genus or species inside it (sum of the clade counts of all family rows) | reads |

Each stage that removes reads is described below in two layers, first what happened in plain words and then, under *Technically*, the tool, the threshold and the metric that decides it.

> **Merging and removing repeated reads:** We put together the reads of a sample's barcodes from every chunk and, when a read ID appears more than once, keep only the first copy.
> *Technically:* `samtools cat` under a combined `@RG` header, then deduplication by read ID. Metric: `duplicates_removed`, where 0 is the usual value and a positive number counts the extra copies dropped. The task stops with an error if the records kept differ from the number of unique IDs.

> **Removing human reads:** Each read is aligned to the human genome, and a read that aligns anywhere is removed whole. We keep only the IDs of the reads that remain, so that the next stage can take those reads unchanged from the original BAM, with their methylation tags.
> *Technically:* Hostile 2.0.2 in minimap2 mode with the index `human-t2t-hla-argos985` (the T2T-CHM13v2.0 human genome, the first complete telomere-to-telomere assembly, plus HLA alleles, the highly variable human leukocyte antigen genes, masked against 985 FDA-ARGOS bacterial genomes, a curated set of reference genomes made up mostly of clinical pathogens); any mapped primary alignment counts as host, with no mapping-quality threshold; optional Deacon 0.18.0 second pass with `panhuman-1` (an index built from many human genomes, a pangenome, minus bacterial and viral sequence); the kept read IDs go to `<sample_id>.keep_ids.txt`, which the length and quality filter then uses to select the original records with `samtools view -N`. Metric: `host_pct`, where lower means less human DNA. The task stops if Hostile's input count differs from the primary reads of the BAM, or if the number of records of the deduplicated BAM that match the kept read IDs (`samtools view -c -N`) differs from the number of IDs kept.

> **Length and quality filter:** Among the reads left after host depletion, we keep those that are at least 1,000 bases long and whose mean quality is at least Q10, dropping short reads (which carry few k-mers, the short fixed-length words the classifier looks up, and are misclassified more often) and noisy ones.
> *Technically:* `samtools view -N <sample_id>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'` on the deduplicated BAM (`--min_read_length`, `--min_read_qscore`), which applies the host-depletion list and the filter in one pass; `qs` is the mean quality dorado stored in each read, and both conditions must hold. Metric: reads removed = `host_free_reads` - `clean_reads` (no column holds this difference). When no read of a sample passes, the task does not stop: it writes a clean BAM without reads, logs a warning and writes no FASTQ, so the sample keeps its row with `clean_reads` 0 and is left out of profiling.

> **Classifying reads:** Kraken2 cuts each read into short words (k-mers), looks them up in a database built from gut genomes, and gives the read the most specific taxon its words agree on; a read can stop at species, stop at genus or higher, or stay unclassified.
> *Technically:* Kraken2 2.17.2 against MGnify human-gut v3.0 (MGnify is the microbiome resource of the European Bioinformatics Institute that distributes this database) with `--confidence 0.0` and `--minimum-hit-groups 2`. Metric: `kraken2_classified_pct`, where higher means more reads named (in the HumGut paper, Hiseni et al. 2021, a UHGG-based Kraken2 database classified on average 86% of the reads of gut metagenomes against 44% for the standard Kraken2 database, 2021 builds), although a higher classified fraction is not by itself a higher accuracy.

The columns also check each other, and a mismatch is the quickest sign that something went wrong between stages. We expect these relations to hold for every sample:

- `reads_merged` - `duplicates_removed` = `raw_reads`
- `raw_reads` - `host_reads_removed_hostile` - `host_reads_removed_deacon` = `host_free_reads`
- `host_pct` = 100 × (`raw_reads` - `host_free_reads`) / `raw_reads`
- `clean_reads` ≤ `host_free_reads`, and `clean_reads` = `kraken2_reads`
- `kraken2_classified` + `kraken2_unclassified` = `kraken2_reads`
- `kraken2_reads_at_species` ≤ `kraken2_reads_at_family` ≤ `kraken2_classified`

The first relation assumes the deduplicated BAM holds only primary records, which is what an unaligned BAM from dorado should contain. A sample with `clean_reads` 0 was not profiled, so its six Kraken2 columns hold `NA` and the relations that use them do not apply to it. `kraken2_reads` - `kraken2_reads_at_species` gives the reads that stayed unclassified or stopped above species, which is the part of each sample that no species table can show.

### Read statistics (seqkit)

**Paths:** `<run_id>/preprocessing/read_stats/<sample_id>.raw.seqkit.tsv` and `<sample_id>.clean.seqkit.tsv`.

seqkit 2.14.0 (`seqkit stats --all --tabular`) summarizes the reads of one sample twice: `raw` (after deduplication, still with human, short and low-quality reads; the name does not refer to the raw signal) and `clean` (after host depletion and the filter). Each file has a header row and one data row. seqkit writes more columns than those below, and the full header of a real file is the place to see them; the pipeline copies five values into the metrics files.

| Column | Meaning | Copied to |
|---|---|---|
| `file` | Label of the input, `<sample_id>.raw` or `<sample_id>.clean` | |
| `format` | `FASTQ` | |
| `type` | `DNA` | |
| `num_seqs` | Number of reads | `*_reads` |
| `sum_len` | Total bases | `*_bases` |
| `avg_len` | Mean read length, bp | `*_mean_length` |
| `N50` | Read N50, bp | `*_n50` |
| `AvgQual` | Average quality, computed by seqkit from the per-base qualities | `*_mean_qscore` |

seqkit's `AvgQual` is not the `qs` value that the filter uses, so the two need not agree exactly. Hence a `clean_mean_qscore` close to 10 does not by itself mean that the filter let low-quality reads through.

### Hostile report

**Path:** `<run_id>/preprocessing/host_depletion/<sample_id>.hostile.json`.

Hostile 2.0.2 writes a JSON file (a structured text format) that holds a list with one object per input file; here there is always one input, the sample's FASTQ. MultiQC reads it for its host-depletion section.

| Field | Meaning |
|---|---|
| `version` | Hostile version |
| `aligner` | Aligner used (`minimap2` here) |
| `index` | Index used |
| `options` | Options passed to Hostile |
| `reads_in` | Reads Hostile received; the pipeline checks that it equals the primary reads of the deduplicated BAM |
| `reads_out` | Reads Hostile kept as non-human |
| `reads_removed` | Reads removed as human |
| `reads_removed_proportion` | `reads_removed` / `reads_in`, as a fraction rounded to 5 decimals |

These numbers describe the Hostile pass only, so when the Deacon pass is on, its removals appear in `host_reads_removed_deacon` and in `host_pct`, and Deacon's own summary is published next to this file as `<sample_id>.deacon.json`. The pipeline does not pass that file to MultiQC, and we have not yet seen its fields on a real run. Because the proportion is rounded, `host_pct` (computed from the counts, both passes) is the value to report.

### NanoPlot reports

**Paths:** `<run_id>/preprocessing/nanoplot/<sample_id>_NanoPlot-report.html` and `<sample_id>_NanoStats.txt` (with `--enable_nanoplot true`, the default).

NanoPlot 1.48.0 runs on the clean BAM, so it describes the reads that go into profiling. It runs only for samples with at least one clean read, hence a sample with `clean_reads` 0 has no NanoPlot files. The HTML report has interactive plots of read length and quality (no static images, because the pipeline passes `--no_static`), and `NanoStats.txt` is a tab-separated summary of the same reads (read count, length and quality statistics, written with `--tsv_stats`), which MultiQC turns into its NanoStat section. NanoPlot computes its statistics itself, so its values may differ slightly from seqkit's.

`<sample_id>_NanoStats.txt` has two tab-separated columns, `Metrics` (the name of the statistic) and `dataset` (its value), with one row per statistic. We infer this layout from the header `Metrics dataset` that MultiQC looks for in this file; the exact metric names are listed under [Facts to confirm](#facts-to-confirm-on-the-first-real-run).

### Clean BAM and FASTQ

**Paths:** `<run_id>/preprocessing/bam_clean/<sample_id>.clean.bam` and `<run_id>/preprocessing/fastq_clean/<sample_id>.fastq.gz` | **Host-depleted**

The clean BAM holds every read of the sample that survived deduplication, host depletion and the length and quality filter. One `samtools view` pass over the merged and deduplicated dorado BAM keeps the records whose read ID is on the host-depletion list and that pass the filter, and it copies them unchanged (never rebuilt from FASTQ), so they keep the `MM`/`ML` methylation tags, the `qs` tag and the combined `@RG` header with the model names. This is the file for any later methylation or assembly work. It is unaligned and needs no index.

The clean FASTQ (gzip-compressed) holds exactly the same reads, with the read ID as the read name and without tags. It is the input of Kraken2 and sylph, and its read count equals `clean_reads`.

When no read of a sample passes, the clean BAM is still written but holds only the header, and no FASTQ is written. The sample stays in `read_accounting.tsv` with `clean_reads` 0, and the profiling step skips it with a warning instead of stopping.

### Optional raw BAM

**Path:** `<run_id>/preprocessing/bam_raw/<sample_id>.raw.bam`, only with `--publish_raw_bam true` | **Contains human reads**

This is the merged and deduplicated BAM of the sample, before host depletion and filtering, with the combined `@RG` header of its chunks. It is off by default because it holds human reads and duplicates the chunk BAMs in content.

## Profiling outputs

Profiling classifies the clean reads of each sample, builds the count tables of the run, cross-checks them with a second profiler and assembles the quality report. The Kraken2 database by default is MGnify human-gut v3.0, built from the UHGG v3.0 catalog (Unified Human Gastrointestinal Genome: 286,621 genomes, including metagenome-assembled genomes or MAGs, grouped in 6,461 species clusters) and named after GTDB r232 (Genome Taxonomy Database, release 232).

### Kraken2 report (.kreport)

**Path:** `<run_id>/profiling/kraken2/<sample_id>.kreport`.

The Kraken2 report lists the taxonomy as a tree, each taxon below its parent, with the number of reads at each node. It has six tab-separated columns and no header, and it lists only taxa with at least one read.

| Column | Name | Meaning |
|---|---|---|
| 1 | Percentage | Percentage of all reads given to Kraken2 (classified and unclassified) that fall in the clade rooted at this taxon, 2 decimals |
| 2 | Clade reads | Reads assigned to this taxon or to any taxon below it |
| 3 | Direct reads | Reads assigned exactly to this taxon |
| 4 | Rank code | `U` unclassified, `R` root, `D` domain, `K` kingdom, `P` phylum, `C` class, `O` order, `F` family, `G` genus, `S` species; a code followed by a number (for example `G1`) marks a node without a standard rank, numbered by its distance below the nearest ranked ancestor |
| 5 | Taxonomy ID | Identifier of the taxon in this database's own taxonomy (`names.dmp` and `nodes.dmp`); 0 is unclassified and 1 is the root |
| 6 | Name | Scientific name, indented with leading spaces according to its depth in the tree |

The difference between columns 2 and 3 is what the species and family tables rest on. A family's clade count includes every read placed in that family, in one of its genera or in one of its species, while its direct count holds only reads that stopped exactly at the family. Species are leaves in the UHGG v3.0 database (no strain level below them), so at species both numbers are the same.

The taxonomy IDs come from the MGnify build, not from the taxonomy of the NCBI (National Center for Biotechnology Information), and they change between builds. Hence tables from two databases (for example UHGG v2.0.2 and v3.0) can be compared by name, with the caveats in [Reading the taxonomy](#reading-the-taxonomy-known-traps), but never by taxonomy ID. Note also that column 1 uses all reads as its denominator, unlike the relative tables described below.

### Kraken2 per-read table

**Path:** `<run_id>/profiling/kraken2/<sample_id>.kraken2.tsv.gz`.

The per-read table has one row per clean read, tab-separated, gzip-compressed and without a header row. Kraken2 writes a fifth column (the k-mer hits along the read), which the pipeline drops because it is very large for long reads.

| Column | Meaning | Unit |
|---|---|---|
| 1 | `C` (classified) or `U` (unclassified) | text |
| 2 | Read ID | text |
| 3 | Taxonomy ID assigned to the read; 0 when unclassified | integer |
| 4 | Read length | bp |

The file holds read IDs and lengths but no sequences, and it is useful for looking up where a given read went and for custom summaries, such as summing bases instead of reads per taxon (a sensitivity output suggested by Marić 2024, not computed by the pipeline).

### Taxonomic tables (taxpasta)

**Path:** `<run_id>/profiling/tables/` (and the same file names in `study_<project_name>/tables/`).

taxpasta 0.7.0 merges the Kraken2 reports of all samples into shared tables, using the database taxonomy (`names.dmp` and `nodes.dmp`) to add names and lineages. It needs at least two reports: with fewer, it writes only `tables.log` with a warning and no table.

| File | Layout | Rank | Values |
|---|---|---|---|
| `kraken2_all_ranks_counts_long.tsv` | Long: one row per taxon and sample | Every rank | Direct reads (Kraken2 column 3) |
| `kraken2_species_counts.tsv` | Wide: one row per taxon, one column per sample | Species | Reads at the species (equal to direct reads, since species are leaves) |
| `kraken2_genus_counts.tsv` | Wide | Genus | Reads at the genus or below |
| `kraken2_family_counts.tsv` | Wide | Family | Reads at the family or below (equal to Kraken2 clade reads at `F`) |
| `kraken2_{species,genus,family}_relative_pct.tsv` | Wide | As in the name | Percentage of the sample's column total in the count table of the same rank |
| `kraken2_species_counts.biom` | BIOM | Species | Same counts as `kraken2_species_counts.tsv`, with taxonomy |
| `tables.log` | Text | | One line: how many reports were merged, or the warning |

**Long table:** `kraken2_all_ranks_counts_long.tsv` has one row per taxon and sample, for every taxon at every rank present in the reports. The count is the number of reads assigned directly to that taxon, which is the measure taxpasta uses for Kraken2; reads that stopped at a genus appear on the genus row and on no species row. Columns: the sample name, `taxonomy_id`, the count, and the annotations added by `--add-name`, `--add-rank` and `--add-lineage` (`name`, `rank` and `lineage`, the last being the names of the taxon's ancestors as one text string). This is the table to use for ranks other than species, genus and family, or to see how many reads stopped at each internal node.

**Wide count tables:** `kraken2_species_counts.tsv`, `kraken2_genus_counts.tsv` and `kraken2_family_counts.tsv` have one row per taxon at that rank, the annotation columns `taxonomy_id`, `name` and `lineage`, and one column of integer read counts per sample, named after the sample's report (the `sample_id`).

> **Summing reads up to a rank:** For the family table, every read placed in a family, in one of its genera or in one of its species counts for that family; reads that Kraken2 could place only at order or higher are left out, because they cannot be given to any one family.
> *Technically:* `taxpasta merge --summarise-at family` (and `genus`, `species`), which sums direct counts over each branch and ignores reads above the chosen rank. For species the sum changes nothing; for family it equals the Kraken2 clade count at `F`. Check: a sample's column total in `kraken2_species_counts.tsv` should equal its `kraken2_reads_at_species` in `read_accounting.tsv`, and the total in `kraken2_family_counts.tsv` should equal `kraken2_reads_at_family`.

**Relative tables:** The three `_relative_pct` files keep the rows and annotation columns of the count table of the same rank and turn each count into a percentage of that sample's column total, with 6 decimals. The denominator is therefore the number of reads assigned at that rank or below: for species it is `kraken2_reads_at_species`, for family `kraken2_reads_at_family`, and for genus the reads at genus or below (no read-accounting column holds this last number). It is not the number of clean reads, and not the number of classified reads. Each sample's column sums to 100, or holds only zeros when the sample has no read at that rank. Because the database holds only bacteria and archaea, these percentages also leave out fungi, viruses and any remaining human DNA by construction. In other words, a species at 2% and a family at 2% are shares of different totals, and neither is comparable with column 1 of the Kraken2 report.

**BIOM file:** `kraken2_species_counts.biom` holds the species counts in BIOM format (Biological Observation Matrix, a standard container for count tables), with the taxonomy of each species attached because taxpasta receives the database taxonomy. It is meant for R: `mia::importTaxpasta()` (mia 1.20.0, Bioconductor 3.23) reads it into a TreeSummarizedExperiment, although we have not yet confirmed that this function is exported in mia 1.20.0.

### sylph cross-check

**Paths:** `<run_id>/profiling/sylph/<sample_id>.sylph.tsv`, `<sample_id>.sylphmpa`, and `tables/sylph_taxonomic_abundance.tsv` and `tables/sylph_sequence_abundance.tsv` (with `--enable_sylph true`, the default).

sylph 1.0.0 is a second, independent profiler that we run only to cross-check Kraken2. It uses a different method and a different reference set (the GTDB r232 species representatives, from the same GTDB release as UHGG v3.0), and it reports percentages, not read counts, so it cannot replace the Kraken2 tables.

> **Checking which genomes are present:** sylph compares the short words of the whole sample with those of each reference genome and estimates how similar the sample's version of each species is to that reference; a genome is reported only when the similarity is high enough to call it the same species.
> *Technically:* containment average nucleotide identity (ANI) with coverage correction, `sylph profile` against `gtdb-r232-c200-dbv2.syl2db`. Threshold: 95% ANI (sylph's default species cut-off); a genome at or above it is reported, one below it is not.

sylph gives two percentages that answer different questions: taxonomic abundance weighs each genome by its estimated sequencing depth, so it is closer to the share of genomes (roughly, of cells) of each species. Sequence abundance is the estimated share of reads attributed to each genome, the measure comparable with Kraken2's read fractions. A species whose genome is larger than the sample's average yields more reads per cell, so its sequence abundance tends to exceed its taxonomic abundance (our inference, not a figure from the sylph documentation). The pipeline does not pass sylph's `-u` option, so, as we read the sylph documentation, both percentages are relative to the genomes sylph detected (each sums to 100 within a sample) and neither is a share of all clean reads.

**Per-sample profile:** `<sample_id>.sylph.tsv` is sylph's own output, one row per detected genome, with a header. The columns we rely on are below; sylph writes further columns with its ANI and coverage estimates for each genome.

| Column | Meaning | Unit |
|---|---|---|
| `Sample_file` | FASTQ file profiled (`<sample_id>.fastq.gz`) | text |
| `Genome_file` | Reference genome of the database that was detected | text |
| `Taxonomic_abundance` | Taxonomic abundance of the genome | % |
| `Sequence_abundance` | Sequence abundance of the genome | % |

**Per-sample taxonomic profile:** `<sample_id>.sylphmpa` is written by sylph-tax 1.9.2 (`taxprof -t GTDB_r232`), which attaches the GTDB r232 lineage to each genome and adds up the percentages at every rank, in the table layout of MetaPhlAn, another profiler. It starts with a line `#SampleID` followed by the sample name and the taxonomy used, then a header line, then one row per clade. sylph-tax writes the name of the reads file as the sample name (for example `S001.fastq.gz`); the pipeline replaces it with the bare `sample_id`, so that the merged sylph tables name their samples as the taxpasta tables do. In R, skip the first line when reading it, for example `read.delim(f, skip = 1, check.names = FALSE)`.

| Column | Meaning | Unit |
|---|---|---|
| `clade_name` | Lineage of the clade, written as rank-prefixed names (for example `f__` for family and `s__` for species, the prefixes to strip before joining with Kraken2 names) | text |
| `relative_abundance` | Taxonomic abundance summed over the clade | % |
| `sequence_abundance` | Sequence abundance summed over the clade | % |
| `ANI (if strain-level)` | ANI of the genome, filled only on genome-level rows | % |
| `Coverage (if strain-level)` | Estimated coverage of the genome, filled only on genome-level rows | fold |

When sylph detects no genome in a sample, the pipeline writes a placeholder `.sylphmpa` with the header lines only and logs a warning, so the merge still runs.

**Merged sylph tables:** `sylph_taxonomic_abundance.tsv` (from the `relative_abundance` column) and `sylph_sequence_abundance.tsv` (from the `sequence_abundance` column) are written by `sylph-tax merge`: one row per clade, one column per sample, values in percent. They are the files for the planned concordance check with Kraken2 in R, after the synonym table described in [Reading the taxonomy](#reading-the-taxonomy-known-traps).

### MultiQC report

**Paths:** `<run_id>/profiling/multiqc/multiqc_report.html` and `multiqc_report_data/`.

MultiQC 1.35 gathers the quality-control files of the run into one HTML report, which opens in any browser. Following `references/multiqc_config.yaml`, the report starts with two tables of our own (reads per barcode from `barcode_counts_mqc.tsv` and read accounting from `read_accounting_mqc.tsv`), followed by the seqkit statistics, the NanoPlot summaries, the Hostile results, the Kraken2 reports and the sylph-tax profiles. Sample names are cleaned of the `.kreport` and `.fastq.gz` extensions. `multiqc_report_data/` holds the values MultiQC parsed, as text files, for reuse without the HTML.

The report exists per run only (the study step does not build one), and it is meant for looking at the run, not for analysis: the tables in `reports/` and `tables/` are the sources of its numbers.

### Read accounting after profiling

**Path:** `<run_id>/profiling/reports/read_accounting.tsv`.

This is the same table as in preprocessing, rebuilt for the samples of the manifest with the Kraken2 metrics added, so it has all 27 columns described in [read_accounting.tsv](#read_accountingtsv). A sample that was not profiled (`clean_reads` 0) keeps its row, with `NA` in the Kraken2 columns. For a single run, it is the version to use.

## Study outputs

**Path:** `<results_root>/study_<project_name>/`.

The study step combines the runs listed in `--study_runs`, any set of runs processed with the same Kraken2 database (for example `--study_runs run01,run02` for every flow cell of a study). It reruns taxpasta on the Kraken2 reports of all runs together and `sylph-tax merge` on their `.sylphmpa` files, and it rebuilds the read accounting table from the metrics files of every run. In each run it reads only the samples listed in that run's preprocessing `read_accounting.tsv` (the sample manifest described in [Publishing and reruns](#publishing-and-reruns)) and ignores the files of any other sample with a warning. Sample IDs must be unique across runs. The step stops if two runs have a report with the same name, if a run has no preprocessing `read_accounting.tsv`, or if a run has no Kraken2 report at all.

The files in `tables/` and `reports/` have the same names and columns as their per-run counterparts. The one addition in meaning is that `run_id` in `reports/read_accounting.tsv` identifies the run of each sample, as the samplesheet defines it. When each run is one flow cell (a single loading, or a flow cell with its reloads merged under one `run_id`), it is the flow-cell batch column for the statistical models; when the reloads of a flow cell have their own `run_id`, build a separate `flow_cell` column in the sample metadata (see [`downstream_analysis.md`](downstream_analysis.md)). Barcode counts, cross-sample duplicates and the MultiQC report stay per run, and the `design/` folder is described next.

### Study design

**Path:** `<results_root>/study_<project_name>/design/`, written only when the study step gets `--samplesheet`.

The design files record which samples were merged, from which run and in which group, and check whether the group of each sample can be told apart from the run (flow cell or library loading) it was sequenced in. Any design is accepted, balanced or not; the check only warns, in the log and in `design_check.txt`, when a difference between groups could also be a difference between runs.

| File | Contents |
|---|---|
| `samples.tsv` | One row per merged sample, with the columns `sample_id`, `run_id` and `group` (`NA` when the samplesheet has no `group` column) |
| `design_table.tsv` | One row per run and group, with the columns `run_id`, `group` and `samples` (the number of samples), zero included, so a group missing from a run shows as 0; written only when the samplesheet has a `group` column |
| `design_check.txt` | The design warnings, one per line, or a line saying there is none; written only when the samplesheet has a `group` column |

Warnings: group and run fully confounded (every run holds a single group; this warning then replaces the other two), a group present in a single run, and a run without samples of some group. With one group, or with all samples in one run, the check is skipped and the file says so, and when no warning applies the file says that too.

The samples are those of each run's sample manifest, so a sample with `clean_reads` 0 is listed and counted although it has no column in the count tables, while a sample of a manifest that the samplesheet does not list (such as a `<run_id>_unclassified` pseudo-sample) is left out of the design files with a warning. In the samplesheet, a group starts with a letter or digit and uses only letters, digits, `_`, `.` or `-`; when the column is present it must be filled in every row, and all rows of one sample must carry the same group. The check knows runs, not flow cells, so when the reloads of a flow cell have their own `run_id`, it counts them as separate runs. Nothing deletes the `design/` folder, so a later study execution without `--samplesheet`, or with a samplesheet without `group`, leaves the files of an earlier execution that it does not write in place.

## MAG outputs

**Path:** `<results_root>/study_<project_name>/mags/`.

A MAG (metagenome-assembled genome) is a draft genome rebuilt from the reads of a mixed sample: overlapping reads are joined into contigs (assembly), contigs that behave as one organism are grouped into bins (binning), and the bins that are complete enough and clean enough are kept, one per species. Each MAG is named after the assembly and the bin it came from, so `S001.bin12` is bin 12 of the assembly of sample S001 and `coassembly.bin3` is bin 3 of the pooled assembly of all samples. The name says where the genome was recovered, not where it lives, since the abundance tables give its reads in every sample.

### MAG and bin tables

`tables/mags.tsv` has one row per MAG, and `tables/bins.tsv` has one row for every bin, including those that failed the quality thresholds, so the reader can see what was left out and by how much.

| Column | File | Meaning |
|---|---|---|
| `mag` | both | Name of the MAG; in `bins.tsv`, the MAG that represents the bin after dereplication, or `NA` when the bin failed the quality thresholds |
| `bin` | `bins.tsv` | Name of the bin |
| `taxonomy` | `mags.tsv` | GTDB lineage given by GTDB-Tk (`NA` with `--enable_gtdbtk false`); an empty `s__` means that no GTDB species is within reach, that is, a possible new species |
| `cluster_size` | `mags.tsv` | Number of bins of the same species that this MAG represents |
| `cluster_sets` | `mags.tsv` | Assemblies in which the species was recovered (sample names and `coassembly`) |
| `source_set` | both | Assembly the genome came from |
| `quality_class` | both | MIMAG class (Bowers 2017): `high` with completeness above 90%, contamination below 5%, the 5S, 16S and 23S rRNA genes and tRNAs for at least 18 amino acids; `medium` with completeness of at least 50% and contamination below 10%; `low` otherwise |
| `near_complete` | both | `yes` with completeness above 90% and contamination below 5%, whatever the RNA genes |
| `completeness_pct`, `contamination_pct` | both | CheckM2 estimates: the share of the expected genes that was found, and the share that seems to belong to another genome |
| `genome_size_bp`, `contigs`, `n50_bp`, `gc_content`, `coding_sequences` | both | Size, number of contigs, contig N50 (half of the genome is in contigs at least this long), GC fraction and predicted genes, from CheckM2 |
| `rrna_5s`, `rrna_16s`, `rrna_23s` | both | Complete rRNA genes found by barrnap (partial hits are not counted); `NA` for bins below the quality thresholds |
| `trna_amino_acids` | both | Number of the 20 standard amino acids with at least one tRNA gene, from tRNAscan-SE; `NA` for bins below the quality thresholds |

`tables/contig_to_mag.tsv` links each contig (`contig`) to its MAG (`mag`), and `assembly/<set>.contigs.tsv` gives, for every contig of an assembly, its name in our files (`contig`), the assembly (`set`), the name given by the assembler (`assembler_name`), its length in bases (`length`), the coverage estimated by the assembler (`assembler_coverage`) and whether it closes into a circle (`circular`, `yes` or `no`), which is what a complete bacterial chromosome or plasmid does.

### MAG abundance tables

Four tables have one row per MAG and one column per sample, all of them built from the same alignment of each sample's clean reads against the whole set of MAGs. A read counts for a MAG when it aligns with at least `mag_min_read_identity` (90%) identity over at least `mag_min_read_aligned` (50%) of its length.

| File | Value | Use |
|---|---|---|
| `mag_read_counts.tsv` | Reads assigned to the MAG | Integer counts for the differential-abundance models |
| `mag_relative_abundance_pct.tsv` | Percentage of the sample that belongs to the MAG, corrected for genome size (CoverM `relative_abundance`); the row `unmapped` is the percentage of the reads that match no MAG | Figures, and the share of each community that the MAGs represent |
| `mag_mean_coverage.tsv` | Mean number of times each base of the MAG was sequenced | Depth of each genome in each sample |
| `mag_covered_fraction.tsv` | Fraction of the bases of the MAG covered by at least one read | Presence of the genome in the sample |

The tables are raw, with no presence filter, in the same way as the Kraken2 tables: a genome that is absent from a sample can still collect a few reads from conserved genes of a relative. `mag_covered_fraction.tsv` exists to separate the two situations, because the reads of a genome that is really there spread over it, while stray reads pile up on a few genes. As a reference, for a genome sequenced at a mean coverage of 0.5, about 39% of its bases are expected to be covered when the reads fall at random (`1 - exp(-coverage)`), so a much lower fraction at the same coverage points to stray reads. The threshold is an analysis decision and no value is standard for long reads.

### Assembly and mapping summaries

| File | Columns |
|---|---|
| `reports/assembly_summary.tsv` | One row per assembly: `set`, `contigs`, `total_bp`, `n50_bp`, `longest_bp` and `circular_contigs`, after the minimum contig length |
| `reports/mapping_summary.tsv` | One row per sample and reference: `sample_id`, `reference` (`catalogue`, the contigs of all single-sample assemblies together; `coassembly`; or `mags`), `reads`, `mapped_reads` and `mapped_pct`, before the identity filter of the abundance tables |

`mapped_pct` against `catalogue` and `coassembly` says how much of the community was assembled at all, and the `unmapped` row of `mag_relative_abundance_pct.tsv` says how much of it is represented by a MAG. The reads outside the MAGs are not lost, since the Kraken2 tables count them, which is the reason to keep both views.

## Function outputs

**Path:** `<results_root>/study_<project_name>/function/`.

The function step asks what the community is able to do, and for that it predicts the genes on the contigs of the mags step, gives each gene a KEGG ortholog when one fits (a KO, that is, a family of genes that do the same job in different organisms), and measures every gene in every sample from its clean reads. A gene in these tables is DNA, so the tables show the capacity of the community and not which genes were active.

### Gene tables

| File | Content |
|---|---|
| `genes/genes.tsv.gz` | One row per predicted gene: `gene`, `contig`, `start`, `end`, `strand`, `partial` (`00` for a complete gene, `10`, `01` or `11` when its left end, its right end or both are cut by the end of the contig), `representative` (the gene that stands for its cluster in the annotation), `ko` and `ko_score` (best KO above the threshold of its family), `other_kos` (other KOs above their thresholds) and `mag` (`NA` for contigs outside the MAGs) |
| `genes/representatives.faa.gz` | Protein sequence of each cluster representative |
| `tables/ko_definitions.tsv` | One row per KO found: `ko`, `definition`, `genes` (number of genes with it) and `single_copy_marker` (`yes` for the ribosomal proteins that measure the number of genomes) |
| `tables/mag_ko_gene_counts.tsv` | Number of genes with each KO (rows) in each MAG (columns), written when at least one MAG has an annotated gene |

### KO tables

Three tables have one row per KO and one column per sample.

| File | Value | Use |
|---|---|---|
| `tables/ko_read_counts.tsv` | Alignments of the sample to the genes of the KO | Integer counts for the differential-abundance models |
| `tables/ko_mean_depth.tsv` | Sum, over the genes of the KO, of the mean number of times each base was sequenced | Input for module tools and for other normalizations |
| `tables/ko_copies_per_genome.tsv` | Depth of the KO divided by the depth of one genome | Comparison between samples and figures |

*Copies per genome:* The value says how many copies of the gene an average genome of that community carries, so 0.10 means about one genome in ten, if each carrier has one copy. The depth of one genome is the median depth of 16 ribosomal proteins that almost every bacterium has exactly once. A percentage of the reads would not answer this, because a community with larger genomes dilutes every gene. The value is `NA` for a sample in which more than half of these proteins were not found.

A read long enough to cover three genes counts once for each of them, so the columns of `ko_read_counts.tsv` do not add up to the number of reads.

### Target gene tables

Written only with `--target_proteins` or `--target_kos`.

| File | Content |
|---|---|
| `tables/target_genes.tsv` | One row per target and gene found: `target`, `gene`, `evidence` (`sequence`, `ko` or both), `target_sequence`, `identity_pct`, `target_coverage_pct`, `ko`, `contig` and `mag` |
| `tables/target_read_counts.tsv`, `tables/target_copies_per_genome.tsv` | The same two measures of the KO tables, one row per target and one column per sample; a target that was not found stays as a row of zeros |

### Function summary

`reports/function_summary.tsv` has one row per sample: `reads`, `mapped_reads` and `mapped_pct` (before the identity filter), `genes_covered`, `annotated_depth_pct` (share of the gene depth that has a KO), `genome_depth` (median depth of the ribosomal proteins), `single_copy_kos_found` and `single_copy_kos_searched`. A low `mapped_pct` or a `genome_depth` near zero says that the sample is too shallow for the tables to be read alone.

## Methylation outputs

**Path:** `<results_root>/study_<project_name>/methylation/`.

Bacteria mark their own DNA by adding a methyl group to one base of a short sequence (a motif), usually every time it appears in the genome, and Dorado recognizes these marks in the electrical signal. The methylation step finds the marked motifs of each MAG and measures, in each sample, how many of the readings of those positions are methylated. Three modifications are called with the default models: 6mA (on adenine), 5mC and 4mC (on cytosine).

| File | Content |
|---|---|
| `tables/motifs.tsv` | One row per motif found in a MAG: `mag`, `taxonomy`, `modification`, `mod_code`, `motif`, `offset` (position of the marked base in the motif, starting at 0), `frac_mod`, `high_count`, `low_count` and `mid_count` |
| `tables/motif_methylation.tsv` | One row per sample and motif: `sites_covered`, `valid_calls` (readings that passed the confidence threshold), `modified_calls` and `methylation_pct` |
| `tables/motif_methylation_pct.tsv` | The same percentages with one row per motif and one column per sample; `NA` where the sample has fewer than `motif_min_calls` valid readings |
| `tables/mag_modification.tsv` | One row per MAG and modification, over all the positions of the genome and not only the motifs: `positions_covered`, `valid_calls`, `modified_calls` and `modified_pct` |
| `reports/call_thresholds.tsv` | Confidence threshold of each sample and base, and the median that was applied to all samples |

*Reading a motif:* `GGAAAC` with offset 4 and `frac_mod` 0.99 means that the fifth base of the motif is methylated at almost every place where the motif occurs. `high_count` is the number of places with more than 60% of the readings methylated, `low_count` those with less than 20%, `mid_count` those in between, and `frac_mod` is high / (high + low).

*Limits:* The motifs are searched with the reads of all samples together, so a motif that only one strain methylates can fall in the middle range and be missed. A MAG with little coverage or few contigs may have no row in `motifs.tsv`, which means that the search had too few positions, and not that the species has no methylation. A few percent of modified calls outside the motifs are expected from errors of the model, so a low value in `mag_modification.tsv` is not evidence of methylation.

## Pipeline information

**Path:** `<results_root>/pipeline_info/`.

These are Nextflow's own records of each execution, one set per execution of any step, named after the step and the start time. Their folder follows `--results_root`, including a value set inside a profile (see [Run records](#run-records)).

| File | Contents |
|---|---|
| `<step>_report_<timestamp>.html` | Execution report: which tasks ran, how long they took and the processor time and memory they used |
| `<step>_timeline_<timestamp>.html` | Timeline of every task, useful to see where the time went |
| `<step>_trace_<timestamp>.txt` | Tab-separated table with one row per task (status, exit code, duration and resource use) |

Together with the commit hash of the repository, the database manifests and the images used, these files identify a run, and they should be kept next to the results they describe. The images matter here because a rebuild from the same definition file can resolve slightly different dependencies (the definition files pin the base image and the main tools, but the packages those tools depend on are resolved at build time). Hence the record is the built `.sif` file itself, ideally with its SHA-256, and each image carries inside it the full list of packages installed at build time (`/opt/conda/environment.lock` in the micromamba images, `/opt/dpkg.lock` in `dorado.sif`), against which a rebuild can be compared.

## Database manifest

**Path:** `<databases_root>/db_manifest_<timestamp>.tsv`.

Each execution of `--step databases` that downloads something writes one manifest listing every file it downloaded or built in that execution, with its size and SHA-256 hash (a fingerprint that changes if a single byte of the file changes). Rows are sorted. Only the groups requested with `--databases` are considered (one or more of `dorado_models`, `kraken2`, `sylph`, `host`, `checkm2` and `gtdbtk`; any other value stops the step).

Before downloading, the step checks which of the requested files are already under `<databases_root>` and skips them, logging `Already in <databases_root>, not downloaded again: ...` for each one. For the host, both the `.fa.gz` and the `.mmi` must be there; for a Kraken2 archive such as PlusPF, the files `hash.k2d`, `opts.k2d` and `taxo.k2d`; for a dorado model, its folder. This check replaces `-resume` (Nextflow's option to reuse finished tasks), which cannot help here because each finished download is moved out of `work/` into `<databases_root>`. A skipped file is not listed in the new manifest; its size and SHA-256 are in the manifest of the execution that downloaded it, unless that execution failed, in which case the files it finished reach `<databases_root>` without any manifest (see [`databases.md`](databases.md#the-manifest)). Hence a database set built over several executions is described by several manifests, and an execution that finds everything in place downloads nothing and, as we read the code, writes no new manifest. The check looks only at whether a file exists, not at its content, so a file damaged after its download is not caught here; comparing its SHA-256 with the earlier manifest is the way to verify it.

| Column | Meaning |
|---|---|
| `kind` | Type of reference: `kraken2`, `sylph`, `sylph_taxonomy`, `host`, `deacon`, `checkm2`, `gtdbtk` or `dorado_model` (archives of kind `kraken2_tar` are listed as `kraken2`, one row per extracted file) |
| `name` | Name of the database, index or model, as in `references/database_catalog.tsv` or the model name |
| `file` | Path of the file inside its folder: `<kind>/<name>/` for most references, `host/` for the host FASTA and index, and `dorado_models/` for models, where the value is the model folder (`<model>/`) |
| `source` | Download URL, or `dorado download` for models |
| `bytes` | File size in bytes; for a dorado model, the total size of its folder |
| `sha256` | SHA-256 of the file; for a dorado model, the SHA-256 of the list of its files' SHA-256 values and paths, sorted by path |
| `upstream_checksum` | The kind of check made against the provider, not the provider's value: `md5` or `sha256` (checked against `references/database_catalog.tsv`), `none` (the provider publishes no checksum), `md5_of_archive` (the archive was checked before extraction and then deleted), `sha256_of_file` (the file named in the catalog was checked after extraction) or `tree_sha256` (dorado models: no checksum from ONT is checked; the label only says that `sha256` is the hash of the folder's file list) |

The manifest matters most for UHGG v3.0. MGnify published it as a soft release without checksums (the Kraken2 files are dated 2026-09-30), so its catalog rows say `none` and the manifest's `sha256` column is our only record of the snapshot we used. For the host genome, both the downloaded FASTA and the locally built `.mmi` index are listed, and the upstream check refers to the FASTA.

## Table for each analysis

The pipeline stops at the tables, and the statistics happen in R (see [`downstream_analysis.md`](downstream_analysis.md)), where each question starts from the table listed for it below.

| Need | File | Reason |
|---|---|---|
| Species abundance between groups | `study_<project_name>/tables/kraken2_species_counts.tsv` or `kraken2_species_counts.biom` | Integer read counts, the input of the planned differential-abundance methods (ANCOM-BC2, MaAsLin 3, LinDA or ALDEx2); species is the primary level |
| Composition in a figure | `kraken2_{species,genus,family}_relative_pct.tsv` | Percentages for plots and reporting only, always stating the denominator (reads assigned at that rank) |
| Family level | `kraken2_family_counts.tsv` | Descriptive or sensitivity analysis only: the taxon-specific measurement bias (from DNA extraction, genome size and similar steps) cancels out when the ratio between two species is compared across samples, but not for sums of species such as a family total (McLaren 2019), so family results do not carry the same weight as species results |
| Depth, host fraction and classification rate of each sample | `study_<project_name>/reports/read_accounting.tsv` | One row per sample; `clean_reads` or `kraken2_reads` give the depth covariate, `run_id` the run (the flow-cell block when each run is one flow cell), `clean_n50` the read-length check |
| Study design | `study_<project_name>/design/samples.tsv`, `design_table.tsv` and `design_check.txt` | Group and run of each sample, the samples of each group in each run, and the warnings when group and run are confounded |
| Genomes of the dominant species, their quality and taxonomy | `study_<project_name>/mags/tables/mags.tsv` and `mags/genomes/` | One representative genome per species, with completeness, contamination and MIMAG class |
| Abundance of each genome between groups | `study_<project_name>/mags/tables/mag_read_counts.tsv`, with `mag_covered_fraction.tsv` for presence | Integer counts per genome; complements the species counts, never replaces them, since the MAGs cover only the part of the community that assembled |
| Barcode check | `<run_id>/preprocessing/reports/barcode_counts.tsv` and `cross_sample_duplicates.tsv` | Carryover, missing barcodes and reads shared between samples |
| Second method against Kraken2 | `sylph_sequence_abundance.tsv` (and `sylph_taxonomic_abundance.tsv`) | Independent cross-check after the synonym table; never a source of counts |
| Another rank, or the reads that stopped above species | `kraken2_all_ranks_counts_long.tsv` | Direct counts for every taxon at every rank |
| Bases instead of reads per taxon | `<sample_id>.kraken2.tsv.gz` | Per-read taxonomy ID and length, to be summed in R |

The way the tables were built leads to three rules for using them, the first being that the count tables are raw: Kraken2 reports many false-positive species before filtering, so the low-abundance filter (a taxon is kept in a sample when it has at least 0.05% of that sample's classified reads and at least 10 reads; never 1%) and the prevalence filter (dropping taxa found in too few samples) run in R, keeping the raw tables untouched. Second, any pseudo-sample `<run_id>_unclassified` must be dropped before analysis, while a sample with `clean_reads` 0 keeps its row in `read_accounting.tsv` (with `NA` in the Kraken2 columns) but is absent from every count table, so the two files can list different samples. Third, the flow cell is a block that enters the models as a term rather than being corrected away, which works only when the groups are not confounded with the runs, as `design/design_check.txt` shows before any model is fitted; depth and N50 should also be compared between groups before any differential-abundance test.

## Reading the taxonomy: known traps

The names in the Kraken2 tables come from UHGG v3.0 and GTDB r232, which differ from the NCBI names that most older papers use. These are the points that most often lead to a wrong reading; [`databases.md`](databases.md) has the details.

- **Denominator, prokaryotes only:** The UHGG database holds bacteria and archaea only, with no fungi, viruses or human taxon, so relative abundances exclude those fractions by construction and residual human DNA cannot be measured with it.
- **Blastocystis is mislabeled as an archaeon:** Three lineages of this eukaryote (representative genomes MGYG000825234, MGYG000840688 and MGYG000903611) sit under Archaea, one of them as a phylum-level node, so they inflate Archaea totals until they are relabeled or dropped in R.
- **Escherichia coli in UHGG v3.0:** The gut E. coli cluster is called `ECMA0423 sp047199055`, while GTDB r232 (and therefore sylph) keeps both names. Other renamings to watch: *Methanobrevibacter smithii* is now *Methanocatella smithii*, and *Clostridium perfringens* is now *Sarcina perfringens*. Joining Kraken2 with sylph or with the literature needs a synonym table.
- **Species resolution, GTDB species names:** Kraken2 resolves 6,348 species names, not the 6,461 UHGG clusters, because clusters that share a GTDB name are merged; 303 species, 19 genera and 6 families carry only a placeholder name built from an MGYG accession (MGnify's genome identifier), and 113 of the 280 families have placeholder or suffixed names (such as `CAG-272` or `Burkholderiaceae_B`).
- **GTDB and NCBI families:** *Prevotella* sits in Bacteroidaceae (NCBI: Prevotellaceae), *Faecalibacterium* and *Ruminococcus* in Ruminococcaceae (NCBI: Oscillospiraceae), and *Dialister* in Dialisteraceae (NCBI: Veillonellaceae).
- **Other databases and their releases:** UHGG v2.0.2 uses GTDB r202-era names (about a third of its species names do not exist in r232; it stays in the database catalog as an option for continuity with results already produced with it), and the mouse-gut v1.0 database is not GTDB r232 either, so neither joins directly with sylph r232 or with v3.0 tables.

Taken together, a species name that looks missing or misplaced is more often a naming difference than a biological finding, and it should be checked against the synonym table before it is interpreted.

## Facts to confirm on the first real run

The stub test produced only placeholder files (empty, or with a header and at most a few made-up rows, from which our own report code built its tables), so the following details come from the tools' documentation or from our reading of the code and still need a look at one real output. None of them changes what a column means, but some change how a script should select columns.

1. The exact header and column order of the taxpasta tables (the name of the sample and count columns in the long table, the position of `name` and `lineage` in the wide tables, and the separator inside `lineage`). Select columns by name, not by position, until this is checked.
1. Whether the long table keeps the unclassified reads as a row with taxonomy ID 0, and whether a taxon absent from a sample appears as 0 or as a missing row.
1. That taxpasta names the sample columns after the report file without its extension (the `sample_id`).
1. That `sylph-tax merge` names each sample column after the `#SampleID` line, which the pipeline sets to the `sample_id` in every `.sylphmpa` (placeholders included), so that the sylph and taxpasta tables share sample names.
1. The fields of Deacon's JSON summary (`<sample_id>.deacon.json`).
1. The output of `seqkit stats` for a sample with zero clean reads, and therefore the content of its `clean_*` columns other than `clean_reads`.
1. The full column list of `dorado summary`, `seqkit stats --all` and `sylph profile`, and the metric names inside `NanoStats.txt`.
1. The content of the `filename` column of `dorado summary` when the input is a BAM file.
1. That each sylph percentage sums to 100 within a sample when `-u` is not used.
1. That `mia::importTaxpasta()` is exported in mia 1.20.0 and reads the BIOM file with its taxonomy.
1. That the arithmetic relations listed under [read_accounting.tsv](#read_accountingtsv) hold on real data, starting with `clean_reads` = `kraken2_reads` and the species and family column totals.
