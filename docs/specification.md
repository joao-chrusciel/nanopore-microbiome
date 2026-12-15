# Design specification (v0.1.0)

This document records what version 0.1.0 of nanopore-microbiome does, why each step was built the way it was, which alternatives we weighed and what is still undecided. We wrote it for two readers: a researcher who will use the count tables without being a bioinformatician, and the maintainer, who needs the reason behind each choice before changing the code. Installation and usage are in the [README](../README.md), module-level details and known pitfalls in [`pipeline_notes.md`](pipeline_notes.md), database sources in [`databases.md`](databases.md), cluster instructions in [`atria.md`](atria.md), every parameter in [`parameters.md`](parameters.md), every output file in [`outputs.md`](outputs.md), the downstream plan in [`downstream_analysis.md`](downstream_analysis.md) and the two-layer explanations of each procedure in [`methods_glossary.md`](methods_glossary.md). Papers are cited by first author and year, or by tool name and year when the paper is the tool's own (Hostile, Deacon, Cleanifier); the full references are in [`references.md`](references.md), and the three papers not yet listed there (Liu 2024, Cleanifier and Marwick 2018) carry their source in the text.

Each analytic procedure is described in two layers. First comes what happens to the reads, in plain words; then comes the technical name and the number that decides the outcome, with its threshold and direction. A plain description alone cannot be turned into a Methods section, and a technical one alone hides whether the decision makes sense, so we keep both.

Versions, sizes and defaults below were checked against the code (`src/`, `containers/`, `references/`, `parameters/`) and against primary sources on 2026-10-26. Where something is unknown or was not measured, we say so. Throughout, Gb means gigabases of sequence and GB means gigabytes of storage or memory.

## Contents

1. [Purpose and scope](#1-purpose-and-scope)
1. [Study context and data characteristics](#2-study-context-and-data-characteristics)
1. [Design principles](#3-design-principles)
1. [Steps](#4-steps)
1. [Evaluation of existing pipelines](#5-evaluation-of-existing-pipelines)
1. [Atria constraints and how the design meets them](#6-atria-constraints-and-how-the-design-meets-them)
1. [Reproducibility](#7-reproducibility)
1. [Data protection (LGPD)](#8-data-protection-lgpd)
1. [Validation status](#9-validation-status)
1. [Pending decisions](#10-pending-decisions)
1. [Roadmap](#11-roadmap)

## 1. Purpose and scope

The pipeline answers one question for each stool sample: how many sequencing reads come from each bacterial (and archaeal) species and family. It starts from the raw electrical signal written by an Oxford Nanopore Technologies (ONT) sequencer and ends with integer count tables that the downstream analysis in R can read directly. The method is shotgun metagenomics (sequencing fragments of all the DNA in a sample, rather than a single marker gene such as the 16S ribosomal RNA (rRNA) gene), and the reads are long. Most choices below follow from two facts: long, error-prone reads behave differently from short reads inside taxonomic classifiers, and the human DNA present in stool is personal data.

### In v0.1.0

The pipeline is written in Nextflow (a workflow manager that splits each step into tasks and runs every task inside a software container) and has five steps, selected with `--step` and run one at a time:

1. **databases** downloads, checks and records every reference the other steps need: the Kraken2 database (Kraken2 assigns each read to a taxon), the sylph database and its taxonomy (sylph is an independent second profiler), the host genome index, an optional Deacon index (Deacon is a second human-read filter) and the Dorado models (Dorado is ONT's basecaller).
1. **basecalling** turns POD5 files (ONT's raw signal format) into reads on a GPU (graphics processing unit), calls modified bases and splits the reads by barcode.
1. **preprocessing** reports reads per barcode, merges and deduplicates reads per sample, removes host (human or mouse) reads with Hostile (a host-read remover built on the minimap2 aligner), filters by length and quality, and records what each stage kept and removed.
1. **profiling** classifies the clean reads with Kraken2, builds count and relative-abundance tables with taxpasta (which merges per-sample classifier reports into tables), runs sylph as an independent cross-check and assembles a MultiQC report (one HTML page gathering the quality metrics of every sample).
1. **study** merges the tables of several flow cells into one set, keeping the run as a batch column.

Around the steps there are four Apptainer images (container files that package each tool at a fixed version: `dorado`, `preprocessing`, `profiling`, `multiqc`) with versions pinned in `containers/versions.txt`, parameter files for human stool, mouse stool and cell culture under `parameters/`, and three profiles (`atria` for Atria, the single-node cluster with GPUs, managed by the Slurm job scheduler, where the study is processed, see [Section 6](#6-atria-constraints-and-how-the-design-meets-them); `local`; and `test`).

### Out of v0.1.0

- Assembly and metagenome-assembled genomes (MAGs, draft genomes rebuilt from the reads of one or more samples). See the [Roadmap](#11-roadmap).
- Functional profiling (which genes and pathways are present, as opposed to which taxa).
- Bracken re-estimation of abundances. Raw Kraken2 counts are the product; the reasons are in [4.4](#44-profiling).
- Methylation analysis. Modified-base calls are made at basecalling and kept in the BAM files (compressed binary files that hold each read with its tags; see [3.2](#32-one-canonical-host-free-product)), but no methylation pileup, motif search or differential methylation runs.
- Statistics. Low-abundance and prevalence filtering, diversity, differential abundance and batch handling happen in R, following the downstream analysis plan in [`downstream_analysis.md`](downstream_analysis.md). Fixes to the reference data that need judgment (the Blastocystis relabel and the Kraken2 to sylph species synonym table, see [4.1](#41-databases)) also live there.
- Estimating residual human DNA after host removal. The default Kraken2 database has no human taxon, so it cannot measure it.
- Starting from reads basecalled by MinKNOW (ONT's sequencing software). MinKNOW wrote POD5 only for this study, so v0.1.0 has no FASTQ (plain-text reads with a quality score per base) or BAM entry point.
- Calibration against a mock community (a mix of known microbes in known proportions) and automated regression tests.

Taken together, v0.1.0 is a counting pipeline. It stops at integer read counts per taxon and leaves every analytic decision that depends on those counts to R, where thresholds stay visible and easy to change.

## 2. Study context and data characteristics

The pipeline belongs to the Developmental Cognitive Neuroscience Lab (DCNL) at PUCRS. João Henrique Chrusciel maintains it, and Carolina Luft, a postdoctoral researcher who is not a bioinformatician, leads the project and reviews its scientific choices. The first study compares the gut microbiome of patients and controls from human stool: 10 MinION flow cells (MinION is ONT's portable sequencer), each carrying 8 barcoded samples (4 patients and 4 controls), for 80 samples in total. Every flow cell is therefore a balanced block, which lets the analysis model flow cell as a block instead of correcting it away. With 40 samples per group the design detects a standardized difference of about d = 0.63 at alpha 0.05 with 80% power. Later uses will process mouse stool and cell cultures (contamination screening), which is why the host genome and the databases are parameters rather than fixed choices.

The table lists what we know about the data and what each property implies for the design. Pilot values come from flow cell FBG78390 and from the July 2026 pilot (two stool replicates, run `microbiota01`, processed with the old GitLab pipeline).

| Property | Value | Consequence for the design |
|---|---|---|
| Chemistry | R10.4.1 flow cells (FLO-MIN114), 400 bases per second, 5 kHz sampling | Dorado model family `dna_r10.4.1_e8.2_400bps` |
| Library kit | SQK-RBK114-24 rapid barcoding, no PCR (polymerase chain reaction) | The DNA keeps its native methylation, so modification models are requested at basecalling |
| Raw output | MinKNOW wrote POD5 only | The pipeline has to basecall |
| Yield | 20.65 Gb on the pilot flow cell | Basis for the GPU time estimate in [6.5](#65-gpu-one-task-at-a-time) |
| Read length | Read N50 about 3.7 kb (half of all bases sit in reads at least this long) | Short-read assumptions (Bracken distributions up to 250 or 300 bp) do not hold |
| Depth per sample | 0.95 to 4.45 Gb (a 4.7-fold imbalance) | No subsampling inside the pipeline; depth is recorded for R |
| Unassigned reads | About 15% of bases not assigned to any barcode | Barcode report and an option to keep the unclassified bin |
| MinKNOW runs | One library loading recorded as two MinKNOW runs (`Micro_01` and `RUN_02`) | Merge per sample with all read groups kept |
| Recovered POD5 | `pod5_recovered` folders may repeat reads | Deduplication by read ID |
| Host fraction | About 0.04% of reads removed against the CHM13v2.0 human reference (July pilot) | Host removal barely changes composition, but privacy still needs high sensitivity |
| Classification | 81 to 82% of reads classified with a Kraken2 database built from UHGG (the Unified Human Gastrointestinal Genome catalog) versus 22 to 23% with PlusPF-16 (a general Kraken2 database covering human, fungi, protozoa, viruses and plasmids, capped at 16 GB) in the July pilot | A gut-specific catalog is the default database |

What the pipeline calls a run (`--run_id`) is one library loading on one flow cell, for example `FBG78390_L01`. A run can span several MinKNOW runs, as in the pilot, and several basecalling invocations, as described in [6.2](#62-batching-and-resume). Hence preprocessing merges everything that belongs to a `run_id` before any per-sample analysis and only then deduplicates.

## 3. Design principles

### 3.1 Start from POD5

None of the five pipelines we evaluated ([Section 5](#5-evaluation-of-existing-pipelines)) accepts POD5. Starting from the raw signal is the only way to choose the basecalling model, to request modification models (which cannot be added later without basecalling again) and to control read identity from the first file, which deduplication depends on. In other words, the first decision with scientific consequences, the basecalling model, has to sit inside the pipeline and be recorded with its version, not in a MinKNOW setting.

### 3.2 One canonical host-free product

The canonical output of preprocessing is one BAM file per sample (`preprocessing/bam_clean/<sample>.clean.bam`). BAM (Binary Alignment Map) is a compressed binary format for sequence records; here it holds unaligned reads with all their tags. This file is host-free, deduplicated and filtered by length and quality, and it still carries the modification tags and the original read-group header. The FASTQ file next to it (a text format with the sequence and a quality score for each base) holds the same reads under the same IDs; it exists because the classifiers read FASTQ, and it can be rebuilt from the BAM with `samtools fastq` at any time. The merged BAM before host removal is not published by default (`publish_raw_bam = false`); the per-barcode BAMs of each batch (`basecalling/bam/<chunk>__<barcode>.bam`) are published, because preprocessing reads them, and they still contain human reads ([Section 8](#8-data-protection-lgpd)). A single canonical product limits disk use under the informal 250 GB per-user quota and makes it clear which file may leave the cluster.

### 3.3 Methylation tags preserved

Dorado writes modified-base calls as MM and ML tags (tags of the SAM/BAM format that record which bases are modified and with what probability). Most host-removal tools read FASTQ and lose those tags, Hostile included. We therefore decide which reads are host on a temporary FASTQ, collect the IDs of the reads to keep, and select exactly those reads from the original BAM with `samtools view -N`, in the same pass as the length and quality filter. `samtools view` copies every selected record unchanged, so MM, ML and every other tag survive, and so does the `@RG` header that names the basecalling and modification models. Hence a later methylation layer can start from the clean BAM without basecalling again.

### 3.4 Explicit and pinned versions

Every tool version lives in `containers/versions.txt` and reaches the image builds as a build argument, and so do the digests of the two base images; the only packages the definition files install without a pinned version are the Debian helpers `ca-certificates`, `wget` and `procps` in the dorado image (the dependencies of the pinned packages are still resolved at build time, see [Section 7](#7-reproducibility)). Dorado models are named in full with their version (`dna_r10.4.1_e8.2_400bps_sup@v5.2.0`, never the alias `sup`), and every database file is recorded with its size and SHA-256 checksum (a fingerprint that changes if a single byte changes). We avoided release candidates and releases younger than two weeks on 2026-10-26, which ruled out Kraken2 2.18.0-RC1 and Deacon 0.19.0 and 0.19.1. A pinned version is also what a Methods section has to report, so the same file serves both purposes.

### 3.5 Databases as parameters

The Kraken2 database, the sylph database and taxonomy, the host genome and the Deacon index are parameters looked up by name in `references/database_catalog.tsv`. No path to anyone's home directory is hard-coded; every location derives from `--databases_root`, `--data_root` and `--results_root`, or from an explicit path parameter. Adding a database means adding a catalog row, not editing code, so the same pipeline serves human stool, mouse stool and cell culture through different parameter files.

### 3.6 Fits the Atria QOS

Atria's QOS (quality of service, the per-user limits set by the Slurm scheduler) allows 50 CPUs (central processing units, counted as threads), 56 GB of memory, 4 GPUs, a 4-day walltime and 2 submitted jobs per user. The pipeline runs Nextflow inside one Slurm allocation with the local executor, no task label asks for more than 32 GB, and the memory-heavy classifier and the GPU task run one at a time. [Section 6](#6-atria-constraints-and-how-the-design-meets-them) gives the arithmetic.

### 3.7 No comments in code

The code carries no comments, not even one-line pointers. The reason behind each choice is written in [`pipeline_notes.md`](pipeline_notes.md), under the section named after the module, in the same commit that introduces the choice. Errors stop the run with `error()` and a message saying what to fix, and every task takes its thread count from `task.cpus` instead of separate thread parameters.

### 3.8 Stubs for testing

Every process that calls an external tool has a `stub:` block that creates empty or minimal outputs with the right names. The three processes that only run awk, sort and join (`BARCODE_REPORT`, `CROSS_SAMPLE_DUPLICATES` and `READ_ACCOUNTING`) have none, so the stub run executes their real code on the stub outputs. With `-profile test -stub-run`, the five steps run end to end on placeholder files in seconds, without containers, GPUs or data, which checks the wiring (channels, file names, joins) on any laptop. A stub run says nothing about results; [Section 9](#9-validation-status) states what has and has not been tested.

Relative to the old GitLab pipeline (`dcnl/nanopore`, mtDNA methylation), we kept the structure (Nextflow DSL2, the current Nextflow language; `--step`; parameter YAML files per project; a notes file organized by module) and changed nine things: no inline comments; explicit `task.cpus`; `error()` instead of `println` followed by `System.exit`; no hard-coded maintainer paths; sorted, deterministic batching of input files; keyed joins (files paired by sample name rather than by the order in which they arrive); one image per stage instead of one image for everything; stub blocks; and no helper `.sh` scripts.

## 4. Steps

| Step | Runs on | Reads from | Writes to | Images |
|---|---|---|---|---|
| databases | CPU, needs internet | `references/database_catalog.tsv` | `<databases_root>/` | preprocessing, dorado |
| basecalling | GPU | `<data_root>/raw/<run_id>/` (or `--pod5_path`) | `<results_root>/<run_id>/basecalling/` | dorado |
| preprocessing | CPU | `basecalling/bam/`, `basecalling/summaries/`, samplesheet | `<results_root>/<run_id>/preprocessing/` | preprocessing |
| profiling | CPU | `preprocessing/reports/read_accounting.tsv` (the sample manifest), `preprocessing/fastq_clean/`, metrics and reports | `<results_root>/<run_id>/profiling/` | profiling, preprocessing (read accounting), multiqc |
| study | CPU | profiling and preprocessing outputs of every run in `--study_runs`, filtered by each run's sample manifest, plus the Kraken2 taxonomy under `<databases_root>` | `<results_root>/study_<project_name>/` | profiling, preprocessing |

```mermaid
flowchart LR
    P[POD5 files] --> B[basecalling<br/>Dorado on GPU]
    B --> D[preprocessing<br/>merge, deduplicate,<br/>remove host, filter]
    D --> F[profiling<br/>Kraken2, taxpasta,<br/>sylph, MultiQC]
    F --> S[study<br/>merge runs]
    DB[databases] -.-> B
    DB -.-> D
    DB -.-> F
    DB -.-> S
```

The diagram shows the POD5 files of one run going through basecalling, preprocessing and profiling, with the study step merging several runs at the end; the databases step supplies models and references to the three middle steps, and the Kraken2 taxonomy to the study step. Run reports (trace, timeline and execution report) go to `<results_root>/pipeline_info/` for every step. `nextflow.config` builds these paths after the profiles, so a `results_root` set by a profile reaches them too; with `-profile test`, for instance, they go to `tests/results/pipeline_info/`.

### 4.1 databases

**What it does.** In plain words, this step fetches every reference file once, checks it against the publisher's fingerprint when one exists, and records our own fingerprint of each file, so any later run can show exactly which files it used. Technically, the step reads the catalog (`references/database_catalog.tsv`, with columns `kind`, `name`, `file`, `url`, `checksum_type`, `checksum`), selects the rows for the requested groups and the names set in the parameters, downloads each file with `wget` (5 tries, resumable) and checks it against the upstream MD5 or SHA-256 checksum when one is published. Files land in a fixed layout under `--databases_root`: `dorado_models/<model>/`, `kraken2/<name>/`, `sylph/<name>/`, `sylph_taxonomy/<name>/`, `host/<name>.fa.gz` with its index `host/<name>.mmi`, and `deacon/<name>/`. The host FASTA is indexed once with `minimap2 -x map-ont` (the minimap2 preset for ONT reads), producing the `.mmi` index Hostile uses later. Kraken2 tarballs (kind `kraken2_tar`, used for PlusPF-16) are checked by the MD5 of the archive, unpacked and deleted. Dorado models are fetched with `dorado download --model <exact name>`, one call per model (the basecalling model plus each modification model). Finally the step writes `db_manifest_<timestamp>.tsv` with one row per file: kind, name, file, source, size in bytes, SHA-256 and the type of upstream checksum. For a model directory, the row holds the directory size and a SHA-256 computed over the sorted list of its file checksums.

*What is skipped.* Before anything is downloaded, the step checks `--databases`: only `dorado_models`, `kraken2`, `sylph` and `host` are accepted, and any other name or an empty value stops the run. It then looks for each selected file under `--databases_root`, and a file that is already there is not downloaded again (the log says "Already in <databases_root>, not downloaded again: ..."). For a host genome both the `.fa.gz` and the `.mmi` must exist, for the PlusPF-16 archive the three files `hash.k2d`, `opts.k2d` and `taxo.k2d`, and for a Dorado model its folder. Hence the `db_manifest_<timestamp>.tsv` of a launch covers only the files downloaded in that launch, and earlier downloads are covered by earlier manifests, with one exception: files that finished in a launch that failed are moved into `--databases_root` but recorded in no manifest (our reading of the code, not tested; see [`databases.md`](databases.md#the-manifest)). The check only asks whether the file exists; it does not verify integrity, which is what the SHA-256 recorded in the earlier manifest is for.

**Tools and versions.** `wget` 1.25.0 and minimap2 2.31 from the preprocessing image; Dorado 2.1.2 from the dorado image.

**Key parameters and defaults.**

| Parameter | Default | Meaning |
|---|---|---|
| `--databases` | `dorado_models,kraken2,sylph,host` | Groups to download (only these four names are accepted) |
| `--databases_root` | `databases/` at the repository root | Where every database lives |
| `--database_catalog` | `references/database_catalog.tsv` | Sources and checksums |
| `--kraken2_db_name` | `human-gut_v3.0` | Kraken2 database |
| `--sylph_db_name` / `--sylph_taxonomy` | `gtdb-r232-c200-dbv2` / `GTDB_r232` | sylph database and taxonomy |
| `--host_name` | `human-t2t-hla-argos985` | Host genome |
| `--host_deacon_name` | none | Optional Deacon index for a second host pass |
| `--basecall_model`, `--basecall_mods` | see [4.2](#42-basecalling) | Dorado models to download |

**What the catalog holds in v0.1.0.**

| Kind | Name | Use | Upstream checksum |
|---|---|---|---|
| kraken2 | `human-gut_v3.0` | Default for human stool: human gut catalog v3.0 (UHGG) from MGnify, the European Bioinformatics Institute's microbiome resource, with GTDB r232 taxonomy (GTDB: Genome Taxonomy Database) | None published |
| kraken2 | `human-gut_v2.0.2` | Continuity with the July pilot (GTDB r202 taxonomy) | None published |
| kraken2 | `mouse-gut_v1.0` | Mouse stool | None published |
| kraken2_tar | `pluspf_16_20260626` | Cell culture and broad screening (includes human, fungi, protozoa, viruses) | MD5 of the archive |
| sylph | `gtdb-r232-c200-dbv2` | Cross-check profiler | MD5 from the Google Cloud mirror |
| sylph_taxonomy | `GTDB_r232` | Lineages for sylph-tax | MD5 (Zenodo) |
| host | `human-t2t-hla-argos985` | Default human host | SHA-256 (Hostile manifest) |
| host | `human-t2t-hla` | Unmasked human alternative | SHA-256 |
| host | `mouse-mm39` | Mouse host (byte-identical to GRCm39, the current mouse reference genome, as distributed by NCBI, the US National Center for Biotechnology Information; checked by SHA-256) | SHA-256 |
| host | `cho-crigri-picrh-1.0` | CHO (Chinese hamster ovary) cell lines | MD5 (NCBI) |
| host | `vero-who-p1.0` | Vero cell lines (GenBank GCA_015252025.1; its twin in RefSeq, NCBI's curated collection, is suppressed) | MD5 (NCBI) |
| host | `bovine-ars-ucd2.0` | Fetal bovine serum DNA in cell culture | MD5 (NCBI) |
| deacon | `panhuman-1` | Optional second human pass | None published |
| deacon | `panmouse-1` | Optional second mouse pass | None published |

From the MGnify Kraken2 folders we download only `hash.k2d`, `opts.k2d`, `taxo.k2d`, `seqid2taxid.map` and `taxonomy/{names,nodes}.dmp`. The genome library (15.3 GB), `database.kraken` (3.0 GB) and the Bracken k-mer distributions are skipped, because v0.1.0 neither rebuilds the database nor runs Bracken.

**Why this design.** Two facts drove it. First, MGnify publishes no checksums for its Kraken2 databases, and UHGG v3.0 looks like a soft release: its files are dated 2026-09-30, the README was edited on 2026-10-21, the MGnify programmatic interface (API) returns 404 for the catalog and we found no announcement or paper. The files could therefore change under the same URL. Recording our own SHA-256 at download time freezes the snapshot we used; a later download with a different checksum is, for our purposes, a different database. Second, Hostile builds its minimap2 index on first use, next to the FASTA. Several tasks building the same index at once would race, and a read-only bind would make the build fail. Building the `.mmi` once in this step, with the pinned minimap2, and running Hostile with `--airplane` (no network calls) avoids both problems. Dorado models are downloaded by exact name because `dorado download` without `--model` fetches every model, and models auto-downloaded during basecalling go to the working directory and are deleted when the run ends. A rerun skips what is already on disk instead of relying on `-resume`, because every finished download is moved out of the work directory into `--databases_root` (publishDir mode `move`), so `-resume` has nothing left to reuse.

**Alternatives considered.**

- A database sheet in the style of nf-core/taxprofiler (columns `tool`, `db_name`, `db_params`, `db_path`). It assumes the databases already exist and records neither source nor checksum. The catalog adds both while keeping a new database a row rather than code.
- `hostile index fetch` at run time. It needs network access from the task and leaves the index build to the first task, with the race described above.
- Baking the Dorado models into the image. They are small (the archive of the SUP, super-accuracy, v5.2.0 model is about 187 MB and each modification model about 38 MB), and the container research favored this route. We kept the models in the databases directory instead. One consequence is that switching between SUP and HAC (high-accuracy) models ([pending decision 1](#10-pending-decisions)) does not require rebuilding the image, while the manifest records which model files were used. This choice is open to revision.
- Mirroring the full MGnify folder. It adds about 18 GB (library plus `database.kraken`) that only a Bracken rebuild would use.

**Known database issues.** These are properties of the reference data, not of our code, and anyone using the tables should know them.

1. UHGG v3.0 is a soft release with no published checksums. We freeze it through the manifest, watch for v3.0.x patches and plan to compare it with v2.0.2 on the pilot. About a third of the v2.0.2 species names (1,119 of 3,443) do not exist in GTDB r232, so tables from the two versions have to be bridged by name, with a crosswalk, not by taxonomic ID.
1. Kraken2 species resolution is 6,348 GTDB species names, not the 6,461 UHGG species clusters: 216 clusters share 103 names, and each shared name becomes one taxon. In addition, 303 species, 19 genera and 6 families are placeholders named after an MGYG accession (the UHGG genome identifier), and 113 of the 280 families carry placeholder or suffixed names (for example CAG-272, UBA1381, Burkholderiaceae_B). Taxonomic IDs are internal to each database build and change between versions, so tables are joined on names or lineages, never on IDs.
1. Blastocystis, a eukaryote common in human stool, is mislabeled as Archaea in three lineages (representatives MGYG000825234, which sits as a phylum-level node directly under Archaea, MGYG000840688 and MGYG000903611). Blastocystis reads therefore show up as archaeal "families" named after MGYG accessions and must be relabeled or dropped downstream.
1. UHGG v3.0 has no "Escherichia coli" node: the gut E. coli cluster is named "ECMA0423 sp047199055". GTDB r232 keeps both names, so sylph may report either one. Joining Kraken2 and sylph results, or comparing with the literature, needs a species synonym table. Two other renames to expect: Methanobrevibacter smithii is now Methanocatella smithii, and Clostridium perfringens is now Sarcina perfringens.
1. GTDB and NCBI place several gut genera in different families: Prevotella in Bacteroidaceae (GTDB) versus Prevotellaceae (NCBI); Faecalibacterium and Ruminococcus in Ruminococcaceae versus Oscillospiraceae; Dialister in Dialisteraceae versus Veillonellaceae. Family-level comparisons with NCBI-based studies need a crosswalk.
1. The UHGG database holds prokaryotes only and no human taxon. Relative abundances therefore exclude fungi and viruses by construction, and residual human DNA cannot be measured with it.
1. mouse-gut v1.0 (built in 2023) uses an older GTDB release than r232; its names (Bacillota and similar) place it after r207, but the exact release is unconfirmed. Its names do not join directly with sylph's r232 names.
1. Family sums are not protected against taxon-specific measurement bias. McLaren (2019) showed that ratios between taxa are invariant to that bias but sums over groups of taxa are not. Hence the primary differential-abundance contrast is at species level, and family-level results are descriptive or sensitivity outputs.

### 4.2 basecalling

**What it does.** The step finds POD5 files recursively under `<data_root>/raw/<run_id>/` (or `--pod5_path`), sorts their paths, splits the sorted list into batches of `--pod5_batch_size` files (default 100) and runs one basecalling task per batch. Each task runs `dorado basecaller` and writes an unaligned BAM to standard output, then checks it with `samtools quickcheck -u` (the `-u` flag accepts unaligned files, which have no `@SQ` reference lines in the header; without it, samtools 1.16.1 rejects every unaligned Dorado BAM). A second task per batch writes a per-read summary (`dorado summary`) and splits the BAM by the barcode the basecaller already assigned (`dorado demux --no-classify`). The result is one BAM per barcode per batch, named `<chunk>__<barcode>.bam`, where `<chunk>` is the batch name, plus one for unclassified reads, published under `basecalling/bam/`, and one summary per batch under `basecalling/summaries/`. Batch names come from the first file of the batch (`<parent folder>_<file name without extension>`), so they stay the same if the step is run again on the same files. If two batches of the same launch would get the same name (folders of the same name whose first files share a name), the step stops before basecalling, because their BAMs would overwrite each other. Collisions across separate launches, as in staged basecalling ([6.2](#62-batching-and-resume)), are not detected by the code, so the manual check in [`atria.md`](atria.md) still applies.

*Barcode labels after demux.* `dorado demux` writes nested folders (`demux/<experiment>/<sample>/<run>/bam_pass|bam_fail/<barcode>/file.bam`), and the task takes the barcode of each file from the folder directly above it, never from a match anywhere in the path. The experiment and sample names come from MinKNOW as free text and could themselves contain `barcode07` or `unclassified`, and a match on the whole path could then send reads to the wrong barcode. File lists are sorted, so the merge order is the same on every run, and the task stops with an explicit message if demux wrote no BAM or if a folder name is neither `barcodeNN` nor `unclassified`.

*Basecalling and modified bases.* A neural network reads the electrical signal of each DNA molecule passing through the pore and translates it into bases. A second set of networks looks at the same signal around each adenine and cytosine and estimates the probability that the base carries a methyl group. Technically, this is `dorado basecaller` with the model `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` and the modification models `4mC_5mC@v1` and `6mA@v1`, with calls stored as MM and ML tags. Reads whose mean quality score is below 9 (`--min-qscore 9`; quality scores are on the Phred scale, where Q10 means one expected error in 10 bases) are discarded at this point and never written.

*Barcodes.* Before pooling, each sample's DNA was tagged with a short known sequence (its barcode). Dorado finds that tag at the start of each read, records which sample the read belongs to and trims the tag away. Technically, this is `--kit-name SQK-RBK114-24` with `--trim all` (adapters, primers and barcodes); Dorado's trimming rewrites the MM and ML tags consistently, so the modification calls stay valid. Reads without a confident barcode go to the unclassified bin.

**Tool and version.** Dorado 2.1.2, in an image built on Debian 12 slim from ONT's release tarball, with Debian's samtools 1.16.1-1 for the BAM checks. Dorado 2.x needs an NVIDIA driver that supports CUDA 12.8 (CUDA is NVIDIA's GPU computing platform).

**Key parameters and defaults.**

| Parameter | Default | Meaning |
|---|---|---|
| `--basecall_model` | `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` | Basecalling model (SUP, super-accuracy) |
| `--basecall_mods` | `4mC_5mC@v1,6mA@v1` | Modification models |
| `--barcoding_kit` | `SQK-RBK114-24` | Barcoding kit |
| `--basecall_trim` | `all` | Trim adapters, primers and barcodes |
| `--qscore_thresh` | `9` | Minimum mean quality written by Dorado |
| `--pod5_batch_size` | `100` | POD5 files per basecalling task |
| `--gpu_devices` | `all` | Passed as `--device cuda:all` |
| `--models_dir` | `<databases_root>/dorado_models` | Where the models are read from |
| `--pod5_path` | `<data_root>/raw/<run_id>` | Where the POD5 files are found |

**Why these choices.**

- *Dorado 2.1.2.* It is the newest stable release (2026-08-26). Only the 2.x line has the HAC v6.0.0 model and the updated modification models, and 2.1.2 fixes two bugs that matter here: the `barcode_arrangement` column of `dorado summary`, which always read "unclassified" before (the barcode report depends on it), and the non-determinism of HAC v6.0.0. The cost is the CUDA 12.8 requirement (a driver of at least 570.26 natively, or at least 525 through CUDA 12.x minor-version compatibility), which has not been checked on Atria yet ([pending decision 7](#10-pending-decisions)).
- *SUP v5.2.0 as the default.* The primary aim is taxonomy, so read accuracy comes first. SUP v5.2.0 is the newest model of the super-accuracy tier, the most validated simplex accuracy tier for this chemistry; no SUP v6.0.0 exists, and we found no per-read accuracy comparison between SUP v5.2.0 and HAC v6.0.0. HAC (high-accuracy) v6.0.0 is the alternative, and the choice is [pending decision 1](#10-pending-decisions). In its favor, ONT reports better basecall accuracy at bacterial methylation motifs and better modification models (without figures), one user reported that the v5.2.0 6mA model found 0 of 1,846 EcoRI sites that the v6 model called at about 99% (Dorado issue 1538, anecdotal), and Dorado's own benchmark table puts HAC v6.0.0 at about 5 times the speed of SUP v5.2.0 on an RTX A6000.
- *4mC_5mC plus 6mA.* Dorado allows one modification model per canonical base, so a cytosine model (4mC_5mC) and an adenine model (6mA) can run together, covering the methylation types expected in bacterial DNA. The calls exist only if requested at basecalling, and basecalling again would mean staging about 253 GiB of POD5 per flow cell a second time.
- *BAM to standard output, then demux.* Dorado's `--output-dir` mode writes MinKNOW-style nested folders and cannot be combined with `--resume-from`, and `dorado demux` in 2.x no longer reads from standard input, so the batch BAM is written to a file and split by a second task. `--emit-fastq` is refused when modification models are loaded, so BAM is mandatory anyway.
- *Batches of POD5 files instead of one task per flow cell.* A failed or interrupted task costs one batch, `-resume` skips finished batches after the 4-day walltime, and the step can run several times for the same `run_id` on different POD5 subsets ([6.2](#62-batching-and-resume)). Dorado's own `--resume-from` is fragile inside Nextflow, because a retried task gets a new work directory.
- *An explicit `--device cuda:all`.* Dorado's default device, `auto`, silently falls back to the CPU when no GPU is visible (for example, in a container started without `--nv`). An explicit CUDA device makes a wrong setup fail at once instead of basecalling on the CPU for days.
- *Q9 at basecalling and Q10 later.* Reads below Q9 never reach disk, while the analysis threshold is applied with samtools in preprocessing, so it can be changed without basecalling again as long as it stays at Q9 or above; a lower threshold would need basecalling again.
- *No `--emit-moves`.* Move tables add size and are needed only for signal-level reanalysis or for the move-aware models of `dorado polish`, which matters only for the assembly layer in the Roadmap.

**Alternatives considered.**

- HAC v6.0.0 with the same modification models ([pending decision 1](#10-pending-decisions)).
- epi2me-labs/wf-basecalling v1.5.9, ONT's own POD5 workflow. It ships Dorado 1.4.0, accepts a single modification model (so 6mA and 4mC_5mC cannot be requested together), lists models only up to v5.2.0 and demultiplexes only reads with a quality of at least 10. We used it as a structural reference only.
- Dorado 1.x (1.4.0, the last 1.x feature release, or 1.3.4, a backport release) if Atria's driver cannot run CUDA 12.8 builds. Neither has the v6 models.
- Dorado `--output-dir`, which removes the demux task but loses resumability.
- Canonical basecalling now and modification calling later, which requires keeping the POD5 files, something the disk quota does not allow.

### 4.3 preprocessing

Preprocessing turns the per-batch, per-barcode BAMs of one run into one clean BAM and one FASTQ per sample, together with a record of every read removed on the way. The samplesheet (a CSV, comma-separated values, file with columns `run_id`, `barcode`, `sample_id`) is validated first: barcodes must look like `barcode09`; sample IDs must start with a letter and use only letters, numbers, `_` or `-` (and may not be `unclassified`); a `run_id` and `barcode` pair may appear only once; and a `sample_id` may not appear in more than one `run_id`. Several barcodes may map to one sample, in which case their reads are merged. Before any task starts, the step also compares the samplesheet barcodes of the run with the barcodes present in `basecalling/bam/`. A samplesheet barcode with no BAM gives a warning and is left out (it shows as `missing` in `barcode_counts.tsv`), and if no samplesheet barcode of the run has a BAM, the step stops with an error that lists the barcodes it found.

**Reads per barcode (`BARCODE_REPORT`).** We count the reads of every barcode across all batch summaries and compare them with what the samplesheet says should be there. A barcode with reads that is not in the samplesheet points to DNA left over from a previous library on the same flow cell, or to misassignment. Technically, the report gives reads, bases, mean quality and percentage of all reads per barcode, with a status: `expected` (in the samplesheet, with reads), `missing` (in the samplesheet, no reads), `unexpected` (reads but not in the samplesheet, the carryover check) or `unclassified`. Any `unexpected` barcode with reads deserves inspection; v0.1.0 flags it in the table and the MultiQC report but applies no automatic threshold.

**Merging and deduplication (`MERGE_DEDUP`, `CROSS_SAMPLE_DUPLICATES`).** All batches of a sample, including those from both MinKNOW runs of the same loading, are joined into one file. If the same read appears more than once, only the first copy is kept. We then check whether any read appears in two different samples, which should never happen. Technically, `samtools cat` merges the batches under a combined header that keeps every `@RG` line (so each MinKNOW run and model stays recorded); duplicates are identified by read name, and the first occurrence in sorted batch order is kept; the task fails unless the number of records kept equals the number of unique read IDs. The metrics are `reads_merged` and `duplicates_removed` (expected 0 unless recovered files overlap), and read IDs shared between samples are listed in `reports/cross_sample_duplicates.tsv` (expected empty). Dorado has no handling for duplicate read IDs, so duplicates from `pod5_recovered` would reach the BAM, and the later `samtools view -N` would silently double them; removing them with `pod5 merge --merge-duplicate-reads` before basecalling would double the POD5 disk use instead.

**Read statistics before filtering (`READ_STATS`, stage `raw`).** `seqkit stats --all` on the deduplicated BAM gives reads, bases, mean length, N50 and mean quality per sample.

**Host depletion (`HOST_DEPLETION`).** Every read is compared with the host genome (human, mouse or a cell line). A read that lines up anywhere on the host genome, even partly, is treated as host and removed. The removal works by listing the reads to keep; the next task (the length and quality filter) copies exactly those reads from the original file, so their methylation tags are untouched. Optionally, a second tool with a different method checks the survivors against many human genomes and removes any further matches.

Technically, `samtools fastq -n` writes a temporary FASTQ, and `hostile clean --aligner minimap2 --index <host>.mmi --threads <task.cpus> --airplane` (Hostile 2.0.2) aligns it with minimap2, secondary alignments off, keeping only reads whose primary record is unmapped. The decision rule is any mapped primary alignment means host, with no MAPQ (mapping quality) or aligned-fraction threshold. The optional second pass is `deacon filter` (Deacon 0.18.0) with the `panhuman-1` index and its defaults: a read counts as host when it shares at least 2 minimizers (short sequence words sampled along the read) and at least 1% of its minimizers with the index (`-a 2` and `-r 0.01`, both required). The kept IDs come from `seqkit seq --name --only-id` and are written to `<sample>.keep_ids.txt`; the task writes no BAM of its own. Two count checks make the task fail if something went wrong: reads entering (primary records only, `-F 0x900`) must equal Hostile's `reads_in`, and the records of the deduplicated BAM that match the kept IDs (`samtools view -c -N`) must equal the number of kept IDs. Besides the keep list, the task emits Hostile's JSON report, the Deacon summary `<sample>.deacon.json` when the Deacon pass runs (both published to `preprocessing/host_depletion/`) and a metrics file with `host_index` (the index file used), `host_reads_removed_hostile`, `host_reads_removed_deacon`, `host_pct` (100 times removed over input, computed from the counts rather than taken from Hostile, whose own proportion is rounded to 5 decimals) and `host_free_reads`. Temporary FASTQ files are deleted at the end of a successful task; a task that fails before that point leaves them, human reads included, in its work directory.

The default index, `human-t2t-hla-argos985`, combines T2T-CHM13v2.0 (the complete, telomere-to-telomere human reference) with IPD-IMGT/HLA 3.51 sequences (the highly variable human leukocyte antigen genes, which a single reference cannot represent), and masks 317,973 positions (0.010%) that match 985 FDA-ARGOS bacterial genomes (a curated set of microbial reference genomes, mostly clinical pathogens).

Why this design:

- Hostile with minimap2 is the benchmarked approach for ONT reads. In the Hostile paper (2023), 0.038% of human ONT reads were retained and 99.989% of simulated bacterial reads were kept, and masking cut bacterial false removals from 891 to 251 reads while human retention moved from 0.038029% to 0.038069%. Hall (2024), on real ONT data held out from every database, found Hostile and plain minimap2 the most accurate (Youden index 0.984, where 1 means perfect sensitivity and specificity), ahead of a Kraken2 human database (0.979) and NCBI's human read scrubber (0.974). The masking gain is an in-sample estimate (the same 985 genomes were used to mask and to test), so its size for gut commensals is unknown.
- No MAPQ filter. Human reads in repeats map with MAPQ 0, and a MAPQ threshold would leave them in the data, which is a privacy leak. A read that is part human and part microbial (a chimera, rare in transposase-based rapid libraries) is removed whole, at negligible cost to abundances.
- Specificity matters little for overall composition here. The pilot removed about 0.04% of reads, so even if every removed read were microbial, the overall distortion would be at most about 0.04%. The real risk is a loss concentrated in a few taxa with human-like sequence, which v0.1.0 does not measure.
- A keep-list rather than a remove-list. If Hostile's output were truncated, a keep-list would lose reads, which shows up as a higher `host_pct` (computed from the kept IDs), while a remove-list would leak host reads.
- The `map-ont` preset. A prebuilt `.mmi` fixes the seeding parameters (k and w), so the `lr:hq` preset used by nf-core/mag would need a second index, and we found no benchmark of the two presets for host depletion of R10.4.1 reads.
- Explicit `--threads`. Without it, Hostile sizes itself from every CPU visible on the node rather than from the Slurm allocation, splitting threads about 2 to 1 between minimap2 and compression.
- Deacon as an option. `panhuman-1` adds the haplotype diversity of the Human Pangenome Reference Consortium, possibly relevant for an admixed Brazilian cohort. In the Deacon preprint (2025), on simulated ONT reads, human false-negative rates were similar (4e-5 for Deacon, 5e-5 for Hostile) and Deacon's bacterial false-positive rate was lower (1e-4 versus 2e-3). Hostile ran there with its unmasked index, and specificity was measured on the same genomes subtracted from `panhuman-1`, so part of that gap is an artifact. Running it is a privacy decision ([pending decision 3](#10-pending-decisions)).

Alternatives considered:

- ONT's route, `samtools fastq -T '*' | minimap2 -ax map-ont -y | samtools view -f 4`: one pass that keeps the exported tags, but it replaces Dorado's header and needs a reheader.
- The host step of wf-metagenomics: minimap2 runs without `-y`, so MM and ML never reach the output, and host BAMs are published by default.
- `dorado aligner`: it strips MM, ML and MN (the tag recording the read length that the MM and ML offsets refer to) from every secondary and supplementary record unless `-Y` is set, its documentation does not say whether unmapped reads are written, and its default preset is `lr:hq`.
- Host IDs from a minimap2 PAF file (minimap2's tabular alignment format) followed by `samtools view -N ^ids`: the same rule plus the aligned fraction of each read, but custom code with no JSON report.
- Kraken2-based removal (nohuman): Kraken2-based tools had the highest long-read false-positive rates in the Deacon preprint (simulated ONT reads) and in Cleanifier (2026, PacBio reads; *Bioinformatics*, https://doi.org/10.1093/bioinformatics/btaf632).
- NCBI's sra-human-scrubber: it masks human reads with N by default, which would invalidate the MM offsets, and it had the lowest sensitivity on real ONT data in Hall (2024), at 0.977.

**Length and quality filter (`FILTER_READS`).** We drop reads shorter than 1,000 bases or with a mean quality below 10, because short reads lower classification precision and low-quality reads carry more sequencing errors into the k-mer lookup that the classifier relies on (k-mers are short sequence words of fixed length k; see [4.4](#44-profiling)). Technically, the task reads the deduplicated BAM together with the keep list from host depletion and writes the clean BAM in one pass, `samtools view -N <sample>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'`; `qs` is Dorado's mean read quality, so the filter uses the same quality definition as the basecaller. A read is kept when its ID is in the keep list, its length is at least `--min_read_length` (1000) and its `qs` is at least `--min_read_qscore` (10). Records are copied unchanged, so the MM and ML tags and the `@RG` header survive, and no intermediate host-free BAM is written, which saves one full-size BAM per sample in the work directory. The 1,000 bp default matches nf-core/taxprofiler and nf-core/mag, and Van Uffelen (2024) filtered at more than 1,000 bp and Q above 7 in its benchmark. Portik (2022) found that reads under 2 kb lowered precision and recommended removing them, while Marić (2024) found that keeping only the longest reads lowered accuracy, because read-length distributions differ between organisms. We therefore keep 1,000 bp as the primary cut and leave 2,000 bp as a sensitivity analysis. Q10 agrees with the suggestion in the Melon documentation (Q10 and at least 1 kb before profiling) and with the default of wf-basecalling. Filtering with samtools on the BAM keeps the tags and needs no extra tool. Nothing is subsampled: taxprofiler's Filtlong option, for instance, keeps at most 500,000,000 bases per sample by default, which would cut every sample here to about 0.5 Gb and change depth silently. chopper (mag's default) and nanoq (taxprofiler's) were the alternatives; both read FASTQ and would lose the tags.

*A sample with no read left.* If no read of a sample survives host depletion and the filter, the task does not stop the run. It writes the empty clean BAM, prints a warning and writes no FASTQ; the sample is then skipped by NanoPlot and by profiling, and it still appears in `read_accounting.tsv` with `clean_reads` 0. In other words, a sample that loses every read does not hold back the other samples of the run, and the loss stays visible in the accounting.

**Read statistics after filtering and NanoPlot.** `seqkit stats` runs again on the clean BAM (stage `clean`). NanoPlot 1.48.0, for every sample with at least one clean read, reads the clean BAM directly (`--ubam`) with `--no_static --tsv_stats`, because static image export with kaleido 1.x needs a Chrome browser that the offline image does not have.

**Read accounting (`READ_ACCOUNTING`).** One table, one row per sample, with a column for every count kept or removed at every stage, so that any sample's losses can be traced. Technically, each stage writes a long metrics file (`<sample>.metrics_1_dedup.tsv`, `metrics_2_raw`, `metrics_3_host` and `metrics_4_clean`; profiling adds `metrics_5_kraken2`), and the module pivots them into `reports/read_accounting.tsv` plus a MultiQC table, with `NA` for missing values. The table is built from the outputs of the tasks of this preprocessing run, not from the published folders, so it also serves as the sample manifest that profiling and study read ([4.4](#44-profiling)).

**Tools and versions.** samtools 1.24, minimap2 2.31, Hostile 2.0.2, Deacon 0.18.0, seqkit 2.14.0 and NanoPlot 1.48.0, all in the preprocessing image.

**Key parameters and defaults.**

| Parameter | Default | Meaning |
|---|---|---|
| `--samplesheet` | required | CSV with `run_id`, `barcode`, `sample_id` |
| `--keep_unclassified` | `false` | Process the unclassified bin as a sample named `<run_id>_unclassified` |
| `--host_name` / `--host_index` | `human-t2t-hla-argos985` / derived | Host genome and its `.mmi` |
| `--host_deacon_name` / `--host_deacon_index` | none | Optional Deacon second pass |
| `--min_read_length` | `1000` | Minimum read length in bases |
| `--min_read_qscore` | `10` | Minimum Dorado mean quality (`qs`) |
| `--enable_nanoplot` | `true` | NanoPlot reports on the clean BAM |
| `--publish_raw_bam` | `false` | Publish the merged BAM before host removal |

### 4.4 profiling

**What it does.** Kraken2 classifies the clean FASTQ of each sample and writes a report per sample (`.kreport`) plus a compressed per-read table with four columns (classified or not, read ID, taxonomic ID, read length). A metrics file per sample records the totals. taxpasta merges the reports into count and relative-abundance tables, sylph profiles the same reads as an independent check, the read accounting table gains the classification columns, and MultiQC gathers everything into one report.

*Which samples are profiled.* A published folder can still hold files of a sample that is no longer part of the run (a sample renamed in the samplesheet, for example, or leftovers of an older preprocessing run), so profiling does not take every file it finds there. Technically, it reads `<results_root>/<run_id>/preprocessing/reports/read_accounting.tsv` as the sample manifest and stops if that table is missing. Files of samples not in the manifest are ignored with a warning that names them; samples with `clean_reads` 0 are not profiled, also with a warning; and a sample in the manifest with reads but no clean FASTQ stops the step with an error, since the folder and the manifest then disagree.

*Classification.* Kraken2 cuts each read into short overlapping words, looks each word up in a catalog built from known gut genomes and assigns the read to the most specific taxon its words agree on; when the words point to several related species, the read goes to their common ancestor (a genus or a family) instead. Technically, this is k-mer classification with a lowest-common-ancestor rule (k = 35 and minimizer length 31 for the MGnify databases). `--confidence 0.0` sets the fraction of a read's k-mers that must support the final label (0 accepts any label; higher is stricter), and `--minimum-hit-groups 2` requires at least two distinct groups of k-mers to hit the database before a read is classified (higher is stricter).

*Species and family counts.* The species count is the number of reads assigned to that species or to anything below it (in the default UHGG database nothing sits below species, so these are the reads assigned exactly to the species); the family count is the number of reads assigned to the family or to anything inside it. Reads assigned only to a higher level, such as a phylum, are not counted at species or family, but they stay in the accounting. Technically, `taxpasta merge --summarise-at species|genus|family` sums direct counts over each branch, so every wide table holds clade counts at its rank. In UHGG v3.0 species are leaves, so the species count equals the direct count at rank S; in a database whose taxonomy has nodes below species (possibly the case for PlusPF-16, whose taxonomy we have not inspected), it also includes the reads assigned to those nodes, such as strains. The long all-ranks table is not summarized: each row is the direct count of that node, so higher-rank rows there are not clade totals. taxpasta drops unclassified reads (taxonomic ID 0) and reads assigned above the chosen rank without warning, so the accounting metrics come from the raw report instead: `kraken2_reads`, `kraken2_classified`, `kraken2_unclassified`, `kraken2_classified_pct`, `kraken2_reads_at_species` and `kraken2_reads_at_family`.

*Relative abundance.* Each taxon's share of the reads that could be placed at that level. Technically, relative abundance is 100 times the count over the sum of that sample's column in the summarized table, so the denominator is the number of reads assigned at or below the rank, not all reads and not all classified reads. The denominator differs between ranks and has to be stated in any Methods section.

The tables, under `profiling/tables/`, are `kraken2_all_ranks_counts_long.tsv` (all ranks, long format, with name, rank and lineage), `kraken2_{species,genus,family}_counts.tsv` (wide, with name and lineage), `kraken2_{species,genus,family}_relative_pct.tsv` and `kraken2_species_counts.biom` (BIOM, the Biological Observation Matrix format, which `mia::importTaxpasta` reads in R). When `--enable_sylph` is true, the same folder also holds `sylph_taxonomic_abundance.tsv` and `sylph_sequence_abundance.tsv`. taxpasta needs at least two samples; with only one it writes a warning and no tables.

**Why Kraken2 with UHGG is the primary source of counts.**

- It is the only option we evaluated that gives native integer read counts at every rank, and the downstream differential-abundance methods (tests of which taxa differ between patients and controls) need counts (ANCOM-BC2, ALDEx2 and LinDA take counts; MaAsLin 3 asks for read depth as a covariate).
- The catalog is gut-specific: in the July pilot, 81 to 82% of reads were classified with UHGG (probably v2.0.2) against 22 to 23% with PlusPF-16.
- It fits in memory: the v3.0 `hash.k2d` is 22.0 GB, under the 32 GB task label.
- UHGG v3.0 and the sylph database share the GTDB r232 release, so most names line up between the two tools, with the exceptions listed in [4.1](#41-databases).

The known weakness is precision. Before any filtering, k-mer classifiers report many taxa that are not there: Portik (2022), on an R10.3 ZymoBIOMICS D6300 mock community at a 0.001% threshold, measured a Kraken2 precision of 0.06 with recall 1.00, and Van Uffelen (2024) measured a median species-level precision of 0.018. Most of these false positives sit at low abundance, so the filter belongs in R, applied on top of raw tables that we keep. In plain terms, a taxon that makes up a tiny share of a sample's reads will be treated as absent from that sample. Technically, the plan is to set a taxon to zero in a sample when it falls below 0.05% of that sample's classified reads (primary, following Van Uffelen 2024) or below 0.1% (sensitivity, following Portik 2022), with a floor of 10 reads, and never at 1%, which dropped recall below 0.6 in staggered communities in Portik (2022). Keeping the raw tables means the threshold can change without running the pipeline again.

**Why confidence 0.0 and two hit groups.** The published abundance thresholds (0.05% and 0.1%) were derived with Kraken2 at confidence 0, so changing the confidence would break that correspondence. The published confidence optima (0.15 for abundance error and 0.60 for F1, the harmonic mean of precision and recall, in Wright 2023; 0.2 to 0.4 in Liu 2024, *aBIOTECH*, PMC11624175, on simulated HiSeq paired-end reads) come from short-read data, and ONT k-mers carry errors that lower the score, so those values do not transfer. Calibrating both parameters needs a mock community ([pending decision 5](#10-pending-decisions) and the [Roadmap](#11-roadmap)). Two hit groups is Kraken2's own default.

**Why Kraken2 2.17.2.** It is the current stable release. The version pinned by taxprofiler, 2.1.5, crashes with `--memory-mapping` (fixed in 2.1.6), and 2.18.0-RC1 is a release candidate that changes the hash-table cell sizes. The v3.0 hash uses the standard 32-bit cell layout, which 2.17.2 loads. The module decompresses the FASTQ before classification, which sidesteps the hangs on compressed input that the 2.18.0-RC1 changelog lists as fixed for 2.17, and it keeps only the first four columns of the per-read output, because the fifth (the k-mer hit list) is very large for long reads.

*The sylph cross-check.* sylph asks a different question: which reference genomes are present in the sample, judged by how much of each genome's sequence is contained in the reads and how similar it is, corrected for coverage. A genome counts as present when the reads match it at 95% identity or more. Technically, sylph 1.0.0 estimates containment average nucleotide identity (ANI) with coverage correction against `gtdb-r232-c200-dbv2` (GTDB r232, 199,923 species representatives), with a species threshold of ANI at least 95%; `sylph-tax taxprof -t GTDB_r232` (sylph-tax 1.9.2) adds lineages, and the merged tables give taxonomic abundance (coverage-based) and sequence abundance (percentage of reads). sylph names each sample after its reads file (for example `S001.fastq.gz`), so the `SYLPH_TAX` task rewrites the `#SampleID` line of each `.sylphmpa` profile to the bare sample ID, and the merged sylph tables use the same sample names as the Kraken2 tables. sylph reports no read counts for long reads (`--estimate-read-count` works for short reads only), so it cannot be primary. It uses a different algorithm and reference set from Kraken2, needs about 5 GB of memory, and Shaw (2025, published online 2024) found that sylph and Bracken were the only methods that worked on a Nanopore dataset with default settings (an older chemistry). sylph's README cites an ONT benchmark that traces to a 2026 conference poster, not peer reviewed, whose numbers we could not check. Downstream, a Kraken2 species at 0.05% or more that sylph does not detect is a candidate false positive or novel taxon, a comparison that depends on the synonym table described in [4.1](#41-databases).

**MultiQC.** MultiQC 1.35 has native modules for seqkit, NanoPlot (through its NanoStat module), Hostile, Kraken and sylph-tax; the barcode report and the read accounting table enter as custom tables (`*_mqc.tsv`). It runs from its own image because MultiQC 1.35 and NanoPlot 1.48.0 require incompatible versions of the same plotting library (python-kaleido 0.2.1 versus at least 1.0.0).

**Tools and versions.** Kraken2 2.17.2, taxpasta 0.7.0, sylph 1.0.0, sylph-tax 1.9.2, Python 3.12 and pandas 2.2.3 in the profiling image (taxpasta's behavior with pandas 3 has not been tested); MultiQC 1.35 in the multiqc image.

**Key parameters and defaults.**

| Parameter | Default | Meaning |
|---|---|---|
| `--kraken2_db_name` / `--kraken2_db` | `human-gut_v3.0` / derived | Kraken2 database |
| `--kraken2_taxonomy` | `<db>/taxonomy` if present, otherwise the database folder itself (the layout the code expects for PlusPF-16, not yet checked on the real archive) | `names.dmp` and `nodes.dmp` for taxpasta |
| `--kraken2_confidence` | `0.0` | Kraken2 confidence score |
| `--kraken2_min_hit_groups` | `2` | Minimum hit groups |
| `--kraken2_memory` | `32 GB` | Memory of the Kraken2 task |
| `--enable_sylph` | `true` | Run the sylph cross-check |
| `--sylph_db_name` / `--sylph_taxonomy` | `gtdb-r232-c200-dbv2` / `GTDB_r232` | sylph database and taxonomy |
| `--multiqc_config` | `references/multiqc_config.yaml` | Report layout |

**Alternatives considered.**

| Option | Why it is not the primary source of counts |
|---|---|
| Bracken 3.1p1 | taxprofiler 2.0.1 skips it on ONT; Van Uffelen (2024) found no change in precision, recall or F1 and no gain in abundance error (L1, the summed absolute difference between true and estimated abundances, lower is better: 0.673 for Bracken against 0.667 for Kraken2); Chen (2024) found its abundances unreliable because it assumes one read length; the UHGG k-mer distributions stop at 250 bp against a 3.7 kb N50, and wf-metagenomics uses a 300 bp distribution on ONT reads. A long-read sensitivity run is in the Roadmap. |
| Melon 0.3.0 | Reports genome copies, not reads, from marker-gene reads only. Third check in the Roadmap. |
| Metabuli 1.2.0 with HRGM2 (Human Reference Gut Microbiome v2) | The only other read-count classifier with a gut database that fits the node (85 GB on disk, GTDB taxonomy), but slower and needs `--max-ram` at 50 or less. |
| Centrifuger (GTDB r232), Metabuli `gtdb232`, Kraken2 GTDB r226 genome representatives | Prebuilt databases of about 230 GB, 744 GB and 691 GB (the Kraken2 hash alone): beyond memory or disk. |
| MetaPhlAn 4.2 | Long-read support described as initial, at least 30 GB of memory, its own marker-based taxonomy, mainly relative abundance. |
| EMU, lemur, MetaMaps, ganon | 16S only; preprint with NCBI markers and relative abundance; no repository news since 2018 and precision 0.18 on ONT in Portik (2022); suitability for long reads unclear according to taxprofiler. |
| PlusPF-16 as primary | 22 to 23% of reads classified in the pilot. Kept for cell culture, where a broad database is needed. |

### 4.5 study

**What it does.** For the runs listed in `--study_runs`, the step merges the Kraken2 reports with taxpasta (the same tables as in profiling, now across runs), merges the sylph tables, and builds one read accounting table from the preprocessing and profiling metrics of every run, with `run_id` as a column. Each run's `preprocessing/reports/read_accounting.tsv` works as its sample manifest, as in profiling: Kraken2 reports, sylph profiles and metrics files of samples absent from it are ignored with a warning that names them. The step stops with an error if a listed run has no `read_accounting.tsv` or no Kraken2 report, or if a sample name appears in more than one run (the samplesheet already forbids a sample in two runs).

*Flow cell as a batch.* Samples sequenced on the same flow cell share run conditions, and because every flow cell carries 4 patients and 4 controls, comparing groups within flow cells removes that shared effect without changing the counts. Technically, `run_id` travels with the tables as a blocking factor and is modeled in R (permutations within flow cell for distance-based tests, a random intercept `(1|flow_cell)` in the differential-abundance models), and the counts are not batch-corrected in the primary analysis; ConQuR or MMUPHin stay as sensitivity analyses. Nygaard (2016), on microarray data, showed that batch-removal methods which preserve group differences inflate confidence when groups are unbalanced across batches. Our groups are balanced within every flow cell, the case where modeling the batch should be safe (our reading of that result).

**Tools and versions.** taxpasta 0.7.0 and sylph-tax 1.9.2 from the profiling image; the read accounting pivot (awk) from the preprocessing image.

**Key parameters and defaults.**

| Parameter | Default | Meaning |
|---|---|---|
| `--study_runs` | required | Comma-separated run IDs to merge |
| `--project_name` | `microbiome` | Output folder `study_<project_name>` |
| `--kraken2_db_name` / `--kraken2_taxonomy` | `human-gut_v3.0` / `<db>/taxonomy` if present, otherwise the database folder | Taxonomy taxpasta uses for the merged tables |
| `--enable_sylph` | `true` | Merge the sylph tables |

**Why a separate step.** Flow cells are sequenced at different times. Each run is profiled when it is ready, and the study step is run again as runs accumulate, so the merged tables are produced the same way every time. All runs must be profiled with the same Kraken2 database for the merge to make sense; v0.1.0 does not check this, and the database manifest and the run reports in `pipeline_info/` are the record.

**Alternatives considered.** Merging only in R is possible from the per-run outputs, and the [downstream plan](downstream_analysis.md) may still do it; the step exists so that the merged tables have one canonical recipe. taxprofiler's run merging concatenates the runs of a sample after preprocessing; we merge within a run during preprocessing instead and forbid a sample from spanning runs, which keeps run and sample nested.

## 5. Evaluation of existing pipelines

Before writing our own pipeline, we checked five candidates against three needs: start from POD5 with modification models, deduplicate by read ID, and produce integer count tables at species and family level within the Atria QOS.

| Pipeline | Purpose | Input | ONT support | Fit verdict | What we borrowed |
|---|---|---|---|---|---|
| nf-core/bacass 2.6.0 | Assembly and annotation of bacterial isolates (Unicycler, Flye, Canu, Dragonflye, MEGAHIT and others; Medaka 2.2.1; Prokka, Bakta) | FASTQ, optional Fast5 folder | For isolate genomes only; no metagenome mode, no POD5 | Does not fit: one genome per sample, and Kraken2 serves only as a contamination check | Nothing structural; its downsampling step (Rasusa) is noted only as an idea for a depth-sensitivity analysis |
| nf-core/daamicrobiome (dev) | Consensus differential abundance (ADAPT, corncob, LinDA, LOCOM, MaAsLin2, metagenomeSeq) | One phyloseq RDS (R data file) with taxa as rows | Not applicable: it starts after profiling | Not an upstream pipeline, and unreleased (dev branch only, 13 commits, placeholder DOI, the digital object identifier used for citation) | Its input contract as a target: integer counts, a taxonomy table and a flow-cell column usable as a confounder |
| nf-core/taxprofiler 2.0.1 | Taxonomic profiling with many classifiers, standardized with taxpasta | Gzipped FASTQ or FASTA only | Kraken2, sylph, Melon and others run on ONT; Bracken, KMCP and ganon are skipped on ONT | Best fit for the profiling half, but no POD5, no read-ID deduplication, labels of 72 GB and 200 GB, sylph 0.7.0 (cannot read the `.syl2db` format), Melon 0.2.5 (cannot read current Melon databases), no `--summarise-at`, Nextflow 25.10.4 or later | taxpasta 0.7.0 tables, minimum read length 1,000 bp, minimap2 host removal with a `map-ont` index, Bracken skipped on ONT, databases treated as data |
| nf-core/mag 5.5.0 | Assembly, binning and MAG annotation | Gzipped FASTQ | Flye `--meta --nano-hq`, metaMDBG 1.2, chopper 0.9.0, minimap2 `lr:hq` host removal for high-quality ONT | Produces no count tables: read-level profiling (Kraken2, Centrifuge) was removed in 5.0.0 | Minimum length 1,000 bp, and assembly as a separate layer, possibly mag itself run on our host-free FASTQ ([Roadmap](#11-roadmap)) |
| epi2me-labs/wf-metagenomics v2.14.2 | ONT's own metagenomic classification | FASTQ or BAM | Native | Not adopted: one rank per run, no BIOM, Bracken on long reads with a 300 bp distribution, no UHGG preset (custom databases allowed), a host step that drops MM and ML (minimap2 without `-y`) and publishes host BAMs by default, no release since January 2026 | Kraken2 confidence 0 as the starting point, and the lesson not to publish host reads |

We also weighed a mixed option: our own basecalling, preprocessing and deduplication, followed by taxprofiler 2.0.1 run unchanged on the clean FASTQ. It would have required overriding the resource labels, could not use the current sylph database or `--summarise-at` without custom configuration, and runs MetaPhlAn 4.1.1 through its short-read (bowtie2) path on long reads if MetaPhlAn is enabled. In other words, taxprofiler would have saved little code while adding a second set of version pins to track, so we wrote our own steps and borrowed its interfaces and defaults, citing them.

## 6. Atria constraints and how the design meets them

Atria is a single Slurm node (`atria`, partition `CIACD`) with 2 Intel Xeon Gold 5320 processors (104 threads), 128 GB of memory (at most 112,000 MB per job) and 5 NVIDIA RTX A6000 GPUs with 48 GB each. The `normal` QOS allows 50 CPUs, 56 GB, 4 GPUs and a 4-day walltime per user, with at most 2 submitted jobs. Disk is an informal 250 GB per user inside a shared group quota with no grace period. The login node kills long processes, `sbatch` rejects scripts with Windows (CRLF) line breaks, batch jobs need an explicit `PATH` export to find `nextflow` (`~/.local/bin`), and a job that omits `--mem` gets the partition default of 120 MB. The GPUs are often fully allocated by other groups. Compute nodes have outbound internet, and Atria shares no filesystem with Antares (the system the group uses for permanent archiving). Practical commands are in [`atria.md`](atria.md); this section explains how the design fits.

### 6.1 Local executor in one allocation

With at most 2 submitted jobs per user, letting Nextflow submit one Slurm job per task would hit the limit at once. The `atria` profile therefore runs Nextflow inside one `sbatch` allocation with the local executor, which starts tasks as processes inside that allocation. `executor.cpus` is read from `SLURM_CPUS_PER_TASK`, and `executor.memory` is `SLURM_MEM_PER_NODE` minus 4,096 MB (never below 1,024 MB); when those variables are absent, the profile falls back to 16 CPUs and 28 GB. `queueSize` is 8, and `process.resourceLimits` caps every task at the same CPUs and memory and at 96 hours, the QOS walltime. Without these limits, the local executor would schedule as if it had the whole node (104 threads and 128 GB) and could push the job past its cgroup (the kernel limit that enforces the job's memory request), which kills the job. The job must request CPUs and memory explicitly (`--cpus-per-task` and `--mem`), because Slurm sets `SLURM_CPUS_PER_TASK` and `SLURM_MEM_PER_NODE` only from those options; without them the profile falls back to 16 CPUs and 28 GB that the job does not have, and the partition default memory is 120 MB. Two allocations can run at once, for example basecalling of one run while another run is preprocessed. If the QOS limits apply to the sum of a user's running jobs, which we have not checked on Atria ([`atria.md`](atria.md#1-what-atria-is)), the two share 50 CPUs and 56 GB, and the arithmetic below assumes that case. A basecalling job that gives its `gpu` task the full 32 GB has to request 36 GB (the task plus the 4 GB kept for Nextflow), which leaves 42 CPUs and 20 GB; a second job of 20 GB gives its executor 16 GB, less than the 32 GB `cpu_high` label of host depletion. The arithmetic in 6.4 assumes a single allocation holding the whole 56 GB.

The 4 GB left out of the executor's memory are for the Nextflow Java process, which runs inside the same allocation; the job templates in [`atria.md`](atria.md) cap its heap at 4 GB (`NXF_OPTS="-Xms1g -Xmx4g"`). Tasks are therefore scheduled only within what remains of the allocation. What happens when a task uses more memory than its label declares and the whole job reaches its limit (whether that task fails on its own or takes the Java process down with it) could not be confirmed from the Nextflow documentation. v0.1.0 sets no retries (`errorStrategy 'finish'`), so a task that fails is rerun with `-resume`.

### 6.2 Batching and resume

POD5 files are sorted by full path and split into batches of 100, so the batch list is identical every time the same files are found. A basecalling task covers one batch; if a task fails or the 4-day walltime ends, `nextflow run ... -resume` skips the finished batches. `errorStrategy` is `finish`, so running tasks complete before Nextflow stops, and their work is not lost.

Batches also make disk staging possible. The basecalling step can run several times for the same `run_id`, each time on a different subset of POD5 files copied in and deleted afterwards, and every invocation adds the per-barcode BAMs of its batches (`<chunk>__<barcode>.bam`) and the per-batch summaries to `basecalling/bam/` and `basecalling/summaries/`. Preprocessing then reads everything under those folders. If two staging rounds overlap and a read is basecalled twice, the read-ID deduplication in preprocessing removes the second copy, and `duplicates_removed` shows it. Batch names, on the other hand, must not repeat across rounds: within one launch the step stops when two batches would share a name ([4.2](#42-basecalling)), but a later launch cannot see the batches of an earlier one, so a repeated name would overwrite the earlier BAMs and the manual check in [`atria.md`](atria.md) is what prevents it.

### 6.3 Disk staging arithmetic

One flow cell holds about 253 GiB of POD5 (about 272 GB), already above the informal 250 GB per-user quota on its own. The default human-stool databases add about 22.0 GB (UHGG v3.0 Kraken2 hash and taxonomy), 20.0 GB (sylph `.syl2db`), 1.0 GB (host FASTA) and under 0.3 GB (Dorado models), about 43 GB in total, plus the host `.mmi`, whose size we have not measured. Adding UHGG v2.0.2 for the pilot comparison (16.6 GB) and the PlusPF-16 index for cell culture (14.9 GB, with about 12.0 GB more for the archive during extraction) brings the core set to about 75 GB. With the default set in the user's own space, about 207 GB remain for POD5, the Nextflow work directory and results together, less than a single flow cell of POD5.

Hence the design assumes that POD5 is staged in parts: copy a subset, basecall it, delete it and copy the next, with the databases ideally in a shared, read-only lab location ([pending decision 7](#10-pending-decisions)). The `atria` profile publishes outputs as hard links (`publish_mode = "link"`) rather than copies, so published files cost no extra space as long as the work directory and results sit on the same filesystem. We have not measured BAM and FASTQ sizes per flow cell, so the space used by basecalled reads, clean BAMs and the work directory is still an estimate to be made on the pilot.

### 6.4 Memory per label

The local executor starts a task only when the CPUs and memory it requests fit in what is free in the allocation, so the label sizes decide how many tasks run at once.

| Label | CPUs | Memory | Concurrency limit | Processes | Measured or reported peak of the main tool |
|---|---|---|---|---|---|
| `cpu_low` | 2 | 4 GB | allocation, `queueSize` 8 | barcode report, cross-sample check, read statistics, read accounting, taxpasta, sylph-tax, MultiQC, single-file and model downloads, database manifest | small |
| `cpu_mid` | 8 | 16 GB | allocation | demux, merge and deduplication, length and quality filter, NanoPlot, sylph profile, Kraken2 tarball download | sylph about 5 GB |
| `cpu_high` | 16 | 32 GB | allocation | host depletion, host index build | Hostile with minimap2 13 to 14 GB for long reads (Hostile paper); Deacon about 5 GB |
| `kraken2` | 8 | `--kraken2_memory` (32 GB) | `maxForks 1` | Kraken2 | the database is held in memory: 22.0 GB for UHGG v3.0 |
| `gpu` | 8 | 32 GB | `maxForks 1` | Dorado basecaller | host memory of Dorado with two modification models undocumented |

In a 56 GB allocation the executor has 52 GB, since 4 GB stay with Nextflow ([6.1](#61-local-executor-in-one-allocation)). Two `cpu_high` tasks would need 64 GB, so host depletion runs one sample at a time; one `cpu_high` task plus one `cpu_mid` task fit (48 GB). `maxForks 1` keeps a single copy of the Kraken2 database in memory, since each Kraken2 process loads its own copy and only two 22 GB copies would fit in 52 GB at all. The 32 GB host-depletion label is conservative against the reported peak and could be lowered after the pilot to let two samples run together. The `local` profile caps tasks at 12 GB, below the 22.0 GB UHGG v3.0 hash, so profiling with the default database needs Atria or a larger machine.

### 6.5 GPU, one task at a time

The `gpu` label sets `maxForks 1`, and Dorado receives `--device cuda:all` by default, so one basecalling task uses every GPU granted to the allocation (up to 4 under the QOS) and batches run one after the other. Apptainer exposes the GPUs through `--nv`; the `atria` profile adds `--nvccli` (which hands GPU setup to NVIDIA's container command-line tool), carried over from the old pipeline's Atria configuration. `--nvccli` is experimental in Apptainer, needs `nvidia-container-cli` on the host and is not allowed in setuid mode, so it is one of the checks in [pending decision 7](#10-pending-decisions). Nextflow before 26.10 does not hand out individual GPUs to tasks under the local executor, which is why v0.1.0 uses one task with all GPUs instead of one GPU per task.

For planning, Dorado's own batch-size benchmark for the RTX A6000 gives peak GPU-only speeds of about 7.05e6 samples per second for SUP v5.2.0 and 3.69e7 for HAC v6.0.0. At 12.5 signal samples per base (5,000 samples per second over 400 bases per second), a 20.65 Gb flow cell holds about 2.6e11 samples, which works out to about 10 GPU-hours for SUP and about 2 GPU-hours for HAC v6.0.0, or about 26 hours of wall time for 10 flow cells on 4 GPUs with SUP. These are upper-bound speeds before the cost of the two modification models, which is undocumented; if the modification models slowed basecalling by more than about 3.5 times, 10 SUP flow cells would no longer fit one 4-day allocation. Basecalling only requests GPUs in its own allocation, so the CPU steps never wait for GPUs that other groups are using.

## 7. Reproducibility

**Software.** Every tool version is pinned in `containers/versions.txt`, and each image is built with:

```sh
apptainer build --build-arg-file containers/versions.txt --warn-unused-build-args images/<name>.sif containers/<name>.def
```

`--build-arg-file` needs Apptainer 1.2.0 or later. `--warn-unused-build-args` is required because the single versions file also defines variables that a given definition file does not use, which would otherwise stop the build.

| Image | Base | Tools |
|---|---|---|
| `dorado.sif` | `debian:12-slim`, by digest | Dorado 2.1.2 (ONT tarball), samtools 1.16.1-1 (Debian), plus Debian's `ca-certificates`, `wget` and `procps` without a pinned version |
| `preprocessing.sif` | `mambaorg/micromamba:2.9.0-debian12-slim`, by digest | samtools 1.24, minimap2 2.31, Hostile 2.0.2, Deacon 0.18.0, seqkit 2.14.0, NanoPlot 1.48.0, wget 1.25.0, procps-ng 4.0.6 |
| `profiling.sif` | `mambaorg/micromamba:2.9.0-debian12-slim`, by digest | Kraken2 2.17.2, taxpasta 0.7.0, sylph 1.0.0, sylph-tax 1.9.2, Python 3.12, pandas 2.2.3, procps-ng 4.0.6 |
| `multiqc.sif` | `mambaorg/micromamba:2.9.0-debian12-slim`, by digest | MultiQC 1.35, procps-ng 4.0.6 |

The images are split for two reasons. MultiQC 1.35 and NanoPlot 1.48.0 cannot share an environment (the python-kaleido conflict in [4.4](#44-profiling)), and Dorado's license (the Oxford Nanopore Technologies PLC Public License 1.0, research purposes only) forbids a larger work that combines Dorado with GPL-licensed software, so Dorado lives alone. The micromamba base is the Debian 12 variant (`2.9.0-debian12-slim`) because the `latest` and `2.9.0` tags now point to Debian 13, and each micromamba definition file sets `PATH` to `/opt/conda/bin` in `%environment`, because `apptainer exec` (what Nextflow uses) skips the image entrypoint that would otherwise activate the environment (the Debian-based `dorado.def` links Dorado into `/usr/local/bin` instead). Every image also carries `ps` (procps-ng in the micromamba images, Debian's procps in the dorado image), because Nextflow's task-metrics wrapper, which feeds the trace, timeline and report, calls `ps` inside every task container and fails the task with exit status 1 when it is missing. Every image checks its tools in `%test` at build time: `--version` for most, `seqkit version` and `sylph-tax --help` where that is the available check, `python -c "import pandas"` in the profiling image and `ps --version` in all four.

Base images are named by digest in the `From:` line (`debian@{{ DEBIAN_DIGEST }}` and `mambaorg/micromamba@{{ MICROMAMBA_DIGEST }}`, with both digests in `versions.txt`), because a tag can be re-pushed: the micromamba tag was re-pushed as recently as 2026-10-24. The readable tags stay in `versions.txt` and in each image's `%labels`. Pinning the base and the listed packages does not pin everything, though, since the conda and apt dependencies of those packages are still resolved at build time. Each image therefore records its full package list when it is built, `/opt/conda/environment.lock` (`micromamba env export --explicit`) in the three micromamba images and `/opt/dpkg.lock` (`dpkg-query -W`) in `dorado.sif`, and a rebuild is compared against these lists. In other words, a definition file alone is not a reproducible environment; the built `.sif` and its SHA-256 are. The pipeline does not record that checksum itself, so keeping the release images and their checksums (within the Dorado license) is a manual step.

**Workflow.** `nextflow.config` declares the manifest version 0.1.0 and `nextflowVersion = '!>=24.10.0'`, where the `!` makes Nextflow refuse to run on an older version. Every step writes a trace, a timeline and an execution report to `<results_root>/pipeline_info/`, named after the step and a timestamp, and prints a banner with its effective settings at start. Project settings live in `parameters/<project>/<step>.yaml` and are passed with `-params-file`. The label settings read `images_dir` and `kraken2_memory` inside closures, which Nextflow runs when each task starts, so these two parameters can be set in a profile as well as on the command line or in a `-params-file`. `PYTHONNOUSERSITE=1` stops Python packages installed under the user's home directory from leaking into the containers, which matters because Apptainer mounts `$HOME` by default.

**Determinism.** POD5 paths are sorted before batching; the files written by `dorado demux` are listed in sorted order before they are merged per barcode; batch BAMs are merged in name order, so deduplication always keeps the same copy of a repeated read; text sorting uses `LC_ALL=C`; and files are paired by key (barcode, then sample ID), never by arrival order. Dorado 2.1.2 fixed the non-determinism of HAC v6.0.0; we have not verified whether GPU basecalling is bit-for-bit reproducible otherwise.

**Data.** The database catalog fixes the source and the upstream checksum of every reference, and `db_manifest_<timestamp>.tsv` records the size and SHA-256 of every file downloaded in that launch, including the MGnify files that have no upstream checksum. Files already present are not downloaded again ([4.1](#41-databases)), so the full record of a databases folder is the set of its manifests, plus the SHA-256 recorded by hand for any file left by a failed launch ([`databases.md`](databases.md#the-manifest)). Dorado model names carry their version.

**Project records.** Changes are recorded in `CHANGELOG.md` (Keep a Changelog 1.1.0) under Semantic Versioning, and `CITATION.cff` (Citation File Format 1.2.0) describes how to cite the pipeline. Following The Turing Way's compendium principles (Marwick 2018, as cited in https://book.the-turing-way.org/reproducible-research/compendia), the repository holds methods and environment only; data, databases, images, work directories and results live outside it and are excluded by `.gitignore`.

## 8. Data protection (LGPD)

Stool contains human DNA, and human reads are genetic data about the participants, protected under Brazil's general personal data protection law (LGPD, Lei Geral de Proteção de Dados Pessoais) and subject to the conditions approved by the research ethics committee (CEP, Comitê de Ética em Pesquisa). The design treats every file written before host depletion as restricted.

| Contains human reads | Host-free |
|---|---|
| POD5 files | `preprocessing/bam_clean/*.clean.bam` (canonical) |
| `basecalling/bam/*.bam` (per batch and barcode, including the unclassified bin) | `preprocessing/fastq_clean/*.fastq.gz` |
| Work directory copies: batch BAMs, merged BAMs and the temporary FASTQ of any failed host-depletion task | All of `profiling/` and `study_<project_name>/` |
| `preprocessing/bam_raw/` (only when `publish_raw_bam = true`) | `profiling/kraken2/*.kraken2.tsv.gz` (read IDs and taxa of host-free reads only) |

What v0.1.0 does about it:

- Host reads are never written as a file of their own: host depletion selects the reads to keep, and the temporary FASTQ files of Hostile and Deacon are deleted when the task succeeds (a failed task leaves them in the work directory, one more reason to remove work directories).
- The merged BAM before host removal is not published by default (`publish_raw_bam = false`).
- On Atria, the four processes that write files holding human reads (`BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION`) run with `umask 077`, so the files they write can be read by their owner only; with `publish_mode = "link"`, the default of the `atria` profile, the published hard links share that mode. The databases step is not affected, and whether owner-only or group-readable access is right is part of [pending decision 3](#10-pending-decisions).
- The host-free BAM is the only read-level product meant to leave Atria, and public deposition (for example to the European Nucleotide Archive or NCBI's Sequence Read Archive) should happen only from host-free files.
- Human reads in repeats are removed too, because there is no MAPQ threshold ([4.3](#43-preprocessing)).
- Sequencing data and samplesheets with participant information are never committed; `.gitignore` blocks the common sequence, alignment and index formats and every CSV file except the samplesheet template and the test samplesheet, and `CONTRIBUTING.md` asks authors to check before every commit. Sample IDs must be pseudonymous codes and file names must carry no personal data; the samplesheet check enforces the format of sample IDs, not their content.

What it does not do. Host depletion is not perfect: in the Hostile paper, 0.038% of human ONT reads survived. The default Kraken2 database has no human taxon, so residual human DNA in the clean files is not measured. The optional Deacon pass adds sensitivity for human haplotypes that the single reference misses, at a small cost in microbial reads. Reads without a barcode (about 15% of bases in the pilot) go through host depletion only when `keep_unclassified = true`; otherwise they stay only in the basecalling BAMs, which contain human reads. Whether to run the Deacon pass, and whether POD5 files, basecalling BAMs and work directories may be kept after processing (and for how long, and where), are decisions for João together with the CEP ([pending decision 3](#10-pending-decisions)). Until then, those files stay in access-controlled storage on Atria, and the work directory should be removed once a run is verified.

## 9. Validation status

What has been checked:

- **Static analysis.** `nextflow lint` runs clean on all 23 files (`main.nf`, `nextflow.config`, the three profile configs, the 13 modules and the 5 sub-workflows), with Nextflow 25.04.6 for v0.1.0 and 26.10.7 for the current code. `nextflow lint` first appeared in Nextflow 25.04, so it needs 25.04 or later (as in `CONTRIBUTING.md`), while the pipeline itself runs on 24.10 or later. A clean lint did not guarantee a clean run: on Nextflow 26.10.7, whose default is the strict syntax parser, every step of v0.1.0 stopped at `No such variable: name` in `databases.nf` although the lint passed, because four `publishDir` paths read process inputs (see `docs/pipeline_notes.md`, conventions shared by all modules).
- **Wiring.** The stub run (`-profile test -stub-run`) passes for all five steps (the databases step with `--databases_root tests/results/databases`, as in `CONTRIBUTING.md`) on the fixtures in `tests/data/` (a two-sample samplesheet, placeholder POD5 folders and placeholder databases). The databases step was stubbed with all four groups plus the Deacon `panhuman-1` index, and the basecalling stub writes an extra barcode (`barcode05`) that is not in the samplesheet, which checks that the keyed join in preprocessing drops BAMs of barcodes absent from the samplesheet instead of failing. Because `BARCODE_REPORT`, `CROSS_SAMPLE_DUPLICATES` and `READ_ACCOUNTING` have no stub, the stub run executes their real code, so the `unexpected` status of `barcode05` is computed there as well. The `READ_STATS` stub writes one read per sample, so the sample manifest marks the test samples as profiled and the profiling and study stubs go through it. Stub runs write their run reports to `tests/results/pipeline_info/`, and `.gitignore` ignores everything under `tests/data/databases` except the seven placeholder files, so a stub databases run that forgets `--databases_root` cannot add files to the repository.
- **Edge scenarios.** Tested in WSL (Windows Subsystem for Linux): a second databases run skips the files already present; an unknown `--databases` group stops the run; a samplesheet barcode without a BAM gives a warning, and a samplesheet with no matching barcode stops preprocessing; a samplesheet with a byte order mark (an invisible character some editors write at the start of a file) and Windows (CRLF) line breaks is parsed correctly; a stale clean FASTQ of a sample not in the manifest is ignored by profiling with a warning; an invalid barcode format stops the run; and `nextflow config -profile atria` keeps `--nv --nvccli` for the GPU label and `umask 077` for the four processes that write files holding human reads.
- **Text-processing logic.** The awk, sort and join code inside the modules was unit-tested with both gawk and mawk on synthetic inputs: the barcode report (including summaries with columns in a different order and kit-prefixed barcode names such as `SQK-RBK114-24_barcode10`), deduplication, the cross-sample duplicate check, the parsing of seqkit statistics, the read accounting pivot, the Kraken2 metrics, the relative-abundance tables, the parsing of Hostile's JSON and the barcode labels in demux.

What has not been checked yet:

- No run on real data. No result of v0.1.0 has been compared with the July 2026 pilot (81 to 82% of reads classified with UHGG and about 0.04% removed as host).
- No image has been built, so the `%test` sections and the conda solver have not run.
- The Atria driver (CUDA 12.8), the Apptainer version and `--nvccli` have not been checked.
- Every resource figure in [Section 6](#6-atria-constraints-and-how-the-design-meets-them) (Hostile and Kraken2 memory, Dorado host memory, GPU time with modification models, file sizes) comes from the literature or from arithmetic, not from our own measurements.

Taken together, v0.1.0 is wired and lint-clean but scientifically unvalidated. Before the first production run, we expect to build the four images, run the databases step, basecall a few pilot POD5 files with both candidate models, process the pilot replicates and compare classification and host fractions with the July numbers.

## 10. Pending decisions

None of these is settled by the maintainer in v0.1.0 (item 5 records a group decision whose costs remain open). The defaults in the code are placeholders that keep the pipeline runnable.

1. **Basecalling model.** Options: SUP v5.2.0 (the current default) or HAC v6.0.0, both with `4mC_5mC@v1` and `6mA@v1`. Trade-off: SUP belongs to the most accurate tier, which serves taxonomy, the primary aim, at about five times the GPU time; HAC v6.0.0 is faster, ONT reports better basecall accuracy at bacterial methylation motifs and better modification models (without figures), and one anecdotal report found that the v5.2.0 6mA model missed EcoRI sites that the v6 model called. The proposal is to benchmark both on a few pilot POD5 files before the 80 samples are basecalled, since changing the model later means basecalling everything again.
1. **UHGG version.** Options: v3.0 (the current default) or v2.0.2. Trade-off: v3.0 shares GTDB r232 with sylph and is the current catalog, but it is a soft release without checksums and with the Blastocystis error; v2.0.2 gives continuity with the July pilot, but uses GTDB r202 names, about a third of which no longer exist in r232. Running the pilot replicates against both would show how much the choice changes the tables.
1. **Second host pass and retention of host-containing files.** Options: Hostile alone, or Hostile followed by Deacon `panhuman-1`; and, separately, keep POD5 files, basecalling BAMs and work directories (encrypted or access-controlled) or delete them once the host-free products are verified; and, on Atria, owner-only access to the files that the pipeline writes with human reads in them (the current `umask 077` of the `atria` profile) or group-readable access. Trade-off: the second pass raises sensitivity for divergent human haplotypes at a small loss of microbial reads; keeping raw files allows basecalling again with a better model but keeps personal data longer; group-readable files let other lab members work on a run, but widen access to personal data. This decision belongs to João with the CEP, under LGPD and the deposition plan.
1. **Which POD5 folders to stage.** Options: `pass` only, or also `fail`, `skip`, `unclassified`, mixed folders, `pod5_recovered`, the two oversize files and recoverable `.tmp` files. Trade-off: more folders mean more reads and less loss, but also more duplicates (recovered files), lower-quality reads (fail, which the Q10 filter removes anyway) and more staging rounds under the disk quota.
1. **Mock community and negative controls.** Options: keep the current plan (no mock, no blanks); add one ZymoBIOMICS Gut Microbiome Standard D6331 library prepared with SQK-RBK114-24 and basecalled with the same model; or add a mock or an extraction blank on every flow cell. The group decided not to sequence a mock community or blanks. The item stays listed because the decision has costs: without a mock we cannot calibrate the Kraken2 confidence, the minimum hit groups or the abundance filter for our chemistry and kit, and without negative controls we cannot measure barcode bleed-through or reagent contamination, both of which produce low-abundance false positives that a relative filter cannot tell apart from real rare taxa.
1. **License, repository name and visibility, authors.** Options: MIT (the current draft), Apache-2.0 or GPL-3.0-or-later; a public or private GitHub repository under a provisional name; and the author list in `CITATION.cff`. Trade-off: MIT and Apache-2.0 are permissive, GPL-3.0 keeps derived work open; a public repository allows Zenodo's GitHub integration to mint a DOI for each release, while a private one needs manual deposits.
1. **Atria checks.** Items: the NVIDIA driver version (CUDA 12.8 needs at least 570.26, or at least 525 through minor-version compatibility, otherwise Dorado 1.x without the v6 models); the Apptainer version (at least 1.2.0 for `--build-arg-file`) and whether `--nvccli` works; and where the core databases (about 75 GB) and the POD5 staging area live. Trade-off: shared, read-only storage for databases frees user quota but depends on the cluster administrators.

## 11. Roadmap

These items are candidates for later versions, roughly in order of how directly they serve the first study.

- **Mock community calibration of the Kraken2 confidence.** If a mock is ever sequenced with the same kit and model, scan `--confidence` over 0, 0.05, 0.1 and 0.2 and `--minimum-hit-groups` over 2 and 3, choose by F1 and by Aitchison distance (a distance between compositions, here between the expected and observed profiles), and freeze the values for every flow cell. For D6331, the truth set would exclude the two fungi (absent from the prokaryote-only UHGG database) and the tiers below the abundance filter, and would use GTDB r232 names (its E. coli strains appear as ECMA0423 sp047199055 in UHGG v3.0).
- **Bracken long-read sensitivity.** Build a long-read k-mer distribution from the UHGG `database.kraken` (with Bracken's `kmer2read_distr` at k = 35 and a read length around 1,000 bp, and perhaps around the 3.7 kb N50), run Bracken 3.1p1 at species and family, and report its estimates next to the raw Kraken2 counts, never in their place. No published guidance validates Bracken at kilobase read lengths, so this stays a sensitivity analysis.
- **Melon.** Melon 0.3.0 with its GTDB R232 database (7.85 GB) as a third, marker-gene-based check, reporting genome copies per species, which are closer to cell proportions than read counts.
- **Assembly and MAG layer.** metaMDBG 1.4 in nanoMDBG mode (`--in-ont`) per sample; on 50 Gb of ONT gut data it needed about 5 hours and 17 GB, against about 8 hours and 115 GB for metaFlye (Benoit 2026). Then SemiBin2 multi-sample binning (`--sequencing-type long_read`) within each flow cell, which is what Han (2025) benchmarked, CheckM2 1.1.0 for completeness (with DIAMOND pinned to 2.1.11), and taxonomy with skani or sylph against GTDB instead of GTDB-Tk, which needs about 140 GB of memory and fits neither the QOS nor the node. R10.4 reads give near-finished MAGs without short-read polishing (Sereika 2022). The simpler route is nf-core/mag 5.5.0 run on the host-free FASTQ. The preserved MM and ML tags could also feed methylation-aware bin refinement with Nanomotif (still a preprint), with one caveat: its documentation asks for untrimmed reads, while v0.1.0 trims adapters, primers and barcodes at basecalling (`--trim all`), so whether the clean BAM works for Nanomotif is untested.
- **Functional profiling with gut-brain modules.** HUMAnN has no documented long-read support. The routes for ONT are gene calls on assemblies annotated with KofamScan or eggNOG-mapper 2.1.15, or frameshift-aware DIAMOND searches on reads (`-F 15`), producing a table of KEGG orthologs (gene functions in the Kyoto Encyclopedia of Genes and Genomes) that Omixer-RPM turns into gut-brain modules (GBMs, Valles-Colomer 2019) and gut metabolic modules (GMMs). The GBMs describe microbial pathways that produce or degrade neuroactive compounds, which matters to a cognitive neuroscience lab, and that is why this layer is listed even though its preferred route depends on assembly.
- **nf-test regression tests.** Snapshot tests that compare the count tables produced from a small fixed input with stored expected tables, so that a tool update that changes results fails a test instead of passing silently. The expected snapshots are generated files that must be committed, an explicit exception to the rule against committing generated files. Continuous integration (CI) runners on GitHub have no GPU, so these tests would start after basecalling, from a tiny BAM fixture.
- **Nextflow 26.10 accelerator directive.** Since Nextflow 26.10 (26.10.0 released on 2026-10-12), the local executor hands out GPUs to tasks that declare `accelerator`, setting `CUDA_VISIBLE_DEVICES` per task. Moving to it would let 4 basecalling batches run in parallel on one GPU each, instead of one batch on all GPUs. We left it out of v0.1.0 because the 26.10 line was only about two weeks old on 2026-10-26 (26.10.3 came out on 2026-10-20), and because it needs checking that `CUDA_VISIBLE_DEVICES` reaches the Apptainer container.

Each of these would add a step or an option without changing the canonical host-free BAM or the raw count tables, which is the property we most want to keep stable across versions.
