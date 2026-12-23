# nanopore-microbiome

A Nextflow pipeline for Oxford Nanopore shotgun metagenomics of stool and other host-associated samples, from the raw signal of the sequencer to species, genus and family count tables.

This pipeline counts which bacteria are in each sample and how abundant they are, starting from the raw electrical signal written by the sequencer and ending with count tables (species, genus and family by sample) ready for statistics in R. It only processes the data, so no step runs a statistical test or compares groups. It was written for gut microbiome studies with multiplexed samples on MinION flow cells, where several flow cells, loaded with different numbers of samples and sometimes reloaded, have to end up in one set of tables, and where the human DNA of the participants has to be removed before any analysis while the bacterial methylation signal is kept for later work.

## Table of contents

1. [Description](#description)
1. [Workflow](#workflow)
1. [Requirements](#requirements)
1. [Installation](#installation)
1. [Usage](#usage)
1. [Outputs](#outputs)
1. [Main parameters](#main-parameters)
1. [Testing](#testing)
1. [Compute resources](#compute-resources)
1. [Reproducibility](#reproducibility)
1. [Data protection](#data-protection)
1. [Documentation](#documentation)
1. [Citation](#citation)
1. [License](#license)
1. [Contributing](#contributing)
1. [Contact](#contact)

## Description

The pipeline processes shotgun metagenomics (sequencing all the DNA in a sample, not a single marker gene) from Oxford Nanopore Technologies (ONT) flow cells, with several barcoded samples on each flow cell (each sample's DNA carries a short tag, the barcode, so the reads can be split by sample afterwards). Its defaults target human stool on R10.4.1 flow cells with the rapid barcoding kit SQK-RBK114-24, and the files in [`parameters/`](parameters/) switch it to mouse stool or to contamination screening of cell cultures. Any study design fits: each flow cell may carry a different number of samples, barcode numbers may repeat across flow cells for different samples, a library may be reloaded on the same flow cell, and an optional `group` column in the samplesheet lets the study step check whether the groups being compared are confounded with the flow cells they were sequenced on.

The pipeline keeps the shape of a six-step workflow with one notes file explaining each module, and it borrows the interfaces and defaults of nf-core/taxprofiler 2.0.1 for the profiling part, which it cites. We did not adopt an nf-core pipeline because none of them starts from POD5 (the raw signal files the sequencer writes) or removes duplicated reads by read ID; taxprofiler starts from FASTQ (the text format that stores each read with a quality score per base). The comparison with existing pipelines is in [`docs/specification.md`](docs/specification.md).

Features:

- **POD5 as input:** POD5 is the file format in which ONT's MinKNOW software stores the raw signal, so the basecalling model (basecalling turns the signal into DNA letters) is a recorded choice that can be rerun when better models appear.
- **Native methylation tags:** Basecalling adds modified-base calls (4mC, 5mC and 6mA, that is, N4-methylcytosine, 5-methylcytosine and N6-methyladenine) as `MM`/`ML` tags (the fields that record which bases carry a modification and with what probability) inside the BAM file (Binary Alignment Map, the compressed format for reads). The later steps only concatenate, deduplicate and select records of that BAM, never rebuilding it from FASTQ, so the tags reach the clean files intact.
- **Human reads removed before any analysis:** Stool carries some human DNA, which is personal genetic data. No profiling tool ever sees reads from before host depletion, and the files written from those reads are readable by their owner only (see [Data protection](#data-protection)).
- **Gut-specific database:** By default, Kraken2 (the program that assigns each read to a taxon) runs against the human gut catalogue v3.0 of MGnify (the microbiome resource of the European Bioinformatics Institute, EBI), known as UHGG (Unified Human Gastrointestinal Genome), whose names follow GTDB (Genome Taxonomy Database) release 232. Gut catalogues include many genomes of uncultured bacteria that general databases lack: the HumGut paper reported that a UHGG-based Kraken2 database classified on average 86% of the reads of gut metagenomes, against 44% for the standard Kraken2 database (builds of 2021). A higher classified fraction is not by itself a higher accuracy, which is why sylph profiles the same reads with a different algorithm as an independent check.
- **Design-aware merging of flow cells:** The study step merges any number of runs and, when the samplesheet has a `group` column, writes the number of samples of each group in each run and warns when a difference between groups could also be a difference between runs.
- **Genomes rebuilt from the samples:** The mags step assembles the clean reads into draft genomes (MAGs, metagenome-assembled genomes), rates their quality, names them with the same GTDB release and counts their reads in each sample, so a species without a genome in the databases can still appear in the results.
- **Functions of the community:** The function step predicts the genes of the assembled sequences, names their functions with KEGG orthologs and gives, for each sample, how many copies of each function an average genome carries. A list of genes of interest is optional and, when given as protein sequences or KEGG orthologs, gets its own tables.
- **Methylation as tables:** The methylation step finds the DNA motifs that each genome methylates and measures how methylated they are in each sample, from the modified bases called by Dorado.
- **Workstation or cluster:** The same code runs on one workstation (profile `local`) or on a Slurm cluster (profile `slurm`), with every tool inside one of ten Apptainer images.

## Workflow

The pipeline runs in eight steps, chosen with `--step`, and each step reads what the previous one wrote to disk, so the GPU step can run when a GPU is free, the CPU steps can run later, and any single step can be repeated without repeating the others.

```mermaid
flowchart TD
    accTitle: The eight steps of nanopore-microbiome
    accDescr: POD5 files go through basecalling, preprocessing, profiling and study in order, and the clean reads of preprocessing also feed the mags step, whose contigs and genomes feed the function and methylation steps. The databases step supplies models, the host index, the classification databases and the genome references.
    POD5[("POD5 files<br/>raw signal from MinKNOW")]
    DB["Step 1: databases<br/>download and verify references"]
    BC["Step 2: basecalling, GPU<br/>signal to reads, methylation, barcodes"]
    PRE["Step 3: preprocessing, CPU<br/>merge, deduplicate, remove human reads, filter"]
    PRO["Step 4: profiling, CPU<br/>Kraken2 counts, sylph check, quality report"]
    ST["Step 5: study<br/>merge tables across runs, design check"]
    MAG["Step 6: mags, CPU<br/>assemble, bin, rate and count genomes"]
    FUN["Step 7: function, CPU<br/>genes, KEGG orthologs and target genes"]
    MET["Step 8: methylation, CPU<br/>methylated motifs of each genome"]
    POD5 --> BC --> PRE --> PRO --> ST
    PRE --> MAG
    MAG --> FUN
    MAG --> MET
    DB -. dorado models .-> BC
    DB -. host genome index .-> PRE
    DB -. Kraken2 and sylph databases .-> PRO
    DB -. CheckM2 and GTDB-Tk references .-> MAG
    DB -. KOfam profiles .-> FUN
```

*Text description of the diagram:* The POD5 files enter step 2 (basecalling), whose per-barcode BAM files feed step 3 (preprocessing), whose clean reads feed step 4 (profiling), whose per-sample reports feed step 5 (study). The clean reads of step 3 also feed step 6 (mags), which does not depend on steps 4 and 5, and the contigs and genomes of step 6 feed step 7 (function) and step 8 (methylation), which also read the clean reads of step 3 and do not depend on each other. Step 1 (databases) runs once, before the others, and supplies the basecalling models to step 2, the human genome index to step 3, the Kraken2 and sylph databases to step 4, the CheckM2 and GTDB-Tk references to step 6 and the KOfam profiles to step 7.

**1. databases:** Downloads every reference the other steps need and checks it against the upstream checksum when one exists: the Dorado basecalling models, the host genome (indexed for minimap2, the program that aligns reads to a genome), the Kraken2 database and the sylph database with its taxonomy file. The list of files lives in [`references/database_catalog.tsv`](references/database_catalog.tsv), and the step writes `db_manifest_<timestamp>.tsv` with the size and SHA-256 hash (a fingerprint that changes if a single byte changes) of every file downloaded in that launch (one combined hash per Dorado model folder), recording exactly which snapshot was used. Files already present in the databases folder are not downloaded again, so each manifest covers only its own launch, and the record of earlier downloads stays in the earlier manifests, except for files finished by a launch that failed, which no manifest records (see [`docs/databases.md`](docs/databases.md#the-manifest)).

**2. basecalling (GPU):** The GPU turns the electrical signal into DNA reads, records the modified bases, trims adapters and barcodes, and splits the reads by barcode. Technically, this is Dorado 2.2.0, run on POD5 files sorted by path and split into batches of 100 files, each batch being one GPU task, so a failed batch can be repeated alone. Each batch is named after its first POD5 file and that file's folder, and basecalling stops before starting if two batches of the same launch would get the same name, because their BAM files would overwrite each other. The default model is HAC v6.1.0 (high accuracy) with the `4mC_5mC@v1` and `6mA@v1` modification models; Dorado 2.2.0 added HAC v6.1.0 for bacterial DNA with atypical modifications, and SUP v5.2.0 (super accuracy, the slowest and most accurate tier) can be chosen with `--basecall_model` at a higher GPU cost. When one batch holds files from two MinKNOW runs, for example a first loading and a reload of the same library, every barcode file keeps the read groups of both runs.

**3. preprocessing (CPU):** Joins the batches of each sample using the samplesheet and removes reads written twice, keeping the first copy of each read ID (deduplication by `read_id`, after which the number of records must equal the number of unique IDs). Then every read is aligned to the human genome and every read whose best alignment lands on it is dropped. Technically, this is Hostile 2.0.2 in minimap2 mode with the index `human-t2t-hla-argos985` (the complete T2T-CHM13v2.0 human genome plus HLA alleles, the highly variable immune genes, masked against 985 bacterial genomes from FDA-ARGOS), and a read counts as host when its primary alignment is mapped, with no mapping-quality threshold. Host depletion does not write a new BAM file: it writes the list of read IDs that survived (Hostile and, when enabled, the Deacon pass). The filter step then reads the merged, deduplicated BAM once and copies, unchanged, the records whose ID is on that list and that have at least 1,000 bases and a mean quality score (dorado `qs` tag) of at least 10, in one samtools command (`samtools view -N` with the expression `length(seq) >= 1000 && [qs] >= 10`), so the methylation tags and the read-group header reach the clean BAM as basecalling wrote them. If the read counts do not reconcile between stages, the step stops with an error instead of writing a table. A sample with no read left after host depletion and the filter does not stop the run: it gets an empty clean BAM and a warning in the log of its filter task, no FASTQ and no NanoPlot report, and it stays in `read_accounting.tsv` with `clean_reads` 0, which tells profiling to skip it.

**4. profiling (CPU):** Each read is compared with a catalogue of gut genomes and assigned to the most specific group (a species, a genus, a family) its DNA agrees with, and the assigned reads are counted per sample. Technically, this is Kraken2 2.17.2 against UHGG v3.0 with `--confidence 0.0` (no confidence filter) and `--minimum-hit-groups 2`, followed by taxpasta 0.7.0, which builds the count tables (also as a BIOM file, a standard format for microbiome tables): species counts are the reads assigned directly to a species, and family counts are all reads assigned at or below that family. sylph 1.0.0 with GTDB r232 profiles the same reads as an independent check, using a different algorithm and returning percentages without read counts. MultiQC 1.35 gathers the quality control (QC) metrics of the run into one HTML report. Rare taxa are not dropped here, because the low-abundance filter belongs to the statistical analysis and the raw tables should stay available. Profiling takes the list of samples from the read accounting table of the latest preprocessing run (`<run_id>/preprocessing/reports/read_accounting.tsv`), ignores with a warning the files of any sample not in that table (a sample renamed in the samplesheet, for instance, or leftovers of an older run), skips with a warning the samples with `clean_reads` 0, and stops with an error if a sample with clean reads has no clean FASTQ. Details and thresholds: [`docs/pipeline_notes.md#kraken2`](docs/pipeline_notes.md#kraken2) and [`#sylph`](docs/pipeline_notes.md#sylph).

**5. study:** Rebuilds the count tables from the per-sample Kraken2 reports and sylph profiles of every run listed in `--study_runs`, so all samples sit in one set of tables, and merges the read accounting, whose `run_id` column identifies the run of each sample (the batch term in the statistical models). Sample IDs must be unique across runs. Study applies the same sample list as profiling, run by run: the reports and metrics of samples missing from a run's preprocessing table are ignored with a warning, and a run without that table, or without any Kraken2 report, stops the step. Given `--samplesheet`, the step also writes the sample table and, when the samplesheet has a `group` column, the design table and the design check described under [Outputs](#outputs).

**6. mags (CPU):** Reads that overlap are joined into longer sequences (contigs), the contigs that behave as one organism (similar composition, coverage rising and falling together across the samples) are grouped into a draft genome, and each genome is then rated, named and counted in every sample. Technically, metaMDBG 1.4 assembles each sample and all samples together, SemiBin2 2.6.2 bins the contigs with the coverage of every sample, CheckM2 1.1.0 estimates completeness and contamination, galah 0.8.0 keeps the best genome of each species (95% average nucleotide identity), GTDB-Tk 2.9.0 classifies it against GTDB r232 and CoverM 0.8.0 counts the reads aligned at 90% identity or more. A genome enters the tables when its completeness is at least 50% and its contamination at most 10%, the medium-quality limits of the MIMAG standard. The step takes the runs in `--study_runs` and needs only their preprocessing. Since a genome has to be sequenced several times over before it can be rebuilt, the MAGs represent the dominant species and complement the read counts of profiling, which stay the primary view of the community ([`docs/pipeline_notes.md#step-6-mags`](docs/pipeline_notes.md#step-6-mags)).

## Requirements

- A GNU/Linux system.
- Java 17 or later.
- Nextflow 26.10.7 or later, the release the current code was adapted to, since the manifest stops the pipeline on any older version. The lint and the stub tests of the current code passed on Nextflow 26.10.7 and 26.10.8, under both the strict syntax parser (the default since 26.10) and the older parser (`NXF_SYNTAX_PARSER=v1`). A newer release runs the pipeline after a warning that it was not tested there; to run on a tested release without changing the installed Nextflow, start the command with `NXF_VER=26.10.7`, which makes Nextflow download that release once and use it for that command.
- Apptainer 1.2.0 or later (the first version with `--build-arg-file`, which the image build uses).
- For basecalling only: an NVIDIA GPU and a driver that supports CUDA 12.8 (NVIDIA's GPU computing platform), which Dorado 2.x requires. Run `nvidia-smi` on the GPU node and check that the `CUDA Version` in its header reads 12.8 or higher (native CUDA 12.8 support starts at driver 570.26).
- Memory: with the default database, the Kraken2 index alone takes about 22 GB of RAM (`hash.k2d` of UHGG v3.0), so the machine that runs profiling needs more free RAM than that; on a machine with less free RAM, `--kraken2_memory_mapping true` reads the index from disk instead (see [Compute resources](#compute-resources)).
- Disk space for the POD5 files of each flow cell (one MinION flow cell can reach a few hundred GB of POD5), the databases (about 75 GB for the default set, plus about 160 GB while the GTDB-Tk reference of the mags step is extracted and about 100 GB after that) and the Dorado download, about 3.5 GB while its image is built.
- Internet access, only for the image build and the databases step.

## Installation

### 1. Clone the repository

```sh
git clone https://github.com/joao-chrusciel/nanopore-microbiome.git
cd nanopore-microbiome
```

### 2. Build the images

Every tool runs from one of ten Apptainer images, built from the definitions in [`containers/`](containers/) with the versions pinned in [`containers/versions.txt`](containers/versions.txt):

```sh
mkdir -p images
for name in dorado preprocessing profiling multiqc assembly binning mag_quality gtdbtk function methylation; do
    apptainer build --build-arg-file containers/versions.txt --warn-unused-build-args images/${name}.sif containers/${name}.def
done
```

The build normally runs without root, because Apptainer falls back to fakeroot for unprivileged users, although it can still fail on systems that disable user namespaces. If `/tmp` or your home quota is small, point `APPTAINER_TMPDIR` and `APPTAINER_CACHEDIR` to a scratch directory before building. The last six images serve only the mags, function and methylation steps and can be built later. The tools are split into several images because MultiQC 1.35 and NanoPlot 1.48 need incompatible versions of the same Python package, because Dorado's license (research purposes only, no combination with GPL (GNU General Public License) software) keeps it apart from the rest, and because the tools of the last three steps bring large and unrelated dependencies ([`docs/pipeline_notes.md#containers`](docs/pipeline_notes.md#containers)).

Each definition ends with a test section, which Apptainer runs at the end of the build, calling every tool once (its version command, or `sylph-tax --help` and `python -c "import pandas"` in the profiling image) plus `ps --version`. The `ps` command (from the procps package) is there because Nextflow needs it inside every container to record the task metrics of the trace, report and timeline, and a task fails without it. Each image also stores the full list of packages it was built with (`/opt/conda/environment.lock` in the micromamba images, `/opt/dpkg.lock` in `dorado.sif`), which [Reproducibility](#reproducibility) comes back to.

### 3. Download the databases

```sh
nextflow run src/main.nf -profile local -params-file parameters/human_stool/databases.yaml --databases_root /path/to/databases
```

Files go to `databases/` inside the repository unless you pass `--databases_root`, and every later step needs the same `--databases_root`. Add `--host_deacon_name panhuman-1` to also download the index for the optional second host pass. The folder layout and the known problems of each database (no upstream checksums for UHGG v3.0, Blastocystis labelled as an archaeon, the gut *E. coli* cluster under another name) are described in [`docs/databases.md`](docs/databases.md).

The parameter file asks for four groups through `--databases`: `dorado_models`, `kraken2`, `sylph` and `host`. The mags step needs two more, `checkm2` and `gtdbtk`, and the function step needs `kofam` (1.5 GB compressed). They are left out by default and are downloaded with `--databases checkm2,gtdbtk,kofam` added to the same command. Any subset of the seven, separated by commas, is accepted, and any other value (or an empty one) stops the run. If a download fails halfway, run the same command again: files already in the databases folder are skipped, and the log lists each of them as `Already in <databases_root>, not downloaded again`. A host genome counts as present only when both its `.fa.gz` and its `.mmi` index exist, a Kraken2 archive when its `hash.k2d`, `opts.k2d` and `taxo.k2d` exist, and a Dorado model when its folder exists. Nextflow's `-resume` is not used for this, because the step moves each finished download out of Nextflow's `work/` folder into the databases folder, leaving nothing in `work/` for `-resume` to reuse. The skip checks only that a file exists, not that it is intact; the SHA-256 recorded in the manifest of the launch that downloaded it is what verifies its content. After a failed launch, the files whose download had finished are skipped by the next launch without entering any manifest, so record or delete them first, as described in [`docs/databases.md`](docs/databases.md#the-manifest). The manifest itself is written with the preprocessing image, so build the images before downloading the databases.

## Usage

### Samplesheet

The samplesheet tells the pipeline which barcode holds which sample, with one row per barcode; copy [`references/samplesheet_template.csv`](references/samplesheet_template.csv) and fill it in:

```csv
run_id,barcode,sample_id,group
run01,barcode01,S001,case
run01,barcode02,S002,control
run01,barcode03,S003,case
run02,barcode01,S004,control
run02,barcode02,S005,case
```

`run_id` names one run: a library loading on one flow cell, or a flow cell together with its reloads when they are basecalled as one run. Unless you pass `--pod5_path`, it must match the folder that holds the POD5 files (`data/raw/<run_id>/`). Barcode numbers repeat across flow cells for different samples, as `barcode01` does above, so the pipeline identifies each row by its `run_id` and `barcode` together, never by the barcode alone. `barcode` is written as `barcode` plus two digits. `sample_id` starts with a letter and uses only letters, numbers, `_` or `-`, and cannot be `unclassified`, which is reserved for reads without a barcode. Several barcodes may point to the same sample (their reads are merged), but each `run_id` and `barcode` pair appears once and a sample cannot span two runs. The `group` column is optional: leave it out, or fill it in every row, with one group per sample and values made of letters, numbers, `_`, `.` or `-`. Each run may carry a different number of samples and a different mix of groups. One samplesheet can list every run of a study, since preprocessing uses only the rows whose `run_id` matches `--run_id`. Use pseudonymous sample IDs and keep real samplesheets out of git (`.gitignore` already ignores every `.csv` file except the template and the test samplesheet). A samplesheet saved on Windows is read correctly, with or without a byte order mark (an invisible character that Excel, for instance, writes at the start of a UTF-8 file) and with Windows line breaks.

Before starting, preprocessing compares the barcodes of the run in the samplesheet with the BAM files in `basecalling/bam/`. A barcode with no BAM gives a warning and contributes no reads (its status is `missing` in `barcode_counts.tsv`), so a sample whose barcodes all lack a BAM is left out; if no barcode of the run has a BAM, the step stops and lists the barcodes it found. After any change to the samplesheet, rerun preprocessing before profiling, since profiling and study take the list of samples from the read accounting table that preprocessing writes and ignore, with a warning, the files of samples that are no longer in it.

### Running each step

Each file in [`parameters/`](parameters/) sets `--step` and the defaults for one sample type (`human_stool`, `mouse_stool`, `cell_culture`), and values typed on the command line take precedence over the file. The mouse files switch to the MGnify mouse gut catalogue v1.0 and the mouse genome mm39, and the cell culture files use the broader PlusPF-16 database with sylph turned off. For one run of human stool on a workstation:

```sh
nextflow run src/main.nf -profile local -params-file parameters/human_stool/basecalling.yaml   --run_id run01 --databases_root /path/to/databases
nextflow run src/main.nf -profile local -params-file parameters/human_stool/preprocessing.yaml --run_id run01 --databases_root /path/to/databases --samplesheet /path/to/samplesheet.csv
nextflow run src/main.nf -profile local -params-file parameters/human_stool/profiling.yaml     --run_id run01 --databases_root /path/to/databases
```

and, once every run has been profiled:

```sh
nextflow run src/main.nf -profile local -params-file parameters/human_stool/study.yaml --study_runs run01,run02 --samplesheet /path/to/samplesheet.csv
```

The mags step needs the runs preprocessed, not profiled, so it can start before or after the study step:

```sh
nextflow run src/main.nf -profile local -params-file parameters/human_stool/mags.yaml --study_runs run01,run02 --databases_root /path/to/databases
```

The function and methylation steps read what the mags step wrote, with the same runs and the same `project_name`, in any order:

```sh
nextflow run src/main.nf -profile local -params-file parameters/human_stool/function.yaml    --study_runs run01,run02 --databases_root /path/to/databases
nextflow run src/main.nf -profile local -params-file parameters/human_stool/methylation.yaml --study_runs run01,run02
```

Genes of interest are given to the function step with `--target_proteins genes.faa` (protein sequences) or `--target_kos genes.tsv` (KEGG orthologs), as described in [`docs/parameters.md`](docs/parameters.md#function).

Basecalling looks for POD5 files recursively under `data/raw/<run_id>/` (or under `--pod5_path`) and takes every POD5 it finds there, including the `pod5_fail`, `pod5_skip` and barcode folders that MinKNOW writes, since the new basecalling redoes the pass and fail split of the live basecalling. When disk is limited, basecalling can be run several times for the same `run_id` on different subsets of POD5 files, and preprocessing then merges everything found under `basecalling/bam/`. The pipeline stops when two batches of one launch would share a name, but it cannot see a name shared between separate launches, so before staging a second subset check that no batch name repeats (see [`docs/pipeline_notes.md#basecall`](docs/pipeline_notes.md#basecall)).

### Profiles

A profile, chosen with `-profile`, sets where and how the tasks run:

| Profile | Use | Settings |
|---|---|---|
| `local` | One workstation | Tasks run as local processes inside the images, up to four at a time and one GPU task at a time; Nextflow books at most the machine's CPUs and 12 GB of memory for each task, a cap that only spaces the tasks out, since Kraken2 and Hostile still use the RAM they need (see [Compute resources](#compute-resources)) |
| `slurm` | A cluster with the Slurm scheduler | Each task is submitted as a Slurm job; `--slurm_queue` and `--slurm_gpu_queue` choose the partitions, `--slurm_options` adds `sbatch` options to every job (for example `--account=myproject`) and `--slurm_gpu_options` asks for the GPU (`--gres=gpu:1` by default); results are published as hard links |
| `test` | Stub runs on the bundled test data | No containers, small resource limits, results in `tests/results/` (see [Testing](#testing)) |

Settings that no profile covers, such as a cluster's maximum memory per job or a time limit, go into a small config file passed with `-c my_cluster.config`, which Nextflow reads after the profile. Pipeline parameters, `results_root` above all, belong on the command line or in the `-params-file`, because Nextflow builds the paths of the trace, report and timeline while it reads `src/nextflow.config`, before the `-c` file, so a `results_root` set in that file moves the results but leaves these reports in the default folder (the run then starts with a warning that names both folders).

## Outputs

Everything is written under `results/` (or `--results_root`), one folder per run plus one per study. The table lists the files most people need; every file and column is described in [`docs/outputs.md`](docs/outputs.md).

| File | Contents |
|---|---|
| `<run_id>/preprocessing/reports/barcode_counts.tsv` | Reads, bases and mean quality per barcode, with status `expected`, `missing`, `unexpected` (possible carryover from a previous library) or `unclassified` |
| `<run_id>/preprocessing/reports/read_accounting.tsv` | One row per sample with the reads kept and removed at each stage; profiling and study read it as the list of samples of the run |
| `<run_id>/profiling/reports/read_accounting.tsv` | The same read accounting plus the Kraken2 columns (classified reads and percentage, reads at species and at family) |
| `<run_id>/preprocessing/bam_clean/<sample>.clean.bam` | Host-depleted, filtered reads with methylation tags and the original header, which names the basecalling models |
| `<run_id>/preprocessing/fastq_clean/<sample>.fastq.gz` | The same reads as FASTQ, used for profiling (not written for a sample with no read left) |
| `<run_id>/profiling/kraken2/<sample>.kreport` | Kraken2 report: reads per taxon at every rank |
| `<run_id>/profiling/tables/kraken2_species_counts.tsv` | Species by sample read counts; genus and family tables, `_relative_pct` versions, a long all-rank table and a BIOM file sit next to it |
| `<run_id>/profiling/tables/sylph_taxonomic_abundance.tsv` | sylph percentages for the cross-check (plus `sylph_sequence_abundance.tsv`), with the same sample names as the Kraken2 tables |
| `<run_id>/profiling/multiqc/multiqc_report.html` | One HTML quality report for the run |
| `study_<project_name>/tables/` and `study_<project_name>/reports/` | The same tables rebuilt across all runs; the run of each sample is the `run_id` column of `reports/read_accounting.tsv` |
| `study_<project_name>/mags/tables/mags.tsv` | One row per genome, with quality class, completeness, contamination, taxonomy, size and the sample it came from |
| `study_<project_name>/mags/tables/mag_read_counts.tsv` | Genome by sample read counts; `mag_relative_abundance_pct.tsv`, `mag_mean_coverage.tsv` and `mag_covered_fraction.tsv` sit next to it |
| `study_<project_name>/mags/genomes/` | The sequence of each genome |
| `study_<project_name>/design/` | `samples.tsv` (sample, run and group), `design_table.tsv` (samples of each group in each run, zeros included) and `design_check.txt` (warnings when a group is confounded with the runs), written when the study step gets `--samplesheet` |
| `pipeline_info/<step>_{trace,report,timeline}_<timestamp>` | Nextflow records of what ran, with which resources and for how long |

The relative tables divide each count by the reads assigned at that rank in the sample, not by all reads. taxpasta needs at least two samples, so a run with a single sample writes a warning to `tables.log` instead of merged tables. sylph itself labels each profile with the name of the reads file (for example `S001.fastq.gz`), so the pipeline rewrites that label to the bare sample ID before merging the sylph tables. The design check accepts any design and only warns: when every run holds a single group (group and run fully confounded), when a group sits in a single run, and when a run has no sample of some group. The way to use these tables in R, with the run as a batch term, is described in [`docs/downstream_analysis.md`](docs/downstream_analysis.md).

## Main parameters

Defaults live in [`src/nextflow.config`](src/nextflow.config); the full list, with the reason behind each default, is in [`docs/parameters.md`](docs/parameters.md).

| Parameter | Effect | Default |
|---|---|---|
| `--step` | Step to run, one of the eight | none (set by each parameter file) |
| `--run_id` | One run: a library loading on one flow cell, or a flow cell with its reloads | none (required except for databases, study and mags) |
| `--samplesheet` | CSV (comma-separated) file that maps barcodes to samples, with an optional `group` column | none (required for preprocessing, optional for study) |
| `--study_runs` | Comma-separated run IDs to merge | none (required for study and mags) |
| `--project_name` | Name of the study folder | `microbiome` (the files in `parameters/` set it to `human_stool`, `mouse_stool` or `cell_culture`) |
| `--databases` | Groups the databases step downloads (`dorado_models`, `kraken2`, `sylph`, `host`, `checkm2`, `gtdbtk`) | the first four |
| `--data_root`, `--results_root`, `--databases_root`, `--images_dir` | Where POD5 files, results, databases and images live | `data/`, `results/`, `databases/`, `images/` in the repository |
| `--basecall_model` | Dorado basecalling model | `dna_r10.4.1_e8.2_400bps_hac@v6.1.0` |
| `--basecall_mods` | Modified-base models run with it | `4mC_5mC@v1,6mA@v1` |
| `--barcoding_kit` | ONT barcoding kit of the library | `SQK-RBK114-24` |
| `--pod5_batch_size` | POD5 files per basecalling task | `100` |
| `--qscore_thresh` | Minimum mean quality kept by Dorado itself | `9` |
| `--host_name` | Host genome index | `human-t2t-hla-argos985` |
| `--host_deacon_name` | Optional second host pass with Deacon | none (`panhuman-1` to enable) |
| `--min_read_length` | Reads shorter than this are removed | `1000` |
| `--min_read_qscore` | Reads with a lower mean quality are removed | `10` |
| `--kraken2_db_name` | Kraken2 database | `human-gut_v3.0` |
| `--kraken2_confidence` | Kraken2 confidence score (0 means no filter) | `0.0` |
| `--kraken2_memory` | Memory given to each Kraken2 task | `32 GB` |
| `--kraken2_memory_mapping` | Reads the Kraken2 database from disk instead of loading it into RAM | `false` |
| `--enable_sylph` | Runs the sylph cross-check | `true` |
| `--enable_coassembly` | Also assembles the reads of all samples together | `true` |
| `--mag_min_completeness`, `--mag_max_contamination` | Quality a genome needs to enter the MAG tables, in percent | `50`, `10` |
| `--mag_min_read_identity` | Minimum identity of a read counted for a genome, in percent | `90` |
| `--enable_gtdbtk` | Runs the taxonomic classification of the genomes | `true` |
| `--publish_raw_bam` | Also saves the merged BAM from before host depletion | `false` |
| `--restrict_host_reads` | Makes the files written from reads before host depletion readable by their owner only | `true` |
| `--keep_unclassified` | Treats reads without a barcode as an extra sample | `false` |

The process settings read `--images_dir` and `--kraken2_memory` only when each task starts, so both can be set on the command line, in a `-params-file` or in a profile, like the other parameters.

## Testing

A stub run replaces the tools with placeholder commands, so it checks in seconds that the eight steps connect (inputs found, outputs named, files published), without containers, GPUs or real data. Four small reporting processes have no placeholder (the barcode report, the check of read IDs shared between samples, the read accounting and the MAG tables), so the stub run executes their real code on the placeholder files, with the `awk`, `sort`, `join` and `python3` installed on the machine. It does not test results.

```sh
nextflow lint src/
nextflow run src/main.nf -profile test -stub-run --step databases --databases_root tests/results/databases --databases dorado_models,kraken2,sylph,host,checkm2,gtdbtk,kofam
nextflow run src/main.nf -profile test -stub-run --step basecalling
nextflow run src/main.nf -profile test -stub-run --step preprocessing
nextflow run src/main.nf -profile test -stub-run --step profiling
nextflow run src/main.nf -profile test -stub-run --step study
nextflow run src/main.nf -profile test -stub-run --step mags
nextflow run src/main.nf -profile test -stub-run --step function
nextflow run src/main.nf -profile test -stub-run --step methylation
```

Everything lands in `tests/results/`, including the Nextflow trace, report and timeline (`tests/results/pipeline_info/`), because `src/nextflow.config` builds those paths after the `test` profile has set `results_root`. The `--databases_root` override keeps the stub downloads away from `tests/data/databases`, which holds the empty placeholder files read by the other steps; `.gitignore` ignores anything else written there, so the files of a run that forgets the override stay out of git. The eight steps publish 119 files. What each test covers, the situations tested by hand and the real-data checks are listed in [`tests/README.md`](tests/README.md).

## Compute resources

These figures come from real runs of the current code and give an order of magnitude for planning; they depend on the GPU, the read lengths and the storage.

| Task | Hardware and settings | Measured |
|---|---|---|
| Basecalling of one batch of 100 POD5 files (5.85 GB) from an R10.4.1 rapid barcoding run | One NVIDIA RTX 5090, Dorado 2.2.0, HAC v6.1.0 with `4mC_5mC@v1` and `6mA@v1` | 101.7 s, 6.77 × 10^7 signal samples per second, about 17 s of GPU per GB of POD5, 24.6 GB of GPU memory |
| Demultiplexing of the same batch (DEMUX) | 8 CPU threads | 5.4 s |

Kraken2 loads its whole database into RAM unless `--kraken2_memory_mapping true` is set: about 22 GB for UHGG v3.0, 16.6 GB for v2.0.2, 11.75 GB for the mouse gut catalogue v1.0 and 14.9 GB for PlusPF-16. With memory mapping, the operating system keeps the parts of the database already read in its page cache, so on a local SSD with free RAM close to the database size the first sample is slower and the next ones approach the in-memory speed, while a machine whose RAM is taken by other programs drops those parts and classifies many times slower. Only one Kraken2 task runs at a time.

## Reproducibility

A rerun of the same input, with the same version of this repository, is meant to give the same tables. Tool versions are pinned in [`containers/versions.txt`](containers/versions.txt) and baked into the ten images. The base images (`debian:12-slim` for Dorado, micromamba for the others) are pinned by digest (the SHA-256 of one exact image, which, unlike a tag, cannot later point to another image), and their tags stay in `versions.txt` and in the image labels for readers. The main packages are pinned by version, but the packages they depend on (conda and apt dependencies) are still resolved when the image is built, so a rebuild months later can give a different image. For this reason each image records its full package list at build time (`/opt/conda/environment.lock` or `/opt/dpkg.lock`), against which a rebuild can be compared, and the built `.sif` files, with their SHA-256, are what to keep as the reproducible artifact instead of rebuilding them. The Nextflow manifest refuses versions older than 26.10.7, and a run on an untested release starts with a warning that shows how to run a tested one with `NXF_VER`. Dorado models are called by their exact names (never by aliases such as `sup`) from a folder downloaded once by the databases step. The databases step records the size and SHA-256 of every file it downloads (one combined hash per Dorado model folder) in the `db_manifest_<timestamp>.tsv` of that launch, and since a later launch skips the files already present, every manifest is worth keeping, not only the latest one. This record matters most for UHGG v3.0: MGnify publishes no checksums for it, so the manifest is the only record of the snapshot used. Every Nextflow execution also writes a trace, a report and a timeline to `pipeline_info/` inside the results folder, named after the step and the start time. Inside the pipeline, POD5 files and batch BAMs are processed in sorted order, and `PYTHONNOUSERSITE=1` stops Python packages installed in a user's home from leaking into the containers at run time.

The images are not archived anywhere yet (the Dorado license limits use to research purposes, so whether its image may be archived publicly needs a license check), and the repository has no DOI (Digital Object Identifier, a permanent citable link) yet. Until then, the commit hash plus the manifest and the `pipeline_info` files are what identify an analysis.

## Data protection

Raw POD5 files and every read from before host depletion contain human DNA, which is personal data under data protection laws (for example the GDPR in the European Union or the LGPD in Brazil), so they stay in restricted storage under the ethics approval of each study and are never committed or shared:

| Contains human reads (restricted storage) | Host-depleted (the only read-level outputs that could be shared, if the ethics approval allows) |
|---|---|
| `data/raw/<run_id>/` (POD5 signal) | `<run_id>/preprocessing/bam_clean/` |
| `<run_id>/basecalling/bam/` (every read, human included) | `<run_id>/preprocessing/fastq_clean/` |
| `<run_id>/preprocessing/bam_raw/` (only if `--publish_raw_bam true`) | `<run_id>/profiling/` and `study_<project_name>/` (tables, and the assembled sequences of the mags step) |
| The Nextflow `work/` folder (intermediate BAM files, until cleaned) | |

The basecalling summaries (`basecalling/summaries/`) hold per-read metadata (read ID, length, quality, barcode) but no sequences. `preprocessing/reports/cross_sample_duplicates.tsv` also lists read IDs without sequences, and `preprocessing/host_depletion/` (the Hostile report and, when the Deacon pass runs, the Deacon summary), `preprocessing/metrics/` and `preprocessing/read_stats/` hold counts and summary statistics only. Host-depleted does not mean free of every human read: the Hostile paper reports that about 0.038% of human nanopore reads are retained, and the UHGG database has no human taxon, so it cannot measure what is left; the optional Deacon second pass (`--host_deacon_name panhuman-1`) removes more of them at the cost of one more index and one more pass.

With `--restrict_host_reads true`, the default in every profile, the four processes that write files from reads before host depletion (basecalling, demultiplexing, merging with deduplication, and host depletion) run with `umask 077`, so every file they write, in `work/` and in the results, can be read only by the user who ran the pipeline. The raw read statistics and the length and quality filter also read those reads, but they write only counts and host-depleted reads, so they keep the default permissions, as do all the other processes, the databases step included. Set `--restrict_host_reads false` only when the ethics approval allows a group of users to read the files that contain human reads.

## Documentation

- [`docs/specification.md`](docs/specification.md): what each step does, its inputs and outputs, and the reasons behind each tool.
- [`docs/pipeline_notes.md`](docs/pipeline_notes.md): module-by-module notes, the reasons behind flags and thresholds, and known pitfalls.
- [`docs/databases.md`](docs/databases.md): the database catalogue, the folder layout, the manifest and the known database issues.
- [`docs/parameters.md`](docs/parameters.md): every parameter, its default and when to change it.
- [`docs/outputs.md`](docs/outputs.md): every output folder, file and column (the data dictionary).
- [`docs/downstream_analysis.md`](docs/downstream_analysis.md): how to use the tables in R, with the run as a batch term, how to read the MAG tables, and how to use the function and methylation tables.
- [`docs/methods_glossary.md`](docs/methods_glossary.md): plain explanation, technical name and decision metric for each procedure.
- [`docs/references.md`](docs/references.md): the tools, databases and papers to cite.
- [`tests/README.md`](tests/README.md): what the tests cover and how to run them.

## Citation

If you use this pipeline, cite it with the metadata in [`CITATION.cff`](CITATION.cff) and cite the tools and databases it runs, listed in [`docs/references.md`](docs/references.md). There is no DOI yet, so please give the version and the commit hash.

## License

The pipeline code is released under the MIT license ([`LICENSE`](LICENSE)). The license covers the code in this repository, not the tools inside the images: Dorado, for instance, is distributed under the Oxford Nanopore Technologies PLC Public License 1.0, which allows research use only.

## Contributing

Changes go through branches, pull requests and review, as described in [`CONTRIBUTING.md`](CONTRIBUTING.md). Everyone taking part follows the [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).

## Contact

- João Henrique Chrusciel, maintainer ([ORCID 0000-0003-3928-0831](https://orcid.org/0000-0003-3928-0831)).
- Carolina Luft, project lead (GitHub `carolinaluft`).

For questions about the pipeline, please open an issue in the repository.
