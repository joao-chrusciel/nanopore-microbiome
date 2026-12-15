# nanopore-microbiome

A Nextflow pipeline for Oxford Nanopore shotgun metagenomics of stool, from the raw signal of the sequencer to species, genus and family count tables.

This pipeline counts which bacteria are in each stool sample and how abundant they are, starting from the raw electrical signal written by the sequencer and ending with count tables (species, genus and family by sample) that go into R for the statistics. We wrote it for the gut microbiome studies of the Developmental Cognitive Neuroscience Lab (DCNL) at PUCRS, where most of the people who read the results are not bioinformaticians. We needed one documented path from the sequencer to the tables that anyone in the lab can rerun, audit and cite, removing the participants' human DNA on the way and keeping the bacterial methylation signal for later analyses.

## Table of contents

1. [About the project](#about-the-project)
1. [How it works](#how-it-works)
1. [Getting started](#getting-started)
1. [Usage](#usage)
1. [Outputs](#outputs)
1. [Main parameters](#main-parameters)
1. [Reproducibility](#reproducibility)
1. [Data protection](#data-protection)
1. [Documentation](#documentation)
1. [Current status and pending decisions](#current-status-and-pending-decisions)
1. [How to cite](#how-to-cite)
1. [License](#license)
1. [Contributing](#contributing)
1. [Contact](#contact)

## About the project

The DCNL (Pontifícia Universidade Católica do Rio Grande do Sul, PUCRS) sequences stool with shotgun metagenomics (sequencing all the DNA in the sample, not a single marker gene) on Oxford Nanopore Technologies (ONT) MinION flow cells (MinION is ONT's portable sequencer; the flow cell is the consumable that reads the DNA). The first study compares patients and controls: 10 flow cells with 8 barcoded samples each (each sample's DNA carries a short tag, the barcode, so the reads can be split by sample afterwards), with 4 patients and 4 controls per flow cell and 80 samples in total. Libraries use the rapid barcoding kit SQK-RBK114-24 on R10.4.1 flow cells (FLO-MIN114), without PCR (no amplification step), so the DNA keeps the methylation it had inside the bacteria. Later projects will use the same pipeline for mouse stool and for contamination screening of cell cultures.

The lab already has a Nextflow pipeline (Nextflow is the workflow manager that chains the tools) on GitLab (`dcnl/nanopore`), built to study methylation of mitochondrial DNA. We kept its shape (one `--step` per stage, one notes file explaining each module) but started a separate repository, because the question changed: in the mitochondrial work the human reads are the signal, while here they are the first thing to remove, and the references, tools and outputs change with that. Starting clean also let us fix problems of the old code, such as maintainer paths written into the defaults, a single image for every tool and no stub tests. We did not adopt an nf-core pipeline because none of them starts from POD5 (the raw signal files the sequencer writes, see below) or removes duplicated reads by read ID; nf-core/taxprofiler 2.0.1 fits the profiling part but starts from FASTQ (the text format that stores each read with a quality score per base), so we borrow its interfaces and defaults and cite it (see [`docs/specification.md`](docs/specification.md)).

What is specific to this pipeline:

- **It starts from POD5**, the file format in which ONT's MinKNOW software stores the raw signal, so the basecalling model (basecalling turns the signal into DNA letters) is a recorded choice of ours and can be rerun when better models appear.
- **It keeps the native methylation tags.** Basecalling adds modified-base calls (4mC, 5mC and 6mA, that is, N4-methylcytosine, 5-methylcytosine and N6-methyladenine) as `MM`/`ML` tags (the fields that record which bases carry a modification and with what probability) inside the BAM file (Binary Alignment Map, the compressed format for reads). The later steps only concatenate, deduplicate and select records of that BAM (never rebuilding it from FASTQ), so the tags reach the clean files intact.
- **It removes human reads before any analysis.** Stool carries some human DNA, which is personal genetic data under the LGPD (Lei Geral de Proteção de Dados Pessoais, Brazil's general data protection law). No profiling tool ever sees reads from before host depletion.
- **It uses a gut-specific database.** Kraken2 (the program that assigns each read to a taxon) runs against the human gut catalog v3.0 of MGnify (the microbiome resource of the European Bioinformatics Institute, EBI), known as UHGG (Unified Human Gastrointestinal Genome), whose names follow GTDB (Genome Taxonomy Database) release 232. In the July 2026 pilot (two stool replicates, run with the old pipeline), a UHGG database, probably the earlier v2.0.2, classified 81 to 82% of the reads against 22 to 23% for the general PlusPF-16 database.
- **It runs on Atria**, a GPU server at PUCRS (Slurm partition CIACD, from the Artificial Intelligence and Data Science Center): a single Slurm node (Slurm being the job scheduler) with 104 CPU (central processing unit, the main processor) threads, 128 GB of RAM and 5 NVIDIA RTX A6000 GPUs (graphics processing units, the cards that run basecalling), with a profile that runs each step inside one Slurm allocation and leaves 4 GB of that allocation's memory to Nextflow itself.

## How it works

The pipeline runs in five steps, chosen with `--step`, and each step reads what the previous one wrote to disk. In other words, we can run the GPU step when a GPU is free, run the CPU steps later, and repeat any single step without repeating the others.

```mermaid
flowchart TD
    accTitle: The five steps of nanopore-microbiome
    accDescr: POD5 files go through basecalling, preprocessing, profiling and study in order. The databases step supplies models, the host index and the classification databases.
    POD5[("POD5 files<br/>raw signal from MinKNOW")]
    DB["Step 1: databases<br/>download and verify references"]
    BC["Step 2: basecalling, GPU<br/>signal to reads, methylation, barcodes"]
    PRE["Step 3: preprocessing, CPU<br/>merge, deduplicate, remove human reads, filter"]
    PRO["Step 4: profiling, CPU<br/>Kraken2 counts, sylph check, quality report"]
    ST["Step 5: study<br/>merge tables across runs"]
    POD5 --> BC --> PRE --> PRO --> ST
    DB -. dorado models .-> BC
    DB -. host genome index .-> PRE
    DB -. Kraken2 and sylph databases .-> PRO
```

*Text description of the diagram.* The POD5 files enter step 2 (basecalling), whose per-barcode BAM files feed step 3 (preprocessing), whose clean reads feed step 4 (profiling), whose per-sample reports feed step 5 (study). Step 1 (databases) runs once, before the others, and supplies the basecalling models to step 2, the human genome index to step 3, and the Kraken2 and sylph databases to step 4.

**1. databases.** Downloads every reference the other steps need and checks it against the upstream checksum when one exists: the dorado basecalling models, the host genome (indexed for minimap2, the program that aligns reads to a genome), the Kraken2 database and the sylph database with its taxonomy file. The list of files lives in [`references/database_catalog.tsv`](references/database_catalog.tsv), and the step writes `db_manifest_<timestamp>.tsv` with the size and SHA-256 hash (a fingerprint that changes if a single byte changes) of every file downloaded in that launch (one combined hash per Dorado model folder), recording exactly which snapshot we used. Files already present in the databases folder are not downloaded again, so each manifest covers only its own launch, and the record of earlier downloads stays in the earlier manifests, except for files finished by a launch that failed, which no manifest records (see [`docs/databases.md`](docs/databases.md#the-manifest)).

**2. basecalling (GPU).** The GPU turns the electrical signal into DNA reads, records the modified bases, trims adapters and barcodes, and splits the reads by barcode. Technically, this is Dorado 2.2.0, run on POD5 files sorted by path and split into batches of 100 files, each batch being one GPU task, so a failed batch can be repeated alone. Each batch is named after its first POD5 file and that file's folder, and basecalling stops before starting if two batches of the same launch would get the same name, because their BAM files would overwrite each other. The default model is HAC v6.1.0 (high accuracy), which Dorado 2.2.0 added for bacterial DNA with atypical modifications; SUP v5.2.0 (super accuracy, the slowest and most accurate tier) can still be chosen with `--basecall_model`.

**3. preprocessing (CPU).** Joins the batches of each sample using the samplesheet and removes reads written twice: we keep the first copy of each read ID (deduplication by `read_id`, after which the number of records must equal the number of unique IDs). Then we align every read to the human genome and drop every read whose best alignment lands on it. Technically, this is Hostile 2.0.2 in minimap2 mode with the index `human-t2t-hla-argos985` (the complete T2T-CHM13v2.0 human genome plus HLA alleles, the highly variable immune genes, masked against 985 bacterial genomes from FDA-ARGOS), and a read counts as host when its primary alignment is mapped, with no mapping-quality threshold. Host depletion does not write a new BAM file: it writes the list of read IDs that survived (Hostile and, when enabled, the Deacon pass). The filter step then reads the merged, deduplicated BAM once and copies, unchanged, the records whose ID is on that list and that have at least 1,000 bases and a mean quality score (dorado `qs` tag) of at least 10, in one samtools command (`samtools view -N` with the expression `length(seq) >= 1000 && [qs] >= 10`). Hence the methylation tags and the read-group header reach the clean BAM as basecalling wrote them. If the read counts do not reconcile between stages, the step stops with an error instead of writing a table. A sample with no read left after host depletion and the filter does not stop the run: it gets an empty clean BAM and a warning in the log of its filter task, no FASTQ and no NanoPlot report, and it stays in `read_accounting.tsv` with `clean_reads` 0, which tells profiling to skip it.

**4. profiling (CPU).** Each read is compared with a catalog of gut genomes and assigned to the most specific group (a species, a genus, a family) its DNA agrees with, and the assigned reads are counted per sample. Technically, this is Kraken2 2.17.2 against UHGG v3.0 with `--confidence 0.0` (no confidence filter) and `--minimum-hit-groups 2`, followed by taxpasta 0.7.0, which builds the count tables (also as a BIOM file, a standard format for microbiome tables): species counts are the reads assigned directly to a species, and family counts are all reads assigned at or below that family. sylph 1.0.0 with GTDB r232 profiles the same reads as an independent check, using a different algorithm and returning percentages without read counts. MultiQC 1.35 gathers the quality control (QC) metrics of the run into one HTML report. We do not drop rare taxa here, because the low-abundance filter runs later in R and the raw tables should stay available. Profiling does not trust every file it finds in the preprocessing folders. It takes the list of samples from the read accounting table of the latest preprocessing run (`<run_id>/preprocessing/reports/read_accounting.tsv`), ignores with a warning the files of any sample not in that table (a sample renamed in the samplesheet, for instance, or leftovers of an older run), skips with a warning the samples with `clean_reads` 0, and stops with an error if a sample with clean reads has no clean FASTQ. Details and thresholds: [`docs/pipeline_notes.md#kraken2`](docs/pipeline_notes.md#kraken2) and [`#sylph`](docs/pipeline_notes.md#sylph).

**5. study.** Rebuilds the count tables from the per-sample Kraken2 reports and sylph profiles of every run listed in `--study_runs`, so all samples sit in one set of tables, and merges the read accounting, whose `run_id` column identifies the run of each sample (the flow-cell term in the statistical models). Sample IDs must be unique across runs. Study applies the same sample list as profiling, run by run: the reports and metrics of samples missing from a run's preprocessing table are ignored with a warning, and a run without that table, or without any Kraken2 report, stops the step.

## Getting started

### Requirements

- A GNU/Linux system.
- Java 17 or later.
- Nextflow 26.10.7 or later, the release the current code was adapted to, since the manifest stops the pipeline on any older version. A newer release runs the pipeline after a warning that it was not tested there; to run on a tested release without changing the installed Nextflow, start the command with `NXF_VER=26.10.7`, which makes Nextflow download that release once and use it for that command. We ran `nextflow lint` and the stub tests of v0.1.0 with Nextflow 25.04.6, and those of the current code with Nextflow 26.10.7 and 26.10.8, under both the strict syntax parser (the default since 26.10) and the older parser (`NXF_SYNTAX_PARSER=v1`).
- Apptainer 1.2.0 or later (the first version with `--build-arg-file`, which the image build uses).
- For basecalling only: an NVIDIA GPU and a driver that supports CUDA 12.8 (NVIDIA's GPU computing platform), which Dorado 2.x requires. Run `nvidia-smi` on the GPU node and check that the `CUDA Version` in its header reads 12.8 or higher (native CUDA 12.8 support starts at driver 570.26).
- Disk space. One flow cell of POD5 can take about 253 GiB, the databases about 75 GB (our planning estimate for the core set), and the Dorado download alone about 3.5 GB while its image is built.
- Internet access, only for the image build and the databases step.

### 1. Clone the repository

```sh
git clone https://github.com/joao-chrusciel/nanopore-microbiome.git
cd nanopore-microbiome
```

This is the planned address: the repository is not public yet and its name is provisional.

### 2. Build the four images

Every tool runs from one of four Apptainer images, built from the definitions in [`containers/`](containers/) with the versions pinned in [`containers/versions.txt`](containers/versions.txt):

```sh
mkdir -p images
for name in dorado preprocessing profiling multiqc; do
    apptainer build --build-arg-file containers/versions.txt --warn-unused-build-args images/${name}.sif containers/${name}.def
done
```

The build normally runs without root, because Apptainer falls back to fakeroot for unprivileged users, although it can still fail on systems that disable user namespaces. If `/tmp` or your home quota is small, point `APPTAINER_TMPDIR` and `APPTAINER_CACHEDIR` to a scratch directory before building. The tools are split into four images because MultiQC 1.35 and NanoPlot 1.48 need incompatible versions of the same Python package, and because Dorado's license (research purposes only, no combination with GPL (GNU General Public License) software) keeps it apart from the rest ([`docs/pipeline_notes.md#containers`](docs/pipeline_notes.md#containers)).

Each definition ends with a test section, which Apptainer runs at the end of the build, calling every tool once (its version command, or `sylph-tax --help` and `python -c "import pandas"` in the profiling image) plus `ps --version`. The `ps` command (from the procps package) is there because Nextflow needs it inside every container to record the task metrics of the trace, report and timeline, and a task fails without it. Each image also stores the full list of packages it was built with (`/opt/conda/environment.lock` in the three micromamba images, `/opt/dpkg.lock` in `dorado.sif`), which we come back to under [Reproducibility](#reproducibility).

### 3. Download the databases

```sh
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/databases.yaml
```

On Atria, run this inside a Slurm job (template in [`docs/atria.md`](docs/atria.md#71-databases)); on a workstation, use `-profile local`.

Files go to `databases/` inside the repository unless you pass `--databases_root`. Add `--host_deacon_name panhuman-1` to also download the index for the optional second host pass. The folder layout and the known problems of each database (no upstream checksums for UHGG v3.0, Blastocystis labeled as an archaeon, the gut *E. coli* cluster under another name) are described in [`docs/databases.md`](docs/databases.md).

The parameter file asks for four groups through `--databases`: `dorado_models`, `kraken2`, `sylph` and `host`. Any subset of them, separated by commas, is accepted, and any other value (or an empty one) stops the run. If a download fails halfway, run the same command again: files already in the databases folder are skipped, and the log lists each of them as `Already in <databases_root>, not downloaded again`. A host genome counts as present only when both its `.fa.gz` and its `.mmi` index exist, the PlusPF Kraken2 archive when its `hash.k2d`, `opts.k2d` and `taxo.k2d` exist, and a Dorado model when its folder exists. We do not rely on Nextflow's `-resume` for this, because the step moves each finished download out of Nextflow's `work/` folder into the databases folder, leaving nothing in `work/` for `-resume` to reuse. The skip checks only that a file exists, not that it is intact; the SHA-256 recorded in the manifest of the launch that downloaded it is what verifies its content. After a failed launch, though, the files whose download had finished are skipped by the next launch without entering any manifest, so we record or delete them first, as described in [`docs/databases.md`](docs/databases.md#the-manifest).

### 4. Test the wiring with a stub run

A stub run replaces the tools with placeholder commands, so it checks in seconds that the five steps connect (inputs found, outputs named, files published), without containers, GPUs or real data. Three small reporting processes have no placeholder (the barcode report, the check of read IDs shared between samples and the read accounting), so the stub run executes their real `awk`, `sort` and `join` code on the placeholder files, with the tools installed on the machine. It does not test results.

```sh
nextflow lint src/
nextflow run src/main.nf -profile test -stub-run --step databases --databases_root tests/results/databases
nextflow run src/main.nf -profile test -stub-run --step basecalling
nextflow run src/main.nf -profile test -stub-run --step preprocessing
nextflow run src/main.nf -profile test -stub-run --step profiling
nextflow run src/main.nf -profile test -stub-run --step study
```

Everything lands in `tests/results/`, including the Nextflow trace, report and timeline (`tests/results/pipeline_info/`), because `src/nextflow.config` builds those paths after the `test` profile has set `results_root`. The `--databases_root` override keeps the stub downloads away from `tests/data/databases`, which holds the empty placeholder files read by the other steps; `.gitignore` ignores anything else written there, so the files of a run that forgets the override stay out of git. `nextflow lint` first appeared in Nextflow 25.04, so it needs 25.04 or later even though the pipeline itself accepts 24.10; with an older launcher, a prefix such as `NXF_VER=26.10.7` fetches a release that has it, for that one command. An older release also needs a Java it supports: on a machine with Java 25, Nextflow 25.04.6 stops with `Unsupported class file major version 69`.

## Usage

### Samplesheet

The samplesheet tells the pipeline which barcode holds which sample. Copy [`references/samplesheet_template.csv`](references/samplesheet_template.csv) and fill one row per barcode:

```csv
run_id,barcode,sample_id
run01,barcode09,S001
run01,barcode10,S002
```

`run_id` names one library loading on one flow cell (for example `FBG78390_L01`), and, unless you pass `--pod5_path`, it must match the folder that holds the POD5 files (`data/raw/<run_id>/`). `barcode` is written as `barcode` plus two digits. `sample_id` starts with a letter and uses only letters, numbers, `_` or `-`. Several barcodes may point to the same sample (their reads are merged), but each `run_id` and `barcode` pair appears once and a sample cannot span two runs. Use pseudonymous sample IDs and keep the real samplesheets out of git (`.gitignore` already ignores every `.csv` file except the template and the test samplesheet). `sample_id` cannot be `unclassified`, which is reserved for reads without a barcode. One samplesheet can list every run of the study; preprocessing uses only the rows whose `run_id` matches `--run_id`. A samplesheet saved on Windows is read correctly, with or without a byte order mark (an invisible character that Excel, for instance, writes at the start of a UTF-8 file) and with Windows line breaks.

Before starting, preprocessing compares the barcodes of the run in the samplesheet with the BAM files in `basecalling/bam/`. A barcode with no BAM gives a warning and contributes no reads (its status is `missing` in `barcode_counts.tsv`), so a sample whose barcodes all lack a BAM is left out; if no barcode of the run has a BAM, the step stops and lists the barcodes it found. After any change to the samplesheet, rerun preprocessing before profiling, since profiling and study take the list of samples from the read accounting table that preprocessing writes and ignore, with a warning, the files of samples that are no longer in it.

### Running each step

Each file in [`parameters/`](parameters/) sets `--step` and the defaults for one sample type (`human_stool`, `mouse_stool`, `cell_culture`); values typed on the command line take precedence over the file. The mouse files switch to the MGnify mouse gut catalog v1.0 and the mouse genome mm39, and the cell culture files use the broader PlusPF-16 database with sylph turned off. For one flow cell of the human stool study:

```sh
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/basecalling.yaml   --run_id FBG78390_L01
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/preprocessing.yaml --run_id FBG78390_L01 --samplesheet /path/to/samplesheet.csv
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/profiling.yaml     --run_id FBG78390_L01
```

and, once every flow cell has been profiled:

```sh
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/study.yaml --study_runs FBG78390_L01,FBH12345_L01
```

Basecalling looks for POD5 files recursively under `data/raw/<run_id>/` (or under `--pod5_path`). Because disk is limited, it can be run several times for the same `run_id` on different subsets of POD5 files; preprocessing then merges everything found under `basecalling/bam/`. The pipeline stops when two batches of one launch would share a name, but it cannot see a name shared between separate launches, so before staging a second subset we run the manual check of [`docs/atria.md`](docs/atria.md#6-disk-plan-for-one-flow-cell). On Atria, each command runs inside a Slurm allocation; the batch script, the GPU queue and the storage rules are in [`docs/atria.md`](docs/atria.md). On a workstation, use `-profile local`.

## Outputs

Everything is written under `results/` (or `--results_root`), one folder per run plus one per study. The table lists the files most people need; every file and column is described in [`docs/outputs.md`](docs/outputs.md).

| File | What it holds |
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
| `pipeline_info/<step>_{trace,report,timeline}_<timestamp>` | Nextflow records of what ran, with which resources and for how long |

The relative tables divide each count by the reads assigned at that rank in the sample, not by all reads. taxpasta needs at least two samples, so a run with a single sample writes a warning to `tables.log` instead of merged tables. sylph itself labels each profile with the name of the reads file (for example `S001.fastq.gz`), so the pipeline rewrites that label to the bare sample ID before merging the sylph tables.

## Main parameters

Defaults live in [`src/nextflow.config`](src/nextflow.config); the full list, with the reason behind each default, is in [`docs/parameters.md`](docs/parameters.md).

| Parameter | What it controls | Default |
|---|---|---|
| `--step` | Which of the five steps to run | none (set by each parameter file) |
| `--run_id` | One library loading on one flow cell | none (required except for databases and study) |
| `--samplesheet` | CSV (comma-separated) file that maps barcodes to samples | none (required for preprocessing) |
| `--study_runs` | Comma-separated run IDs to merge | none (required for study) |
| `--project_name` | Name of the study folder | `microbiome` (the files in `parameters/` set it to `human_stool`, `mouse_stool` or `cell_culture`, so the human study writes `study_human_stool/`) |
| `--databases` | Groups the databases step downloads (`dorado_models`, `kraken2`, `sylph`, `host`) | all four |
| `--data_root`, `--results_root`, `--databases_root`, `--images_dir` | Where POD5 files, results, databases and images live | `data/`, `results/`, `databases/`, `images/` in the repository |
| `--basecall_model` | Dorado basecalling model | `dna_r10.4.1_e8.2_400bps_hac@v6.1.0` |
| `--basecall_mods` | Modified-base models run with it | `4mC_5mC@v1,6mA@v1` |
| `--pod5_batch_size` | POD5 files per basecalling task | `100` |
| `--qscore_thresh` | Minimum mean quality kept by Dorado itself | `9` |
| `--host_name` | Host genome index | `human-t2t-hla-argos985` |
| `--host_deacon_name` | Optional second host pass with Deacon | none (`panhuman-1` to enable) |
| `--min_read_length` | Reads shorter than this are removed | `1000` |
| `--min_read_qscore` | Reads with a lower mean quality are removed | `10` |
| `--kraken2_db_name` | Kraken2 database | `human-gut_v3.0` |
| `--kraken2_confidence` | Kraken2 confidence score (0 means no filter) | `0.0` |
| `--enable_sylph` | Runs the sylph cross-check | `true` |
| `--publish_raw_bam` | Also saves the merged BAM from before host depletion | `false` |
| `--keep_unclassified` | Treats reads without a barcode as an extra sample | `false` |

The process settings read `--images_dir` and `--kraken2_memory` (the memory given to each Kraken2 task, `32 GB` by default) only when each task starts, so both can be set on the command line, in a `-params-file` or in a profile, like the other parameters.

## Reproducibility

We tried to make a rerun of the same input, with the same version of this repository, give the same tables. Tool versions are pinned in [`containers/versions.txt`](containers/versions.txt) and baked into the four images. The base images (`debian:12-slim` for Dorado, micromamba for the other three) are pinned by digest (the SHA-256 of one exact image, which, unlike a tag, cannot later point to another image), and their tags stay in `versions.txt` and in the image labels for readers. The main packages are pinned by version, but the packages they depend on (conda and apt dependencies) are still resolved when the image is built, so a rebuild months later can give a different image. For this reason each image records its full package list at build time (`/opt/conda/environment.lock` or `/opt/dpkg.lock`), against which a rebuild can be compared, and the built `.sif` files, with their SHA-256, are what we keep as the reproducible artifact instead of rebuilding them. The Nextflow manifest refuses versions older than 24.10. Dorado models are called by their exact names (never by aliases such as `sup`) from a folder downloaded once by the databases step. The databases step records the size and SHA-256 of every file it downloads (one combined hash per Dorado model folder) in the `db_manifest_<timestamp>.tsv` of that launch, and since a later launch skips the files already present, every manifest is worth keeping, not only the latest one. This record matters most for UHGG v3.0: MGnify publishes no checksums for it, so the manifest is our only record of the snapshot we used. Every Nextflow execution also writes a trace, a report and a timeline to `pipeline_info/` inside the results folder, named after the step and the start time. Inside the pipeline, POD5 files and batch BAMs are processed in sorted order, and `PYTHONNOUSERSITE=1` stops Python packages installed in a user's home from leaking into the containers at run time.

Two things are still missing: the images are not archived anywhere (the Dorado license limits use to research purposes, so whether its image may be archived publicly needs a license check), and the repository has no DOI (Digital Object Identifier, a permanent citable link) yet. Until then, the commit hash plus the manifest and the `pipeline_info` files are what identify an analysis.

## Data protection

Raw POD5 files and every read from before host depletion contain human DNA, so they stay in restricted storage under the study's ethics approval (CEP, Comitê de Ética em Pesquisa) and are never committed or shared. In practice:

| Contains human reads (restricted storage) | Host-depleted (the only read-level outputs that could be shared, if the ethics approval allows) |
|---|---|
| `data/raw/<run_id>/` (POD5 signal) | `<run_id>/preprocessing/bam_clean/` |
| `<run_id>/basecalling/bam/` (every read, human included) | `<run_id>/preprocessing/fastq_clean/` |
| `<run_id>/preprocessing/bam_raw/` (only if `--publish_raw_bam true`) | `<run_id>/profiling/` and `study_<project_name>/` (tables only) |
| The Nextflow `work/` folder (intermediate BAM files, until cleaned) | |

The basecalling summaries (`basecalling/summaries/`) hold per-read metadata (read ID, length, quality, barcode) but no sequences. `preprocessing/reports/cross_sample_duplicates.tsv` also lists read IDs without sequences, and `preprocessing/host_depletion/` (the Hostile report and, when the Deacon pass runs, the Deacon summary), `preprocessing/metrics/` and `preprocessing/read_stats/` hold counts and summary statistics only. Host-depleted does not mean free of every human read: the Hostile paper reports that about 0.038% of human nanopore reads are retained, and the UHGG database has no human taxon, so it cannot measure what is left. The optional Deacon pass exists for this reason, and whether to use it is one of the pending decisions below.

On Atria (profile `atria`), the four processes that write files from reads before host depletion (basecalling, demultiplexing, merging with deduplication, and host depletion) run with `umask 077`, so every file they write, in `work/` and in the results, can be read only by the user who ran the pipeline. The `atria` profile publishes with `publish_mode link`, so the published files are hard links to the files in `work/` and keep the same restriction. The raw read statistics and the length and quality filter also read those reads, but they write only counts and host-depleted reads, so they keep the default permissions, as do all the other processes, the databases step included. Whether the rest of the group should be able to read the restricted files is part of pending decision 3.

## Documentation

- [`docs/specification.md`](docs/specification.md): what each step does, its inputs and outputs, and why we chose each tool.
- [`docs/pipeline_notes.md`](docs/pipeline_notes.md): module-by-module notes, the reasons behind flags and thresholds, and known pitfalls.
- [`docs/databases.md`](docs/databases.md): the database catalog, the folder layout, the manifest and the known database issues.
- [`docs/parameters.md`](docs/parameters.md): every parameter, its default and when to change it.
- [`docs/outputs.md`](docs/outputs.md): every output folder, file and column (the data dictionary).
- [`docs/atria.md`](docs/atria.md): how to run on Atria with Slurm, the GPU queue, storage and quotas.
- [`docs/downstream_analysis.md`](docs/downstream_analysis.md): the planned analysis in R and the roadmap (assembly, MAGs, functional profiling).
- [`docs/methods_glossary.md`](docs/methods_glossary.md): plain explanation, technical name and decision metric for each procedure.
- [`docs/references.md`](docs/references.md): the tools, databases and papers to cite.

## Current status and pending decisions

Version 0.1.0 passes `nextflow lint` (Nextflow 25.04.6) and the stub test of all five steps; the current code passes both on Nextflow 26.10.7 and 26.10.8, where the stub runs publish the same 80 files under the strict and the older syntax parser. We also tested by hand a few situations the stub test does not reach: a databases rerun skipping the files already present, an unknown `--databases` group, a samplesheet barcode without a BAM, a run with no matching barcode at all, a samplesheet with a byte order mark and Windows line breaks, a stale FASTQ of a sample no longer in the read accounting table (ignored by profiling with a warning) and an invalid barcode format. The four images have not been built on Atria yet, and the pipeline has not run on real data, so no number produced by it has been checked. The following decisions are still open, each waiting on a benchmark or on the lab:

1. Basecalling model: SUP v5.2.0 (default) or HAC v6.0.0, both with 4mC_5mC and 6mA, to be benchmarked on a few pilot POD5 files.
1. Kraken2 database: UHGG v3.0 (default) or v2.0.2, for continuity with the July pilot.
1. Host depletion: whether to add the Deacon second pass, whether BAM files that still contain human reads may be kept at all, and whether they stay readable by their owner only (the current setting on Atria) or by the group (CEP and LGPD).
1. Which POD5 folders to stage (pass, fail, skip, unclassified, mixed, recovered, two oversized files and recoverable `.tmp` files).
1. Controls: the group decided against a mock community (ZymoBIOMICS D6331) and negative controls, so the Kraken2 confidence and the barcode bleed-through cannot be calibrated.
1. License, repository name and visibility, and the authors listed in `CITATION.cff`.
1. Atria: the installed NVIDIA driver (CUDA 12.8) and Apptainer versions, and where to store the databases and the staged POD5 files.

Genome assembly, MAGs (metagenome-assembled genomes) and functional profiling are left out of v0.1.0 and described as a roadmap in [`docs/downstream_analysis.md`](docs/downstream_analysis.md).

## How to cite

If you use this pipeline, cite it with the metadata in [`CITATION.cff`](CITATION.cff) and cite the tools and databases it runs, listed in [`docs/references.md`](docs/references.md). There is no DOI yet, so please give the version and the commit hash.

## License

The pipeline code is released under the MIT license ([`LICENSE`](LICENSE)), pending confirmation by the lab. The license covers the code in this repository, not the tools inside the images: Dorado, for instance, is distributed under the Oxford Nanopore Technologies PLC Public License 1.0, which allows research use only.

## Contributing

Changes go through branches, pull requests and review, as described in [`CONTRIBUTING.md`](CONTRIBUTING.md). Everyone taking part follows the [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).

## Contact

- João Henrique Chrusciel, maintainer ([ORCID 0000-0003-3928-0831](https://orcid.org/0000-0003-3928-0831)).
- Carolina Luft, project lead (GitHub `carolinaluft`).

For questions about the pipeline, please open an issue in the repository.
