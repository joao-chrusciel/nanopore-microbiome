# Parameter reference

This page lists every parameter of nanopore-microbiome, the Nextflow pipeline we use (Nextflow is the workflow manager that chains the tools and runs each one as a separate task) to go from Oxford Nanopore Technologies (ONT) shotgun sequencing to species and family count tables of the microbiome. The pipeline starts from POD5 files (the raw electrical signal files that MinKNOW, the sequencer software, writes during a run). Every default lives in the `params` block of [`src/nextflow.config`](../src/nextflow.config). When a default is `null`, [`src/main.nf`](../src/main.nf) either asks for the value, stopping with an error if it is missing, or builds a path from other parameters. What each step does and why is in [`specification.md`](specification.md), module details are in [`pipeline_notes.md`](pipeline_notes.md), the reference databases in [`databases.md`](databases.md), and the setup of Atria (the server with graphics processing units, GPUs, that we use at PUCRS, managed by the Slurm job scheduler) in [`atria.md`](atria.md).

Each command runs one step, chosen with `--step`. A value can reach the pipeline from four places (the defaults in `src/nextflow.config`, a profile, a parameter file and the command line), and [Which value wins](#which-value-wins) explains the order between them. Options with one dash (`-profile`, `-params-file`, `-resume`, `-stub-run`) belong to Nextflow itself, while options with two dashes (`--step`, `--run_id`) are the pipeline parameters described here. In other words, a parameter is written with two dashes on the command line and without dashes in a parameter file.

## Table of contents

1. [Reading the tables](#reading-the-tables)
1. [Global](#global)
1. [Databases](#databases)
1. [Basecalling](#basecalling)
1. [Preprocessing](#preprocessing)
1. [Profiling](#profiling)
1. [Study](#study)
1. [Resources and run reports](#resources-and-run-reports)
1. [Derived paths at a glance](#derived-paths-at-a-glance)
1. [Thresholds that decide which reads count](#thresholds-that-decide-which-reads-count)
1. [Parameter files](#parameter-files)
1. [Profiles](#profiles)
1. [Which value wins](#which-value-wins)
1. [Parameters tied to pending decisions](#parameters-tied-to-pending-decisions)
1. [What this page does not settle](#what-this-page-does-not-settle)

## Reading the tables

The **Default** column copies each value exactly as it is written in `src/nextflow.config`. `${projectDir}` is the folder that holds `main.nf` (`src/`), so `"${projectDir}/../data"` points to `data/` at the repository root. A `null` default means the parameter has no value until someone gives one: some of these are required (the step stops without them), some switch a feature off, and some are filled in by `main.nf` from other parameters, as the **Notes** column says.

**Used in step** lists the steps that read the parameter. The types are String, Path (a string that names a file or folder), Integer, Number (integer or decimal), Boolean (`true` or `false`) and Memory (a string with a unit, such as `'32 GB'`). The parameters are grouped by the step that uses them most, so a name parameter such as `host_name` sits with preprocessing even though the databases step also reads it to know what to download.

[top](#table-of-contents)

## Global

| Parameter | Type | Default | Used in step | What it does | Notes |
|---|---|---|---|---|---|
| `project_name` | String | `"microbiome"` | study | Short name of the study; it names the folder of the merged study tables. | The study step writes to `<results_root>/study_<project_name>`. Each parameter file sets it to its study type (`human_stool`, `mouse_stool`, `cell_culture`) and the `test` profile sets `"test"`. The other steps do not read it. |
| `step` | String | `null` | all | Chooses the step to run: `databases`, `basecalling`, `preprocessing`, `profiling` or `study`. | Required; any other value stops the run with "Set --step to one of: ...". It also names the Nextflow reports in `<results_root>/pipeline_info` (`<step>_timeline_<suffix>.html`, `<step>_report_<suffix>.html`, `<step>_trace_<suffix>.txt`). Every parameter file sets it, so `--step` is only typed when no parameter file is used. |
| `run_id` | String | `null` | basecalling, preprocessing, profiling | Names one library loading on one flow cell (the consumable that holds the nanopores), for example `FBG78390_L01`. | Required by these three steps (`requireRunId()` in `main.nf`). Outputs go to `<results_root>/<run_id>`, the default POD5 folder is `<data_root>/raw/<run_id>`, and preprocessing keeps only the samplesheet rows with this `run_id`, and stops if no row has it. When MinKNOW splits one loading into two runs, as happened with the pilot flow cell FBG78390, both belong to the same `run_id`. Never written in the parameter files. |
| `samplesheet` | Path | `null` | preprocessing, study | CSV table (comma-separated values) that says which barcode holds which sample. | Required by preprocessing, optional in the study step, where it gives each sample its group. Columns `run_id,barcode,sample_id`, plus an optional `group` column (for example the condition of each sample), which must then be filled in every row, with one group per sample; other extra columns are allowed and ignored. Every line must have as many comma-separated fields as the header, or the step stops naming that line; blank lines are skipped. `readSamplesheet()` checks that each barcode looks like `barcode09` (`barcode` plus two digits), that `sample_id` starts with a letter, uses only letters, numbers, `_` or `-` and is not `unclassified`, that each `run_id` and `barcode` pair appears once, that a `sample_id` stays within one `run_id`, and, when the `group` column exists, that each group starts with a letter or number, uses only letters, numbers, `_`, `.` or `-`, and stays the same in every row of a sample. Several barcodes may point to the same `sample_id`, and their reads are merged. Lines are split on commas without quoting, so values cannot contain commas; a byte order mark at the start of the file (added by some spreadsheet programs) is removed. Template: [`references/samplesheet_template.csv`](../references/samplesheet_template.csv). Never written in the parameter files. |
| `data_root` | Path | `"${projectDir}/../data"` | basecalling | Folder that holds the raw data. | Only used to build the default `pod5_path` (`<data_root>/raw/<run_id>`). `data/` is excluded by `.gitignore`. |
| `results_root` | Path | `"${projectDir}/../results"` | all | Folder where every step writes its results. | Per run: `<results_root>/<run_id>/{basecalling,preprocessing,profiling}`. Study: `<results_root>/study_<project_name>`. Nextflow reports of every step, the databases step included: `<results_root>/pipeline_info`. A `results_root` set by a profile reaches these reports too, so the stub runs of the `test` profile write them to `tests/results/pipeline_info`. |
| `publish_mode` | String | `"copy"` | basecalling, preprocessing, profiling, study | How finished files reach `results_root`: `copy` writes a second copy, while `link` makes a hard link to the file in the Nextflow work directory (`work/`, where each task runs and leaves its files), so the data are stored once. | The `atria` profile sets `"link"`, saving space on the cluster's shared disk quota. A hard link only works inside one file system, so the work directory and `results_root` should sit on the same disk. The databases step does not use it: database files are moved into `databases_root` and the manifest is copied. |

Each step checks its own inputs before it starts. Most inputs are opened with `checkIfExists`, so a missing file stops the step at launch instead of halfway through.

| Step | Required values | Reads (paths under `results_root` unless stated) |
|---|---|---|
| `databases` | `step` | nothing from earlier steps; downloads from the URLs in the catalog |
| `basecalling` | `step`, `run_id` | POD5 files under `pod5_path`; models in `models_dir` |
| `preprocessing` | `step`, `run_id`, `samplesheet` | `<run_id>/basecalling/bam/*__*.bam`, `<run_id>/basecalling/summaries/*_summary.tsv`, `host_index`, and the Deacon index when `host_deacon_name` or `host_deacon_index` is set |
| `profiling` | `step`, `run_id` | `<run_id>/preprocessing/reports/read_accounting.tsv` (the sample manifest, see [Profiling](#profiling)), `<run_id>/preprocessing/fastq_clean/*.fastq.gz`, preprocessing metrics and reports, `kraken2_db`, `kraken2_taxonomy`, `multiqc_config`, and the sylph files when `enable_sylph` is `true` |
| `study` | `step`, `study_runs` | `<run>/preprocessing/reports/read_accounting.tsv` and `<run>/profiling/kraken2/*.kreport` of every listed run, plus their metrics and sylph outputs, and `kraken2_taxonomy` (so the Kraken2 database used in profiling must still be present) |

Preprocessing also compares the samplesheet with what basecalling produced, before it starts any task. A barcode of this run that has no BAM in `<run_id>/basecalling/bam/` gives a warning, and its sample is left out (it shows as `missing` in `barcode_counts.tsv`); when none of the run's barcodes has a BAM, the step stops with an error that lists the barcodes it did find. In other words, one mistyped barcode costs one sample and a warning, while a samplesheet whose barcodes do not match the run at all stops the step before any work is done.

[top](#table-of-contents)

## Databases

The databases step downloads the references listed in [`references/database_catalog.tsv`](../references/database_catalog.tsv) and the dorado models (dorado is ONT's basecaller). It checks each file against the catalog checksum when there is one, and records the size and SHA-256 checksum (a fingerprint of the file content) of every reference file it downloads, the extracted Kraken2 files and the host `.mmi` index included, and for each dorado model the folder size and one checksum over all its files, in `<databases_root>/db_manifest_<suffix>.tsv`. Which reference it fetches is set by name parameters that belong to the steps that later read the files: `basecall_model` and `basecall_mods` ([Basecalling](#basecalling)), `host_name` and `host_deacon_name` ([Preprocessing](#preprocessing)), and `kraken2_db_name`, `sylph_db_name` and `sylph_taxonomy` ([Profiling](#profiling)). Hence the databases step and the step that reads a database have to run with the same names, which is why the parameter files repeat them.

Files that are already in `databases_root` are not downloaded again. Before any download, the step looks for each requested file at the place where it would write it, and the log names every file it skips ("Already in <databases_root>, not downloaded again: ..."). A host genome counts as present only when both `<name>.fa.gz` and `<name>.mmi` exist, the PlusPF archive (kind `kraken2_tar`) when `hash.k2d`, `opts.k2d` and `taxo.k2d` exist in its folder, a dorado model when its folder exists, and every other catalog row when its own file exists, so a Kraken2 database listed file by file, as the MGnify ones are, is completed file by file. This rule takes the place of Nextflow's `-resume`, which cannot reuse a finished download here: the step moves the downloaded files out of `work/` into `databases_root` (publish mode `move`), leaving nothing behind for `-resume` to find. Hence a databases run that stopped halfway can be launched again and fetches only what is missing. Two limits follow. First, the manifest of a launch lists only the files downloaded in that launch, so the record of a whole `databases_root` is the set of its manifests, as long as no launch failed: the files finished by a failed launch reach `databases_root` without any manifest (see [`databases.md`](databases.md#the-manifest)). Second, the check looks at whether a file exists, not at its content, so a damaged file is not caught here; the sha256 recorded in the earlier manifest is what can verify it.

| Parameter | Type | Default | Used in step | What it does | Notes |
|---|---|---|---|---|---|
| `databases_root` | Path | `"${projectDir}/../databases"` | all | Folder that holds every reference database and the dorado models. | Layout written by the databases step: `dorado_models/<model>/`, `kraken2/<name>/`, `sylph/<name>/`, `sylph_taxonomy/<name>/`, `host/<name>.fa.gz` and `host/<name>.mmi`, `deacon/<name>/`, plus the `db_manifest_<suffix>.tsv` manifests. The other steps build their default database paths from it ([Derived paths](#derived-paths-at-a-glance)). |
| `database_catalog` | Path | `"${projectDir}/../references/database_catalog.tsv"` | databases | Table of downloadable references, one row per file, with the columns `kind`, `name`, `file`, `url`, `checksum_type` and `checksum`. | `checksum_type` is `md5`, `sha256` or `none`; rows of kind `kraken2_tar` (archives) are always checked with md5. A requested name that is missing from the catalog stops the run and asks for a new row (see [`databases.md`](databases.md)). |
| `databases` | String (comma-separated) | `"dorado_models,kraken2,sylph,host"` | databases | Which groups of references to download in this run. | Only the four names below are accepted; any other name, or an empty value, stops the run before anything is downloaded. `dorado_models`: `basecall_model` plus one model per entry of `basecall_mods`, fetched with `dorado download`. `kraken2`: catalog rows of kind `kraken2` or `kraken2_tar` named `kraken2_db_name`. `sylph`: kind `sylph` named `sylph_db_name` and kind `sylph_taxonomy` named `sylph_taxonomy`. `host`: kind `host` named `host_name`, indexed with `minimap2 -x map-ont`, plus kind `deacon` named `host_deacon_name` when that is set. There is no separate Deacon group. |

[top](#table-of-contents)

## Basecalling

The basecalling step turns the raw signal into DNA reads with dorado on a GPU, calls modified bases (methylation) on the same reads, and splits the reads by barcode. POD5 files are sorted and cut into batches. Each batch gives one BAM per barcode, named `<chunk>__<barcode>.bam`, where `<chunk>` is the batch name described under `pod5_batch_size`, in `<run_id>/basecalling/bam/`, and one per-read summary in `<run_id>/basecalling/summaries/`. BAM (binary alignment map) is the compressed format that stores each read with its quality and tags; here the BAMs are unaligned, which lets the methylation tags travel with each read through the later steps.

| Parameter | Type | Default | Used in step | What it does | Notes |
|---|---|---|---|---|---|
| `pod5_path` | Path | `null` | basecalling | Folder searched, with all its subfolders, for POD5 files. | Default `<data_root>/raw/<run_id>`. Every `*.pod5` below it is basecalled, whatever the subfolder (pass, fail, skip, recovered and so on), so which folders enter a run is decided by what is staged there (pending decision 4). Basecalling can run again for the same `run_id` with another `pod5_path`, staging a flow cell in parts; the new BAMs land in the same `basecalling/bam/` and preprocessing merges all of them. Reads that appear twice (for example in recovered folders) are removed by read ID in preprocessing. |
| `pod5_batch_size` | Integer | `100` | basecalling | Number of POD5 files per basecalling task. | Files are sorted by full path and cut into groups of this size, so the same input always gives the same batches. A batch is named after its first file (`<parent folder>_<file name without extension>`). Smaller batches make shorter GPU tasks, so a failed or interrupted task costs less to repeat with `-resume` (Nextflow's option to reuse finished tasks and rerun only the rest); this is our design judgment, not an ONT recommendation. Two batches of the same launch that would get the same name (folders of the same name whose batches start with files of the same name) stop the step before basecalling starts, because their BAMs would overwrite each other. The code does not see the batches of earlier launches, so when a flow cell is staged in parts the manual check in [`atria.md`](atria.md#6-disk-plan-for-one-flow-cell) still applies. The `test` profile sets `1`. |
| `models_dir` | Path | `null` | basecalling | Folder with the downloaded dorado models. | Default `<databases_root>/dorado_models`; must exist. Each model is a subfolder named after it, as `dorado download` writes it. |
| `basecall_model` | String | `"dna_r10.4.1_e8.2_400bps_hac@v6.1.0"` | databases, basecalling | Basecalling model for the R10.4.1 pore chemistry at 400 bases per second: the HAC tier (high accuracy), version 6.1.0, which Dorado 2.2.0 added for bacterial DNA with atypical modifications. | The databases step downloads it. `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` (SUP, super accuracy, the newest SUP model for this chemistry; no SUP v6 exists) can be set instead, at a higher GPU cost: Dorado 2.2.0's batch-size table puts HAC v6.1.0 at about 6.7 times the speed of SUP v5.2.0 on an RTX A6000. One dorado issue (#1538) reported that the v5.2.0 6mA model missed a bacterial 6mA motif that the v6.0.0 model called, which is still anecdotal. Dorado 1.x cannot run v6 models. |
| `basecall_mods` | String (comma-separated) | `"4mC_5mC@v1,6mA@v1"` | databases, basecalling | Modified-base models run during basecalling: `4mC_5mC` calls N4-methylcytosine and 5-methylcytosine, and `6mA` calls N6-methyladenine. | Each entry becomes the model `<basecall_model>_<entry>`, passed to dorado with `--modified-bases-models` and downloaded by the databases step. Dorado accepts one model per canonical base, so `4mC_5mC` and `5mC_5hmC` cannot be combined. SUP v5.2.0 and HAC v6.0.0 both offer `4mC_5mC@v1` and `6mA@v1`. An empty string in a parameter file switches modified-base calling off. The calls are stored as MM/ML tags in the BAM (the standard tags that record which bases are modified, MM, and how likely each call is, ML). |
| `barcoding_kit` | String | `"SQK-RBK114-24"` | basecalling | Barcoding kit used to build the library: rapid barcoding with 24 barcodes and no PCR (polymerase chain reaction), so native methylation is kept. | Passed to `dorado basecaller --kit-name`, which assigns barcodes during basecalling; `dorado demux --no-classify` then only splits the reads by the barcode already assigned. `DEMUX` takes each BAM's barcode from the name of the folder that holds it, never from other parts of the path (the MinKNOW experiment and sample names are free text and could contain `barcode09` or `unclassified`). A folder name that is neither `barcode` plus digits nor `unclassified` stops the task, and so does a batch for which demux wrote no BAM. |
| `basecall_trim` | String | `"all"` | basecalling | What dorado cuts from the read ends. | `--trim`; dorado 2.2.0 accepts `none`, `all` (adapters, primers and barcodes) and `adapters`. Dorado rewrites the methylation (MM/ML) and move tags when it trims, so the modification calls stay in register with the trimmed sequence. |
| `qscore_thresh` | Number | `9` | basecalling | Minimum mean read quality at basecalling; reads below it are dropped. | `--min-qscore` (dorado default 0). The BAM is written to standard output, so failing reads are discarded instead of going to a fail folder, and they appear in no later report. The stricter quality filter is `min_read_qscore` in preprocessing. |
| `gpu_devices` | String | `"all"` | basecalling | Which GPUs dorado uses. | Passed as `--device cuda:<gpu_devices>`: `all`, one index (`0`) or a list (`0,2`). Naming a CUDA device (CUDA is NVIDIA's GPU computing platform) makes the task fail when no GPU is visible, instead of basecalling silently on the CPU (central processing unit, the ordinary processor); since `cuda:` is always added, CPU basecalling cannot be selected here. Dorado 2.x is built for CUDA 12.8, which needs NVIDIA driver 570.26 or newer natively (drivers from 525 may work through CUDA minor-version compatibility, and the Dorado README still lists 525.105), so check `nvidia-smi` on Atria (pending decision 7). |

[top](#table-of-contents)

## Preprocessing

The preprocessing step merges the batch BAMs of each sample, removes duplicated reads, removes host reads, filters reads by length and quality, and writes a clean BAM and a clean FASTQ (a text file with each read's sequence and per-base quality) per sample. It also writes a reads-per-barcode report, read statistics from seqkit (a toolkit for sequence files) before and after filtering, NanoPlot reports and a read accounting table that follows each sample through every step. Host reads are found with Hostile (a host-removal tool that aligns reads to the host genome with minimap2), which gives the list of read IDs to keep. The clean BAM is then written from the original BAM in one pass that applies this list together with the length and quality filter, copying each record unchanged and keeping the methylation tags intact.

| Parameter | Type | Default | Used in step | What it does | Notes |
|---|---|---|---|---|---|
| `publish_raw_bam` | Boolean | `false` | preprocessing | Keeps, in the results, each sample's merged and deduplicated BAM from before host removal. | When `true`, writes `<run_id>/preprocessing/bam_raw/<sample_id>.raw.bam`. These BAMs still hold the participants' human reads, so whether they may be kept is a question for CEP/LGPD (the research ethics committee, Comitê de Ética em Pesquisa, and Brazil's General Data Protection Law, Lei Geral de Proteção de Dados) and part of pending decision 3. Under the `atria` profile, with its `publish_mode = "link"`, these files are readable by their owner only (see [atria](#atria)). |
| `restrict_host_reads` | Boolean | `true` | basecalling, preprocessing | Makes the files written from reads before host depletion readable by their owner only. | Runs `umask 077` before BASECALL, DEMUX, MERGE_DEDUP and HOST_DEPLETION, the four processes that write files holding human reads, in `work/` and in the results. Set `false` only when the ethics approval allows a group to read those files. |
| `keep_unclassified` | Boolean | `false` | preprocessing | Treats the reads without a barcode as one extra sample. | When `true`, the `unclassified` BAMs become a sample named `<run_id>_unclassified` that goes through every preprocessing step and, since it is then listed in the read accounting table that profiling takes as its sample manifest, through profiling as well. Useful to see what the unassigned reads are (about 15% of the bases in the pilot flow cell). The barcode report counts unclassified reads either way. |
| `host_name` | String | `"human-t2t-hla-argos985"` | databases, preprocessing | Chooses the host genome whose reads are removed. The default is the human T2T-CHM13v2.0 assembly (telomere-to-telomere) plus HLA alleles (human leukocyte antigen), masked against 985 bacterial genomes from FDA-ARGOS (a reference genome collection of the US Food and Drug Administration), so that fewer bacterial reads are removed by mistake. | Catalog names: `human-t2t-hla-argos985`, `human-t2t-hla` (the same genome without masking), `mouse-mm39`, `cho-crigri-picrh-1.0`, `vero-who-p1.0` and `bovine-ars-ucd2.0`. The databases step downloads the FASTA (plain-text sequence file) and builds `<name>.mmi` with `minimap2 -x map-ont`. Preprocessing reads `host_index`. |
| `host_index` | Path | `null` | preprocessing | minimap2 index of the host genome, used by Hostile. | Default `<databases_root>/host/<host_name>.mmi`; must exist. Set it only to use an index stored elsewhere. |
| `host_deacon_name` | String | `null` | databases, preprocessing | Optional second host filter with Deacon, which matches reads to the host by shared k-mers (short subsequences of fixed length) instead of alignment. `null` means no second pass. | Catalog names: `panhuman-1`, `panmouse-1`. Downloaded with the `host` group when set. Deacon runs on the reads that Hostile kept, with its default thresholds, and its removals are counted apart (`host_reads_removed_deacon`). Its summary, `<sample_id>.deacon.json`, is published next to the Hostile report in `<run_id>/preprocessing/host_depletion/`. Pending decision 3 (privacy). |
| `host_deacon_index` | Path | `null` | preprocessing | Deacon index file. | When `null` and `host_deacon_name` is set: `<databases_root>/deacon/<host_deacon_name>/<host_deacon_name>.k31w15.idx`, which must exist. When both are `null`, the Deacon pass is skipped. |
| `min_read_length` | Integer | `1000` | preprocessing | Shortest read kept, in bases. | Part of one `samtools view -N <sample_id>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'` call, which also removes the host reads (see [Thresholds](#thresholds-that-decide-which-reads-count)). |
| `min_read_qscore` | Number | `10` | preprocessing | Lowest mean read quality kept. | Uses dorado's `qs` tag (the read's mean quality as dorado computed it), so the two quality filters (`qscore_thresh` at basecalling and this one) share one definition of read quality. The mean quality values in the seqkit and NanoPlot reports (for example `raw_mean_qscore` and `clean_mean_qscore`, from seqkit's AvgQual) are computed by those tools, not taken from `qs`. A sample with no read left after the filter does not stop the step; it stays in the read accounting table with `clean_reads` 0 and is not profiled (see [Thresholds](#thresholds-that-decide-which-reads-count)). |
| `enable_nanoplot` | Boolean | `true` | preprocessing | Runs NanoPlot (read length and quality plots) on each clean BAM. | Writes `<sample_id>_NanoPlot-report.html` and `<sample_id>_NanoStats.txt`; the latter feeds MultiQC. Interactive plots only (`--no_static`). Runs only for samples with at least one clean read. |

[top](#table-of-contents)

## Profiling

The profiling step assigns reads to taxa with Kraken2, which matches each read's k-mers against a database, and turns the per-sample reports into merged count tables with taxpasta (all ranks in long format; species, genus and family as wide counts and as percentages; species as BIOM, a standard format for count tables). It also runs sylph as an independent cross-check and builds a MultiQC report (one HTML page that gathers the quality reports of every tool).

| Parameter | Type | Default | Used in step | What it does | Notes |
|---|---|---|---|---|---|
| `kraken2_db_name` | String | `"human-gut_v3.0"` | databases, profiling, study | Chooses the Kraken2 database. The default is UHGG v3.0 (Unified Human Gastrointestinal Genome catalog, distributed by MGnify at the European Bioinformatics Institute, EMBL-EBI), whose names come from GTDB release 232 (Genome Taxonomy Database). | Catalog names: `human-gut_v3.0`, `human-gut_v2.0.2` (GTDB r202 names, probably the database of the July 2026 pilot), `mouse-gut_v1.0` and `pluspf_16_20260626` (a broad database from the collection of prebuilt Kraken2 databases published by Ben Langmead, Standard plus protozoa and fungi, capped at 16 GB, human included). The July pilot classified 81 to 82% of reads with UHGG (probably v2.0.2) against 22 to 23% with PlusPF-16. UHGG v3.0 is a release published only on the EBI file server (FTP, file transfer protocol) without upstream checksums, so the sha256 values in our manifest freeze the snapshot we downloaded. v3.0 against v2.0.2 is pending decision 2. |
| `kraken2_db` | Path | `null` | profiling, study | Folder of the Kraken2 database. | Default `<databases_root>/kraken2/<kraken2_db_name>`; must exist. |
| `kraken2_taxonomy` | Path | `null` | profiling, study | Folder with `names.dmp` and `nodes.dmp`, which taxpasta uses to add names, ranks and lineages. | Default `<kraken2_db>/taxonomy` when that folder exists (the MGnify layout), otherwise `<kraken2_db>` itself (the layout the code expects for the PlusPF archive). Must exist. |
| `kraken2_confidence` | Number | `0.0` | profiling | Minimum share of a read's k-mers that must support the assigned taxon. | `--confidence` (Kraken2 default 0.0). Not calibrated for ONT data (see [Thresholds](#thresholds-that-decide-which-reads-count)). |
| `kraken2_min_hit_groups` | Integer | `2` | profiling | Minimum number of separate k-mer hits a read needs before Kraken2 classifies it. | `--minimum-hit-groups` (Kraken2 default 2). |
| `enable_sylph` | Boolean | `true` | profiling, study | Runs sylph as an independent cross-check of Kraken2. | sylph estimates which genomes are present, and their abundance, from shared k-mers (containment average nucleotide identity, ANI), using a different algorithm and reference set than Kraken2. It gives taxonomic and sequence abundance but no read counts for long reads, so it cannot replace Kraken2. When `false`, neither the sylph database nor its taxonomy is needed, and the study step skips the sylph tables. Profiling against GTDB r232 needs about 5 GB of RAM (working memory). The merged sylph tables name each sample by its bare `sample_id`, as the Kraken2 tables do, because `SYLPH_TAX` rewrites the `#SampleID` line of each `.sylphmpa` file, which sylph fills with the reads file name (for example `S001.fastq.gz`). |
| `sylph_db_name` | String | `"gtdb-r232-c200-dbv2"` | databases, profiling | Chooses the sylph database. | Only catalog entry: GTDB r232 in the `.syl2db` format (needs sylph 1.0.0 or later), about 20 GB on disk. |
| `sylph_db` | Path | `null` | profiling | sylph database file. | Default `<databases_root>/sylph/<sylph_db_name>/<sylph_db_name>.syl2db`; must exist when `enable_sylph` is `true`. |
| `sylph_taxonomy` | String | `"GTDB_r232"` | databases, profiling | Taxonomy that sylph-tax uses to turn genome hits into taxon names. | The databases step downloads `gtdb_r232_metadata.tsv.gz`; profiling passes the name to `sylph-tax taxprof -t`. It must match the release of the sylph database. |
| `sylph_taxonomy_dir` | Path | `null` | profiling | Folder with the sylph-tax taxonomy metadata. | Default `<databases_root>/sylph_taxonomy/<sylph_taxonomy>`; must exist when `enable_sylph` is `true`. |
| `multiqc_config` | Path | `"${projectDir}/../references/multiqc_config.yaml"` | profiling | MultiQC settings file. | Must exist. MultiQC reads the seqkit, NanoPlot, Hostile, Kraken2 and sylph-tax outputs plus our custom read accounting and barcode tables. |

Profiling does not take every file it finds in the run folder. It reads the sample list from `<run_id>/preprocessing/reports/read_accounting.tsv`, the table that the latest preprocessing run wrote from the outputs of its own tasks, and uses it as the sample manifest; when this file is missing, the step stops and asks for preprocessing first. Files of samples that are not in the manifest (a sample renamed in the samplesheet, for example, or the leftovers of an older run) are ignored with a warning that names them. Samples with `clean_reads` of 0 are not profiled, also with a warning, and a sample in the manifest that has reads but no clean FASTQ in `fastq_clean/` stops the step with an error. Hence the count tables always follow the latest preprocessing run, even when earlier runs left extra files in the published folders.

[top](#table-of-contents)

## Study

The study step merges the outputs of several runs (each `run_id` is one library loading, usually one per flow cell) into one set of tables in `<results_root>/study_<project_name>`: the taxpasta count tables, the sylph tables and the read accounting table, whose `run_id` column records the loading each sample came from, so the statistics in R can model it as a block.

| Parameter | Type | Default | Used in step | What it does | Notes |
|---|---|---|---|---|---|
| `study_runs` | String (comma-separated) | `null` | study | Lists the runs to merge, for example `FBG78390_L01,FBH12345_L01`. | Required by the study step. Each run must already have its sample manifest (`<results_root>/<run>/preprocessing/reports/read_accounting.tsv`) and Kraken2 reports in `<results_root>/<run>/profiling/kraken2/`, and sample names must not repeat across runs; any of these problems stops the step. Never written in the parameter files. |
| `slurm_queue` | String | `null` | all, `slurm` profile | Slurm partition for the tasks. | `null` leaves the choice to the cluster's default partition. |
| `slurm_gpu_queue` | String | `null` | basecalling, `slurm` profile | Slurm partition for the GPU task. | Falls back to `slurm_queue` when `null`. |
| `slurm_options` | String | `null` | all, `slurm` profile | Extra `sbatch` options for every task, for example `--account=myproject`. | Passed as `clusterOptions`. |
| `slurm_gpu_options` | String | `'--gres=gpu:1'` | basecalling, `slurm` profile | `sbatch` options that request one GPU for the basecalling task. | Some clusters ask for `--gpus=1` or a GPU type, for example `--gres=gpu:a100:1`. |

Each run's sample manifest, described under [Profiling](#profiling), also decides what enters the study: the Kraken2 reports, metrics and sylph profiles of samples that are not in a run's `read_accounting.tsv` are ignored with a warning that names them. In other words, a sample renamed in the samplesheet and processed again enters the study tables once, under its new name, even if the files of its old name are still in the run folder.

The study step also reads parameters described above: `project_name` (the output folder), `results_root`, `kraken2_db_name` or `kraken2_db` together with `kraken2_taxonomy` (taxpasta needs the same taxonomy used in profiling), and `enable_sylph`. For this reason `study.yaml` repeats `kraken2_db_name` and `enable_sylph` from `profiling.yaml`; a study step run with a different database name would either stop, when that database is missing, or merge the reports against the wrong taxonomy.

[top](#table-of-contents)

## Resources and run reports

| Parameter | Type | Default | Used in step | What it does | Notes |
|---|---|---|---|---|---|
| `images_dir` | Path | `"${projectDir}/../images"` | all | Folder with the four Apptainer images (container files that hold the tools at pinned versions). | `dorado.sif`, `preprocessing.sif`, `profiling.sif` and `multiqc.sif`, chosen per process by label. Not used by the `test` profile, which turns Apptainer off. How to build the images is in the [README](../README.md). Each image keeps the full list of packages it was built with (`/opt/conda/environment.lock` in `preprocessing.sif`, `profiling.sif` and `multiqc.sif`, `/opt/dpkg.lock` in `dorado.sif`), because the dependencies below the pinned tools are resolved at build time; a rebuild is compared against these lists, and the built `.sif` file (with its sha256) is what makes a run reproducible. Every image also carries `ps` (from procps), which Nextflow needs inside each task container to collect the task metrics of the run reports below. Set `images_dir` on the command line or in a parameter file, not in a profile (see [Which value wins](#which-value-wins)). |
| `kraken2_memory` | Memory | `'32 GB'` | profiling | Memory given to each Kraken2 task. | Feeds the `kraken2` label. Without memory mapping (the default), Kraken2 loads the whole database into RAM, so it has to fit in this memory: `hash.k2d` is about 22 GB for UHGG v3.0, 16.6 GB for v2.0.2 and 11.75 GB for mouse-gut v1.0, and the PlusPF-16 index is 14.9 GB (the `cell_culture` files use `"24 GB"`). Only one Kraken2 task runs at a time (`maxForks = 1`), so a single copy of the database sits in RAM. With `kraken2_memory_mapping`, the task needs much less than the database size, and a scheduler request can be lowered accordingly. |
| `kraken2_memory_mapping` | Boolean | `false` | profiling | Reads the Kraken2 database from disk instead of loading it into RAM. | `--memory-mapping`. For machines with less free RAM than the database. The operating system keeps the parts of the database already read in its page cache, so on a local SSD with free RAM close to the database size the first sample is slower and the next ones approach the in-memory speed; when other programs take the RAM, the cached parts are dropped and classification can become many times slower. Avoid it with a database on network storage. |
| `trace_report_suffix` | String | `new java.util.Date().format('yyyy-MM-dd_HH-mm-ss')` | all | Time stamp added to the names of the run reports. | Set at launch, for example `2026-10-26_14-26-30`. It names `<step>_timeline_<suffix>.html`, `<step>_report_<suffix>.html` and `<step>_trace_<suffix>.txt` in `<results_root>/pipeline_info`, and the database manifest `db_manifest_<suffix>.tsv`. |

CPUs and memory per task are not parameters. They are set by labels in the `process` scope of `src/nextflow.config`, and each profile then caps them (see [Profiles](#profiles)). The labels below are the whole resource layer; `kraken2_memory` is the only value of it exposed as a parameter. The base config also sets `errorStrategy = 'finish'`: when a task fails, Nextflow lets the running tasks finish and starts no new ones.

| Label | CPUs | Memory | Other settings | Processes |
|---|---|---|---|---|
| `cpu_low` | 2 | `'4 GB'` | | `DOWNLOAD_DATABASE_FILE`, `DOWNLOAD_DORADO_MODELS`, `DATABASE_MANIFEST`, `BARCODE_REPORT`, `CROSS_SAMPLE_DUPLICATES`, `READ_STATS`, `READ_ACCOUNTING`, `TAXPASTA_TABLES`, `SYLPH_TAX`, `SYLPH_MERGE`, `MULTIQC` |
| `cpu_mid` | 8 | `'16 GB'` | | `DOWNLOAD_KRAKEN2_TAR`, `DEMUX`, `MERGE_DEDUP`, `FILTER_READS`, `NANOPLOT`, `SYLPH_PROFILE` |
| `cpu_high` | 16 | `'32 GB'` | | `DOWNLOAD_HOST_INDEX`, `HOST_DEPLETION` |
| `kraken2` | 8 | `params.kraken2_memory` | `maxForks = 1` | `KRAKEN2` |
| `gpu` | 8 | `'32 GB'` | `maxForks = 1`, `containerOptions = '--nv'` (`'--nv --nvccli'` under `atria`) | `BASECALL` |

[top](#table-of-contents)

## Derived paths at a glance

Most path parameters default to `null` because `main.nf` builds them from a root folder and a name. An explicit path always wins over the derived one, which is useful for a database kept outside `databases_root` (a shared read-only copy, for example).

| Value used by the pipeline | Built from, when the parameter is `null` | Step |
|---|---|---|
| POD5 folder (`pod5_path`) | `<data_root>/raw/<run_id>` | basecalling |
| `models_dir` | `<databases_root>/dorado_models` | basecalling |
| Modified-base models | `<basecall_model>_<entry>` for each entry of `basecall_mods` | databases, basecalling |
| `host_index` | `<databases_root>/host/<host_name>.mmi` | preprocessing |
| `host_deacon_index` | `<databases_root>/deacon/<host_deacon_name>/<host_deacon_name>.k31w15.idx`, only when `host_deacon_name` is set | preprocessing |
| `kraken2_db` | `<databases_root>/kraken2/<kraken2_db_name>` | profiling, study |
| `kraken2_taxonomy` | `<kraken2_db>/taxonomy` if that folder exists, otherwise `<kraken2_db>` | profiling, study |
| `sylph_db` | `<databases_root>/sylph/<sylph_db_name>/<sylph_db_name>.syl2db` | profiling |
| `sylph_taxonomy_dir` | `<databases_root>/sylph_taxonomy/<sylph_taxonomy>` | profiling |
| Run folder | `<results_root>/<run_id>` | basecalling, preprocessing, profiling |
| Study folder | `<results_root>/study_<project_name>` | study |

Because `main.nf` builds these paths after all parameters are known, changing `databases_root` alone moves every derived database path at once. The same holds for `results_root` and the run folders, so a run can be redirected to another disk with one value.

[top](#table-of-contents)

## Thresholds that decide which reads count

Five rules decide which reads reach the count tables, each set by one or two parameters. Each rule is described first in plain terms and then by its technical name and the number that decides it.

**Basecalling quality floor.** Dorado gives every read an average quality score and drops the reads under 9 before writing them, so these reads never appear in any count downstream.
*Technically:* `dorado basecaller --min-qscore 9` (`qscore_thresh`). Reads with a mean Q-score below 9 are discarded; raising the value removes more reads.

**Host removal.** We align every read to the host genome and treat any read that lands on it as host, without a minimum mapping quality. The reads that remain are then pulled from the original BAM by their read ID, which keeps the methylation tags (MM/ML) and the read-group header intact.
*Technically:* Hostile 2.0.2 in minimap2 mode with `host_index` (any mapped primary alignment counts as host) and an optional Deacon pass with `host_deacon_index` (pending decision 3) produce `<sample_id>.keep_ids.txt`, the list of kept read IDs; no host-free BAM is written. `FILTER_READS` then applies this list to the merged, deduplicated BAM with `samtools view -N`, in the same pass as the length and quality filter below. Metric: `host_pct` in `<sample_id>.metrics_3_host.tsv`, the percentage of input reads removed. The July 2026 pilot removed about 0.04% of reads against CHM13v2.0. Two checks stop the host depletion task when counts disagree: Hostile must read as many reads as the BAM holds, and the number of BAM records that match the kept IDs (`samtools view -c -N`) must equal the number of kept IDs.

**Length and quality filter.** After host removal we keep the reads that are at least 1,000 bases long and whose mean quality is at least 10. The length follows published long-read benchmarks (Van Uffelen et al., 2024, kept reads over 1,000 bp; Portik et al., 2022, recommend removing reads under 2 kb, which we keep as a sensitivity run with `--min_read_length 2000`). Q10 matches the filter suggested in the Melon README, while Van Uffelen et al. used Q above 7. A Q-score of 10 means an expected error rate of 1 in 10 bases. A sample in which no read passes stays in the read accounting, with zero clean reads, but is left out of profiling.
*Technically:* `samtools view -N <sample_id>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'` (`min_read_length`, `min_read_qscore`), where `qs` is dorado's mean Q-score tag. A read passes only if both conditions hold, and raising either threshold removes more reads. Metric: `clean_reads` (after the filter) against `host_free_reads` (the number of kept IDs, before it) in the read accounting table. When no read of a sample passes, `FILTER_READS` still writes the empty clean BAM, prints a warning and writes no FASTQ; the run goes on, NanoPlot skips the sample, and profiling leaves it out because its `clean_reads` is 0.

**Kraken2 confidence.** Kraken2 cuts each read into k-mers (35 bases long in UHGG v3.0) and looks each one up in the database. The confidence score is the share of the read's k-mers that point to the assigned taxon or to taxa below it; at 0.0 no minimum share is asked, and the hit-group rule below is the only gate.
*Technically:* `--confidence` (`kraken2_confidence`), a score of C/Q (k-mers in the assigned clade over k-mers queried). Default 0.0; raising it gives fewer but more precise assignments. The published optima (0.15 for the best L1 abundance error, 0.60 for the best F1 balance of precision and recall, 0.2 to 0.4 as a moderate range) come from short-read simulations, and no ONT optimum has been published. Calibrating the value needs a mock community (a sample made of known microbes in known amounts, such as ZymoBIOMICS D6331), and the group decided not to sequence a mock or blanks (negative controls with no sample DNA; pending decision 5). We therefore keep 0.0, keep the raw tables, and filter low-abundance taxa later in R (at least 0.05% of classified reads and at least 10 reads, never 1%), since Kraken2 shows low precision on ONT data before filtering (median species precision 0.018 in Van Uffelen et al., 2024).

**Minimum hit groups.** A read needs at least two separate hits in the database before Kraken2 assigns it, so a single chance match is not enough for a call.
*Technically:* `--minimum-hit-groups 2` (`kraken2_min_hit_groups`, the Kraken2 default). Raising it (3 is the next value worth testing) trades sensitivity for precision.

Taken together, the host and length rules rest on published long-read benchmarks, the basecalling floor has no documented source in our notes, and the two Kraken2 values are tool defaults that we cannot calibrate without a mock community. This is why the abundance filter is applied in R on the raw tables, where it can change without rerunning the pipeline.

[top](#table-of-contents)

## Parameter files

### Layout

Each study type has a folder under `parameters/` with one YAML file (a plain-text `name: value` format) per step:

```txt
parameters/
  human_stool/    databases.yaml  basecalling.yaml  preprocessing.yaml  profiling.yaml  study.yaml
  mouse_stool/    the same five files
  cell_culture/   the same five files
```

Every file sets `project_name` and `step`, so passing a file also chooses the step; the other entries are the scientific settings of that step. Apart from `project_name` and `step`, the `human_stool` files repeat the defaults of `src/nextflow.config` value by value. Writing them down anyway means that the file used for a run records its settings, even if a default changes in a later version.

### What each file sets

| File | Parameter | `human_stool` | `mouse_stool` | `cell_culture` |
|---|---|---|---|---|
| all five | `project_name` | `"human_stool"` | `"mouse_stool"` | `"cell_culture"` |
| all five | `step` | the step in the file name | the same | the same |
| `databases.yaml` | `databases` | `"dorado_models,kraken2,sylph,host"` | `"dorado_models,kraken2,sylph,host"` | `"dorado_models,kraken2,host"` |
| `databases.yaml`, `basecalling.yaml` | `basecall_model`, `basecall_mods` | `"dna_r10.4.1_e8.2_400bps_hac@v6.1.0"`, `"4mC_5mC@v1,6mA@v1"` | the same | the same |
| `databases.yaml`, `profiling.yaml`, `study.yaml` | `kraken2_db_name` | `"human-gut_v3.0"` | `"mouse-gut_v1.0"` | `"pluspf_16_20260626"` |
| `databases.yaml`, `profiling.yaml` | `sylph_db_name`, `sylph_taxonomy` | `"gtdb-r232-c200-dbv2"`, `"GTDB_r232"` | the same | not set |
| `databases.yaml`, `preprocessing.yaml` | `host_name` | `"human-t2t-hla-argos985"` | `"mouse-mm39"` | `"human-t2t-hla-argos985"` |
| `basecalling.yaml` | `barcoding_kit`, `basecall_trim`, `qscore_thresh`, `pod5_batch_size`, `gpu_devices` | `"SQK-RBK114-24"`, `"all"`, `9`, `100`, `"all"` | the same | the same |
| `preprocessing.yaml` | `min_read_length`, `min_read_qscore`, `keep_unclassified`, `enable_nanoplot` | `1000`, `10`, `false`, `true` | the same | the same |
| `profiling.yaml` | `kraken2_confidence`, `kraken2_min_hit_groups` | `0.0`, `2` | the same | the same |
| `profiling.yaml` | `kraken2_memory` | `"32 GB"` | `"32 GB"` | `"24 GB"` |
| `profiling.yaml`, `study.yaml` | `enable_sylph` | `true` | `true` | `false` |

No parameter file sets `host_deacon_name`, `publish_raw_bam`, `publish_mode` or any path, so these keep their defaults (or the profile's value) unless given on the command line.

Two study types need care beyond the defaults. In `mouse_stool`, the Kraken2 database (mouse-gut v1.0, built in 2023) does not use GTDB r232 names, while the sylph database does, so the species names of the two tools do not join directly. In `cell_culture`, the files keep the human host and use PlusPF-16, which contains the human genome but no mouse, CHO (Chinese hamster ovary) or other cell-line hosts. For a non-human cell line, `host_name` has to change in both `databases.yaml` and `preprocessing.yaml`; the catalog already has `cho-crigri-picrh-1.0`, `vero-who-p1.0` and `bovine-ars-ucd2.0` (the last for fetal bovine serum).

### Running a step with a parameter file

The parameter file goes after `-params-file`, and the values that change with each run go on the command line:

```sh
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/databases.yaml
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/basecalling.yaml --run_id FBG78390_L01
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/preprocessing.yaml --run_id FBG78390_L01 --samplesheet <path/to/samplesheet.csv>
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/profiling.yaml --run_id FBG78390_L01
nextflow run src/main.nf -profile atria -params-file parameters/human_stool/study.yaml --study_runs FBG78390_L01,FBH12345_L01
```

On Atria these commands run inside a job submitted with `sbatch` (the Slurm command for batch jobs), as described in [`atria.md`](atria.md).

### Values that always go on the command line

`--run_id` and `--samplesheet` are never written in the parameter files, and neither is `--study_runs`. They change with each flow cell, while the parameter files stay the same for every run of a study type, so one set of five files can serve all ten flow cells of the first study. The samplesheet also links barcodes to participants, which is why it stays outside the repository (`.gitignore` ignores every `*.csv` file except the template and the test samplesheet).

To change one value for one run without editing a file, add it on the command line, as in `--min_read_length 2000` for a sensitivity run; the command line wins over the file. Values that appear in more than one file (`basecall_model` and `basecall_mods` in `databases.yaml` and `basecalling.yaml`; `host_name` in `databases.yaml` and `preprocessing.yaml`; `kraken2_db_name` in `databases.yaml`, `profiling.yaml` and `study.yaml`; the sylph names in `databases.yaml` and `profiling.yaml`) must be changed in all of them, or a later step will look for a model or database that was never downloaded.

[top](#table-of-contents)

## Profiles

A profile, chosen with `-profile`, adapts the pipeline to the machine it runs on. The three profiles live in `src/configs/` and are applied on top of `src/nextflow.config`.

| Setting | `atria` | `local` | `test` |
|---|---|---|---|
| Parameters set | `publish_mode = "link"` | none | `project_name`, `run_id = "test_run"`, `study_runs = "test_run"`, `data_root`, `results_root`, `databases_root`, `samplesheet` (all pointing into `tests/`), `pod5_batch_size = 1`, `publish_mode = "copy"` |
| Executor | local; `cpus` from `SLURM_CPUS_PER_TASK` (16 if unset), `memory` = `SLURM_MEM_PER_NODE` minus 4096 MB, at least 1024 MB (`'28 GB'` if unset), `queueSize = 8` | local, `queueSize = 4` | local, `cpus = 4`, `memory = '4 GB'`, `queueSize = 4` |
| Cap per task (`resourceLimits`) | the same CPUs and memory as the executor, `time: 96.h` | all processors of the machine, `memory: '12 GB'`, `time: 24.h` | `cpus: 2`, `memory: '1 GB'`, `time: 1.h` |
| GPU tasks (`gpu` label) | `maxForks = 1`, `containerOptions = '--nv --nvccli'` | `maxForks = 1`, `containerOptions = '--nv'` | base config |
| File permissions | `beforeScript = 'umask 077'` for `BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION` | not set | not set |
| Apptainer | on, `autoMounts = true`, `pullTimeout = '60m'` | on, `autoMounts = true`, `pullTimeout = '60m'` | off |

### atria

The `atria` profile is for Atria, where Nextflow runs inside one Slurm allocation and uses the local executor, starting tasks itself within the CPUs and memory that Slurm granted to the job. The cap of 96 hours per task matches the 4-day walltime of the cluster. GPU tasks run one at a time with `--nv --nvccli`; `--nvccli` is experimental in Apptainer, needs `nvidia-container-cli` on the node and cannot be used when Apptainer runs in setuid mode, so the Atria installation has to be checked (pending decision 7). The sbatch request should always set `--mem`, since the partition default is 120 MB when it is omitted. The tasks get `SLURM_MEM_PER_NODE` minus 4096 MB (never less than 1024 MB), so 4 GB of the allocation stay with the Nextflow process itself, whose Java heap the job templates in [`atria.md`](atria.md) cap at 4 GB (`NXF_OPTS="-Xms1g -Xmx4g"`); when the variable is absent, the tasks get 28 GB. A failed task is not retried (`errorStrategy = 'finish'` from the base config).

The profile also sets `umask 077` before the four processes that write reads still holding human DNA to disk (`BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION`, the last one only in a temporary FASTQ file), so the files they write can be read by their owner only, keeping them away from the other users of the shared cluster. With `publish_mode = "link"`, the published hard links are the same files and keep that mode. Whether owner-only access is right, or the group should be able to read these files, is part of pending decision 3 (CEP/LGPD). The databases step and every other process keep the default permissions, `READ_STATS_RAW` and `FILTER_READS` included, since they read the raw BAM but write only statistics and host-free reads.

### local

The `local` profile is for a workstation with Apptainer and, for basecalling, an NVIDIA GPU. It caps every task at 12 GB, below the 32 GB that the `cpu_high`, `kraken2` and `gpu` labels request. Nextflow uses this cap to decide how many tasks run at once, but Kraken2 still needs enough physical RAM to hold its database (about 22 GB for UHGG v3.0), so profiling with the default database probably needs a machine with more memory than the cap suggests. We have not run real data under this profile.

### test

The `test` profile is meant for stub runs, started with Nextflow's `-stub-run` option: every process that has a stub block replaces its command with it, creating placeholder files, so we can check that the steps connect without containers, GPUs or real data. Three processes have no stub block (`BARCODE_REPORT`, `CROSS_SAMPLE_DUPLICATES` and `READ_ACCOUNTING`), so the stub run executes their real `awk`, `sort` and `join` code, directly on the machine since Apptainer is off. The `READ_STATS` stub writes one read per sample, so the read accounting table lists the test samples with clean reads and the profiling stub run includes them. Since the profile sets `run_id`, `samplesheet` and `study_runs`, the test commands only need `--step`:

```sh
nextflow run src/main.nf -profile test -stub-run --step databases --databases_root tests/results/databases
nextflow run src/main.nf -profile test -stub-run --step basecalling
nextflow run src/main.nf -profile test -stub-run --step preprocessing
nextflow run src/main.nf -profile test -stub-run --step profiling
nextflow run src/main.nf -profile test -stub-run --step study
```

The `--databases_root` override keeps the stub downloads out of `tests/data/databases`, which holds the empty placeholder files that the other steps read (see [`CONTRIBUTING.md`](../CONTRIBUTING.md)). `.gitignore` ignores everything in that folder except the seven placeholder files, so whatever a databases run writes there without the override cannot be committed by mistake. The reports of the stub runs go to `tests/results/pipeline_info`. Running without any profile uses the base config alone: Apptainer on, `publish_mode = "copy"`, and the label requests without caps.

[top](#table-of-contents)

## Which value wins

When the same parameter is set in more than one place, Nextflow uses the first value it finds in this order:

1. A value on the command line (`--name value`).
1. A value in the file passed with `-params-file`.
1. A value in the `params` block of the chosen profile (`src/configs/<profile>.config`).
1. The default in the `params` block of `src/nextflow.config`.

We checked this order on 2026-10-26 with Nextflow 25.04.6, using `-preview` (which runs the workflow logic and prints the step header without running any task; it still writes the timeline, report and trace files to `<results_root>/pipeline_info`, so `--results_root` should point to a throwaway folder when this check is repeated). With `-profile atria`, `-params-file parameters/cell_culture/databases.yaml` and `--host_name mouse-mm39`, the header showed the step, groups and Kraken2 database from the file (`databases`, `dorado_models,kraken2,host`, `pluspf_16_20260626`) and the host from the command line (`mouse-mm39`). With `-profile test`, which sets `pod5_batch_size = 1`, adding `parameters/human_stool/basecalling.yaml` (which sets `100`) gave 100 files per task, and adding `--pod5_batch_size 7` on top gave 7; the profile alone gave 1.

The same order reaches config settings that read a parameter, because parameters from the command line and from the parameter file are already known when Nextflow reads the config files. In our check, a `step` given only in the parameter file named the reports (`databases_report_<suffix>.html`), and by the same route a `kraken2_memory` from a parameter file sets the memory of the `kraken2` label. On the command line, `true`, `false` and plain numbers are read as booleans and numbers, so `--enable_sylph false` switches sylph off (also checked with `-preview`). A value from a profile's `params` block arrives later, only where `src/nextflow.config` reaches its profiles block. The timeline, report and trace blocks come after that point, so a `results_root` set by a profile reaches the report paths. The `process` block with the labels comes before it, but the labels read `images_dir` and `kraken2_memory` inside closures, which Nextflow runs only when each task starts, so a value set by a profile reaches the tasks too. Settings outside `params` (executor, resource limits, labels) cannot be changed with a two-dash option; they need an edit of the config files or an extra config file given with Nextflow's `-c` option.

[top](#table-of-contents)

## Parameters tied to pending decisions

Several defaults stand in for decisions that are still open. They let the pipeline run, but they should be read as provisional until each decision is recorded.

| Pending decision | Parameters involved | Current default |
|---|---|---|
| 1. Basecalling model | `basecall_model` (and the `basecall_mods` versions that go with it) | SUP v5.2.0 with `4mC_5mC@v1,6mA@v1`; alternative HAC v6.0.0 |
| 2. UHGG release | `kraken2_db_name` | `human-gut_v3.0`; alternative `human-gut_v2.0.2`, for continuity with the July pilot |
| 3. Second host pass and host-containing BAMs | `host_deacon_name`, `host_deacon_index`, `publish_raw_bam` | no Deacon pass, raw BAMs not published; under `atria`, the files of `BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION`, the processes that write human reads to disk, are owner-only (`umask 077`, set in `atria.config`, not a parameter) |
| 4. Which POD5 folders to stage | `pod5_path` (and what is copied under `data_root`) | everything under `<data_root>/raw/<run_id>` |
| 5. Mock community and negative controls | `kraken2_confidence`, `kraken2_min_hit_groups` | Kraken2 defaults, uncalibrated |
| 7. Atria setup (driver, Apptainer version, storage) | `databases_root`, `data_root`, `images_dir`, `gpu_devices` | folders next to the repository, all GPUs |

Decision 6 (license, repository name and authors) has no parameter.

[top](#table-of-contents)

## What this page does not settle

- Our notes give no reason for `qscore_thresh = 9`; this page describes its effect only.
- Inside a Slurm allocation, `cuda:all` should mean the GPUs granted to the job, since Slurm sets `CUDA_VISIBLE_DEVICES`, but we have not checked this on Atria.
- The fallback of `kraken2_taxonomy` to the database folder assumes that the PlusPF archive keeps `names.dmp` and `nodes.dmp` at its top level, and the skip rule of the databases step assumes the same for `hash.k2d`, `opts.k2d` and `taxo.k2d`; we have not opened the real archive. If the files sat in a subfolder, the databases step would download the archive again on every launch.
- As far as we know from the Slurm documentation (not checked on Atria), `SLURM_MEM_PER_NODE` is set only when the sbatch request has `--mem`, so a job without it gets the 28 GB fallback of the `atria` profile while Slurm grants only the partition default of 120 MB; always passing `--mem` avoids the problem.
- The `local` profile has not been tested with real data.
- So far these parameters have been exercised only by stub runs, `-preview` checks and scenario tests of some of the edge cases above (for example a second databases run over files already present, a samplesheet barcode without a BAM, and a leftover FASTQ in profiling); the images have not been built and no step has run on real data on Atria yet.

[top](#table-of-contents)
