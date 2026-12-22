# Parameter reference

This page lists every parameter of nanopore-microbiome, a Nextflow pipeline (Nextflow is the workflow manager that chains the tools and runs each one as a separate task) that goes from Oxford Nanopore Technologies (ONT) shotgun sequencing of host-associated samples to species and family count tables of the microbiome. The pipeline starts from POD5 files (the raw electrical signal files that MinKNOW, the sequencer software, writes during a run). Every default lives in the `params` block of [`src/nextflow.config`](../src/nextflow.config). When a default is `null`, [`src/main.nf`](../src/main.nf) either asks for the value, stopping with an error if it is missing, or builds a path from other parameters. What each step does and why is in [`specification.md`](specification.md), module details are in [`pipeline_notes.md`](pipeline_notes.md), the reference databases in [`databases.md`](databases.md), and how to run the pipeline on a workstation with a graphics processing unit (GPU) or on a cluster managed by the Slurm job scheduler in the [README](../README.md#profiles).

Each command runs one step, chosen with `--step`, and a value can reach the pipeline from four places (the defaults in `src/nextflow.config`, a profile, a parameter file and the command line), and [Precedence of values](#precedence-of-values) explains the order between them. Options with one dash (`-profile`, `-params-file`, `-resume`, `-stub-run`) belong to Nextflow itself, while options with two dashes (`--step`, `--run_id`) are the pipeline parameters described here. In other words, a parameter is written with two dashes on the command line and without dashes in a parameter file.

## Table of contents

1. [Reading the tables](#reading-the-tables)
1. [Global](#global)
1. [Databases](#databases)
1. [Basecalling](#basecalling)
1. [Preprocessing](#preprocessing)
1. [Profiling](#profiling)
1. [Study](#study)
1. [MAGs](#mags)
1. [Function](#function)
1. [Methylation](#methylation)
1. [Resources and run reports](#resources-and-run-reports)
1. [Derived paths at a glance](#derived-paths-at-a-glance)
1. [Thresholds that decide which reads count](#thresholds-that-decide-which-reads-count)
1. [Parameter files](#parameter-files)
1. [Profiles](#profiles)
1. [Precedence of values](#precedence-of-values)
1. [Options most often changed](#options-most-often-changed)
1. [Points left open](#points-left-open)

## Reading the tables

The **Default** column copies each value exactly as it is written in `src/nextflow.config`. `${projectDir}` is the folder that holds `main.nf` (`src/`), so `"${projectDir}/../data"` points to `data/` at the repository root. A `null` default means the parameter has no value until someone gives one: some of these are required (the step stops without them), some switch a feature off, and some are filled in by `main.nf` from other parameters, as the **Notes** column says.

**Used in step** lists the steps that read the parameter. The types are String, Path (a string that names a file or folder), Integer, Number (integer or decimal), Boolean (`true` or `false`) and Memory (a string with a unit, such as `'32 GB'`). The parameters are grouped by the step that uses them most, so a name parameter such as `host_name` sits with preprocessing even though the databases step also reads it to know what to download.

[top](#table-of-contents)

## Global

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `project_name` | String | `"microbiome"` | study, mags | Short name of the study; it names the folder of the merged study tables. | The study step writes to `<results_root>/study_<project_name>`. Each parameter file sets it to its study type (`human_stool`, `mouse_stool`, `cell_culture`) and the `test` profile sets `"test"`. The other steps do not read it. |
| `step` | String | `null` | all | Chooses the step to run: `databases`, `basecalling`, `preprocessing`, `profiling`, `study`, `mags`, `function` or `methylation`. | Required; any other value stops the run with "Set --step to one of: ...". It also names the Nextflow reports in `<results_root>/pipeline_info` (`<step>_timeline_<suffix>.html`, `<step>_report_<suffix>.html`, `<step>_trace_<suffix>.txt`). Every parameter file sets it, so `--step` is only typed when no parameter file is used. |
| `run_id` | String | `null` | basecalling, preprocessing, profiling | Names one run, for example `run01`: one library loading on one flow cell (the consumable that holds the nanopores), or a flow cell with its reloads merged, as the user prefers. | Required by these three steps (`requireRunId()` in `main.nf`). Outputs go to `<results_root>/<run_id>`, the default POD5 folder is `<data_root>/raw/<run_id>`, and preprocessing keeps only the samplesheet rows with this `run_id`, and stops if no row has it. Barcode numbers repeat across flow cells, so a sample is identified by its `run_id` and barcode together. When MinKNOW writes one loading as two runs, both belong to the same `run_id`, and `DEMUX` builds each barcode's header from the `@RG` lines (read groups) of all its files, so a basecalling batch that spans the two MinKNOW runs keeps both read groups. Never written in the parameter files. |
| `samplesheet` | Path | `null` | preprocessing, study | CSV table (comma-separated values) that says which barcode holds which sample. | Required by preprocessing, optional in the study step, where it gives each sample its group. Columns `run_id,barcode,sample_id`, plus an optional `group` column (for example the condition of each sample), which must then be filled in every row, with one group per sample; other extra columns are allowed and ignored. Every line must have as many comma-separated fields as the header, or the step stops naming that line; blank lines are skipped. `readSamplesheet()` checks that each barcode looks like `barcode09` (`barcode` plus two digits), that `sample_id` starts with a letter, uses only letters, numbers, `_` or `-` and is not `unclassified`, that each `run_id` and `barcode` pair appears once, that a `sample_id` stays within one `run_id`, and, when the `group` column exists, that each group starts with a letter or number, uses only letters, numbers, `_`, `.` or `-`, and stays the same in every row of a sample. Several barcodes may point to the same `sample_id`, and their reads are merged. Lines are split on commas without quoting, so values cannot contain commas; a byte order mark at the start of the file (added by some spreadsheet programs) is removed. Template: [`references/samplesheet_template.csv`](../references/samplesheet_template.csv). Never written in the parameter files. |
| `data_root` | Path | `"${projectDir}/../data"` | basecalling | Folder that holds the raw data. | Only used to build the default `pod5_path` (`<data_root>/raw/<run_id>`). `data/` is excluded by `.gitignore`. |
| `results_root` | Path | `"${projectDir}/../results"` | all | Folder where every step writes its results. | Per run: `<results_root>/<run_id>/{basecalling,preprocessing,profiling}`. Study: `<results_root>/study_<project_name>`. Nextflow reports of every step, the databases step included: `<results_root>/pipeline_info`. A `results_root` set by a profile reaches these reports too, so the stub runs of the `test` profile write them to `tests/results/pipeline_info`. A `results_root` set in a config file given with `-c` moves the step outputs but not these reports, which stay where the profile or the default puts them, and the run starts with a warning that names both folders (see [Precedence of values](#precedence-of-values)). |
| `publish_mode` | String | `"copy"` | basecalling, preprocessing, profiling, study, mags | Way finished files reach `results_root`: `copy` writes a second copy, while `link` makes a hard link to the file in the Nextflow work directory (`work/`, where each task runs and leaves its files), so the data are stored once. | The `slurm` profile sets `"link"`, which saves space on the shared disks of a cluster, and on a workstation `--publish_mode link` saves the same space. A hard link only works inside one file system, so the work directory and `results_root` should sit on the same disk. The databases step does not use it: database files are moved into `databases_root` and the manifest is copied. |

Each step checks its own inputs before it starts, opening most of them with `checkIfExists`, so a missing file stops the step at launch instead of halfway through.

| Step | Required values | Reads (paths under `results_root` unless stated) |
|---|---|---|
| `databases` | `step` | nothing from earlier steps; downloads from the URLs in the catalog |
| `basecalling` | `step`, `run_id` | POD5 files under `pod5_path`; models in `models_dir` |
| `preprocessing` | `step`, `run_id`, `samplesheet` | `<run_id>/basecalling/bam/*__*.bam`, `<run_id>/basecalling/summaries/*_summary.tsv`, `host_index`, and the Deacon index when `host_deacon_name` or `host_deacon_index` is set |
| `profiling` | `step`, `run_id` | `<run_id>/preprocessing/reports/read_accounting.tsv` (the sample manifest, see [Profiling](#profiling)), `<run_id>/preprocessing/fastq_clean/*.fastq.gz`, preprocessing metrics and reports, `kraken2_db`, `kraken2_taxonomy`, `multiqc_config`, and the sylph files when `enable_sylph` is `true` |
| `study` | `step`, `study_runs` | `<run>/preprocessing/reports/read_accounting.tsv` and `<run>/profiling/kraken2/*.kreport` of every listed run, plus their metrics and sylph outputs, `kraken2_taxonomy` (so the Kraken2 database used in profiling must still be present), and `samplesheet` when it is given |
| `mags` | `step`, `study_runs` | `<run>/preprocessing/reports/read_accounting.tsv` and `<run>/preprocessing/fastq_clean/*.fastq.gz` of every listed run, `checkm2_db`, and `gtdbtk_db` when `enable_gtdbtk` is `true` |

Preprocessing also compares the samplesheet with what basecalling produced, before it starts any task. A barcode of this run that has no BAM in `<run_id>/basecalling/bam/` gives a warning, and its sample is left out (it shows as `missing` in `barcode_counts.tsv`); when none of the run's barcodes has a BAM, the step stops with an error that lists the barcodes it did find. In other words, one mistyped barcode costs one sample and a warning, while a samplesheet whose barcodes do not match the run at all stops the step before any work is done.

[top](#table-of-contents)

## Databases

The databases step downloads the references listed in [`references/database_catalog.tsv`](../references/database_catalog.tsv) and the dorado models (dorado is ONT's basecaller). It checks each file against the catalog checksum when there is one, and records the size and SHA-256 checksum (a fingerprint of the file content) of every reference file it downloads, the extracted Kraken2 files and the host `.mmi` index included, and for each dorado model the folder size and one checksum over all its files, in `<databases_root>/db_manifest_<suffix>.tsv`. Which reference it fetches is set by name parameters that belong to the steps that later read the files: `basecall_model` and `basecall_mods` ([Basecalling](#basecalling)), `host_name` and `host_deacon_name` ([Preprocessing](#preprocessing)), and `kraken2_db_name`, `sylph_db_name` and `sylph_taxonomy` ([Profiling](#profiling)). Hence the databases step and the step that reads a database have to run with the same names, which is why the parameter files repeat them.

Files that are already in `databases_root` are not downloaded again, because before any download the step looks for each requested file at the place where it would write it, and the log names every file it skips ("Already in <databases_root>, not downloaded again: ..."). A host genome counts as present only when both `<name>.fa.gz` and `<name>.mmi` exist, the PlusPF archive (kind `kraken2_tar`) when `hash.k2d`, `opts.k2d` and `taxo.k2d` exist in its folder, a dorado model when its folder exists, and every other catalog row when its own file exists, so a Kraken2 database listed file by file, as the MGnify ones are, is completed file by file. This rule takes the place of Nextflow's `-resume`, which cannot reuse a finished download here: the step moves the downloaded files out of `work/` into `databases_root` (publish mode `move`), leaving nothing behind for `-resume` to find. Hence a databases run that stopped halfway can be launched again and fetches only what is missing. Two limits follow. First, the manifest of a launch lists only the files downloaded in that launch, so the record of a whole `databases_root` is the set of its manifests, as long as no launch failed: the files finished by a failed launch reach `databases_root` without any manifest (see [`databases.md`](databases.md#the-manifest)). Second, the check looks at whether a file exists, not at its content, so a damaged file is not caught here; the sha256 recorded in the earlier manifest is what can verify it.

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `databases_root` | Path | `"${projectDir}/../databases"` | all | Folder that holds every reference database and the dorado models. | Layout written by the databases step: `dorado_models/<model>/`, `kraken2/<name>/`, `sylph/<name>/`, `sylph_taxonomy/<name>/`, `host/<name>.fa.gz` and `host/<name>.mmi`, `deacon/<name>/`, plus the `db_manifest_<suffix>.tsv` manifests. The other steps build their default database paths from it ([Derived paths](#derived-paths-at-a-glance)). |
| `database_catalog` | Path | `"${projectDir}/../references/database_catalog.tsv"` | databases | Table of downloadable references, one row per file, with the columns `kind`, `name`, `file`, `url`, `checksum_type` and `checksum`. | `checksum_type` is `md5`, `sha256`, `none` or, for archives checked after extraction, `sha256_of_file`; rows of kind `kraken2_tar` (archives) are always checked with md5. A requested name that is missing from the catalog stops the run and asks for a new row (see [`databases.md`](databases.md)). |
| `databases` | String (comma-separated) | `"dorado_models,kraken2,sylph,host"` | databases | Groups of references to download in this run. | Only the names below are accepted; any other name, or an empty value, stops the run before anything is downloaded. `dorado_models`: `basecall_model` plus one model per entry of `basecall_mods`, fetched with `dorado download`. `kraken2`: catalog rows of kind `kraken2` or `kraken2_tar` named `kraken2_db_name`. `sylph`: kind `sylph` named `sylph_db_name` and kind `sylph_taxonomy` named `sylph_taxonomy`. `host`: kind `host` named `host_name`, indexed with `minimap2 -x map-ont`, plus kind `deacon` named `host_deacon_name` when that is set. There is no separate Deacon group. `checkm2` and `gtdbtk`: kinds of the same names, named `checkm2_db_name` and `gtdbtk_db_name`; only the mags step needs them, and they stay out of the default because the GTDB-Tk reference takes about 100 GB. `kofam`: kinds `kofam` and `kofam_list` named `kofam_db_name`; only the function step needs it. |

[top](#table-of-contents)

## Basecalling

The basecalling step turns the raw signal into DNA reads with dorado on a GPU, calls modified bases (methylation) on the same reads, and splits the reads by barcode. POD5 files are sorted and cut into batches. Each batch gives one BAM per barcode, named `<chunk>__<barcode>.bam`, where `<chunk>` is the batch name described under `pod5_batch_size`, in `<run_id>/basecalling/bam/`, and one per-read summary in `<run_id>/basecalling/summaries/`. BAM (binary alignment map) is the compressed format that stores each read with its quality and tags; here the BAMs are unaligned, which lets the methylation tags travel with each read through the later steps. Dorado 2.2.0 writes the read-group IDs of these BAMs as `<MinKNOW run ID>_<model>_<barcode>` (without the barcode for unclassified reads); no step of the pipeline parses this ID.

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `pod5_path` | Path | `null` | basecalling | Folder searched, with all its subfolders, for POD5 files. | Default `<data_root>/raw/<run_id>`. Every `*.pod5` below it is basecalled, whatever the subfolder (pass, fail, skip, recovered and so on), so which folders enter a run is decided by what is staged there. Giving the pipeline every folder lets the new basecalling redo the pass and fail split of MinKNOW's live basecalling, at the cost of more duplicated reads, which the deduplication by read ID removes and counts, and more low-quality reads, which the quality filters remove; giving it only `pod5_pass`, for example, keeps the live split. Files that MinKNOW left as `.tmp` enter only after `pod5 recover`, because the pipeline reads `*.pod5` files only. Basecalling can run again for the same `run_id` with another `pod5_path`, staging a flow cell in parts; the new BAMs land in the same `basecalling/bam/` and preprocessing merges all of them. Reads that appear twice (for example in recovered folders) are removed by read ID in preprocessing. |
| `pod5_batch_size` | Integer | `100` | basecalling | Number of POD5 files per basecalling task. | Files are sorted by full path and cut into groups of this size, so the same input always gives the same batches. A batch is named after its first file (`<parent folder>_<file name without extension>`). Smaller batches make shorter GPU tasks, so a failed or interrupted task costs less to repeat with `-resume` (Nextflow's option to reuse finished tasks and rerun only the rest); this is our design judgment, not an ONT recommendation. Two batches of the same launch that would get the same name (folders of the same name whose batches start with files of the same name) stop the step before basecalling starts, because their BAMs would overwrite each other. The code does not see the batches of earlier launches, so when a flow cell is staged in parts, the POD5 file names of the parts are compared by hand before the second part is basecalled, for example with `find <part1> <part2> -name '*.pod5' -printf '%f\n' \| sort \| uniq -d`, which should print nothing. The `test` profile sets `1`. |
| `models_dir` | Path | `null` | basecalling | Folder with the downloaded dorado models. | Default `<databases_root>/dorado_models`; must exist. Each model is a subfolder named after it, as `dorado download` writes it. |
| `basecall_model` | String | `"dna_r10.4.1_e8.2_400bps_hac@v6.1.0"` | databases, basecalling | Basecalling model for the R10.4.1 pore chemistry at 400 bases per second: the HAC tier (high accuracy), version 6.1.0, which Dorado 2.2.0 added for bacterial DNA with atypical modifications. | The databases step downloads it. `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` (SUP, super accuracy, the newest SUP model for this chemistry; no SUP v6 exists) remains an option at a higher GPU cost: Dorado 2.2.0's batch-size table puts HAC v6.1.0 at about 6.7 times the speed of SUP v5.2.0 on an RTX A6000, and no comparison of per-read accuracy between the two on metagenomic reads has been published that we know of. One dorado issue (#1538) reported that the v5.2.0 6mA model missed a bacterial 6mA motif that the v6.0.0 model called, which is still anecdotal. Measured on real data (one batch of 100 POD5 files, 5.85 GB, from an R10.4.1 rapid barcoding run), HAC v6.1.0 with both modification models basecalled 6.77 × 10^7 signal samples per second on one NVIDIA RTX 5090, about 17 s of GPU per GB of POD5, using 24.6 GB of GPU memory. Dorado 1.x cannot run v6 models. |
| `basecall_mods` | String (comma-separated) | `"4mC_5mC@v1,6mA@v1"` | databases, basecalling | Modified-base models run during basecalling: `4mC_5mC` calls N4-methylcytosine and 5-methylcytosine, and `6mA` calls N6-methyladenine. | Each entry becomes the model `<basecall_model>_<entry>`, passed to dorado with `--modified-bases-models` and downloaded by the databases step. Dorado accepts one model per canonical base, so `4mC_5mC` and `5mC_5hmC` cannot be combined. HAC v6.1.0, HAC v6.0.0 and SUP v5.2.0 all offer `4mC_5mC@v1` and `6mA@v1`. An empty string in a parameter file switches modified-base calling off. The calls are stored as MM/ML tags in the BAM (the standard tags that record which bases are modified, MM, and how likely each call is, ML). |
| `barcoding_kit` | String | `"SQK-RBK114-24"` | basecalling | Barcoding kit used to build the library: rapid barcoding with 24 barcodes and no PCR (polymerase chain reaction), so native methylation is kept. | Passed to `dorado basecaller --kit-name`, which assigns barcodes during basecalling; `dorado demux --no-classify` then only splits the reads by the barcode already assigned. `DEMUX` takes each BAM's barcode from the name of the folder that holds it, never from other parts of the path (the MinKNOW experiment and sample names are free text and could contain `barcode09` or `unclassified`). A folder name that is neither `barcode` plus digits nor `unclassified` stops the task, and so does a batch for which demux wrote no BAM. |
| `basecall_trim` | String | `"all"` | basecalling | Read ends that dorado trims. | `--trim`; dorado 2.2.0 accepts `none`, `all` (adapters, primers and barcodes) and `adapters`. Dorado rewrites the methylation (MM/ML) and move tags when it trims, so the modification calls stay in register with the trimmed sequence. |
| `qscore_thresh` | Number | `9` | basecalling | Minimum mean read quality at basecalling; reads below it are dropped. | `--min-qscore` (dorado default 0). The BAM is written to standard output, so failing reads are discarded instead of going to a fail folder, and they appear in no later report. The stricter quality filter is `min_read_qscore` in preprocessing. |
| `gpu_devices` | String | `"all"` | basecalling | GPUs that dorado uses. | Passed as `--device cuda:<gpu_devices>`: `all`, one index (`0`) or a list (`0,2`). Naming a CUDA device (CUDA is NVIDIA's GPU computing platform) makes the task fail when no GPU is visible, instead of basecalling silently on the CPU (central processing unit, the ordinary processor); since `cuda:` is always added, CPU basecalling cannot be selected here. Dorado 2.x is built for CUDA 12.8, which needs NVIDIA driver 570.26 or newer natively (drivers from 525 may work through CUDA minor-version compatibility, and the Dorado README still lists 525.105), so check the driver with `nvidia-smi` before the first run (see [Requirements](../README.md#requirements)). |

[top](#table-of-contents)

## Preprocessing

The preprocessing step merges the batch BAMs of each sample, removes duplicated reads, removes host reads, filters reads by length and quality, and writes a clean BAM and a clean FASTQ (a text file with each read's sequence and per-base quality) per sample. It also writes a reads-per-barcode report, read statistics from seqkit (a toolkit for sequence files) before and after filtering, NanoPlot reports and a read accounting table that follows each sample through every step. Host reads are found with Hostile (a host-removal tool that aligns reads to the host genome with minimap2), which gives the list of read IDs to keep. The clean BAM is then written from the original BAM in one pass that applies this list together with the length and quality filter, copying each record unchanged and keeping the methylation tags intact.

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `publish_raw_bam` | Boolean | `false` | preprocessing | Keeps, in the results, each sample's merged and deduplicated BAM from before host removal. | When `true`, writes `<run_id>/preprocessing/bam_raw/<sample_id>.raw.bam`. These BAMs still hold the participants' human reads, which are personal data under data protection laws (for example the GDPR in the European Union or the LGPD in Brazil), so whether they may be kept follows the ethics approval of the study (see [Data protection](../README.md#data-protection)). With `restrict_host_reads` set to `true` (the default), `MERGE_DEDUP` writes them readable by their owner only, and with `publish_mode = "link"` (the default of the `slurm` profile) the published hard link is the same file and keeps that mode. |
| `restrict_host_reads` | Boolean | `true` | basecalling, preprocessing | Makes the files written from reads before host depletion readable by their owner only. | Runs `umask 077` before BASECALL, DEMUX, MERGE_DEDUP and HOST_DEPLETION, the four processes that write files holding human reads, in `work/` and in the results. Set `false` only when the ethics approval allows a group to read those files (see [Data protection](../README.md#data-protection)). The rule is the same in every profile. |
| `keep_unclassified` | Boolean | `false` | preprocessing | Treats the reads without a barcode as one extra sample. | When `true`, the `unclassified` BAMs become a sample named `<run_id>_unclassified` that goes through every preprocessing step and, since it is then listed in the read accounting table that profiling takes as its sample manifest, through profiling as well. Useful to see what the unassigned reads are. The barcode report counts unclassified reads either way. |
| `host_name` | String | `"human-t2t-hla-argos985"` | databases, preprocessing | Chooses the host genome whose reads are removed. The default is the human T2T-CHM13v2.0 assembly (telomere-to-telomere) plus HLA alleles (human leukocyte antigen), masked against 985 bacterial genomes from FDA-ARGOS (a reference genome collection of the US Food and Drug Administration), so that fewer bacterial reads are removed by mistake. | Catalog names: `human-t2t-hla-argos985`, `human-t2t-hla` (the same genome without masking), `mouse-mm39`, `cho-crigri-picrh-1.0`, `vero-who-p1.0` and `bovine-ars-ucd2.0`. The databases step downloads the FASTA (plain-text sequence file) and builds `<name>.mmi` with `minimap2 -x map-ont`. Preprocessing reads `host_index`. |
| `host_index` | Path | `null` | preprocessing | minimap2 index of the host genome, used by Hostile. | Default `<databases_root>/host/<host_name>.mmi`; must exist. Set it only to use an index stored elsewhere. |
| `host_deacon_name` | String | `null` | databases, preprocessing | Optional second host filter with Deacon, which matches reads to the host by shared k-mers (short subsequences of fixed length) instead of alignment. `null` means no second pass. | Catalog names: `panhuman-1`, `panmouse-1`. Downloaded with the `host` group when set. Deacon runs on the reads that Hostile kept, with its default thresholds, and its removals are counted apart (`host_reads_removed_deacon`). Its summary, `<sample_id>.deacon.json`, is published next to the Hostile report in `<run_id>/preprocessing/host_depletion/`. A privacy option: the pangenome raises the sensitivity for human haplotypes that differ from the single reference, at a small loss of microbial reads. |
| `host_deacon_index` | Path | `null` | preprocessing | Deacon index file. | When `null` and `host_deacon_name` is set: `<databases_root>/deacon/<host_deacon_name>/<host_deacon_name>.k31w15.idx`, which must exist. When both are `null`, the Deacon pass is skipped. |
| `min_read_length` | Integer | `1000` | preprocessing | Shortest read kept, in bases. | Part of one `samtools view -N <sample_id>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'` call, which also removes the host reads (see [Thresholds](#thresholds-that-decide-which-reads-count)). |
| `min_read_qscore` | Number | `10` | preprocessing | Lowest mean read quality kept. | Uses dorado's `qs` tag (the read's mean quality as dorado computed it), so the two quality filters (`qscore_thresh` at basecalling and this one) share one definition of read quality. The mean quality values in the seqkit and NanoPlot reports (for example `raw_mean_qscore` and `clean_mean_qscore`, from seqkit's AvgQual) are computed by those tools, not taken from `qs`. A sample with no read left after the filter does not stop the step; it stays in the read accounting table with `clean_reads` 0 and is not profiled (see [Thresholds](#thresholds-that-decide-which-reads-count)). |
| `enable_nanoplot` | Boolean | `true` | preprocessing | Runs NanoPlot (read length and quality plots) on each clean BAM. | Writes `<sample_id>_NanoPlot-report.html` and `<sample_id>_NanoStats.txt`; the latter feeds MultiQC. Interactive plots only (`--no_static`). Runs only for samples with at least one clean read. |

[top](#table-of-contents)

## Profiling

The profiling step assigns reads to taxa with Kraken2, which matches each read's k-mers against a database, and turns the per-sample reports into merged count tables with taxpasta (all ranks in long format; species, genus and family as wide counts and as percentages; species as BIOM, a standard format for count tables). It also runs sylph as an independent cross-check and builds a MultiQC report (one HTML page that gathers the quality reports of every tool).

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `kraken2_db_name` | String | `"human-gut_v3.0"` | databases, profiling, study | Chooses the Kraken2 database. The default is UHGG v3.0 (Unified Human Gastrointestinal Genome catalog, distributed by MGnify at the European Bioinformatics Institute, EMBL-EBI), whose names come from GTDB release 232 (Genome Taxonomy Database). | Catalog names: `human-gut_v3.0`, `human-gut_v2.0.2` (GTDB r202 names), `mouse-gut_v1.0` and `pluspf_16_20260626` (a broad database from the collection of prebuilt Kraken2 databases published by Ben Langmead, Standard plus protozoa and fungi, capped at 16 GB, human included). The HumGut paper (Hiseni et al., 2021, Microbiome) reported that a UHGG-based Kraken2 database classified on average 86% of the reads of gut metagenomes against 44% for the standard Kraken2 database (2021 builds); a higher classified fraction is not by itself a higher accuracy. UHGG v3.0 is a release published only on the EBI file server (FTP, file transfer protocol) without upstream checksums, so the sha256 values in the manifest freeze the snapshot that was downloaded. v2.0.2 is an option for continuity with analyses that used it, but about a third of its species names do not exist in GTDB r232 (see [`databases.md`](databases.md#name-changes-between-uhgg-v202-and-v30)). |
| `kraken2_db` | Path | `null` | profiling, study | Folder of the Kraken2 database. | Default `<databases_root>/kraken2/<kraken2_db_name>`; must exist. |
| `kraken2_taxonomy` | Path | `null` | profiling, study | Folder with `names.dmp` and `nodes.dmp`, which taxpasta uses to add names, ranks and lineages. | Default `<kraken2_db>/taxonomy` when that folder exists (the MGnify layout), otherwise `<kraken2_db>` itself (the layout the code expects for the PlusPF archive). Must exist. |
| `kraken2_confidence` | Number | `0.0` | profiling | Minimum share of a read's k-mers that must support the assigned taxon. | `--confidence` (Kraken2 default 0.0). Not calibrated for ONT data (see [Thresholds](#thresholds-that-decide-which-reads-count)). |
| `kraken2_min_hit_groups` | Integer | `2` | profiling | Minimum number of separate k-mer hits a read needs before Kraken2 classifies it. | `--minimum-hit-groups` (Kraken2 default 2). |
| `enable_sylph` | Boolean | `true` | profiling, study | Runs sylph as an independent cross-check of Kraken2. | sylph estimates which genomes are present, and their abundance, from shared k-mers (containment average nucleotide identity, ANI), using a different algorithm and reference set than Kraken2. It gives taxonomic and sequence abundance but no read counts for long reads, so it cannot replace Kraken2. When `false`, neither the sylph database nor its taxonomy is needed, and the study step skips the sylph tables. Profiling against GTDB r232 needs about 5 GB of RAM (working memory). The merged sylph tables name each sample by its bare `sample_id`, as the Kraken2 tables do, because `SYLPH_TAX` rewrites the `#SampleID` line of each `.sylphmpa` file, which sylph fills with the reads file name (for example `S001.fastq.gz`). |
| `sylph_db_name` | String | `"gtdb-r232-c200-dbv2"` | databases, profiling | Chooses the sylph database. | Only catalog entry: GTDB r232 in the `.syl2db` format (needs sylph 1.0.0 or later), about 20 GB on disk. |
| `sylph_db` | Path | `null` | profiling | sylph database file. | Default `<databases_root>/sylph/<sylph_db_name>/<sylph_db_name>.syl2db`; must exist when `enable_sylph` is `true`. |
| `sylph_taxonomy` | String | `"GTDB_r232"` | databases, profiling | Taxonomy that sylph-tax uses to turn genome hits into taxon names. | The databases step downloads `gtdb_r232_metadata.tsv.gz`; profiling passes the name to `sylph-tax taxprof -t`. It must match the release of the sylph database. |
| `sylph_taxonomy_dir` | Path | `null` | profiling | Folder with the sylph-tax taxonomy metadata. | Default `<databases_root>/sylph_taxonomy/<sylph_taxonomy>`; must exist when `enable_sylph` is `true`. |
| `multiqc_config` | Path | `"${projectDir}/../references/multiqc_config.yaml"` | profiling | MultiQC settings file. | Must exist. MultiQC reads the seqkit, NanoPlot, Hostile, Kraken2 and sylph-tax outputs plus the pipeline's own read accounting and barcode tables. |

Profiling does not take every file it finds in the run folder. It reads the sample list from `<run_id>/preprocessing/reports/read_accounting.tsv`, the table that the latest preprocessing run wrote from the outputs of its own tasks, and uses it as the sample manifest; when this file is missing, the step stops and asks for preprocessing first. Files of samples that are not in the manifest (a sample renamed in the samplesheet, for example, or the leftovers of an older run) are ignored with a warning that names them. Samples with `clean_reads` of 0 are not profiled, also with a warning, and a sample in the manifest that has reads but no clean FASTQ in `fastq_clean/` stops the step with an error. Hence the count tables always follow the latest preprocessing run, even when earlier runs left extra files in the published folders.

[top](#table-of-contents)

## Study

The study step merges the outputs of several runs (each `run_id` is one library loading, usually one per flow cell) into one set of tables in `<results_root>/study_<project_name>`: the taxpasta count tables, the sylph tables and the read accounting table, whose `run_id` column records the loading each sample came from, so the statistics in R can model it as a block.

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `study_runs` | String (comma-separated) | `null` | study | Lists the runs to merge, for example `run01,run02`. | Required by the study step. Each run must already have its sample manifest (`<results_root>/<run>/preprocessing/reports/read_accounting.tsv`) and Kraken2 reports in `<results_root>/<run>/profiling/kraken2/`, and sample names must not repeat across runs; any of these problems stops the step. Never written in the parameter files. |

Each run's sample manifest, described under [Profiling](#profiling), also decides what enters the study: the Kraken2 reports, metrics and sylph profiles of samples that are not in a run's `read_accounting.tsv` are ignored with a warning that names them. In other words, a sample renamed in the samplesheet and processed again enters the study tables once, under its new name, even if the files of its old name are still in the run folder.

The study step also reads parameters described above: `project_name` (the output folder), `results_root`, `kraken2_db_name` or `kraken2_db` together with `kraken2_taxonomy` (taxpasta needs the same taxonomy used in profiling), and `enable_sylph`. For this reason `study.yaml` repeats `kraken2_db_name` and `enable_sylph` from `profiling.yaml`; a study step run with a different database name would either stop, when that database is missing, or merge the reports against the wrong taxonomy.

When `--samplesheet` is given, the study step also reads the group of each sample from the optional `group` column and writes `<results_root>/study_<project_name>/design/`, which shows the design of the study next to its count tables. `samples.tsv` lists each merged sample with its `sample_id`, `run_id` and `group` (`NA` when the samplesheet has no `group` column), `design_table.tsv` counts the samples of each group in each run, zeros included, and `design_check.txt` warns when group and run are fully confounded (every run holds samples of a single group), when a group is in a single run, or when a run lacks some group, the same warnings appearing in the log. Any design is accepted: the warnings only make visible, before the statistics, which group differences cannot be told apart from differences between runs. The design check is skipped, with a note in `design_check.txt`, when the study has fewer than two groups or fewer than two runs; without a `group` column, only `samples.tsv` is written, and without `--samplesheet` the folder is not written. Samples of the merged runs that are missing from the samplesheet are left out of the design files with a warning that names them.

[top](#table-of-contents)

## MAGs

The mags step assembles the clean reads of the runs in `--study_runs`, groups the contigs into genomes and measures each genome in each sample, writing everything to `<results_root>/study_<project_name>/mags`. It needs only the preprocessing of each run, so it can start before profiling, and it reads `study_runs`, `project_name`, `results_root` and `databases_root` in the same way as the study step.

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `enable_coassembly` | Boolean | `true` | mags | Also assembles the reads of all samples together. | Recovers species that are too shallow in any single sample, at the price of mixing the strains of different people in one genome (see [`pipeline_notes.md`](pipeline_notes.md#assembly)). Skipped when the study has a single sample. |
| `assembly_min_contig_length` | Integer (bases) | `1000` | mags | Drops shorter contigs right after assembly. | The same length as the minimum read length, since a shorter contig carries less than one read. |
| `mag_map_preset` | String | `"lr:hq"` | mags | minimap2 preset used to align the reads to the contigs and to the MAGs. | `lr:hq` is minimap2's preset for accurate long reads; `map-ont` is the alternative for older chemistries. |
| `binning_min_contig_length` | Integer (bases) | `2500` | mags | Shorter contigs do not enter binning. | `--min-len` of SemiBin2, which by default chooses between 1000 and 2500 from the data; a fixed value keeps the rule the same in every launch. |
| `binning_min_bin_kb` | Integer (kb) | `200` | mags | Bins with fewer bases are discarded. | `--minfasta-kbs` of SemiBin2, whose default is also 200. |
| `binning_seed` | Integer | `42` | mags | Random seed of the binning model. | SemiBin2 trains a neural network, and without a fixed seed two launches on the same data can give different bins. |
| `checkm2_db_name` | String | `"checkm2_v3"` | databases, mags | Reference database of CheckM2. | Name of a `checkm2` row of the catalog. |
| `checkm2_db` | Path | `null` | mags | Folder with the CheckM2 database, when it is outside `databases_root`. | The step expects exactly one `*.dmnd` file under it. |
| `checkm2_low_memory` | Boolean | `true` | mags | Runs CheckM2 in low-memory mode. | `--lowmem`, which searches the database in smaller blocks, taking longer and using less RAM. |
| `mag_min_completeness` | Number (%) | `50` | mags | Minimum completeness of a MAG. | Medium-quality threshold of the MIMAG standard (Bowers 2017). |
| `mag_max_contamination` | Number (%) | `10` | mags | Maximum contamination of a MAG. | Medium-quality threshold of the MIMAG standard. |
| `mag_ani` | Number (%) | `95` | mags | Genomes at least this similar are treated as one species. | ANI (average nucleotide identity) threshold of galah; 95% is the usual species boundary. A higher value, such as 98 or 99, keeps strains apart. |
| `mag_min_read_identity` | Number (%) | `90` | mags | Reads aligned to a MAG with lower identity are not counted. | See [`pipeline_notes.md`](pipeline_notes.md#mag_abundance) for the measurement behind the value. |
| `mag_min_read_aligned` | Number (%) | `50` | mags | Reads with a smaller part aligned to a MAG are not counted. | Excludes reads that share only one conserved gene with the genome. |
| `enable_gtdbtk` | Boolean | `true` | mags | Classifies the MAGs with GTDB-Tk. | Needs the GTDB-Tk reference (about 100 GB on disk). With `false`, the MAGs come without taxonomy and every other output is the same. |
| `gtdbtk_db_name` | String | `"gtdbtk_r232"` | databases, mags | Reference package of GTDB-Tk. | GTDB release 232, the same release behind the Kraken2 and sylph defaults, so the names match. |
| `gtdbtk_db` | Path | `null` | mags | Folder with the GTDB-Tk reference, when it is outside `databases_root`. | |
| `gtdbtk_memory` | Memory | `"32 GB"` | mags | Memory requested for GTDB-Tk and given to its placement stage. | Feeds the `gtdbtk` label and `--gplace_max_memory`; with less memory the placement runs in more pieces and takes longer. |

[top](#table-of-contents)

## Function

The function step predicts the genes of the contigs assembled by the mags step, annotates them and measures them in every sample, writing everything to `<results_root>/study_<project_name>/function`. It reads the contigs of `study_<project_name>/mags`, so `project_name` and `study_runs` must be the same as in the mags step, and it also uses `mag_map_preset`.

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `protein_cluster_identity` | Number (%) | `95` | function | Proteins at least this similar are annotated once. | `--min-seq-id` of MMseqs2. It only saves annotation time, since every gene keeps its own coverage. |
| `protein_cluster_coverage` | Number (%) | `80` | function | Part of the longer protein that has to align with the shorter one. | `-c` with `--cov-mode 1`. |
| `kofam_db_name` | String | `"kofam_2026-10-01"` | databases, function | Release of KOfam, the profiles behind the KOs. | Names the `kofam` and the `kofam_list` rows of the catalog, which always come from the same release. |
| `kofam_db`, `kofam_list` | Path | `null` | function | Profile folder and KO list, when they are outside `databases_root`. | |
| `kofam_profile_set` | String | `"prokaryote"` | function | Set of profiles searched. | `prokaryote` or `eukaryote`, the two lists that come with KOfam. |
| `kofam_proteins_per_task` | Integer | `100000` | function | Proteins annotated by each task. | Only changes how the work is split. |
| `gene_min_read_identity` | Number (%) | `90` | function | Reads aligned with lower identity are not counted. | The same threshold as `mag_min_read_identity`. |
| `target_proteins` | Path | `null` | function | FASTA file with the protein sequences of the genes of interest. | The name of the target is the header up to the first vertical bar, so `>tnaA\|sequence1` and `>tnaA\|sequence2` belong to the target `tnaA`. |
| `target_kos` | Path | `null` | function | Table with the KOs of the genes of interest. | Tab-separated, with the header `target` and `ko`, one KO per line; a target can have several lines. |
| `target_min_identity` | Number (%) | `50` | function | Minimum identity to a target protein. | See [`pipeline_notes.md`](pipeline_notes.md#target_genes). |
| `target_min_coverage` | Number (%) | `80` | function | Minimum part aligned, both of the target protein and of the gene. | A gene cut by the end of its contig can fail this rule even when it is the right one. |

[top](#table-of-contents)

## Methylation

The methylation step reads the methylation tags of the clean BAM files and the genomes of the mags step, writing everything to `<results_root>/study_<project_name>/methylation`. It needs the same `study_runs` and `project_name` as the mags step, basecalling with modification models (the default), and it also uses `mag_map_preset` and `mag_min_read_identity`.

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `methylation_filter_percentile` | Number (%) | `10` | methylation | Share of the least confident calls left out. | The default of modkit. The threshold is measured in each sample and the median of the samples is applied to all of them. |
| `methylation_seed` | Integer | `42` | methylation | Seed of the reads drawn to measure the threshold. | |
| `motif_min_coverage` | Integer | `5` | methylation | Positions with fewer valid readings, all samples together, do not enter the motif search. | `--min-coverage` of `modkit motif search`. |
| `motif_min_sites` | Integer | `300` | methylation | A motif needs at least this many places in the genome. | `--min-sites`; the default of modkit. A lower value finds longer and rarer motifs, with more chance findings. |
| `motif_min_fraction` | Number (0 to 1) | `0.85` | methylation | Minimum fraction of the places of the motif that are methylated. | `--min-frac-mod`; the default of modkit. |
| `motif_exhaustive_search` | Boolean | `false` | methylation | Runs the second, exhaustive phase of the motif search. | `false` adds `--skip-search` to `modkit motif search`. The exhaustive phase can find weaker motifs, and it took more than ten times longer on a public genome of 2.8 Mb ([`pipeline_notes.md`](pipeline_notes.md#methylation)). |
| `motif_min_calls` | Integer | `50` | methylation | Valid readings a sample needs for its percentage to appear in the wide table. | With 50 readings, the 95% interval of a percentage near 50% is about 14 points to each side. The long table keeps every value. |

[top](#table-of-contents)

## Resources and run reports

| Parameter | Type | Default | Used in step | Description | Notes |
|---|---|---|---|---|---|
| `images_dir` | Path | `"${projectDir}/../images"` | all | Folder with the ten Apptainer images (container files that hold the tools at pinned versions). | `dorado.sif`, `preprocessing.sif`, `profiling.sif`, `multiqc.sif` and, for the mags step, `assembly.sif`, `binning.sif`, `mag_quality.sif` and `gtdbtk.sif`, for the function step `function.sif` and for the methylation step `methylation.sif`, chosen per process by label. Not used by the `test` profile, which turns Apptainer off. How to build the images is in the [README](../README.md). Each image keeps the full list of packages it was built with (`/opt/conda/environment.lock` in `preprocessing.sif`, `profiling.sif` and `multiqc.sif`, `/opt/dpkg.lock` in `dorado.sif`), because the dependencies below the pinned tools are resolved at build time; a rebuild is compared against these lists, and the built `.sif` file (with its sha256) is what makes a run reproducible. Every image also carries `ps` (from procps), which Nextflow needs inside each task container to collect the task metrics of the run reports below. The labels read `images_dir` when each task starts, so it can be set on the command line, in a parameter file, in a profile or in a config file given with `-c` (see [Precedence of values](#precedence-of-values)). |
| `kraken2_memory` | Memory | `'32 GB'` | profiling | Memory given to each Kraken2 task. | Feeds the `kraken2` label. Without memory mapping (the default), Kraken2 loads the whole database into RAM, so it has to fit in this memory: `hash.k2d` is about 22 GB for UHGG v3.0, 16.6 GB for v2.0.2 and 11.75 GB for mouse-gut v1.0, and the PlusPF-16 index is 14.9 GB (the `cell_culture` files use `"24 GB"`). Only one Kraken2 task runs at a time (`maxForks = 1`), so a single copy of the database sits in RAM. With `kraken2_memory_mapping`, the task needs much less than the database size, and a scheduler request can be lowered accordingly. |
| `kraken2_memory_mapping` | Boolean | `false` | profiling | Reads the Kraken2 database from disk instead of loading it into RAM. | `--memory-mapping`. For machines with less free RAM than the database. The operating system keeps the parts of the database already read in its page cache, so on a local SSD with free RAM close to the database size the first sample is slower and the next ones approach the in-memory speed; when other programs take the RAM, the cached parts are dropped and classification can become many times slower. Avoid it with a database on network storage. |
| `slurm_queue` | String | `null` | all, `slurm` profile | Slurm partition for the tasks. | `null` leaves the choice to the cluster's default partition. |
| `slurm_gpu_queue` | String | `null` | basecalling, `slurm` profile | Slurm partition for the GPU task. | Falls back to `slurm_queue` when `null`. |
| `slurm_options` | String | `null` | all, `slurm` profile | Extra `sbatch` options for every task, for example `--account=myproject`. | Passed as `clusterOptions`. |
| `slurm_gpu_options` | String | `'--gres=gpu:1'` | basecalling, `slurm` profile | `sbatch` options that request one GPU for the basecalling task. | Some clusters ask for `--gpus=1` or a GPU type, for example `--gres=gpu:a100:1`. |
| `trace_report_suffix` | String | `new java.util.Date().format('yyyy-MM-dd_HH-mm-ss')` | all | Time stamp added to the names of the run reports. | Set at launch, for example `2026-10-26_14-26-30`. It names `<step>_timeline_<suffix>.html`, `<step>_report_<suffix>.html` and `<step>_trace_<suffix>.txt` in `<results_root>/pipeline_info`, and the database manifest `db_manifest_<suffix>.tsv`. |

CPUs and memory per task are not parameters but are set by labels in the `process` scope of `src/nextflow.config`, and the `local` and `test` profiles then cap them, while the `slurm` profile passes each label's request to Slurm as it is (see [Profiles](#profiles)). The labels below are the whole resource layer; `kraken2_memory` and `gtdbtk_memory` are the only values of it exposed as parameters. The base config also sets `errorStrategy = 'finish'`: when a task fails, Nextflow lets the running tasks finish and starts no new ones.

| Label | CPUs | Memory | Other settings | Processes |
|---|---|---|---|---|
| `cpu_low` | 2 | `'4 GB'` | | `GENE_REFERENCE`, `GENE_COVERAGE`, `COMMON_THRESHOLDS`, `METHYLATION_TABLES`, `CONTIG_CATALOGUE`, `MAG_REFERENCE`, `COVERM`, `MAG_TABLES`, `DOWNLOAD_DATABASE_FILE`, `DOWNLOAD_DORADO_MODELS`, `DATABASE_MANIFEST`, `BARCODE_REPORT`, `CROSS_SAMPLE_DUPLICATES`, `READ_STATS`, `READ_ACCOUNTING`, `TAXPASTA_TABLES`, `SYLPH_TAX`, `SYLPH_MERGE`, `MULTIQC` |
| `cpu_mid` | 8 | `'16 GB'` | | `PREDICT_GENES`, `SEARCH_TARGETS`, `FUNCTION_TABLES`, `ALIGN_MODBAM`, `FIND_MOTIFS`, `MOTIF_CALLS`, `DOWNLOAD_REFERENCE_TAR`, `MAP_READS`, `DEREPLICATE`, `RNA_GENES`, `DOWNLOAD_KRAKEN2_TAR`, `DEMUX`, `MERGE_DEDUP`, `FILTER_READS`, `NANOPLOT`, `SYLPH_PROFILE` |
| `cpu_high` | 16 | `'32 GB'` | | `DOWNLOAD_HOST_INDEX`, `HOST_DEPLETION`, `ASSEMBLE`, `BIN_CONTIGS`, `CHECKM2`, `CLUSTER_PROTEINS`, `ANNOTATE_KO` |
| `kraken2` | 8 | `params.kraken2_memory` | `maxForks = 1` | `KRAKEN2` |
| `gtdbtk` | 8 | `params.gtdbtk_memory` | `maxForks = 1` | `GTDBTK_CLASSIFY` |
| `gpu` | 8 | `'32 GB'` | `maxForks = 1`, `containerOptions = '--nv'` | `BASECALL` |

Three labels run one task at a time (`maxForks = 1`) in every profile: the `gpu` label, so that a single basecalling task uses the GPU and two batches never compete for GPU memory, the `kraken2` label, so that a single copy of the Kraken2 database sits in RAM, and the `gtdbtk` label, for the same reason. Under the `slurm` profile the same rule means that only one basecalling job and one Kraken2 job are submitted at a time, whatever the size of the cluster.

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
| `checkm2_db` | `<databases_root>/checkm2/<checkm2_db_name>` | mags |
| `gtdbtk_db` | `<databases_root>/gtdbtk/<gtdbtk_db_name>` | mags |
| Run folder | `<results_root>/<run_id>` | basecalling, preprocessing, profiling |
| Study folder | `<results_root>/study_<project_name>` | study, mags (subfolder `mags/`) |

Because `main.nf` builds these paths after all parameters are known, changing `databases_root` alone moves every derived database path at once. The same holds for `results_root` and the run folders, so a run can be redirected to another disk with one value.

[top](#table-of-contents)

## Thresholds that decide which reads count

Five rules decide which reads reach the count tables, each set by one or two parameters. Each rule is described first in plain terms and then by its technical name and the number that decides it.

**Basecalling quality floor:** Dorado gives every read an average quality score and drops the reads under 9 before writing them, so these reads never appear in any count downstream.
*Technically:* `dorado basecaller --min-qscore 9` (`qscore_thresh`). Reads with a mean Q-score below 9 are discarded; raising the value removes more reads.

**Host removal:** We align every read to the host genome and treat any read that lands on it as host, without a minimum mapping quality. The reads that remain are then pulled from the original BAM by their read ID, which keeps the methylation tags (MM/ML) and the read-group header intact.
*Technically:* Hostile 2.0.2 in minimap2 mode with `host_index` (any mapped primary alignment counts as host) and an optional Deacon pass with `host_deacon_index` produce `<sample_id>.keep_ids.txt`, the list of kept read IDs; no host-free BAM is written. `FILTER_READS` then applies this list to the merged, deduplicated BAM with `samtools view -N`, in the same pass as the length and quality filter below. Metric: `host_pct` in `<sample_id>.metrics_3_host.tsv`, the percentage of input reads removed. Two checks stop the host depletion task when counts disagree: Hostile must read as many reads as the BAM holds, and the number of BAM records that match the kept IDs (`samtools view -c -N`) must equal the number of kept IDs.

**Length and quality filter:** After host removal we keep the reads that are at least 1,000 bases long and whose mean quality is at least 10. The length follows published long-read benchmarks (Van Uffelen et al., 2024, kept reads over 1,000 bp; Portik et al., 2022, recommend removing reads under 2 kb, which suits a sensitivity run with `--min_read_length 2000`). Q10 matches the filter suggested in the Melon README, while Van Uffelen et al. used Q above 7. A Q-score of 10 means an expected error rate of 1 in 10 bases. A sample in which no read passes stays in the read accounting, with zero clean reads, but is left out of profiling.
*Technically:* `samtools view -N <sample_id>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'` (`min_read_length`, `min_read_qscore`), where `qs` is dorado's mean Q-score tag. A read passes only if both conditions hold, and raising either threshold removes more reads. Metric: `clean_reads` (after the filter) against `host_free_reads` (the number of kept IDs, before it) in the read accounting table. When no read of a sample passes, `FILTER_READS` still writes the empty clean BAM, prints a warning and writes no FASTQ; the run goes on, NanoPlot skips the sample, and profiling leaves it out because its `clean_reads` is 0.

**Kraken2 confidence:** Kraken2 cuts each read into k-mers (35 bases long in UHGG v3.0) and looks each one up in the database. The confidence score is the share of the read's k-mers that point to the assigned taxon or to taxa below it; at 0.0 no minimum share is asked, and the hit-group rule below is the only gate.
*Technically:* `--confidence` (`kraken2_confidence`), a score of C/Q (k-mers in the assigned clade over k-mers queried). Default 0.0; raising it gives fewer but more precise assignments. The published optima (0.15 for the best L1 abundance error, 0.60 for the best F1 balance of precision and recall, 0.2 to 0.4 as a moderate range) come from short-read simulations, and no ONT optimum has been published. Calibrating the value needs a mock community (a sample made of known microbes in known amounts, such as ZymoBIOMICS D6331) and blanks (negative controls with no sample DNA) sequenced with the study, after which the calibrated value is passed with `--kraken2_confidence`. Without them, the default keeps 0.0, keeps the raw tables, and leaves the filtering of low-abundance taxa to R (at least 0.05% of classified reads and at least 10 reads, never 1%), since Kraken2 shows low precision on ONT data before filtering (median species precision 0.018 in Van Uffelen et al., 2024).

**Minimum hit groups:** A read needs at least two separate hits in the database before Kraken2 assigns it, so a single chance match is not enough for a call.
*Technically:* `--minimum-hit-groups 2` (`kraken2_min_hit_groups`, the Kraken2 default). Raising it (3 is the next value worth testing) trades sensitivity for precision.

Taken together, the host and length rules rest on published long-read benchmarks, the basecalling floor has no documented source, and the two Kraken2 values are tool defaults that cannot be calibrated without a mock community. This is why the abundance filter is applied in R on the raw tables, where it can change without rerunning the pipeline.

[top](#table-of-contents)

## Parameter files

### Layout

Each study type has a folder under `parameters/` with one YAML file (a plain-text `name: value` format) per step:

```txt
parameters/
  human_stool/    databases.yaml  basecalling.yaml  preprocessing.yaml  profiling.yaml  study.yaml  mags.yaml
  mouse_stool/    the same six files
  cell_culture/   the same files without mags.yaml
```

Every file sets `project_name` and `step`, so passing a file also chooses the step; the other entries are the scientific settings of that step. Apart from `project_name` and `step`, the `human_stool` files repeat the defaults of `src/nextflow.config` value by value. Writing them down anyway means that the file used for a run records its settings, even if a default changes in a later version.

### Settings in each file

| File | Parameter | `human_stool` | `mouse_stool` | `cell_culture` |
|---|---|---|---|---|
| all | `project_name` | `"human_stool"` | `"mouse_stool"` | `"cell_culture"` |
| all | `step` | the step in the file name | the same | the same |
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

The `mags.yaml` files of `human_stool` and `mouse_stool` repeat the defaults listed under [MAGs](#mags), and `cell_culture` has none, because contamination screening asks which organisms are present and not what their genomes are.

No parameter file sets `host_deacon_name`, `publish_raw_bam`, `publish_mode` or any path, so these keep their defaults (or the profile's value) unless given on the command line.

Two study types need care beyond the defaults: in `mouse_stool`, the Kraken2 database (mouse-gut v1.0, built in 2023) does not use GTDB r232 names, while the sylph database does, so the species names of the two tools do not join directly, and in `cell_culture`, the files keep the human host and use PlusPF-16, which contains the human genome but no mouse, CHO (Chinese hamster ovary) or other cell-line hosts. For a non-human cell line, `host_name` has to change in both `databases.yaml` and `preprocessing.yaml`; the catalog already has `cho-crigri-picrh-1.0`, `vero-who-p1.0` and `bovine-ars-ucd2.0` (the last for fetal bovine serum).

### Running a step with a parameter file

The parameter file goes after `-params-file`, and the values that change with each run go on the command line:

```sh
nextflow run src/main.nf -profile local -params-file parameters/human_stool/databases.yaml
nextflow run src/main.nf -profile local -params-file parameters/human_stool/basecalling.yaml --run_id run01
nextflow run src/main.nf -profile local -params-file parameters/human_stool/preprocessing.yaml --run_id run01 --samplesheet <path/to/samplesheet.csv>
nextflow run src/main.nf -profile local -params-file parameters/human_stool/profiling.yaml --run_id run01
nextflow run src/main.nf -profile local -params-file parameters/human_stool/study.yaml --study_runs run01,run02 --samplesheet <path/to/samplesheet.csv>
nextflow run src/main.nf -profile local -params-file parameters/human_stool/mags.yaml --study_runs run01,run02
```

With `-profile slurm` in place of `-profile local`, the same commands submit each task as a Slurm job, with the partition and the `sbatch` options given by the `slurm_*` parameters (see [Profiles](#profiles)); the Nextflow process itself then runs wherever the cluster allows a long-running process, often inside a small job of its own (see the [README](../README.md#profiles)).

### Values that always go on the command line

`--run_id` and `--samplesheet` are never written in the parameter files, and neither is `--study_runs`. They change with each flow cell, while the parameter files stay the same for every run of a study type, so one set of files can serve every flow cell of a study. The samplesheet also links barcodes to participants, which is why it stays outside the repository (`.gitignore` ignores every `*.csv` file except the template and the test samplesheet).

To change one value for one run without editing a file, add it on the command line, as in `--min_read_length 2000` for a sensitivity run; the command line wins over the file. Values that appear in more than one file (`basecall_model` and `basecall_mods` in `databases.yaml` and `basecalling.yaml`; `host_name` in `databases.yaml` and `preprocessing.yaml`; `kraken2_db_name` in `databases.yaml`, `profiling.yaml` and `study.yaml`; the sylph names in `databases.yaml` and `profiling.yaml`) must be changed in all of them, or a later step will look for a model or database that was never downloaded.

[top](#table-of-contents)

## Profiles

A profile, chosen with `-profile`, adapts the pipeline to the machine it runs on. The three profiles live in `src/configs/` and are applied on top of `src/nextflow.config`.

| Setting | `local` | `test` | `slurm` |
|---|---|---|---|
| Parameters set | none | `project_name`, `run_id = "test_run"`, `study_runs = "test_run"`, `data_root`, `results_root`, `databases_root`, `samplesheet` (all pointing into `tests/`), `pod5_batch_size = 1`, `publish_mode = "copy"` | `publish_mode = "link"` |
| Executor | local, `queueSize = 4` | local, `cpus = 4`, `memory = '4 GB'`, `queueSize = 4` | slurm, `queueSize = 20`, `submitRateLimit = '10/1min'` |
| Cap per task (`resourceLimits`) | all processors of the machine, `memory: '12 GB'`, `time: 24.h` | `cpus: 2`, `memory: '1 GB'`, `time: 1.h` | not set; each task asks Slurm for the CPUs and memory of its label |
| Partition and `sbatch` options | not used | not used | `queue` from `slurm_queue` and `clusterOptions` from `slurm_options`; for the `gpu` label, `slurm_gpu_queue` (falling back to `slurm_queue`) and `slurm_options` plus `slurm_gpu_options` |
| GPU tasks (`gpu` label) | `maxForks = 1`, `containerOptions = '--nv'` | base config | `containerOptions = '--nv'`, `maxForks = 1` from the base config |
| File permissions | `umask 077` for `BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION` while `restrict_host_reads` is `true` (base config) | the same | the same |
| Apptainer | on, `autoMounts = true`, `pullTimeout = '60m'` | off | on, `autoMounts = true`, `pullTimeout = '60m'` |

The file permissions row comes from the base config and holds in every profile: before the four processes that write reads still holding human DNA to disk (`BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION`, the last one only in a temporary FASTQ file), `restrict_host_reads` runs `umask 077`, so the files they write can be read by their owner only, keeping them away from the other users of a shared workstation or cluster. With `publish_mode = "link"`, the published hard links are the same files and keep that mode. Who else may read these files follows the ethics approval of each study (see [Data protection](../README.md#data-protection)). The databases step and every other process keep the default permissions, `READ_STATS_RAW` and `FILTER_READS` included, since they read the raw BAM but write only statistics and host-free reads.

### local

The `local` profile is for a workstation with Apptainer and, for basecalling, an NVIDIA GPU, where Nextflow starts every task on the same machine. It caps every task at 12 GB, below the 32 GB that the `cpu_high`, `kraken2` and `gpu` labels request. Nextflow uses this cap to decide how many tasks run at once, but Kraken2 still needs enough physical RAM to hold its database (about 22 GB for UHGG v3.0), so profiling with the default database needs a machine with more memory than the cap suggests, or `kraken2_memory_mapping` on a local SSD. The GPU task runs alone (`maxForks = 1`) and uses every GPU it can see (`gpu_devices = "all"`). The POD5 files, the `work/` folder and the results all take disk space, and the work folder keeps the per-batch BAMs and each sample's merged BAM until it is cleaned, so the free disk sets how much of a flow cell can be staged at once (see [Requirements](../README.md#requirements)).

### slurm

The `slurm` profile is for a cluster managed by the Slurm job scheduler, where Nextflow submits each task as a separate Slurm job with `sbatch` (the Slurm command for batch jobs) and asks for the CPUs and memory of the task's label. The partition comes from `slurm_queue` (the cluster's default partition when it is `null`), the GPU task can go to its own partition with `slurm_gpu_queue`, extra `sbatch` options for every job, such as an account, go in `slurm_options`, and the GPU request goes in `slurm_gpu_options` (default `--gres=gpu:1`; some clusters ask for `--gpus=1` or a GPU type instead). Nextflow keeps at most 20 jobs in the queue and submits at most 10 per minute, so a large run does not flood the scheduler. Because the per-task requests reach Slurm unchanged, the `cpu_high`, `kraken2` and `gpu` labels ask for 32 GB each, and `kraken2_memory` should match the RAM the chosen Kraken2 database needs (or `kraken2_memory_mapping` can lower it). The profile publishes with `link`, which saves space on shared disks, so the `work/` folder and `results_root` should sit on the same file system. A failed task is not retried (`errorStrategy = 'finish'` from the base config).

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

## Precedence of values

When the same parameter is set in more than one place, Nextflow uses the first value it finds in this order:

1. A value on the command line (`--name value`).
1. A value in the file passed with `-params-file`.
1. A value in the `params` block of a config file given with `-c`.
1. A value in the `params` block of the chosen profile (`src/configs/<profile>.config`).
1. The default in the `params` block of `src/nextflow.config`.

This order was checked on 2026-10-26 with Nextflow 25.04.6, using `-preview` (which runs the workflow logic and prints the step header without running any task; it still writes the timeline, report and trace files to `<results_root>/pipeline_info`, so `--results_root` should point to a throwaway folder when this check is repeated). With `-params-file parameters/cell_culture/databases.yaml` and `--host_name mouse-mm39`, the header showed the step, groups and Kraken2 database from the file (`databases`, `dorado_models,kraken2,host`, `pluspf_16_20260626`) and the host from the command line (`mouse-mm39`). With `-profile test`, which sets `pod5_batch_size = 1`, adding `parameters/human_stool/basecalling.yaml` (which sets `100`) gave 100 files per task, and adding `--pod5_batch_size 7` on top gave 7; the profile alone gave 1. The place of the `-c` file was checked on 2026-12-15 with Nextflow 26.10.8, under both parsers, with a profile, a `-c` file and a parameter file that each set `results_root`: the run took the value of the parameter file, and without the parameter file, the value of the `-c` file.

The same order reaches config settings that read a parameter, because parameters from the command line and from the parameter file are already known when Nextflow reads the config files. In that check, a `step` given only in the parameter file named the reports (`databases_report_<suffix>.html`), and by the same route a `kraken2_memory` from a parameter file sets the memory of the `kraken2` label. On the command line, `true`, `false` and plain numbers are read as booleans and numbers, so `--enable_sylph false` switches sylph off (also checked with `-preview`). A value from a profile's `params` block arrives later, only where `src/nextflow.config` reaches its profiles block. The timeline, report and trace blocks come after that point, so a `results_root` set by a profile reaches the report paths. The `process` block with the labels comes before it, but the labels read `images_dir` and `kraken2_memory` inside closures, which Nextflow runs only when each task starts, so a value set by a profile or by a `-c` file reaches the tasks too. Settings outside `params` (executor, resource limits, labels) cannot be changed with a two-dash option; they need an edit of the config files or an extra config file given with Nextflow's `-c` option.

A config file given with `-c` is read only after the whole of `src/nextflow.config`, so a `results_root` set in its `params` block wins for the step outputs, whose paths are built when the workflow starts, but arrives too late for the paths of the timeline, report and trace, built while `src/nextflow.config` was read. The reports then stay in the folder set by the profile or by the default, away from the results, and `main.nf` warns at launch with both folders (this was checked on Nextflow 26.10.8 under both parsers, with `results_root` given on the command line, in a parameter file, in a `-c` file and left to the `test` profile, and only the `-c` file led to the warning). For this reason `results_root`, like every other parameter, goes on the command line or in the parameter file, and the `-c` file is kept for settings outside `params`.

[top](#table-of-contents)

## Options most often changed

The defaults suit human stool libraries built with the rapid barcoding kit on R10.4.1 flow cells and processed on one workstation, and the table below lists the options a study is most likely to change, with the reason to change each one and the parameter files in which a change has to be repeated so that the databases step downloads what the later steps read.

| Option | Parameters | Default | Reason to change |
|---|---|---|---|
| Sample type | `-params-file parameters/<type>/<step>.yaml` | `human_stool` | `mouse_stool` and `cell_culture` switch the Kraken2 database, the host genome and the sylph cross-check together (see [Settings in each file](#settings-in-each-file)). |
| Basecalling model | `basecall_model`, `basecall_mods` (in `databases.yaml` and `basecalling.yaml`) | HAC v6.1.0 with `4mC_5mC@v1,6mA@v1` | SUP v5.2.0 (`dna_r10.4.1_e8.2_400bps_sup@v5.2.0`, with the same modification models) for higher per-read accuracy at a higher GPU cost; an empty `basecall_mods` switches modified-base calling off when methylation is not needed. |
| Barcoding kit | `barcoding_kit` | `SQK-RBK114-24` | A library built with another ONT barcoding kit. |
| POD5 folders | `pod5_path` | `<data_root>/raw/<run_id>` | POD5 files kept elsewhere, or a flow cell staged in parts; what is staged decides which MinKNOW folders (pass, fail, skip, recovered) enter basecalling. |
| Host genome | `host_name` (in `databases.yaml` and `preprocessing.yaml`), or `host_index` | `human-t2t-hla-argos985` | Another host, such as a non-human cell line (see [`databases.md`](databases.md#cell-line-hosts-in-the-catalog)). |
| Second host pass | `host_deacon_name` (in `databases.yaml` and `preprocessing.yaml`) | `null` (no second pass) | Stricter removal of human reads for privacy, at a small loss of microbial reads. |
| Reads with human DNA | `publish_raw_bam`, `restrict_host_reads` | `false`, `true` | Keeping the BAMs from before host depletion, or letting a group read the files that hold human reads, only when the ethics approval of the study allows it. |
| Length filter | `min_read_length` | `1000` | `2000` for a sensitivity run, following Portik et al. (2022). |
| Kraken2 database | `kraken2_db_name` (in `databases.yaml`, `profiling.yaml` and `study.yaml`) | `human-gut_v3.0` | `human-gut_v2.0.2` for continuity with analyses that used it, or a database for another sample type. |
| Kraken2 thresholds | `kraken2_confidence`, `kraken2_min_hit_groups` | `0.0`, `2` | Values calibrated on a mock community and negative controls sequenced with the study. |
| Kraken2 memory | `kraken2_memory`, `kraken2_memory_mapping` | `'32 GB'`, `false` | A larger database needs more memory; a machine with less free RAM than the database can read it from disk with memory mapping, slower but feasible on a local SSD. |
| sylph cross-check | `enable_sylph` | `true` | `false` when the sylph database is not downloaded or does not suit the samples, as in cell culture. |
| Folders | `data_root`, `results_root`, `databases_root`, `images_dir` | folders next to the repository | Data, results and databases on other disks, or one shared read-only database folder for several users. |
| Publishing | `publish_mode` | `"copy"` (`"link"` under `slurm`) | `link` stores the large BAMs once, when `work/` and `results_root` sit on the same file system. |
| Slurm settings | `slurm_queue`, `slurm_gpu_queue`, `slurm_options`, `slurm_gpu_options` | `null`, `null`, `null`, `'--gres=gpu:1'` | The partition names, account and GPU request syntax of each cluster. |

[top](#table-of-contents)

## Points left open

- No documented source gives a reason for `qscore_thresh = 9`; this page describes its effect only.
- Under the `slurm` profile, `cuda:all` should mean the GPUs granted to the basecalling job, since Slurm sets `CUDA_VISIBLE_DEVICES` for it, but this has not been checked on a cluster.
- The fallback of `kraken2_taxonomy` to the database folder assumes that the PlusPF archive keeps `names.dmp` and `nodes.dmp` at its top level, and the skip rule of the databases step assumes the same for `hash.k2d`, `opts.k2d` and `taxo.k2d`; the real archive has not been opened. If the files sat in a subfolder, the databases step would download the archive again on every launch.
- The `slurm` profile has not been run on a cluster.
- Apart from basecalling, which has run on real data under the `local` profile (one batch, see `basecall_model`), these parameters have been exercised only by stub runs, `-preview` checks and scenario tests of some of the edge cases above (for example a second databases run over files already present, a samplesheet barcode without a BAM, and a leftover FASTQ in profiling).

[top](#table-of-contents)
