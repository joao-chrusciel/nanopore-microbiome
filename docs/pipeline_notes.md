# Pipeline notes (per script)

This file documents what each Nextflow script in `src/` does, what goes in and out of it, when it runs and the non-obvious choices behind it (the gotchas). Our code carries no comments, so the reason behind a choice lives here, in the section named after the file, and it changes in the same commit as the code it explains (see `CONTRIBUTING.md`). It complements `README.md` (installation and usage), `docs/specification.md` (what each step does and why, at the level of the study design) and `docs/databases.md` (database versions and their known issues). Here we stay at the level of the code, which is where a later edit can break something without failing loudly.

Each heading carries the name of a file, so a section can be linked by anchor (for example `docs/pipeline_notes.md#basecall`). Sub-workflow sections use the file name in capitals (`DATABASES`) and module sections use it in lowercase (`databases`). Anchors are lowercase, so both would claim `#databases`; the module, which comes second, is reached as `#databases-1`, the link the contents list below already uses.

The terms that recur throughout these notes start with the input: ONT (Oxford Nanopore Technologies) sequencers write the raw electrical signal to POD5 files (ONT's raw signal format). Basecalling turns that signal into reads, which we keep as unaligned BAM (Binary Alignment Map: a compressed table with one record per read, holding the sequence, the per-base qualities and tags such as the methylation calls) and, for the profilers, as FASTQ (a plain-text format with the sequence and per-base quality of each read). A run (`--run_id`, for example `run01`) is one library loading on one flow cell, or one flow cell with its reloads merged, as the user prefers; barcode numbers repeat across flow cells, so a sample is identified by its run and barcode together, never by the barcode alone. A batch is a set of POD5 files basecalled by one task, and the code calls its ID `chunk_id`. The batch BAM holds all reads of one batch, and a chunk BAM holds the reads of one barcode from one batch (`<chunk_id>__<barcode>.bam`). In Nextflow terms, a process is one step written as a script, and a task is one run of that process on one input (one sample or one batch). Each task runs in its own folder under `work/`, and its final files are published (copied or linked) to the results folder. Inputs travel between processes through channels; we write one channel item as `tuple(a, b)`, a small list such as a sample ID and its file, and a value channel holds a single item that every task of a process reuses, such as a database path. `-resume` reruns a launch and skips the tasks whose inputs and script have not changed (Nextflow recognizes them by a hash, the task hash). The tools, in the order they appear: dorado (ONT's basecaller), samtools (a toolkit for BAM files), Hostile and Deacon (removal of host reads), seqkit and NanoPlot (read statistics), Kraken2 and sylph (taxonomic profilers), taxpasta (turns profiler reports into tables) and MultiQC (gathers the quality-control, or QC, outputs into one HTML report). Every tool runs inside an Apptainer container (a portable software image), either on one workstation (`-profile local`) or on a cluster where the `slurm` profile submits each task as a job to the Slurm scheduler.

## Contents

- [Conventions shared by all modules](#conventions-shared-by-all-modules)
- [Entry, configuration and containers](#entry-configuration-and-containers)
  - [main](#main)
  - [nextflow](#nextflow)
  - [local](#local)
  - [slurm](#slurm)
  - [test](#test)
  - [containers](#containers)
- [Step 1: databases](#step-1-databases)
  - [DATABASES](#databases)
  - [databases](#databases-1)
- [Step 2: basecalling](#step-2-basecalling)
  - [BASECALLING](#basecalling)
  - [basecall](#basecall)
- [Step 3: preprocessing](#step-3-preprocessing)
  - [PREPROCESSING](#preprocessing)
  - [barcode_report](#barcode_report)
  - [merge_dedup](#merge_dedup)
  - [read_stats](#read_stats)
  - [host_depletion](#host_depletion)
  - [filter_reads](#filter_reads)
  - [nanoplot](#nanoplot)
  - [read_accounting](#read_accounting)
- [Step 4: profiling](#step-4-profiling)
  - [PROFILING](#profiling)
  - [kraken2](#kraken2)
  - [taxpasta](#taxpasta)
  - [sylph](#sylph)
  - [multiqc](#multiqc)
- [Step 5: study](#step-5-study)
  - [STUDY](#study)
- [Step 6: mags](#step-6-mags)
  - [MAGS](#mags)
  - [assembly](#assembly)
  - [map_reads](#map_reads)
  - [binning](#binning)
  - [mag_quality](#mag_quality)
  - [mag_taxonomy](#mag_taxonomy)
  - [mag_abundance](#mag_abundance)
  - [mag_tables](#mag_tables)
- [Step 7: function](#step-7-function)
  - [FUNCTION](#function)
  - [genes](#genes)
  - [ko_annotation](#ko_annotation)
  - [target_genes](#target_genes)
  - [gene_abundance](#gene_abundance)
  - [function_tables](#function_tables)
- [Step 8: methylation](#step-8-methylation)
  - [METHYLATION](#methylation)
  - [methylation](#methylation-1)
- [Open points found while writing these notes](#open-points-found-while-writing-these-notes)

## Conventions shared by all modules

Every module follows the conventions below (error handling, collation, the awk dialect, the metrics format, labels, publishing, the hand-over between steps and the stubs), which the per-file sections therefore do not repeat.

- Every script starts with `set -euo pipefail`, so a failing command anywhere in a pipe stops the task. A check that fails writes `[PROCESS_NAME] ERROR: ...` to standard error and exits with status 1; the few non-fatal situations print `WARN` instead and carry on. The exception is the checksum checks in databases.nf (`md5sum`/`sha256sum --check --status`), which stop the task without a message; a download task that fails silently has most likely failed its checksum.
- The scripts that sort, `join`, `uniq` or merge sorted lists export `LC_ALL=C`: BARCODE_REPORT, MERGE_DEDUP, CROSS_SAMPLE_DUPLICATES, HOST_DEPLETION and READ_ACCOUNTING in preprocessing, and DEMUX in basecalling. `sort -m`, `join` and `uniq -d` assume their inputs were sorted under the same collation (the rule that decides which string comes first), while the images set `LC_ALL=C.UTF-8` for everything else. Fixing byte order inside the script removes one way of getting silently wrong matches, whatever the environment of the machine, and in DEMUX it also fixes the order of the files that `samtools cat` concatenates. The sorts in databases.nf only order output, so they run under the image's `C.UTF-8`.
- The awk code sticks to POSIX features (the portable feature set every awk supports). On Debian-based images the default `awk` is usually mawk (general knowledge, not checked inside our images), and the awk and `join` logic was tested outside the images with both gawk and mawk. Hence we avoid the extensions of GNU awk (gawk), such as `gensub` or `asort`, and regular-expression interval braces such as `[0-9]{2}`, which some mawk builds do not support. A literal dot is written `[.]` instead of `\.`, which also saves one layer of backslash escaping between Groovy, bash and awk. One exception: READ_ACCOUNTING splits on `-F'.metrics_'`, where the dot matches any character; it still splits correctly because sample IDs cannot contain `.metrics_`.
- Per-sample metrics are written as long three-column files (`sample`, `metric`, `value`) named `<sample>.metrics_<n>_<stage>.tsv`, where `<n>` orders the stages (1 dedup, 2 raw, 3 host, 4 clean, 5 kraken2). [read_accounting](#read_accounting) pivots them into one wide table, so a new metric only needs a new line in its own module.
- Labels choose resources and images: `cpu_low`, `cpu_mid`, `cpu_high`, `kraken2`, `gtdbtk` and `gpu` set CPUs and memory, while `dorado`, `preprocessing`, `profiling`, `multiqc`, `assembly`, `binning`, `mag_quality` and `gtdbtk` pick the Apptainer image (see [nextflow](#nextflow) and [containers](#containers)). Tools always receive `${task.cpus}` as their thread count, never a separate thread parameter. The only setting chosen by process name instead of by label is the `withName` selector that restricts the files of BASECALL, DEMUX, MERGE_DEDUP and HOST_DEPLETION to their owner (see `restrict_host_reads` in [nextflow](#nextflow)).
- Run outputs are published to `<results_root>/<run_id>/<step>/...` and study outputs to `<results_root>/study_<project_name>/`, with `params.publish_mode` (copy by default, hard link in the [slurm](#slurm) profile) and `overwrite: true`, so re-running a step replaces its published files. Databases are published to `<databases_root>/`, and only that step publishes with `move` (see [databases](#databases-1)). When the publish folder comes from a process input (the database kind and name in DOWNLOAD_DATABASE_FILE, `out_dir` in READ_ACCOUNTING, TAXPASTA_TABLES and SYLPH_MERGE), `publishDir` receives it as a closure (`publishDir path: { out_dir }`). The strict syntax parser, the default in Nextflow 26.10, evaluates a plain string in that position when the process is defined, before any input exists, and stops every step with `No such variable` (on 26.10.7, `nextflow lint` passed and the run still failed); the closure defers the path to each task. On Nextflow 26.10.7 the stub runs of all steps publish the same files with the closure under both parsers. The study design files are the one exception to `publishDir`: `main.nf` writes them with `collectFile(storeDir: ...)`, so `publish_mode` does not apply to them (see the study design check in [main](#main)). Intermediate files that no later step reads, such as the batch BAM, the list of read IDs kept by host depletion and, by default, the deduplicated raw BAM, stay in `work/`; the temporary FASTQ files are deleted by the task that wrote them.
- Steps hand over through the published folders, not through channels: preprocessing reads `basecalling/`, profiling reads `preprocessing/`, and study reads the profiling outputs of several runs. Deleting or moving a published folder therefore breaks the next step, while cleaning `work/` does not. Publishing replaces files of the same name but never deletes the files a new launch did not write, so profiling and study take their list of samples from `preprocessing/reports/read_accounting.tsv` instead of trusting every file in the folders (see the sample manifest in [main](#main)).
- Every process except BARCODE_REPORT, CROSS_SAMPLE_DUPLICATES, READ_ACCOUNTING and MAG_TABLES has a `stub:` block that writes empty or minimal placeholder files, so a `-stub-run` with the test profile exercises the wiring without containers, GPUs (graphics processing units) or data (see [test](#test)). MAG_TABLES has no stub either, and runs its Python script. The other three need only shell tools (awk, `sort`, `join`, `grep`), so the stub test runs their real code on the placeholder files written by the other stubs.

## Entry, configuration and containers

### main

File: `src/main.nf`

`main.nf` is the entry workflow: it first compares the running Nextflow release with the releases the pipeline was tested on (26.10.7 and 26.10.8) and, on any other release, logs a warning that shows how to run a tested one by starting the command with `NXF_VER=26.10.7` (`NXF_VER=26.10.7 nextflow run ...`), which makes Nextflow download that release once and leaves the installed one unchanged; releases older than 26.10.7 never get this far, because the manifest refuses them (see [nextflow](#nextflow)). It then reads `--step`, which must be one of `databases`, `basecalling`, `preprocessing`, `profiling`, `study`, `mags`, `function` or `methylation`, and stops with an error that names the valid values otherwise. Before the step starts, `reportsFolder()` reads the path of the trace that Nextflow is writing from the session configuration (`workflow.session.config`, a field missing from the documented list of `workflow` properties, so a release without it skips the check) and compares its folder with `<results_root>/pipeline_info`; the two differ when `results_root` comes from a config file given with `-c` (see [nextflow](#nextflow)), and a warning then names both folders and points to the command line or the parameter file. Finally, `main.nf` prints a parameter banner for the step and calls the matching sub-workflow. The eight steps are separate Nextflow launches, run one after the other, and each one reads what the previous one published.

The on/off parameters are read as `params.<name>.toString().toBoolean()`, because the strict syntax parser, the default since Nextflow 26.10, delivers every value typed on the command line as text, and the text `false` counts as true in a condition. With the plain `params.<name>`, `--enable_sylph false` still ran sylph and `--enable_gtdbtk false` still ran GTDB-Tk. The older parser and the parameter files (`-params-file`) deliver a true boolean and were not affected. Numbers arrive as text too, so those that enter a calculation are converted in `main.nf` (`as BigDecimal`).

Derived default paths: any path left empty on the command line or in the parameter file is built from three roots (`data_root`, `results_root`, `databases_root`) and the database names, so the parameter files only need names:

| Value | Default when the parameter is empty |
|---|---|
| run folder | `<results_root>/<run_id>` |
| `models_dir` | `<databases_root>/dorado_models` |
| `kraken2_db` | `<databases_root>/kraken2/<kraken2_db_name>` |
| `kraken2_taxonomy` | `<kraken2_db>/taxonomy` when that folder exists, otherwise `<kraken2_db>` itself |
| `host_index` | `<databases_root>/host/<host_name>.mmi` |
| `host_deacon_index` | `<databases_root>/deacon/<host_deacon_name>/<host_deacon_name>.k31w15.idx`, or none when `host_deacon_name` is empty |
| `sylph_db` | `<databases_root>/sylph/<sylph_db_name>/<sylph_db_name>.syl2db` |
| `sylph_taxonomy_dir` | `<databases_root>/sylph_taxonomy/<sylph_taxonomy>` |
| `pod5_path` | `<data_root>/raw/<run_id>` |
| `checkm2_db` | `<databases_root>/checkm2/<checkm2_db_name>` |
| `gtdbtk_db` | `<databases_root>/gtdbtk/<gtdbtk_db_name>` |
| study folder | `<results_root>/study_<project_name>` |

The modified-base model names are built by appending each entry of `basecall_mods` to the base model (`dna_r10.4.1_e8.2_400bps_hac@v6.1.0` plus `6mA@v1` gives `dna_r10.4.1_e8.2_400bps_hac@v6.1.0_6mA@v1`), which is also the name of the folder that `dorado download` creates. The taxonomy fallback covers Kraken2 databases that keep `names.dmp` and `nodes.dmp` next to the hash files instead of in a `taxonomy/` subfolder.

Steps of each branch before its sub-workflow:

- `databases`: splits `--databases` into groups and stops unless every group is one of `dorado_models`, `kraken2`, `sylph`, `host`, `checkm2` or `gtdbtk` (an empty value stops it too), looks up the matching rows of the database catalog (`references/database_catalog.tsv`) by kind and name, and stops if a requested name has no row. The `kraken2` group accepts rows of kind `kraken2` (one row per file) or `kraken2_tar` (one archive); `sylph` pulls both the database and its taxonomy metadata; `host` pulls `host_name` and, when `host_deacon_name` is set, the Deacon index. Dorado models are not in the database catalog: the model list (base model plus modified-base models) goes straight to `dorado download`. Rows and models already present under `databases_root` are then dropped, each with the log line `Already in <databases_root>, not downloaded again: ...` (see the skip rule in [databases](#databases-1)).
- `basecalling`: requires `--run_id`; collects every `*.pod5` at any depth under the POD5 folder, sorts the full paths, cuts the sorted list into batches of `pod5_batch_size` files and names each batch after its first file (`<parent folder>_<file name without extension>`). It stops if two batches of the launch would get the same name (see [basecall](#basecall)).
- `preprocessing`: requires `--run_id` and `--samplesheet`; validates the samplesheet, keeps the rows of this run (and stops if no row has this `run_id`), compares their barcodes with the barcodes of the chunk BAMs in `basecalling/bam/` (a samplesheet barcode without any BAM gives a warning, and when no barcode of the run has a BAM the step stops with an error that lists the barcodes it found), writes the expected barcodes (`barcode<TAB>sample_id`, sorted) to a small file and picks up the chunk BAMs (`basecalling/bam/*__*.bam`) and the batch summaries. Both globs use `checkIfExists`, so the step stops if `basecalling/` has no chunk BAM or summary.
- `profiling`: requires `--run_id`; reads the sample manifest of the run (below), then the clean FASTQ files, the metrics files and the QC files that MultiQC needs from the published preprocessing folder, keeping only the files of samples in the manifest.
- `study`: requires `--study_runs` (comma-separated run IDs, for example `run01,run02`); reads the sample manifest of each run, collects the Kraken2 reports of those runs (only for samples in each manifest), stops if a report name (hence a sample name) repeats across runs or if a run has no report, and passes the metrics and sylph files of the same samples along. With `--samplesheet`, it also writes the study design files (below).
- `mags`: requires `--study_runs`; reads the sample manifest of each run, collects the clean FASTQ files of its samples and stops if one is missing, if a sample name repeats across runs, if a sample is called `coassembly` or if the CheckM2 database folder does not hold exactly one `*.dmnd` file, so a forgotten download shows up before hours of assembly.

Sample manifest (`readRunManifest` and `keepSamples`): the published folders can hold files of samples that no longer belong to the run, for example the old files of a sample renamed in the samplesheet or the leftovers of an earlier preprocessing launch, because publishing never deletes what a new launch did not write. Profiling and study therefore do not trust every file they find. *Technically:* both read `<results_root>/<run_id>/preprocessing/reports/read_accounting.tsv` as the sample manifest. That table is built from the process outputs of the latest preprocessing launch, not from the folder, so it lists exactly the samples of that launch (see [read_accounting](#read_accounting)). The rules:

- the step stops if the manifest is missing, which means preprocessing has not run for that run;
- files of samples not in the manifest are ignored, with a warning that names those samples; the sample name is recovered from each file name by removing its known suffix (`.metrics_...`, `.fastq.gz`, `.kreport`, `.sylphmpa`, `.hostile.json`, `.raw.seqkit.tsv`, `.clean.seqkit.tsv` or `_NanoStats.txt`);
- a sample whose `clean_reads` is 0 (or not a whole number, such as `NA`) is not profiled, with a warning that names it (see [filter_reads](#filter_reads));
- a sample of the manifest with at least one clean read but no clean FASTQ stops profiling with an error;
- study filters the files of each run by that run's manifest in the same way.

Samplesheet validation (`readSamplesheet`): the samplesheet is a plain CSV (comma-separated values) file with at least the columns `run_id,barcode,sample_id`, plus an optional `group` column that only the study step reads; other extra columns are allowed and ignored. The function:

- removes a UTF-8 byte order mark at the start of the file (Excel's "CSV UTF-8" format writes one, and the first header would then not read as `run_id`), reads Windows line endings (CRLF) as well and skips blank lines;
- stops if a required column is missing, or if a row has a different number of fields from the header (the message gives the line number);
- requires `barcode` to look like `barcode09`, the word followed by two digits, as dorado names barcodes;
- requires `sample_id` to start with a letter and to use only letters, digits, `_` and `-`, and refuses the value `unclassified`;
- when the `group` column is present, requires a group in every row, starting with a letter or digit and using only letters, digits, `_`, `.` and `-` (an empty cell stops the run with a message to fill the group of every row or leave the column out), and refuses a `sample_id` whose rows (one per barcode) carry different groups;
- refuses a `run_id` and `barcode` pair that appears more than once;
- refuses a `sample_id` that appears under more than one `run_id`.

Several barcodes may map to one sample within a run; [merge_dedup](#merge_dedup) merges them. The whole file is validated, rows of other runs included, before the rows of the current run are kept.

Study design check (`studyDesign`): any study design is accepted, balanced or not, but when every sample of a group was sequenced in the same run, a difference between groups cannot be told apart from a difference between runs, and the study step makes that visible before the statistics. *Technically:* with `--samplesheet`, the study branch takes every sample of each run's manifest (samples with `clean_reads` 0 included), matches it to the samplesheet by `sample_id` and writes three files to `<results_root>/study_<project_name>/design/`:

- `samples.tsv`, with `sample_id`, `run_id` and `group` (`NA` for every sample when the samplesheet has no `group` column);
- `design_table.tsv`, only with a `group` column, with the number of samples of every run and group (`run_id`, `group`, `samples`), zeros included;
- `design_check.txt`, only with a `group` column, with one warning per line, which also go to the log as `Study design: ...` warnings.

The warnings are: group and run fully confounded (every run holds samples of a single group; when this holds, no other warning is given), a group present in a single run, and a run without samples of some group. With fewer than two groups or fewer than two runs, the check is skipped and `design_check.txt` holds a line that says so; when no warning applies, it holds a line saying that every group is in more than one run and every run has samples of every group. The check never stops the step.

Inputs: command-line parameters and files only; no channels come in. Outputs: the channels each sub-workflow takes, plus the banner in the log.

Runs when: always; the branch is chosen by `--step`.

Gotchas:

- The CSV reader splits on commas and trims spaces, and it does not understand quotes. A comma inside a field (for example in an extra notes column) shifts the columns and triggers the field-count error, so extra columns must stay free of commas.
- Real samplesheets stay out of the repository: `.gitignore` ignores every `*.csv` except `references/samplesheet_template.csv` and `tests/data/samplesheet_test.csv`.
- The sample ID rules protect file names further down: `sample_id` becomes part of every per-sample file (`S001.metrics_1_dedup.tsv`, `S001_read_ids.txt`), [read_accounting](#read_accounting) recovers the stage from the text after `.metrics_` in each file name, and MultiQC strips known extensions from names (hence no dots), and `unclassified` is reserved for the bin that `--keep_unclassified` turns into a sample called `<run_id>_unclassified`. Starting with a letter keeps a name like `001` from being read as a number by MultiQC or R.
- A sample cannot span runs because each run is preprocessed and profiled on its own; the study step places samples side by side, it does not merge reads of one sample from two flow cells. Two MinKNOW runs of the same library loading (MinKNOW being ONT's sequencing control software, which writes a new run folder each time sequencing is started again) belong under one `run_id`. A reload of the flow cell can share the `run_id` of its first loading only when every barcode keeps its sample; when a barcode carries another sample in the reload, the reload needs its own `run_id`, because the samplesheet identifies a sample by run and barcode.
- POD5 paths are sorted before the batches are cut, so the same POD5 folder always gives the same batches and the same task hashes, and `-resume` can skip batches that were already basecalled. Without the sort, the listing order would depend on the file system.
- The `**.pod5` pattern basecalls every POD5 below the run folder, whatever the subfolder (`pod5_pass`, `pod5_fail`, `pod5_skip`, recovered folders). What gets basecalled is therefore decided by what the user stages in that folder. Staging every folder lets dorado redo the pass and fail split of MinKNOW's live basecalling with its own model and Q9 cut, at the cost of more duplicated reads (recovered folders can repeat reads, which [merge_dedup](#merge_dedup) removes and counts) and more low-quality reads (removed by the Q10 filter in [filter_reads](#filter_reads)); staging `pod5_pass` alone saves disk and GPU time but keeps the live basecaller's decision. Files left as `.tmp` by an interrupted run enter only after `pod5 recover`, because the pattern matches `*.pod5` files only.
- Profiling and study derive the Kraken2 database and taxonomy paths from the current parameters, not from the runs being merged, and the study branch does not check that all runs were profiled against the same database. taxpasta merges by taxon ID, and the taxon IDs of MGnify (the microbiome resource of EMBL-EBI, the European Bioinformatics Institute, which builds our default Kraken2 databases) are internal to each database version, so runs profiled with different databases would merge into a table that looks valid but is not. Keeping `kraken2_db_name` identical in the profiling and study parameter files avoids this.
- The design files list the samples of the run manifests, not those of the count tables: a sample with `clean_reads` 0 is in `samples.tsv` and is counted in `design_table.tsv` although it has no column in the taxpasta tables, and a sample of a manifest that the samplesheet does not list (such as the `<run_id>_unclassified` pseudo-sample of `--keep_unclassified`) is left out of the design files with a warning that names it. Only the samplesheet rows of the runs in `--study_runs` are read, so one samplesheet can hold every run of a study.
- The check knows runs, not flow cells, so when the reloads of one flow cell have their own `run_id` it counts them as separate runs, and a group confined to that flow cell but spread over two of its loadings is not reported as being in a single run; a `flow_cell` column in the sample metadata covers that case in the analysis (see `docs/downstream_analysis.md`).
- `samples.tsv`, `design_table.tsv` and `design_check.txt` are written by `collectFile(storeDir: ...)` in `main.nf`, not by a process, and nothing deletes the `design/` folder. A later study launch without `--samplesheet`, or with a samplesheet without `group`, therefore leaves the files of an earlier launch that it does not write in place.
- The tested-release check compares the version text with the list `26.10.7` and `26.10.8`, so any newer release runs, after the warning, since the manifest sets only a minimum.
- Optional QC inputs are tolerated: profiling builds the MultiQC file list without `checkIfExists`, so with `--enable_nanoplot false` the NanoStats pattern matches nothing and the report has no NanoPlot section.
- Invalid input stops the run through `error`, which ends it as a Nextflow error carrying our message, rather than through `println` followed by `System.exit`.

### nextflow

File: `src/nextflow.config`

Main configuration: the manifest, the default parameters, the resource and image labels, the host-read restriction, the Apptainer settings, the run reports and the three profiles (`local`, `test`, `slurm`).

The manifest names the pipeline, sets version `0.1.0`, points `homePage` to the GitHub repository and requires `nextflowVersion = '!>=26.10.7'`; the leading `!` makes Nextflow stop, instead of only warning, when an older version runs the pipeline, while a release newer than the tested 26.10.7 and 26.10.8 runs after a warning from [main](#main). The `params` block holds the defaults of every step, and the values of each sample type live in `parameters/<preset>/<step>.yaml` (human stool, mouse stool and cell culture), passed to Nextflow as a params file. Mouse stool, for instance, switches to `mouse-gut_v1.0` and `mouse-mm39`, while cell culture uses `pluspf_16_20260626` with `kraken2_memory` at 24 GB and sylph turned off. Two defaults apply in every profile, `restrict_host_reads` (`true`, below) and `kraken2_memory_mapping` (`false`, see [kraken2](#kraken2)), while `slurm_queue`, `slurm_gpu_queue`, `slurm_options` and `slurm_gpu_options` (`--gres=gpu:1`) are read only by the [slurm](#slurm) profile.

Resource labels (the `local` and `test` profiles cap them with `resourceLimits`, see [local](#local) and [test](#test), and the `slurm` profile asks Slurm for them, see [slurm](#slurm)):

| Label | CPUs | Memory | Other |
|---|---|---|---|
| `cpu_low` | 2 | 4 GB | |
| `cpu_mid` | 8 | 16 GB | |
| `cpu_high` | 16 | 32 GB | |
| `kraken2` | 8 | `params.kraken2_memory` (32 GB) | `maxForks 1` |
| `gtdbtk` | 8 | `params.gtdbtk_memory` (32 GB) | `maxForks 1` |
| `gpu` | 8 | 32 GB | `maxForks 1`, `containerOptions '--nv'` |

The image labels map to `<images_dir>/<name>.sif` (SIF being the Apptainer image file format), a path built inside a closure that Nextflow runs when each task starts, so `images_dir` can also come from a profile or from a config file passed with `-c`. At launch, Nextflow runs these closures once more to fill the workflow metadata, at a moment when no parameter is visible to them, so each closure returns an image only when `params.containsKey('images_dir')` is true; without that check every launch printed `Access to undefined parameter images_dir`, although the tasks received the right image. Apptainer is enabled with `autoMounts`, so input paths outside the project are mounted into the container automatically. Timeline, report and trace files go to `<results_root>/pipeline_info/<step>_<kind>_<timestamp>`, paths that Nextflow builds while it reads this file, before any config file given with `-c`, so a `results_root` set in such a file moves the step outputs but not these reports, and [main](#main) warns when the two folders differ.

Host-read restriction: a `withName: 'BASECALL|DEMUX|MERGE_DEDUP|HOST_DEPLETION'` selector sets `beforeScript` to a closure that returns `umask 077` when `restrict_host_reads` is `true` (the default) and `true`, the shell command that does nothing, when it is `false`. The selector sits in the base configuration, so it holds in every profile.

Inputs and outputs: none; Nextflow reads this file at launch and no channel passes through it.

Runs when: always; profiles are added with `-profile`.

Gotchas:

- `errorStrategy = 'finish'`: when a task fails, the tasks already running finish and no new ones start, so the published outputs of completed tasks are kept and `-resume` restarts from the failure. No automatic retries are configured.
- The `kraken2` label runs one sample at a time (`maxForks 1`), so only one copy of the database hash sits in memory (about 22 GB for UHGG v3.0, the Unified Human Gastrointestinal Genome catalog that is our default Kraken2 database, see [kraken2](#kraken2)). Raising `kraken2_memory` makes sense only when the workstation or the Slurm node has that much memory to give.
- The `gpu` label also runs one task at a time, and that task uses every GPU it can see (`--device cuda:all`, see [basecall](#basecall)). Nextflow added GPU allocation per task to the local executor (the `accelerator` directive) in version 26.10, which the manifest now requires, but we kept one GPU task holding all its GPUs: on a workstation with a single GPU both schemes give the same result, and under the `slurm` profile a job sees the GPUs that `slurm_gpu_options` requests (Slurm normally hides the other GPUs of the node from the job; general Slurm behaviour, not tested with this pipeline). The 32 GB of the label is host memory; GPU memory is a separate limit, and one basecalling task with the default models used 24.6 GB of it in the measurement described in [basecall](#basecall).
- `env { PYTHONNOUSERSITE = 1 }`: Apptainer mounts the home directory by default, and Python inside a container would otherwise load packages installed with `pip install --user` under `~/.local`, shadowing the versions pinned in the image. The nf-core pipeline template sets the same variable.
- `trace_report_suffix` is a timestamp taken when the configuration is read. It names the report files and the database manifest, so two launches never overwrite each other's reports.
- The order of the blocks matters, because Nextflow reads this file from top to bottom. The timeline, report and trace blocks come after the `profiles` block, so a `results_root` set by a profile (the test profile sets one) already holds when their file paths are built; stub runs thus write their reports to `tests/results/pipeline_info`. The label settings and the host-read selector come before the profiles, which is why they read `images_dir`, `kraken2_memory` and `restrict_host_reads` inside closures (`container = { "${params.images_dir}/dorado.sif" }`, `memory = { params.kraken2_memory }`, `beforeScript = { params.restrict_host_reads ? 'umask 077' : 'true' }`), since Nextflow runs a closure only when each task starts, after every profile, parameter file and command-line value has been applied.
- `umask 077` (the mask that decides who may read and write the files a process creates) makes every file written by BASECALL, DEMUX, MERGE_DEDUP and HOST_DEPLETION (the four processes whose outputs come from reads still containing human DNA) readable and writable by its owner only: the batch BAM, the chunk BAMs and summaries, the merged raw BAM, the read ID lists, the temporary FASTQ and the host depletion files. READ_STATS_RAW and FILTER_READS also read the raw BAM, but they write only statistics (READ_STATS_RAW) and host-depleted reads (FILTER_READS), so they are not covered. The owner-only mode holds in `work/` and in the published folders: a hard link (`link`, the default of the `slurm` profile) is the same file, and a published copy (`copy`) keeps the mode as well, which the stub run shows (`-rw-------` for the chunk BAMs, the summaries, the `metrics_1_dedup` and `metrics_3_host` files and the Hostile summaries, while the clean BAM and the read accounting table keep the account's default permissions). Reads from before host depletion contain human DNA, which is personal data under data protection laws (for example the GDPR in the European Union or the LGPD in Brazil), so by default they stay private to the account that ran the pipeline; where the ethics approval of the study lets other accounts read them, `--restrict_host_reads false` turns the restriction off (see [Data protection](../README.md#data-protection)). The staged POD5 files, which the pipeline only reads, and the databases step are not affected.
- Default paths are relative to `projectDir` (the `src/` folder), so `../data`, `../results`, `../databases` and `../images` are folders at the repository root. On a cluster they usually point to shared storage instead (`data_root`, `results_root`, `databases_root`, `images_dir`), and the work folder has to sit on shared storage too, because each task runs on whichever node Slurm picks (see [slurm](#slurm)).

### local

File: `src/configs/local.config`

Profile for a workstation: local executor with `queueSize = 4`, `resourceLimits` of all the machine's processors, 12 GB and 24 h per task, and the `gpu` label with `maxForks 1` and `--nv`.

Inputs and outputs: none; Nextflow reads this file at launch and no channel passes through it.

Runs when: `-profile local`.

Gotchas:

- `executor.cpus` and `executor.memory` are not set, so Nextflow assumes the whole machine is available.
- The 12 GB cap only changes what Nextflow books for each task; the tools still use what they need. Kraken2 with UHGG v3.0 loads a hash of about 22 GB, and Hostile in minimap2 mode with the human index peaked at 13 to 14 GB in its paper, so a full run needs more RAM than the cap suggests. In other words, the cap suits small tests and smaller databases, while the full human stool configuration needs a workstation with RAM for the Kraken2 hash in the profiling step and for several Hostile tasks side by side in the preprocessing step.
- On a workstation whose free RAM is close to the size of the Kraken2 database, with the database on a local SSD, `kraken2_memory_mapping` lets Kraken2 read the database from disk and leaves the operating system's page cache to keep it, which makes the samples after the first one faster; with clearly less free RAM it is much slower (see [kraken2](#kraken2)).
- Only one basecalling task runs at a time (`maxForks 1` on the `gpu` label), whatever the number of GPUs, and it uses all of them (see [nextflow](#nextflow)).
- Disk: during basecalling, the staged POD5 files, the batch BAMs that stay in `work/` and the published chunk BAMs (a second copy with the default `publish_mode copy`) share the disk. Basecalling a flow cell in parts and cleaning `work/` between parts (see [BASECALLING](#basecalling)) keeps the peak lower, and so does `--publish_mode link` when `work/` and the results are on the same file system.

### slurm

File: `src/configs/slurm.config`

Generic profile for a cluster with the Slurm scheduler: Nextflow runs with the `slurm` executor and submits every task as its own Slurm job, asking for the CPUs and memory of the task's label, while Nextflow itself runs outside those jobs (on a login node, or in a job of its own, as the rules of the cluster allow).

- `executor`: `queueSize = 20` (at most 20 jobs of the launch queued or running at once) and `submitRateLimit = '10/1min'` (at most 10 submissions per minute), so a launch with many batches or samples does not flood the scheduler.
- `process.queue = { params.slurm_queue }`: the partition of every job; when `slurm_queue` is empty, Slurm uses the cluster's default partition.
- `process.clusterOptions = { params.slurm_options ?: '' }`: extra `sbatch` options for every job, passed as they are (for example an account or a time limit).
- `gpu` label: `queue = { params.slurm_gpu_queue ?: params.slurm_queue }`, `clusterOptions` made of `slurm_options` followed by `slurm_gpu_options` (default `--gres=gpu:1`, one GPU per basecalling job), joined with a space after dropping the empty ones, and `containerOptions '--nv'`; `maxForks 1` comes from the base label.
- `publish_mode = "link"`.

Inputs and outputs: none; Nextflow reads this file at launch and no channel passes through it.

Runs when: `-profile slurm`.

Gotchas:

- `queue` and `clusterOptions` are closures, which Nextflow runs only when each task starts, after every profile, parameter file and command-line value has been applied, so `slurm_queue`, `slurm_gpu_queue`, `slurm_options` and `slurm_gpu_options` can be set in a `-params-file` or on the command line like any other parameter.
- The memory of each label becomes the job's memory request, so on a cluster that enforces it, a task that needs more is killed. There is no retry (`errorStrategy = 'finish'`), so a task killed for lack of memory ends the launch, and `-resume` restarts it once the label or `kraken2_memory` is raised. The `kraken2` label asks for `kraken2_memory` (32 GB by default) for a hash of about 22 GB with UHGG v3.0.
- No label sets a time limit, so each job gets the default time limit of its partition. A time limit added to `slurm_options` (for example `--time=24:00:00`) applies to every job, GPU jobs included, since the GPU options are appended to `slurm_options`.
- `--gres=gpu:1` is the common way to ask Slurm for one GPU, but clusters differ (a GPU type in the request, or `--gpus=1`), and `slurm_gpu_options` takes whatever the cluster expects. Since BASECALL uses every GPU it can see, asking for two GPUs lets one basecalling job use both; with `maxForks 1`, the profile never runs two basecalling jobs at the same time.
- `kraken2` and `gpu` keep `maxForks 1` here too, so the basecalling step runs one GPU job at a time and the profiling step one Kraken2 job at a time, even when the cluster has free nodes; the other tasks run side by side up to `queueSize`.
- The work folder, the images, the databases and the POD5 folder have to be on storage that every compute node can read, since Slurm may start each job on a different node; `autoMounts` then mounts their paths into the containers.
- `link` publishes hard links: the published files cost no second copy on a cluster with per-user quotas and survive a cleanup of `work/`. A hard link cannot cross file systems, so `work/` and `results/` have to live on the same one.
- `--memory-mapping` reads the Kraken2 database from disk, so on a cluster whose databases sit on network storage `kraken2_memory_mapping` is best left off (see [kraken2](#kraken2)).
- The host-read restriction of [nextflow](#nextflow) applies in this profile as in the others: the Slurm jobs of BASECALL, DEMUX, MERGE_DEDUP and HOST_DEPLETION run with `umask 077` unless `restrict_host_reads` is `false`.

### test

File: `src/configs/test.config`

Profile for the stub tests: it sets `project_name = "test"`, `run_id` and `study_runs` to `test_run`, all roots under `tests/`, the samplesheet `tests/data/samplesheet_test.csv`, `pod5_batch_size = 1` and `publish_mode = "copy"`; it limits the executor to 4 CPUs and 4 GB and each task to 2 CPUs, 1 GB and 1 h, and it turns Apptainer off. The commands are listed in `CONTRIBUTING.md` (Testing): `nextflow lint` and one `-stub-run` per step.

Inputs and outputs: none; Nextflow reads this file at launch and no channel passes through it.

Runs when: `-profile test`, always together with `-stub-run`.

Gotchas:

- With a batch size of 1, the two test POD5 files become two batches, which exercises batching and the merge of several chunk BAMs into one sample.
- The DEMUX stub writes BAMs for `barcode01`, `barcode02`, `barcode05` and `unclassified`, while the test samplesheet lists only `barcode01` and `barcode02`. `barcode05` thus tests that a barcode absent from the samplesheet is dropped before merging, and `unclassified` tests the default exclusion. BARCODE_REPORT has no stub, so its real counting runs on the DEMUX stub summaries, which hold one read of `barcode01` and one of `barcode05` per batch. The test report therefore shows `barcode01` as `expected`, `barcode05` as `unexpected` and `barcode02` as `missing`, even though `barcode02` has chunk BAMs (the stub summaries hold no read of it).
- The READ_STATS stub writes one read per sample, so `clean_reads` is 1 in the test read accounting and the sample manifest marks both test samples as profiled; with 0, the profiling and study stubs would leave them out.
- The test samplesheet has a `group` column (`T001` in group `A`, `T002` in group `B`, both in `test_run`), so the study stub writes `design/samples.tsv`, `design_table.tsv` and a `design_check.txt` that says the check was skipped, because the test study has a single run.
- `restrict_host_reads` keeps its default here, so the stub files of BASECALL, DEMUX, MERGE_DEDUP and HOST_DEPLETION are written with `umask 077`, and the published copies (`publish_mode = "copy"`) show `-rw-------`, which is how the owner-only mode of published copies was checked (see [nextflow](#nextflow)).
- `databases_root` points to `tests/data/databases`, which holds empty placeholder databases for the later steps. For the databases step, `CONTRIBUTING.md` overrides it with `--databases_root tests/results/databases`, because the download processes publish with `move` and `overwrite` and would otherwise replace the placeholders. `.gitignore` ignores everything under `tests/data/databases` except the seven placeholder files, so a databases run that forgets the override cannot add files there to the repository.
- Containers are off, so stubs run with the shell tools of the host only, which is why they use nothing beyond `touch`, `printf`, `echo`, `mkdir`, `dirname` and `gzip` (plus shell loops). The three processes without a stub run their awk, `sort` and `join` code with the host's own tools, which may be gawk or mawk; the POSIX rule of the [conventions](#conventions-shared-by-all-modules) keeps both working.

### containers

Files: `containers/dorado.def`, `containers/preprocessing.def`, `containers/profiling.def`, `containers/multiqc.def`, `containers/assembly.def`, `containers/binning.def`, `containers/mag_quality.def`, `containers/gtdbtk.def`, `containers/versions.txt`

Ten Apptainer definition files (`.def`), built into `.sif` images under `images/`. Every tool version and the digests of the two base images live in `versions.txt`, and the definition files only reference them through `{{ NAME }}` placeholders. The build command is `apptainer build --build-arg-file containers/versions.txt --warn-unused-build-args images/<name>.sif containers/<name>.def`, which needs Apptainer 1.2.0 or later.

| Image | Base | Contents | Used by |
|---|---|---|---|
| `dorado.sif` | `debian:12-slim`, pinned by digest | dorado 2.2.0 (ONT tarball), samtools 1.16.1-1 (Debian package), ca-certificates, wget, procps | BASECALL, DEMUX, DOWNLOAD_DORADO_MODELS |
| `preprocessing.sif` | `mambaorg/micromamba:2.9.0-debian12-slim`, pinned by digest | samtools 1.24, minimap2 2.31, hostile 2.0.2, deacon 0.18.0, seqkit 2.14.0, nanoplot 1.48.0, wget 1.25.0, procps-ng 4.0.6 | preprocessing modules, database downloads, DATABASE_MANIFEST, READ_ACCOUNTING |
| `profiling.sif` | `mambaorg/micromamba:2.9.0-debian12-slim`, pinned by digest | python 3.12, pandas 2.2.3, kraken2 2.17.2, taxpasta 0.7.0, sylph 1.0.0, sylph-tax 1.9.2, procps-ng 4.0.6 | KRAKEN2, TAXPASTA_TABLES, SYLPH_PROFILE, SYLPH_TAX, SYLPH_MERGE |
| `multiqc.sif` | `mambaorg/micromamba:2.9.0-debian12-slim`, pinned by digest | multiqc 1.35, procps-ng 4.0.6 | MULTIQC |
| `assembly.sif` | the same micromamba base | metamdbg 1.4, minimap2 2.31, samtools 1.24, seqkit 2.14.0, coverm 0.8.0, procps-ng 4.0.6 | ASSEMBLE, CONTIG_CATALOGUE, MAP_READS, MAG_REFERENCE, COVERM |
| `binning.sif` | the same micromamba base | semibin 2.6.2, procps-ng 4.0.6 | BIN_CONTIGS |
| `mag_quality.sif` | the same micromamba base | checkm2 1.1.0, galah 0.8.0, barrnap 1.10.6, trnascan-se 2.0.13, procps-ng 4.0.6 | CHECKM2, DEREPLICATE, RNA_GENES, MAG_TABLES |
| `gtdbtk.sif` | the same micromamba base | gtdbtk 2.9.0, procps-ng 4.0.6 | GTDBTK_CLASSIFY |
| `function.sif` | the same micromamba base | pyrodigal 3.7.1, mmseqs2 18.8cc5c, kofamscan 1.3.0, diamond 2.2.8, bedtools 2.31.1, samtools 1.24, python 3.12, procps-ng 4.0.6 | PREDICT_GENES, CLUSTER_PROTEINS, ANNOTATE_KO, SEARCH_TARGETS, GENE_COVERAGE, FUNCTION_TABLES |
| `methylation.sif` | the same micromamba base | ont-modkit 0.6.4, minimap2 2.31, samtools 1.24, bedtools 2.31.1, python 3.12, procps-ng 4.0.6 | ALIGN_MODBAM, COMMON_THRESHOLDS, FIND_MOTIFS, MOTIF_CALLS, METHYLATION_TABLES |

Inputs: `versions.txt` and the `.def` files. Outputs: `images/<name>.sif`, read by the image labels.

Runs when: images are built once by hand; Nextflow only reads them from `images_dir`.

Gotchas:

- Separate images instead of one, for two hard reasons: multiqc 1.35 pins python-kaleido 0.2.1 while nanoplot 1.48.0 needs python-kaleido 1.0.0 or later, so they cannot share one conda environment, and Dorado is distributed under the Oxford Nanopore Technologies PLC Public License 1.0 (research purposes only, no combination with works under the GNU General Public License, or GPL), so it lives in its own image, and the `%help` text of `dorado.def` repeats that the image must not be redistributed combined with GPL software. The four images of the mags step are separate from the others so that a study that never runs it does not have to build them, and from each other because SemiBin2, CheckM2 and GTDB-Tk each bring a large set of Python libraries, which are easier to update one at a time.
- Dorado is installed from ONT's tarball, not from conda. `tar` runs with `--no-same-owner`, so a fakeroot build does not fail on the owner IDs stored in the archive, and the binary is located with `find` and linked into `/usr/local/bin`, so the build does not depend on the folder name inside the tarball. The tarball alone is about 3.5 GB.
- The dorado image takes samtools from Debian (1.16.1), older than the 1.24 of the preprocessing image; it is only used for `samtools quickcheck -u`, `samtools view -H` and `samtools cat`. `ca-certificates`, `wget` and `procps` come from Debian without a pinned version (only samtools is pinned there), and `/opt/dpkg.lock` records which versions were installed.
- Every image carries `ps`: procps in the dorado image, procps-ng 4.0.6 in the micromamba images. With the timeline, report and trace turned on, Nextflow's task wrapper collects task metrics with `ps` inside the task container, and a task fails with exit status 1 when `ps` is missing. Hence `%test` runs `ps --version` in every image.
- Dorado 2.x requires CUDA 12.8 (NVIDIA's GPU computing platform). The dorado README still lists a driver of at least 525.105, which corresponds to CUDA 12.x minor-version compatibility, while native CUDA 12.8 needs a driver of at least 570.26. The driver of each machine that runs basecalling, workstation or cluster node, has to be checked with `nvidia-smi` before the first real run (see [Requirements](../README.md#requirements)).
- Both base images are pinned by digest in the `From:` line (`debian@{{ DEBIAN_DIGEST }}` and `mambaorg/micromamba@{{ MICROMAMBA_DIGEST }}`), because a tag can be moved to a newer image while a digest names one image only; the tags (`12-slim` and `2.9.0-debian12-slim`) stay in `versions.txt` and in `%labels` for readers. We chose the `2.9.0-debian12-slim` micromamba image because `latest` and `2.9.0` now point to Debian 13. That image does not put `/opt/conda/bin` on `PATH` (it relies on its entrypoint), and `apptainer exec`, which is what Nextflow runs, skips the entrypoint; hence `%environment` exports `PATH` and `MAMBA_ROOT_PREFIX`, and `%post` exports `MAMBA_ROOT_PREFIX` again because `%environment` is not available at build time.
- Packages come from conda-forge and bioconda with `--strict-channel-priority`, and the profiling image pins python 3.12 and pandas 2.2.3: taxpasta 0.7.0 caps python at 3.13, and whether it runs on pandas 3 has not been tested.
- `--warn-unused-build-args` is required: one `versions.txt` feeds every definition file, each using only some of its variables, and since Apptainer 1.2.0 an unused build argument is a fatal error by default.
- Hostile runs its internal pipeline through `/bin/bash`, which the Debian base provides; a minimal base without bash would break host depletion at run time, not at build time.
- `%test` calls each tool's `--version` (`seqkit version` for seqkit, `--help` for sylph-tax), so a broken install fails the build instead of the first task. The profiling image also imports pandas (`python -c "import pandas"`), every image runs `ps --version`, and only the dorado image leaves wget untested.
- Pinning the tools and the base image does not pin everything: conda and apt still resolve the transitive dependencies (the libraries each tool pulls in) at build time, so a rebuild months later can differ. Each image therefore records its full package list when it is built, `/opt/conda/environment.lock` (`micromamba env export --explicit`) in the micromamba images and `/opt/dpkg.lock` (`dpkg-query -W`) in `dorado.sif`. A rebuild should be compared against these lock files. In other words, the reproducible artifact is the built `.sif` itself, kept together with its sha256, not the definition file.
- No dorado model is baked into the image: the databases step downloads the models into `<databases_root>/dorado_models`, which reaches the container as an input path.

## Step 1: databases

### DATABASES

File: `src/sub_workflows/DATABASES.nf`

Routes the selected database catalog rows by kind. Rows of kind `kraken2`, `sylph`, `sylph_taxonomy` and `deacon` go to DOWNLOAD_DATABASE_FILE (one task per file), `kraken2_tar` rows to DOWNLOAD_KRAKEN2_TAR, `checkm2` and `gtdbtk` rows to DOWNLOAD_REFERENCE_TAR, `host` rows to DOWNLOAD_HOST_INDEX, and the dorado model list, only when it is not empty, to DOWNLOAD_DORADO_MODELS. The per-task manifest files of all five are then collected into DATABASE_MANIFEST.

Inputs:

- `catalog_rows`: one `tuple(kind, name, file, url, checksum_type, checksum)` per selected database catalog row (an empty checksum cell arrives as an empty string);
- `dorado_models`: a value channel holding the list of model names, possibly empty;
- `suffix`: the launch timestamp.

Outputs: `manifest`, the path of `db_manifest_<suffix>.tsv`.

Runs when: `--step databases`; the groups in `--databases` decide which rows arrive.

Gotchas:

- The manifest covers only the files downloaded in this launch; files already present under `databases_root` are dropped by `main.nf` before this sub-workflow starts and are not hashed again (see the skip rule in [databases](#databases-1)). Each `db_manifest_<timestamp>.tsv` therefore describes one launch, earlier manifests cover earlier downloads, and keeping all of them is what records which database snapshot the study used.
- When no row and no model is left, because none was selected or everything was already on disk, `collect()` receives nothing and no manifest is written.

### databases

File: `src/modules/databases.nf`

Six processes download, verify and record the references: four download the files of the database catalog, one downloads the dorado models and the last one joins the manifests of all downloads.

- DOWNLOAD_DATABASE_FILE (`cpu_low`, preprocessing image) downloads one file with `wget --tries 0 --retry-connrefused --waitretry=60 --continue` (the same options as the other archive and host downloads below), which retries network errors without limit, refused connections included, waits one more second after each failure up to 60 s and resumes the partial file on every retry, so a download of many hours survives an unstable server, while a 404 or another fatal error still stops the task; it then checks it against the database catalog checksum when there is one (`md5` or `sha256`; `none` skips the check, any other value stops the task) and writes a one-line manifest (kind, name, file, URL, size in bytes, our own sha256, checksum type). The file is published to `<databases_root>/<kind>/<name>/<file>`, keeping relative paths such as `taxonomy/names.dmp`.
- DOWNLOAD_KRAKEN2_TAR (`cpu_mid`) downloads a Kraken2 archive, checks its md5, extracts it into `<name>/`, deletes the archive and writes one manifest line per extracted file. Published to `<databases_root>/kraken2/<name>/`.
- DOWNLOAD_REFERENCE_TAR (`cpu_mid`) downloads the archive of CheckM2 or GTDB-Tk, checks it (`md5` or `sha256` of the archive, or `sha256_of_file` for one file after the extraction), extracts it without its top folder into `<name>/`, stops if the file named in the catalog is not there, deletes the archive and writes one manifest line per file. Published to `<databases_root>/<kind>/<name>/`.
- DOWNLOAD_HOST_INDEX (`cpu_high`) downloads the host genome as `<name>.fa.gz`, checks it, builds the minimap2 index with `minimap2 -x map-ont -d <name>.mmi` (MMI being minimap2's index format) and writes manifest lines for both files. Published to `<databases_root>/host/`.
- DOWNLOAD_DORADO_MODELS (`cpu_low`, dorado image) runs `dorado download --model <name> --models-directory .` for each model, checks that the model folder exists, and writes one manifest line per model with the folder size and a tree hash (the sha256 of the `sha256  path` lines of every file in the model folder, sorted by path). Published to `<databases_root>/dorado_models/`.
- DATABASE_MANIFEST (`cpu_low`) concatenates all manifest lines under a header (`kind`, `name`, `file`, `source`, `bytes`, `sha256`, `upstream_checksum`), sorts them and copies the result to `<databases_root>/db_manifest_<timestamp>.tsv`.

Inputs: one database catalog tuple per task for the four download processes; the model list for DOWNLOAD_DORADO_MODELS; the collected manifest files (staged under `manifests/`) and the timestamp for DATABASE_MANIFEST. Outputs: the database files (published, not consumed by any process) and one `*.manifest.tsv` per task.

Runs when: `--step databases`, through [DATABASES](#databases).

Gotchas:

- Manifests per process: tasks run in separate work folders and cannot append to a shared file, so each download writes its own small manifest, named with `task.index` so the names stay distinct once staged together, and only DATABASE_MANIFEST joins them. A failed download stops the launch (`errorStrategy = 'finish'`), so DATABASE_MANIFEST never runs and that launch writes no `db_manifest_<timestamp>.tsv`.
- Publishing with `move`: the databases are large (the core set is around 75 GB) and are only ever read from `<databases_root>`, so we move them out of `work/` instead of copying them, which would double the disk used. `move` is safe only for files that no other process reads, and the manifest files are read by DATABASE_MANIFEST; hence `saveAs` returns `null` for `*.manifest.tsv`, leaving them in `work/`. Outputs are declared as single files (path globs with `type: 'file'`), never as a folder, so publishing moves file by file into the database tree. The price is that `-resume` cannot reuse a finished download, since its outputs are no longer in `work/`, which is why `main.nf` checks the disk instead (next item).
- Skip rule: files already in `<databases_root>` are not downloaded again. Before any process starts, `main.nf` checks each selected row: for `host`, both `<name>.fa.gz` and `<name>.mmi` must exist; for a `kraken2_tar` archive (the PlusPF database), `hash.k2d`, `opts.k2d` and `taxo.k2d`; for every other kind, the file named in the database catalog; for a dorado model, its folder. What is present is dropped with the log line `Already in <databases_root>, not downloaded again: ...`, so a databases launch can be repeated after a failure, or to add one group, without fetching the large files twice. An existence check does not verify integrity, though; the sha256 in the manifest of the launch that downloaded the file does, and deleting a file is the way to force a new download.
- Open point: when a download fails, the downloads that finished in the same launch are still published (moved) to `<databases_root>`, although DATABASE_MANIFEST never runs. The next launch finds them on disk and skips them, so their sha256 ends up in no manifest. This follows from the code and the `finish` strategy; we have not tested it. Until the code handles it, deleting the files of a failed launch before relaunching, or hashing them by hand, keeps the record complete.
- The MGnify Kraken2 files have no upstream checksum (`checksum_type` is `none`), which leaves our sha256 in the manifest as the only fixed reference. UHGG v3.0 is a soft release (files on the EBI FTP server, a public file server, since 2026-09-30, README edited on 2026-10-21, no entry in the MGnify API, no announcement), so a later download that hashes differently should be treated as a different database version.
- DOWNLOAD_KRAKEN2_TAR always checks md5, whatever `checksum_type` says, because the Kraken2 index archives come with an `.md5` file. A `kraken2_tar` row therefore needs an md5 value.
- The `upstream_checksum` column records which upstream check was applied (`md5`, `sha256`, `none`, `md5_of_archive` for files extracted from a checked archive, `tree_sha256` for dorado models), not the upstream value itself; the values stay in the database catalog.
- The host index is built with `-x map-ont`. A minimap2 index fixes its k-mer size (the length of the short words of sequence it looks up) and window size, and Hostile passes no preset when it receives an `.mmi`, so the preset chosen here is the one host depletion uses. Building the index once in this step also keeps Hostile from building it at first use inside parallel tasks, where the builds would race and would fail on a read-only mount.
- `dorado download` always gets `--model`, because its default is to download all models.
- DOWNLOAD_HOST_INDEX ignores the database catalog's `file` column and saves the FASTA as `<name>.fa.gz`, so NCBI (the US National Center for Biotechnology Information) genomes whose URLs carry long accession names land as, for example, `cho-crigri-picrh-1.0.fa.gz`.
- Downloads need internet on the node that runs the task, which under the `slurm` profile is a compute node; on a cluster whose compute nodes have no outbound internet, the databases step runs with `-profile local` on a node that has it, as the rules of the cluster allow. `wget --continue` resumes only within wget's own retries, while a Nextflow relaunch starts the failed download in a new work folder, from zero; the files that finished are skipped by the existence check.

## Step 2: basecalling

### BASECALLING

File: `src/sub_workflows/BASECALLING.nf`

Runs BASECALL on each POD5 batch and DEMUX on each batch BAM.

Inputs: `pod5_batches`, one `tuple(chunk_id, [pod5 files])` per batch; `models_dir` (path); `basecall_model`, `basecall_mods`, `barcoding_kit`, `basecall_trim`, `qscore_thresh` and `gpu_devices` (values).

Outputs: `bam` (the per-barcode chunk BAMs, flattened) and `summary` (one summary table per batch). `main.nf` does not consume them, because the hand-off to preprocessing is the published folder.

Runs when: `--step basecalling`.

Gotchas:

- Basecalling can be launched several times for the same `run_id` with different subsets of POD5 files, for example when the disk only holds part of a flow cell at a time. Every launch adds chunk BAMs and summaries to `basecalling/`, and preprocessing merges everything it finds there; removing POD5 files from the staging folder does not remove the outputs of earlier launches. Batch names are checked for repeats only within one launch, so across launches a manual check is needed before each new part is staged (see the last item of [basecall](#basecall)).
- Batches let `-resume` restart only the unfinished batches after a failure or a job time limit (no automatic retries are configured), without relying on dorado's `--resume-from`, which inside Nextflow would need the partial BAM passed in by hand, since a retried task starts in a new work folder.

### basecall

File: `src/modules/basecall.nf`

Two processes, BASECALL and DEMUX, turn POD5 files into per-barcode BAMs. BASECALL (labels `gpu` and `dorado`) turns one batch of POD5 files into one BAM: it runs `dorado basecaller <models_dir>/<model> pod5/ --recursive` with the modified-base models, `--kit-name SQK-RBK114-24` (the rapid barcoding kit, whose short DNA tags, the barcodes, let up to 24 samples share a flow cell), `--trim all`, `--min-qscore 9` and `--device cuda:all`, writes the BAM to standard output and checks it with `samtools quickcheck -u`. The barcode of each read is assigned here, during basecalling.

DEMUX (labels `cpu_mid` and `dorado`) runs `dorado summary` on the batch BAM (`<chunk_id>_summary.tsv`) and `dorado demux --no-classify --output-dir demux/`, which sorts reads into files by the barcode already assigned. It then lists the BAMs dorado wrote, sorted, takes the label of each file from the name of the folder directly above it (`barcodeNN` or `unclassified`) and concatenates all files of each label with `samtools cat` into `<chunk_id>__<label>.bam`, under a header that keeps the lines of the first file without its `@RG` lines and adds the sorted, unique `@RG` lines of every file of that label, as [merge_dedup](#merge_dedup) does. It stops if `dorado demux` wrote no BAM, or if a folder name is neither `barcode` followed by digits nor `unclassified`.

Inputs:

- BASECALL: `tuple(chunk_id, pod5 files)`, staged as `pod5/<n>/<file>.pod5`; `models_dir`; the basecalling values.
- DEMUX: `tuple(chunk_id, bam)`.

Outputs:

- BASECALL: `bam`, `tuple(chunk_id, <chunk_id>.bam)`; not published.
- DEMUX: `bam`, the list of `<chunk_id>__*.bam`, published to `basecalling/bam/`; `summary`, `<chunk_id>_summary.tsv`, published to `basecalling/summaries/`.

Runs when: always within the basecalling step.

Gotchas:

- `stageAs: "pod5/?/*"` stages each POD5 file in its own numbered subfolder (`pod5/1/`, `pod5/2/`, and so on). The `pod5_pass` folder and the recovered folders can hold files with the same name, and staged side by side two such files would collide in the task folder. With numbered subfolders the names never meet, and `--recursive` makes dorado read them all.
- `--device cuda:all` is explicit because dorado's default (`auto`) falls back to the CPU when no GPU is visible. A container started without `--nv` would then basecall on the CPU, without any error, at a fraction of the speed; with an explicit CUDA device the task fails at once instead. `gpu_devices` can restrict the devices (`cuda:0,1`).
- The BAM goes to standard output instead of `--output-dir`; redirected to a file, dorado writes compressed BAM, and demultiplexing runs as a separate process. FASTQ output is not an option anyway, since dorado refuses `--emit-fastq` whenever modified-base models are loaded.
- `samtools quickcheck` checks the header and the end-of-file marker, catching a BAM cut short by a killed task before DEMUX reads it. `-u` is needed because dorado writes unaligned BAM, whose header has no `@SQ` lines (the reference sequences an aligned BAM declares); without `-u`, samtools 1.16.1 rejects every unaligned dorado BAM.
- The default model is HAC v6.1.0 (high accuracy) with `4mC_5mC@v1` and `6mA@v1`. SUP v5.2.0 (super accuracy, the slowest and most accurate tier; no SUP v6 exists) remains an option through `basecall_model`, at a higher GPU cost. Dorado 2.2.0 added HAC v6.1.0, together with a bacterial polishing model, for bacterial DNA with atypical modifications, and its batch-size table puts HAC v6.1.0 at about 6.7 times the speed of SUP v5.2.0 on an RTX A6000; one user also reported in dorado issue #1538 that the v6.0.0 models call bacterial 6mA better than v5.2.0. Dorado 2.2.0 also fixes GPU out-of-memory errors when HAC runs with modification models. Only one modified-base model per canonical base may be active, so `4mC_5mC` plus `6mA` is valid while `4mC_5mC` plus `5mC_5hmC` is not.
- Compute: measured on real data (one batch of 100 POD5 files, 5.85 GB, from an R10.4.1 rapid barcoding run), HAC v6.1.0 with both modification models basecalled 6.77 × 10^7 signal samples per second on one NVIDIA RTX 5090, about 17 s of GPU per GB of POD5, using 24.6 GB of GPU memory.
- Read-group IDs: dorado 2.2.0 changed the read-group ID (the `ID` of the `@RG` header lines) to follow ONT's output specification, and writes it as `<MinKNOW run ID>_<model>_<barcode>`, or `<MinKNOW run ID>_<model>` for unclassified reads. No step of the pipeline parses this ID: DEMUX takes the barcode from the folder that `dorado demux` writes, BARCODE_REPORT from the `barcode_arrangement` column of the summary, and MERGE_DEDUP copies the `@RG` lines whole.
- `--min-qscore 9` discards, during basecalling, reads whose mean quality is below Q9 (roughly one error in eight bases). They never reach the summary, the barcode report or the read accounting, which all start from reads at Q9 or above; the stricter Q10 filter comes later, in [filter_reads](#filter_reads).
- `--trim all` removes adapters, primers and barcodes. Dorado rewrites the MM/ML (modified-base) tags and the move table when it trims, so trimmed reads keep valid methylation calls.
- Double underscore: chunk BAMs are named `<chunk_id>__<label>.bam`. Chunk IDs come from MinKNOW file names full of single underscores (in the test, `barcode01_test_pass_barcode01_0`), so a double underscore is the only safe separator; preprocessing reads the barcode as the text after the last `__`, and `main.nf` picks the chunk BAMs up with `*__*.bam`.
- `dorado summary` runs per batch, on a BAM that comes straight from one basecaller run. With dorado 2.0.0, `summary` crashed (SIGABRT) on BAMs merged from several sources, and running it per batch keeps merged input away from it altogether. `ulimit -c 0` disables core dumps, so a crash cannot leave a multi-gigabyte core file in the work folder; a summary failure still stops the task (`set -euo pipefail`). Dorado 2.1.2 also fixed a bug in which the `barcode_arrangement` column always read `unclassified` (the release notes do not say which earlier versions were affected), and [barcode_report](#barcode_report) depends on that column.
- `--no-classify` reuses the barcode assigned by the basecaller (it cannot be combined with `--kit-name`) and implies no trimming, which is fine because the basecaller already trimmed. `dorado demux` requires `--output-dir` and no longer reads standard input (removed in dorado 2.0.0).
- The label comes from the folder directly above each BAM, never from text found anywhere in the path. `dorado demux` writes a nested layout, `demux/<experiment>/<sample>/<run>/bam_pass|bam_fail/<alias>/file.bam`, in which the experiment and sample names are free text typed in MinKNOW and could themselves contain `barcode07` or `unclassified`; only the last folder (the alias) names the barcode. The file list is sorted under `LC_ALL=C`, so the order of the files inside each chunk BAM does not depend on the file system.
- Combined `@RG` header in DEMUX: `samtools cat` alone keeps the header of the first file of each list, and when a batch spans two MinKNOW runs (for example the first loading and a reload of the same library), `dorado demux` writes the reads of the second run into a later file of the same barcode, with its own `@RG` line (the read-group line of the header). Without the combined header, that line was lost and the reads of the second run pointed to a read group that their barcode BAM did not declare, which [merge_dedup](#merge_dedup) could not recover. DEMUX therefore builds the header of each barcode from the `@RG` lines of all its files.
- Chunk IDs have to be unique, because the chunk BAMs of two batches with the same ID would overwrite each other when published (`overwrite: true`), losing reads without an error. An ID repeats when two batches start with files that share both the parent folder name and the file name, for example after staging two copies of the same MinKNOW folder. `main.nf` stops before basecalling when this happens within one launch. Open point: a collision across separate launches (staged basecalling, see [BASECALLING](#basecalling)) is not detected by the code. Until it is, a manual check on the source storage comes before each new part is staged: `find <folders of every part> -name '*.pod5' -printf '%f\n' | sort | uniq -d` prints every POD5 file name found more than once across the parts, and it should print nothing. A repeated file name collides only when the parent folder names match too, so the check errs on the safe side.

## Step 3: preprocessing

### PREPROCESSING

File: `src/sub_workflows/PREPROCESSING.nf`

Wires the preprocessing modules and does the barcode-to-sample join. In order: [barcode_report](#barcode_report) on all batch summaries; each chunk BAM keyed by its barcode label (the text after the last `__`); the samplesheet turned into `(barcode, sample_id)` pairs; BAMs and pairs combined by barcode; the result grouped by sample; then MERGE_DEDUP, CROSS_SAMPLE_DUPLICATES on all read-ID lists, READ_STATS on the raw BAM, HOST_DEPLETION (which returns a list of kept read IDs, not a BAM), FILTER_READS on the raw BAM joined by sample ID with that list, READ_STATS on the clean BAM, NANOPLOT on the clean BAMs that hold at least one read, and READ_ACCOUNTING over all metrics.

Inputs: `chunk_bams` (one path per chunk BAM), `summaries` (paths), `samples` (samplesheet rows as maps with `run_id`, `barcode`, `sample_id`), `expected_barcodes` (path), `host_index` (path), `deacon_index` (path, or an empty list when unused), `min_read_length`, `min_read_qscore`, `run_id` and `out_dir` (values). Each sample reaches MERGE_DEDUP as `tuple(sample_id, "barcode09,barcode10", [chunk BAMs sorted by name])`.

Outputs: `fastq`, `tuple(sample_id, fastq.gz)`, only for samples with at least one clean read; `bam`, `tuple(sample_id, clean.bam)`; `accounts`, the read accounting table.

Runs when: `--step preprocessing`. NANOPLOT runs only with `enable_nanoplot` (default `true`) and only for samples with at least one clean read; the unclassified bin becomes a sample (`<run_id>_unclassified`) only with `keep_unclassified` (default `false`).

Gotchas:

- Chunk BAMs are paired with samples by key (`combine(by: 0)` on the barcode), never by order, which gives every chunk BAM of a barcode the sample of that barcode. Barcodes missing from the samplesheet (unexpected barcodes and, by default, `unclassified`) find no partner and are dropped here; they are still counted by [barcode_report](#barcode_report).
- The reverse is caught at launch, but only as a warning: `main.nf` warns about every samplesheet barcode with no chunk BAM, and it stops only when no barcode of the run has one. When the missing barcode is the only one of its sample, that sample is absent from every later output, read accounting included, and appears only as `missing` in `barcode_counts.tsv`. The warning says the sample is left out even when the sample has other barcodes with BAMs; in that case only the missing barcode is left out, and the sample is merged from the others. Hence the warnings and `barcode_counts.tsv` should be read before profiling.
- BAM lists are sorted by file name before merging, so the record order, and with it which copy of a duplicated read survives, does not depend on the order in which tasks finished.
- Host depletion runs on the deduplicated BAM, before the length and quality filter. The host percentage is therefore a share of all reads of the sample, and the filter only acts on host-free reads.
- A sample with no read left after host depletion and the filter does not stop the launch: it keeps an empty clean BAM, gets no FASTQ and no NanoPlot report, and is left out of profiling (see [filter_reads](#filter_reads)).
- With `keep_unclassified`, the unclassified reads of the whole run go through host depletion like any other sample, which matters if they are ever stored or shared.

### barcode_report

File: `src/modules/barcode_report.nf`

We count the reads and bases each barcode received across all batches of the run, with their average quality, and compare that list with the barcodes the samplesheet says were loaded on the flow cell. *Technically:* an awk pass over every `*_summary.tsv`, joined with the expected barcodes, gives each barcode a status: `expected` (in the samplesheet, with reads), `missing` (in the samplesheet, no reads), `unexpected` (reads but not in the samplesheet) or `unclassified`. `pct_reads` is the barcode's share of all reads in the summaries, unclassified included (100 × barcode reads / all reads). There is no automatic threshold: an unexpected barcode with a visible share points to carryover from a previous library on the same flow cell or to misassignment, and the report is meant for inspection.

Inputs: `summaries` (all batch summaries, collected), `expected_barcodes` (path), `run_id` (value).

Outputs: `barcode_counts.tsv` and `barcode_counts_mqc.tsv` (the same table with a MultiQC header), published to `preprocessing/reports/`.

Runs when: always within the preprocessing step.

Gotchas:

- Column positions are read from the header of each file (`FNR == 1`), so summaries written by dorado versions with a different column order can be mixed.
- The barcode is the first match of `barcode` followed by digits inside `barcode_arrangement` (`SQK-RBK114-24_barcode10` gives `barcode10`); anything else counts as `unclassified`. If the column is missing (basecalling without `--kit-name`) or always says `unclassified` (the bug fixed in dorado 2.1.2), every read lands in `unclassified` instead of stopping the task, so a report with nothing but unclassified reads points back to the basecalling settings.
- `mean_qscore` is the arithmetic mean of the per-read mean quality scores on the Phred scale (Q = -10 log10 of the error probability, so Q10 is one error in ten bases). It serves to compare barcodes, and it is not an error rate.
- `join -e "0"` fills the missing side with `0`. Sample IDs must start with a letter, so a `0` in the sample column can only mean a barcode absent from the samplesheet. Both inputs are sorted under `LC_ALL=C` before the join.
- The report covers reads that passed `--min-qscore 9` during basecalling, since dorado never wrote the others.

### merge_dedup

File: `src/modules/merge_dedup.nf`

MERGE_DEDUP merges all chunk BAMs of one sample (every batch, every MinKNOW run of the library loading and every barcode mapped to the sample) into one BAM and removes duplicated reads. CROSS_SAMPLE_DUPLICATES lists read IDs that appear in more than one sample of the run.

Some reads appear twice because MinKNOW can write recovered copies of POD5 files (`pod5_recovered`) next to the originals, and dorado basecalls both copies. We keep the first copy of each read ID and drop the rest. *Technically:* keep-first deduplication on the read ID (the QNAME field), in name-sorted chunk order. The check that decides: the number of records kept must equal the number of unique read IDs, and any difference stops the task.

Inputs:

- MERGE_DEDUP: `tuple(sample_id, barcodes, [chunk BAMs])`, staged as `chunks/*`; `run_id`.
- CROSS_SAMPLE_DUPLICATES: all `<sample>_read_ids.txt` files of the run, collected.

Outputs:

- MERGE_DEDUP: `bam`, `tuple(sample_id, <sample>.raw.bam)`, published to `preprocessing/bam_raw/` only when `publish_raw_bam` is `true`; `read_ids`, the sorted unique read IDs; `metrics`, `<sample>.metrics_1_dedup.tsv` with `run_id`, `barcodes`, `basecalling_chunks`, `reads_merged` and `duplicates_removed`, published to `preprocessing/metrics/`.
- CROSS_SAMPLE_DUPLICATES: `cross_sample_duplicates.tsv` (`read_id`, comma-separated samples), published to `preprocessing/reports/`.

Runs when: always within the preprocessing step.

Gotchas:

- Combined `@RG` header before `samtools cat`: `samtools cat` takes the header of the first input only, while reads from other batches, or from a second MinKNOW run of the same library, can carry read-group IDs that the first header does not declare. That would leave the BAM inconsistent (read groups referenced but not defined) and would lose the basecall and modified-base model names that dorado writes into the `@RG` lines. We take the first header without its `@RG` lines, append the sorted, unique `@RG` lines of all inputs and pass the result with `samtools cat -h`. Other header lines (`@HD`, `@PG`) come from the first chunk only.
- Keep-first means the copy in the name-sorted first chunk survives. We assume both copies come from the same signal, so the choice should not change the sequence, but we have not verified this on real data. A related open question: dorado can split one read into child reads with new IDs, and if the children of two duplicated copies do not get identical IDs, they would escape deduplication.
- The rewrite only happens when duplicates exist; a sample without any keeps the merged BAM as it is. The rewrite streams SAM text (the plain-text form of BAM) through awk and back into BAM, which keeps every tag (MM/ML included), and awk holds only the duplicated IDs in memory.
- The count check catches an awk or samtools failure that would silently drop or double reads.
- Deduplication has to come before host depletion: `samtools view -N` matches every record whose name is in the keep list, so a duplicated read would be counted twice by the host count check, which would then fail (and FILTER_READS would write it twice).
- The raw BAM still contains host reads, so it is not published by default (`publish_raw_bam` is `false`); it remains in `work/` until the work folder is cleaned. `--publish_raw_bam true` keeps every read of each sample, host reads included, in one merged and deduplicated file, for analyses that need them, at the cost of a second copy, in content, of the chunk BAMs, and of one more set of files with human DNA to store and protect under the ethics approval of the study (see [host_depletion](#host_depletion) and [Data protection](../README.md#data-protection)). With `restrict_host_reads` (the default), MERGE_DEDUP runs with `umask 077`, so the raw BAM is readable by its owner only (see [nextflow](#nextflow)).
- CROSS_SAMPLE_DUPLICATES relies on each per-sample list being sorted under `LC_ALL=C` and already unique: `sort -m` merges the lists without sorting again, and `uniq -d` keeps the IDs found in two or more samples. We expect the table to hold only its header. A shared read ID means the same read reached two barcodes (for example, a duplicated read classified differently in two batches, which we have not seen), and the process reports it without removing anything. It compares samples within one run only.
- `grep -H` prints `file:read_id`, which awk splits on `:`; dorado read IDs are UUIDs (universally unique identifiers made of hexadecimal digits and hyphens) and contain no colon.

### read_stats

File: `src/modules/read_stats.nf`

We count each sample's reads and bases, with their mean length, N50 (the read length at which half of all bases sit in reads of that length or longer) and mean quality, twice: before host removal and after filtering. *Technically:* `seqkit stats --all --tabular` runs on the BAM converted to FASTQ on the fly, as `raw` on the deduplicated BAM and as `clean` on the filtered BAM, and the five values are taken from the seqkit table as metrics.

Inputs: `tuple(sample_id, bam)` and `stage` (`'2_raw'` or `'4_clean'`).

Outputs: `seqkit`, `<sample>.<raw|clean>.seqkit.tsv`, published to `preprocessing/read_stats/` and read by the MultiQC seqkit module; `metrics`, `<sample>.metrics_<stage>.tsv` (for example `S001.metrics_2_raw.tsv`), published to `preprocessing/metrics/`, with `raw_reads` or `clean_reads`, and the matching `_bases`, `_mean_length`, `_n50` and `_mean_qscore`.

Runs when: always within the preprocessing step, included twice under the aliases READ_STATS_RAW and READ_STATS_CLEAN.

Gotchas:

- The numeric prefix of `stage` orders the metrics files for [read_accounting](#read_accounting) and is dropped from metric names and labels (`raw_reads`, `S001.raw`).
- `--stdin-label <sample>.raw` and `<sample>.clean` make MultiQC show the two passes as separate rows.
- Columns are picked by header name, so a change in seqkit's column order does not shift values. `avg_len`, `N50` and `AvgQual` fall back to `NA` when absent; `num_seqs` and `sum_len` are assumed present.
- `mean_qscore` here is seqkit's `AvgQual`, computed from the FASTQ qualities, while [filter_reads](#filter_reads) uses dorado's `qs` tag (the mean read quality that dorado writes into each BAM record). The two are computed by different programs and need not agree, so they should be compared within a column, not across.
- `samtools fastq` pipes straight into seqkit, so no FASTQ is written to disk.

### host_depletion

File: `src/modules/host_depletion.nf`

We look for reads that come from the participant (human DNA in stool) by aligning every read to the human genome, and we remove every read that aligns. The reads we keep are then taken from the original BAM, so their methylation information stays intact. *Technically:* Hostile 2.0.2 in minimap2 mode against `human-t2t-hla-argos985.mmi`. That index holds the complete T2T-CHM13v2.0 human genome (T2T for telomere-to-telomere, a gap-free assembly) plus HLA (the human leukocyte antigen alleles), with the regions it shares with 985 bacterial genomes of FDA-ARGOS (a reference collection of microbial genomes from the US Food and Drug Administration) masked. A read counts as host when its primary alignment is mapped, with no threshold on MAPQ (mapping quality) or on the aligned fraction of the read. An optional second pass uses Deacon (a filter based on minimizers, the representative k-mers of a stretch of sequence) with the `panhuman-1` pangenome index. The kept read IDs are written to a keep list, and [filter_reads](#filter_reads) later takes those reads from the original BAM with `samtools view -N`. The rule that decides: any mapped primary alignment means removal.

Steps in the script: count the input reads (`samtools view -c -F 0x900`, which excludes secondary and supplementary records); write a temporary FASTQ with `samtools fastq -n -0`; run `hostile clean --fastq1 ... --aligner minimap2 --index <host_index> --threads ${task.cpus} --airplane --output hostile_out`, saving its JSON summary; check that Hostile read as many reads as the BAM holds; optionally run `deacon filter -d` (deplete mode) with the index as first argument on Hostile's clean FASTQ, saving its summary with `-s`; list the surviving read IDs with `seqkit seq --name --only-id`, sorted and deduplicated with `sort -u`, into `<sample>.keep_ids.txt`; count the records of the original BAM whose name is in that list (`samtools view -c -N`) and check that the count equals the IDs kept; write the metrics; delete the temporary files. No BAM is written here.

Inputs: `tuple(sample_id, bam)` (the deduplicated BAM), `host_index` (path) and `deacon_index` (path, or an empty list when the second pass is off).

Outputs: `keep_ids`, `tuple(sample_id, <sample>.keep_ids.txt)`, not published; `json`, `<sample>.hostile.json`, published to `preprocessing/host_depletion/` and read by the MultiQC hostile module; `deacon`, `<sample>.deacon.json`, an optional output that exists only when the Deacon pass runs, published to the same folder (MultiQC does not read it); `metrics`, `<sample>.metrics_3_host.tsv` with `host_index`, `host_reads_removed_hostile`, `host_reads_removed_deacon`, `host_pct` and `host_free_reads`, published to `preprocessing/metrics/`.

Runs when: always within the preprocessing step; the Deacon pass runs only when `host_deacon_name` (or `host_deacon_index`) is set.

Gotchas:

- Removal by kept read IDs: Hostile reads and writes FASTQ only, and its long-read command (minimap2 without `-y`, `samtools fastq` without `-T`) drops FASTQ comments and tags, so its output carries no MM/ML methylation tags. We use Hostile only to decide which reads to keep, and FILTER_READS then subsets the original BAM by read ID, which copies every kept record unchanged (MM/ML/MN tags and the `@RG` header with the model names). Hence `samtools fastq` is called without `-T`, keeping the temporary FASTQ small.
- A keep list, not a remove list: a truncated Hostile output then loses reads instead of leaking host reads into the clean data. The loss would show up as a higher `host_pct`, not as an error, because no check compares the kept IDs with Hostile's own `reads_out`.
- Count reconciliation: the input count (`-F 0x900`) must equal Hostile's `reads_in` (Hostile counts with `-F 2304`, the same flags), and the records of the original BAM whose name is in the keep list (`samtools view -c -N`) must equal the number of kept IDs, one record per kept ID, which is what FILTER_READS relies on. Either mismatch stops the task.
- `host_pct` is computed from counts, `100 * (reads_in - kept) / reads_in`, and covers both passes; Hostile's own `reads_removed_proportion` is rounded to 5 decimals. Reads removed by Deacon are Hostile's `reads_out` minus the kept IDs.
- `--threads ${task.cpus}` is always passed. Without it Hostile reads the CPU count of the node; above 32 CPUs it uses a fixed 22 minimap2 plus 9 compression threads, however many CPUs the node has, and at 32 or fewer it gives minimap2 about two thirds of the total. With `--threads` the same split applies to the number we pass.
- `--airplane` stops Hostile from trying to download an index, and `HOSTILE_CACHE_DIR` points to the task folder, so any cache it writes lands somewhere writable instead of the read-only image. The `.mmi` built in the databases step is passed directly, so Hostile never builds one.
- The Deacon pass is an option, off by default (`host_deacon_name` empty). A second pass with a pangenome index removes human reads that a single reference genome misses, at the cost of one more index to download, one more pass per sample and a specificity that is less well measured, since the published specificity figures for both Deacon and the ARGOS masking are partly in-sample estimates. `panhuman-1` adds human haplotype diversity from the Human Pangenome Reference Consortium, which matters most for participants whose ancestry the single T2T-CHM13 genome represents poorly, such as admixed populations. Whether a study needs this pass, and whether BAMs that still contain host reads may be kept at all, follows its ethics approval and data protection plan (see [Data protection](../README.md#data-protection)). Deacon's own summary (`<sample>.deacon.json`) is a declared optional output, published to `preprocessing/host_depletion/` whenever the Deacon pass runs; the removed count also reaches the metrics.
- The default Kraken2 database (UHGG) has no human taxon, so residual human reads after depletion cannot be measured at the profiling step with it.
- The temporary FASTQ files are deleted at the end of the task, but the deduplicated input BAM in `work/` still contains host reads until the work folder is cleaned. With `restrict_host_reads` (the default) this process runs with `umask 077`, so what it writes, the temporary FASTQ included, is readable by its owner only (see [nextflow](#nextflow)).
- Hostile with minimap2 and the human index peaked at 13 to 14 GB of RAM in its paper; `cpu_high` books 32 GB.

### filter_reads

File: `src/modules/filter_reads.nf`

Among the reads that host depletion kept, we keep those that are at least 1,000 bases long and whose average quality is Q10 or higher (about one error in ten bases). *Technically:* `samtools view -N <sample>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'` on the deduplicated raw BAM, where `-N` keeps only the read IDs in the keep list written by [host_depletion](#host_depletion) and `qs` is the per-read mean quality that dorado wrote as a tag. A read is kept only when it is in the list and both conditions hold (`min_read_length` and `min_read_qscore`, default 1000 and 10). The kept reads are written as a clean BAM and, when there is at least one, as a FASTQ.

Inputs: `tuple(sample_id, raw.bam, keep_ids.txt)` (the raw BAM of MERGE_DEDUP joined by sample ID with the keep list of HOST_DEPLETION), `min_read_length`, `min_read_qscore`.

Outputs: `bam`, `tuple(sample_id, <sample>.clean.bam, n_clean)`, where `n_clean` is the number of clean reads, taken from a shell variable of the task (`env('n_clean')`); the BAM is published to `preprocessing/bam_clean/`. `fastq`, `tuple(sample_id, <sample>.fastq.gz)`, an optional output published to `preprocessing/fastq_clean/`.

Runs when: always within the preprocessing step.

Gotchas:

- Host removal and filtering happen in one pass: the keep list and the length and quality expression go into the same `samtools view` call, which copies the selected records unchanged, so the MM/ML methylation tags and the `@RG` header survive. Since no intermediate host-free BAM is written, each sample needs one full-size BAM less in `work/`.
- One quality definition: the filter reads dorado's `qs` tag instead of recomputing quality from the FASTQ with another tool, so the threshold means the same thing for every read.
- The 1,000 bp minimum follows the long-read default of nf-core/taxprofiler.
- The clean BAM keeps MM/ML for later methylation analyses; the FASTQ (`samtools fastq -0`, no `-T`) has no tags and only feeds Kraken2 and sylph.
- A sample with no read left does not stop the launch. FILTER_READS writes the empty clean BAM, prints a `WARN` and writes no FASTQ; READ_STATS still counts the empty BAM, so the sample appears in `read_accounting.tsv` with `clean_reads` 0; NanoPlot skips it; and profiling leaves it out with a warning (see the sample manifest in [main](#main)). In other words, Kraken2 and sylph never receive an empty file, and the empty sample stays visible in the accounting instead of disappearing.
- We expect every dorado record to carry the `qs` tag; how this samtools expression treats a record without it was not tested.

### nanoplot

File: `src/modules/nanoplot.nf`

We draw each sample's read length and quality distributions as an interactive HTML report. *Technically:* NanoPlot runs on the clean BAM with `--ubam`, `--no_static` and `--tsv_stats`, producing `<sample>_NanoStats.txt` and `<sample>_NanoPlot-report.html`.

Inputs: `tuple(sample_id, clean.bam)`, only for clean BAMs with at least one read. Outputs: `stats` and `report`, published to `preprocessing/nanoplot/`.

Runs when: `enable_nanoplot` is `true` (the default), for every sample with at least one clean read.

Gotchas:

- `--ubam` reads the unaligned BAM directly, without a FASTQ conversion.
- `--no_static`: NanoPlot 1.48.0 needs python-kaleido 1.0 or later for static images, and kaleido 1.x requires a Chrome browser that our offline image does not have. The interactive HTML report does not need it.
- `--tsv_stats` writes NanoStats in tab-separated form, which the MultiQC nanostat module reads at the profiling step.
- No later process of the preprocessing step reads these files; profiling picks up NanoStats from the published folder, for the samples in the manifest.

### read_accounting

File: `src/modules/read_accounting.nf`

One table, one row per sample, follows each sample's reads through every step: how many were merged, how many duplicates were dropped, how many were host, how many passed the filter and, after profiling, how many Kraken2 classified. *Technically:* the long metrics files are pivoted into a wide table (`sample_id` plus one column per metric), columns in pipeline order, samples sorted, `NA` where a sample lacks a metric. The table should reconcile row by row: `reads_merged - duplicates_removed = raw_reads`; `raw_reads - host_reads_removed_hostile - host_reads_removed_deacon = host_free_reads`; `clean_reads` at most `host_free_reads`; `kraken2_reads = clean_reads`. A broken equality points to the step between the two columns.

Inputs: `metrics` (all metrics files, staged as `metrics/*`) and `out_dir` (value).

Outputs: `table`, `read_accounting.tsv`; `multiqc`, `read_accounting_mqc.tsv` (the same table with a MultiQC header), both published to `out_dir`.

Runs when: three times in the pipeline. Preprocessing writes `preprocessing/reports/`, profiling writes `profiling/reports/` (adding the Kraken2 columns), and study writes `study_<project_name>/reports/` across runs, where the `run_id` column becomes the batch variable.

Gotchas:

- `out_dir` comes in as an input value because the same module publishes to three places, and `publishDir` reads it from the inputs.
- Files are ordered by the part of the name after `.metrics_` and then by path, so metric columns appear in pipeline order (dedup, raw, host, clean, kraken2).
- Lines with fewer than three fields are skipped, and if the same sample and metric appear twice, the later file wins without a warning.
- The preprocessing table doubles as the sample manifest of profiling and study (see [main](#main)). It can serve that purpose because it is built from the metrics that the processes of the latest preprocessing launch emitted, not from the files in the published folder, so it lists exactly the samples of that launch.
- A sample with `clean_reads` 0 is not profiled, so in the profiling and study tables its Kraken2 columns read `NA`.
- The table is built from the per-sample metrics of each module (the Kraken2 columns come from the raw Kraken2 report), not from the taxpasta tables, because taxpasta drops unclassified reads and reads assigned above the chosen rank.

## Step 4: profiling

### PROFILING

File: `src/sub_workflows/PROFILING.nf`

Runs [kraken2](#kraken2) on each sample and [taxpasta](#taxpasta) over all Kraken2 reports; when sylph is enabled, runs SYLPH_PROFILE, SYLPH_TAX and SYLPH_MERGE; rebuilds the read accounting with the Kraken2 metrics (`profiling/reports/`); and runs [multiqc](#multiqc) over the preprocessing QC files, the Kraken2 reports, the sylph-tax profiles and the read accounting.

Inputs: `fastq`, `tuple(sample_id, fastq.gz)` with the sample ID taken from the file name, only for samples of the manifest with at least one clean read; `preprocessing_metrics` and `preprocessing_reports` (paths of the samples in the manifest, see [main](#main)); `kraken2_db` and `kraken2_taxonomy` (paths); `kraken2_confidence` and `kraken2_min_hit_groups` (values); `sylph_db` and `sylph_taxonomy_dir` (paths, or empty lists when sylph is off); `sylph_taxonomy` (value); `multiqc_config` (path); `out_dir` (value).

Outputs: `kreports` (Kraken2 reports) and `accounts` (read accounting table).

Runs when: `--step profiling`; the sylph branch only with `enable_sylph` (default `true`, `false` in the cell culture parameters).

Gotchas:

- Kraken2 and sylph read the same clean FASTQ and run independently. Kraken2 is the source of read counts; sylph is a cross-check and cannot give read counts for long reads.
- MultiQC runs only here, so the preprocessing QC (barcodes, seqkit, Hostile, NanoPlot) becomes visible in one report after profiling.
- Profiling counts reads against reference genomes only. The genomes rebuilt from the samples (MAGs) belong to the [mags step](#step-6-mags), and the functional profile to the [function step](#step-7-function).

### kraken2

File: `src/modules/kraken2.nf`

Kraken2 breaks each read into short overlapping words (k-mers) and looks them up in UHGG, a catalog of gut genomes; the read is assigned to the most specific taxon its words support, or left unclassified. *Technically:* Kraken2 2.17.2 against MGnify human-gut v3.0, the Kraken2 build of UHGG v3.0 (Unified Human Gastrointestinal Genome catalog, labeled with GTDB r232, the Genome Taxonomy Database release 232), with `--confidence 0.0` and `--minimum-hit-groups 2`, plus `--memory-mapping` when `kraken2_memory_mapping` is `true`. Confidence is the share of a read's non-ambiguous k-mers that fall in the assigned clade (a taxon together with everything below it), and 0.0 accepts any supported label; the minimum hit groups is the number of distinct groups of matching k-mers (overlapping k-mers that share a minimizer) needed before a read is called classified, and a higher value trades sensitivity for precision. The decision on what counts as present is made downstream in R: a species is kept with at least 0.05% of classified reads and at least 10 reads (never a 1% cut-off), and the raw tables are kept.

Inputs: `tuple(sample_id, fastq.gz)`, `kraken2_db` (path), `confidence`, `min_hit_groups` and `memory_mapping` (values).

Outputs: `kreport`, `<sample>.kreport` (reads per taxon at every rank); `reads`, `<sample>.kraken2.tsv.gz` (one line per read: classified or unclassified, read ID, taxon ID, read length); both published to `profiling/kraken2/`. `metrics`, `<sample>.metrics_5_kraken2.tsv` with `kraken2_reads`, `kraken2_classified`, `kraken2_unclassified`, `kraken2_classified_pct`, `kraken2_reads_at_species` and `kraken2_reads_at_family`, published to `profiling/metrics/`.

Runs when: always within the profiling step.

Gotchas:

- The input is decompressed to a plain FASTQ first. Kraken2's changelog lists, only under 2.18.0-RC1, a fix for classification hanging on compressed input in v2.17, and it has no section for 2.17.2, so we cannot tell whether our pinned 2.17.2 includes the fix. Decompressing costs one temporary file, deleted after the run, and takes the question off the table.
- We pin 2.17.2 and not the newer 2.18.0-RC1, a release candidate that also changes the hash-table cell sizes.
- Only columns 1 to 4 of the per-read output are kept. Column 5 (the list of k-mer hits) is very large for long reads, and columns 1 to 4 are enough to recount reads or sum bases per taxon later.
- Species counts are the reads assigned at rank S; in UHGG, species are the leaves of the tree, so direct and clade counts at S are the same. Family counts are clade counts at F, which include every read assigned at or below the family. The metrics sum clade counts over rows whose rank code is exactly `S` or `F`, so sub-ranks such as `S1` are not counted twice. `kraken2_classified` is the clade count of the root (taxon 1) and `kraken2_unclassified` the count of taxon 0.
- Memory: the `hash.k2d` of UHGG v3.0 is about 22 GB, and by default (`kraken2_memory_mapping` is `false`) Kraken2 loads it whole into RAM, so each task holds its own copy; the `kraken2` label (32 GB, one task at a time) keeps a single copy in memory.
- Memory mapping: with `kraken2_memory_mapping` set to `true`, Kraken2 runs with `--memory-mapping` and reads the database from disk instead of loading it. The operating system's page cache then keeps the parts already read, so on a local SSD (solid-state drive) with free RAM close to the size of the database, the samples after the first one run faster; with clearly less free RAM, the cache cannot hold the database and classification becomes much slower; and on network storage, where every read of the database crosses the network, it is best avoided. The changelog lists a fix for the `k2` wrapper dropping this option only under 2.18.0-RC1, which does not affect us because the module calls the classic `kraken2` wrapper.
- Kraken2 has low precision before filtering. On ONT data Portik 2022 measured a precision of 0.06, and Van Uffelen 2024 found a median species precision of 0.018, so the raw tables contain many false positives by design, and the filter belongs to the analysis, not to this module.
- `kraken2_confidence` stays at 0.0 unless a study calibrates it, which needs a mock community of known composition (for example ZymoBIOMICS D6331) and negative controls sequenced with the samples: a higher confidence removes false positives but also leaves more reads unclassified, and only known truth shows where the balance lies on ONT reads, because the published optima come from short-read simulations and do not transfer to them. The same controls measure the bleed-through of reads between barcodes (see [barcode_report](#barcode_report)).
- UHGG is the default for human stool because a gut-specific catalog classifies far more gut reads than a general database: the HumGut paper (Hiseni et al., 2021, Microbiome) reported that a UHGG-based Kraken2 database classified on average 86% of the reads of gut metagenomes against 44% for the standard Kraken2 database (2021 builds), although a higher classified fraction is not by itself a higher accuracy. The database catalog also holds UHGG v2.0.2, an option for continuity with results already produced with it, at the cost of GTDB r202-era names that do not join directly with sylph r232 or with v3.0 tables. The known issues of UHGG v3.0 (Blastocystis labeled as Archaea, MGYG placeholder names, that is MGnify genome accessions used as names when GTDB has none, the E. coli naming trap, no human taxon) affect interpretation, not this module, and are described in `docs/databases.md`.

### taxpasta

File: `src/modules/taxpasta.nf`

TAXPASTA_TABLES merges the Kraken2 reports of all samples into tables: a long table with counts at every rank (with name, rank and lineage); wide count tables at species, genus and family; relative tables in percent for the same three ranks; and a species table in BIOM format (Biological Observation Matrix, read by R packages such as mia). It runs in profiling (one run) and in study (all runs).

For each sample, we divide each species count by the number of reads that reached species level, so the species column adds up to 100; genus and family work the same way with their own totals. *Technically:* the denominator is the column total of the `--summarise-at` table at that rank, so reads left unclassified or assigned only above the rank (for example to a genus) are not in it. What to check by hand (the module does not test it): every sample column sums to 100 at each rank, within rounding at 6 decimals; a sample with no read at that rank gets zeros instead.

Inputs: `kreports` (all reports, staged as `kreports/*`), `taxonomy` (the Kraken2 taxonomy folder) and `out_dir` (value).

Outputs: `kraken2_all_ranks_counts_long.tsv`, `kraken2_<rank>_counts.tsv`, `kraken2_<rank>_relative_pct.tsv` and `kraken2_species_counts.biom` (all optional), plus `tables.log`, published to `<out_dir>` (`profiling/tables/` or `study_<project_name>/tables/`).

Runs when: always within the profiling and study steps.

Gotchas:

- taxpasta needs two or more samples: `taxpasta merge` refuses a single profile. With fewer than two reports the process writes a warning to `tables.log` and exits successfully without tables (the outputs are optional), so a one-sample run does not fail.
- Relative tables use the reads assigned at that rank as denominator. A species percentage is therefore not a percentage of all reads, and species and family percentages have different denominators, so they cannot be compared directly; the count tables and the [read_accounting](#read_accounting) table give the denominators.
- `--summarise-at` sums direct counts across each branch and ignores reads above the chosen rank, which equals Kraken2's clade count at F. The column totals of the family table should therefore match `kraken2_reads_at_family`, which makes a quick consistency check.
- taxpasta adds names and lineages from the database's own taxonomy (`names.dmp`, `nodes.dmp`), which is why study has to use the same database as profiling (see [main](#main)).
- The relative tables are computed by awk reading each count table twice: the first pass sums the sample columns, skipping the annotation columns (`taxonomy_id`, `name`, `rank`, `lineage`, `id_lineage`, `rank_lineage`), and the second divides by those sums with 6 decimals.
- The BIOM output is always wide and carries the taxonomy when `--taxonomy` is given.

### sylph

File: `src/modules/sylph.nf`

sylph compares each sample's reads with a large set of reference genomes and estimates which genomes are present and what share of the sample they explain, using a different method and a different reference set from Kraken2. *Technically:* sylph 1.0.0 `profile` against `gtdb-r232-c200-dbv2.syl2db` (containment ANI, average nucleotide identity, with a coverage correction; a genome is reported when its estimated ANI is 95% or more), then sylph-tax 1.9.2 `taxprof` maps genomes to GTDB r232 names, and `sylph-tax merge` builds two tables. The output is a taxonomic abundance (based on coverage) and a sequence abundance (percent of reads), with no read counts.

Three processes:

- SYLPH_PROFILE (`cpu_mid`): `sylph profile -d <db> -r <fastq> -t ${task.cpus}`; input `tuple(sample_id, fastq.gz)` and the database; output `tuple(sample_id, <sample>.sylph.tsv)`, published to `profiling/sylph/`.
- SYLPH_TAX (`cpu_low`): `sylph-tax --no-config --taxonomy-dir <dir> taxprof <profile> -t GTDB_r232`; input the profile, the taxonomy folder and the taxonomy name; output `<sample>.sylphmpa`, with its `#SampleID` line set to the sample ID, published to `profiling/sylph/`.
- SYLPH_MERGE (`cpu_low`): two `sylph-tax --no-config merge` calls, one per column (`relative_abundance` and `sequence_abundance`); input all `.sylphmpa` files and `out_dir`; output `sylph_taxonomic_abundance.tsv` and `sylph_sequence_abundance.tsv`, published to `<out_dir>` (reused by study).

Runs when: within the profiling step when `enable_sylph` is `true`; SYLPH_MERGE also within study.

Gotchas:

- No counts: sylph's `--estimate-read-count` works for short reads only, so sylph cannot be the primary count source. It serves to confirm Kraken2 species (concordance between two methods), not to replace them.
- sylph-tax runs offline with `--no-config --taxonomy-dir`: it reads the metadata file staged by the databases step (`gtdb_r232_metadata.tsv.gz`, md5 checked) instead of relying on a per-user configuration and a download at run time. `-t GTDB_r232` must match the database release.
- The code assumes that sylph-tax writes no `.sylphmpa` when sylph detected no genome above the ANI threshold (not verified). In that case the process writes a header-only file in the same layout and a `WARN`, so merge and MultiQC still see one file per sample. We have not tested how `sylph-tax merge` treats a header-only file.
- sylph-tax names its output `taxprof_<...>.sylphmpa`, which the process renames to `<sample>.sylphmpa`, the pattern MultiQC's sylphtax module recognizes; the raw sylph table has no MultiQC module.
- sylph writes the name of the reads file (for example `S001.fastq.gz`) as the sample name in the `#SampleID` line, the first line of each `.sylphmpa`. SYLPH_TAX replaces that name with the bare sample ID (the second field of the line, rewritten with awk), so the merged sylph tables use the same sample names as the Kraken2 and taxpasta tables, and joining them needs no renaming.
- We do not pass `-u`, which would scale the sequence abundance by the fraction of reads classified.
- sylph uses the same GTDB release as UHGG v3.0, so names join directly with Kraken2 except for known synonyms (the gut E. coli cluster is `ECMA0423 sp047199055` in UHGG v3.0, while GTDB r232 keeps both names), which the downstream join handles with a synonym table. The mouse-gut v1.0 Kraken2 database predates GTDB r232, so mouse Kraken2 names do not join directly with sylph r232.
- Profiling against the whole GTDB r232 database takes about 5 GB of RAM according to the sylph README, within the 16 GB of `cpu_mid`.

### multiqc

File: `src/modules/multiqc.nf`

Builds the MultiQC 1.35 report with `references/multiqc_config.yaml`: reads per barcode, read accounting, seqkit before and after filtering, NanoPlot (through the nanostat module), Hostile, Kraken2 and sylph-tax, in that order.

Inputs: `reports` (all QC files, staged as `inputs/*`) and `multiqc_config` (path). Outputs: `multiqc_report.html` and `multiqc_report_data/`, published to `profiling/multiqc/`.

Runs when: always within the profiling step.

Gotchas:

- The barcode and read accounting tables arrive as `*_mqc.tsv` custom content (a `#` header with `plot_type: 'table'`, an `id` and a description), and `report_section_order` puts them at the top.
- `extra_fn_clean_exts` strips `.kreport` and `.fastq.gz` from sample names, so sections line up by sample ID.
- The study step has no MultiQC report.

## Step 5: study

### STUDY

File: `src/sub_workflows/STUDY.nf`

Merges the per-run results of the runs listed in `--study_runs`: [taxpasta](#taxpasta) over all Kraken2 reports, [read_accounting](#read_accounting) over all metrics files and, when sylph is enabled, SYLPH_MERGE over all `.sylphmpa` files. Everything is published to `<results_root>/study_<project_name>/{tables,reports}`; the `design/` folder next to them is written by `main.nf`, not by this sub-workflow (see the study design check in [main](#main)).

Inputs: `kreports`, `sylph_mpa` and `metrics` (paths gathered by `main.nf` from each run's published folders, only for the samples in each run's manifest), `kraken2_taxonomy` (path) and `out_dir` (value). Outputs: `accounts` (the cross-run read accounting).

Runs when: `--step study`.

Gotchas:

- Sample names must be unique across runs; `main.nf` checks the Kraken2 report names before anything starts.
- Each run needs its preprocessing `read_accounting.tsv`, and files of samples not in it are ignored with a warning, as in profiling (see the sample manifest in [main](#main)). A study launch therefore reflects the latest preprocessing launch of each run, even if older files are still in the folders.
- The `run_id` column of the read accounting identifies the run of each sample, which the analysis treats as a block to model rather than to batch-correct (see `docs/downstream_analysis.md`). When each run is one flow cell, it is the flow-cell block; when the reloads of a flow cell have their own `run_id`, the flow cell needs a column of its own in the sample metadata. Whether the groups of the study can be told apart from the runs is shown, before any statistics, by `design/design_check.txt` (written only with `--samplesheet` and a `group` column).
- All runs must have been profiled against the same Kraken2 database, which is not checked (see [main](#main)).
- With `enable_sylph` on but no `.sylphmpa` found, `collect()` receives nothing and SYLPH_MERGE silently does not run.
- The step only reads published files and re-runs no tool on reads, so it is fast and can be repeated each time a run is added.

## Step 6: mags

### MAGS

File: `src/sub_workflows/MAGS.nf`

Rebuilds genomes from the clean reads of every run in `--study_runs` and measures them in every sample. The order is: [assembly](#assembly) of each sample and, with `enable_coassembly`, of all samples together; [map_reads](#map_reads) of every sample against the contigs; [binning](#binning) of the contigs; [mag_quality](#mag_quality) (CheckM2, one genome per species, RNA genes); [mag_taxonomy](#mag_taxonomy); [mag_abundance](#mag_abundance); and [mag_tables](#mag_tables).

Inputs: `fastq` (one `tuple(sample_id, fastq)` per sample), `pooled_fastq` (one `tuple('coassembly', [fastq, ...])`, or an empty channel), `settings` (a map with the thresholds, built by `main.nf` from the parameters), `checkm2_db` (the `.dmnd` file), `gtdbtk_db` (folder, or an empty list) and `out_dir` (value). Outputs: `genomes` (the MAG FASTA files) and `mags` (`mags.tsv`).

Runs when: `--step mags`. The step needs the preprocessing of each run and nothing from profiling, and it takes the samples from the same manifest as the other steps (see the sample manifest in [main](#main)).

Gotchas:

- All samples share one set of MAGs, built from every run at once and blind to the `group` column. A set built per group or per flow cell would measure each group against its own reference, and a difference in abundance could then come from the reference instead of from the microbiome.
- Adding a run changes the co-assembly, the bins and therefore the names of the MAGs, so the step is meant to run once, when all flow cells are preprocessed, and the abundance tables of two launches with different `--study_runs` cannot be joined by MAG name.
- When no bin reaches the quality thresholds, the step still writes `bins.tsv` and an empty `mags.tsv`, and the taxonomy and the abundance do not run. When no contig forms a bin at all, only the assembly outputs and the summaries are written.
- `coassembly` is reserved as the name of the pooled assembly, so a sample with that name stops the step.

### assembly

File: `src/modules/assembly.nf`

- ASSEMBLE (`cpu_high`, assembly image) joins overlapping reads into contigs with metaMDBG 1.4 in its Nanopore mode (`metaMDBG asm --in-ont`, the method published as nanoMDBG), drops contigs shorter than `assembly_min_contig_length` and renames the others to `<set>_c<number>`, where the set is the sample or `coassembly`. It writes the contigs, a table with the length, coverage and circularity of each one, and a one-line summary.
- CONTIG_CATALOGUE (`cpu_low`) joins the contigs of all single-sample assemblies in one file, with the headers `<sample>:<contig>` that SemiBin2 expects in its multi-sample mode. The co-assembly is left out of it.

Runs when: `--step mags`, one ASSEMBLE task per sample plus one for the pooled reads.

Gotchas:

- Each sample is assembled alone and all samples are also assembled together, because a species too shallow in every sample can still reach enough depth when they are pooled, while a species that is abundant in one person assembles better from that person alone, without the strains of the others in the way. Delgado and Andersson (2022) measured this on gene catalogues built from short reads: the combined approach represented 87.7% of the reads, against 83.9% and 84.7% for each approach alone. The cost is that a MAG from the co-assembly may be a mixture of strains of different people, and no single person need carry that exact genome. The duplicates between the two sources disappear in the dereplication, which keeps the best genome of each species, and `source_set` tells where it came from.
- Contigs are renamed because every assembly starts counting from `ctg0`, so the names would collide in the catalogue. The original name stays in `assembler_name`.
- metaMDBG expects accurate reads, R10.4 or later, and its polishing is part of the program, so no separate polisher runs after it (Sereika 2022 showed that R10.4 reads give near-finished genomes without short reads).
- *metaMDBG or myloasm:* We compared both on 1.4 Gb of a public human stool (ONT open data, HAC basecalling, one sample), with 4 CPU threads, and used as the answer key the 82 near-complete genomes that ONT's full-depth assembly of the same stool gave.

  | | metaMDBG 1.4 | myloasm 0.7.1 |
  |---|---|---|
  | Time and peak memory | 21 min, 1.7 GB | 20 min, 6.5 GB |
  | Contigs of 1 kb or more | 102 Mb | 184 Mb |
  | Reads aligned to the contigs | 69% | 79% |
  | Genomes with at least 80% of their length recovered (ANI of 98% or more) | 6 | 12 |
  | The same, counting only contigs with a reported coverage of 3x or more | 5 | 2 |
  | Mean length of the complete genes predicted | 761 bp | 657 bp |

  The advantage of myloasm comes from contigs covered by one or two reads, where the errors of a read are not corrected by the others. This shows in the genes: in the myloasm contigs their mean length was 522 bp at 1x and 906 bp at 5x or more, since an inserted or deleted base breaks the reading frame. Completeness, functional annotation and gene content depend on intact genes, and the memory of myloasm (6.9 times that of metaMDBG on average in its preprint) would not fit the co-assembly of a whole study in 30 GB. Hence we kept metaMDBG for both assemblies. The two programs report coverage in different ways, so the fifth row is only approximate, and this is one sample from one person, compared before the binning, so the number of finished MAGs of each assembler was not measured. metaFlye was left out for its memory (115 GB for 50 Gb of reads in the nanoMDBG paper, against 17 GB).

### map_reads

File: `src/modules/map_reads.nf`

MAP_READS (`cpu_mid`, assembly image) aligns the clean reads of one sample to one reference with `minimap2 -a -x <mag_map_preset> --secondary=no`, sorts the result into a BAM file and writes how many reads were mapped. It is used three times under different names: MAP_TO_CATALOGUE (the contigs of all single-sample assemblies), MAP_TO_COASSEMBLY and MAP_TO_MAGS.

Gotchas:

- Unmapped reads stay in the BAM on purpose, since CoverM needs them to compute the share of the sample that matches no MAG.
- `--secondary=no` keeps one primary alignment per read. In the catalogue, the same species assembled in several samples appears several times, and a read that fits all copies equally well goes to one of them at random, which is how the multi-sample mode of SemiBin2 expects its input.
- The BAM files stay in `work/` and are not published, because they are large and can be rebuilt from the FASTQ files and the contigs.

### binning

File: `src/modules/binning.nf`

BIN_CONTIGS (`cpu_high`, binning image) groups contigs into draft genomes with SemiBin2 2.6.2. Contigs of the same organism share two things: a similar composition (the frequency of short DNA words) and a coverage that rises and falls together across the samples. SemiBin2 trains a small neural network on the data themselves to combine both signals. *Technically:* `multi_easy_bin` on the catalogue and `single_easy_bin` on the co-assembly, each with the BAM files of all samples, `--sequencing-type long_read`, `--self-supervised` and a fixed `--random-seed`.

Gotchas:

- The binning image changes two lines of SemiBin2 2.6.2 to lower the memory of the training, without changing its result. In each round the program draws up to 4 million pairs of contigs and builds a table for each side of the pairs, in numbers of 8 bytes, and it keeps the tables of the previous round until the new ones are ready, so from the second round on five tables are in memory at once. With 18 samples (154 columns) this gives about 25 GB (4 million x 154 x 8 bytes x 5), and the original version was killed for lack of memory in the second round on a machine with 15 GB. The recipe (`containers/binning.def`) converts the tables to numbers of 4 bytes, which is the precision that the network receives in any case, and discards them at the end of each round, which brings the same calculation to about 7.4 GB (3 tables). In tests with 100,000 and 200,000 pairs, with and without coverage columns, the weights of the network were identical bit by bit after three rounds. The recipe stops if the two lines are not found, which is the sign to review it when the version of SemiBin2 changes.
- The two binning tasks do not overlap on a workstation with fewer than 32 threads, as each `cpu_high` task books 16 threads or all of them.
- The coverage of a contig in every sample is used in both modes, since Han (2025) compared the strategies on real data and found that binning with the coverage of several samples recovers more genomes than binning each sample alone, on long reads too, with a gain that grows with the number of samples.
- `--engine cpu` is fixed even on a machine with a GPU, because the arithmetic of a GPU can give slightly different weights and therefore different bins, and the training takes minutes on the CPU.
- Files are renamed from `SemiBin_<n>.fa` to `<set>.bin<n>.fa`, so the origin of each genome stays in its name.
- `HOME` points to the task folder, because SemiBin2 looks for a cache under the home directory, which may be read-only inside a container.

### mag_quality

File: `src/modules/mag_quality.nf`

- CHECKM2 (`cpu_high`, mag_quality image) estimates how complete and how contaminated each bin is, from the genes a genome of its kind should have. *Technically:* `checkm2 predict` 1.1.0 with its DIAMOND database version 3 and, by default, `--lowmem`.
- DEREPLICATE (`cpu_mid`) keeps the bins with at least `mag_min_completeness` and at most `mag_max_contamination`, groups those that belong to one species and keeps the best of each group. *Technically:* galah 0.8.0 with skani, at `mag_ani` (95%) average nucleotide identity, ranking the genomes by its default formula, which rewards completeness and penalizes contamination five times as much.
- RNA_GENES (`cpu_mid`) looks for the ribosomal RNA genes with barrnap 1.10.6 and for the transfer RNA genes with tRNAscan-SE 2.0.13, only in the bins that passed the thresholds. The MIMAG standard (Bowers 2017) asks for these genes before a genome can be called high quality.

Gotchas:

- MIMAG counts tRNAs by amino acid, not by gene, so we count how many of the 20 standard amino acids have at least one tRNA gene. Initiator methionine (`fMet`, `iMet`) counts as methionine, `Ile2` as isoleucine, and pseudogenes are not counted.
- barrnap runs with its bacterial models on every genome, since the domain is not known at this point and can stay unknown with `--enable_gtdbtk false`. A gut archaeon such as *Methanobrevibacter* may therefore miss an rRNA gene and stay in the `medium` class, which is worth checking by hand when it matters. tRNAscan-SE uses the general model (`-G`), which covers the three domains.
- barrnap 1.10.6 prints `1.10.5` as its own version, so the package version in `versions.txt` is the one to cite.
- A completeness of 50% and a contamination of 10% are the limits of a medium-quality genome in MIMAG, wide enough for a shallow dataset. `near_complete` and `quality_class` let the analysis be stricter without running the step again.

### mag_taxonomy

File: `src/modules/mag_taxonomy.nf`

GTDBTK_CLASSIFY (`gtdbtk` label and image) names each MAG in the taxonomy of GTDB, the same one behind the Kraken2 and sylph tables. Each genome is first compared with one reference genome of every known species, and the ones without a match at 95% identity are placed in the tree of bacteria or archaea by their marker genes. *Technically:* `gtdbtk classify_wf` 2.9.0 with the release 232 package, and the tables of bacteria and archaea are joined into `gtdbtk_summary.tsv`.

Gotchas:

- GTDB-Tk used to need about 140 GB of memory for bacteria, which kept it out of our plans. Version 2.9.0 replaced the placement program with gplace, which splits the tree into pieces that fit in the memory given by `--gplace_max_memory`, with the same result according to its documentation. We pass `gtdbtk_memory` to it. The comparison with the reference genomes comes before the placement and is not controlled by that option: the GTDB-Tk documentation reports about 15 GB for up to 50 genomes and 40 to 50 GB above that. Hence the MAGs are classified in batches of 50, one after the other, which does not change the result because each genome is classified on its own, and a study with more than 50 MAGs still fits in a workstation with 30 GB.
- We have not run this module with its real reference yet, only its options and its stub, so the memory and the time on a workstation are still to be measured.
- `enable_gtdbtk false` skips the module without changing any other table. Since a workflow relaunched with `-resume` reuses the finished tasks, the taxonomy can be added afterwards.

### mag_abundance

File: `src/modules/mag_abundance.nf`

- MAG_REFERENCE (`cpu_low`) joins the MAGs in one file, so the reads of each sample are aligned against all genomes at once and each read goes to the one it fits best.
- COVERM (`cpu_low`, assembly image) counts, for each sample, the reads of each MAG, its relative abundance, its mean coverage and the fraction of its bases covered. *Technically:* `coverm genome` 0.8.0 on the BAM file, with `--min-read-percent-identity`, `--min-read-aligned-percent` and `--min-covered-fraction 0`.

Gotchas:

- The identity filter matters more than the aligner settings. A read from a species without a MAG still aligns to the closest relative it finds, with many mismatches, and without a filter it would be counted there. We measured this on public human stool reads (ONT `zymo_fecal_2025.05`, R10.4.1, HAC, filtered at 1,000 bp and Q10): 100,000 reads aligned to 82 near-complete genomes of the same sample gave one group of alignments around 97 to 99% identity and another spread between 75 and 85%, with the fewest alignments between 85 and 89%, both for reads above Q20 and for reads below it. Hence the default of 90%, just above that valley and also the lowest accuracy that the Q10 filter lets through.
- With that filter, `lr:hq` and `map-ont` counted almost the same reads (334 and 339 out of 10,000 against six genomes). Without it, the counts were 626 and 894, that is, most of what `map-ont` adds falls below 90%.
- CoverM zeroes by default every genome with less than 10% of its bases covered. We turn that off (`--min-covered-fraction 0`) and publish the covered fraction as a table, so the presence rule is chosen in the analysis and can be reported.

### mag_tables

Files: `src/modules/mag_tables.nf`, `src/bin/mag_tables.py`

MAG_TABLES (`cpu_low`, mag_quality image) joins the outputs above into the tables described in [`outputs.md`](outputs.md#mag-outputs). The logic is a Python script that uses only the standard library, in `src/bin/`, a folder that Nextflow adds to the `PATH` of every task.

Gotchas:

- The process has no stub, so the stub test runs the real script on the placeholder files written by the other stubs.
- `quality_class` follows MIMAG: a genome with more than 90% completeness and less than 5% contamination but without the RNA genes is `medium`, and `near_complete` still marks it.

## Step 7: function

### FUNCTION

File: `src/sub_workflows/FUNCTION.nf`

Predicts the genes of every contig assembled by the mags step, inside and outside the MAGs, annotates them with KEGG orthologs (KOs), searches the genes of interest when they are given, and measures each gene in each sample. The order is: [genes](#genes) (prediction and clustering), [ko_annotation](#ko_annotation), [target_genes](#target_genes), [map_reads](#map_reads) of every sample against all contigs, [gene_abundance](#gene_abundance) and [function_tables](#function_tables).

Runs when: `--step function`, after `--step mags` with the same `--study_runs` and `--project_name`. It stops when the contigs of a sample are missing.

Gotchas:

- The genes come from the contigs and not from the reads, because a gene call on a single read breaks at every inserted or deleted base, while a contig averages the errors of the reads that cover it. The cost is that a gene too shallow to be assembled in any sample is not in the tables, even when a few reads carry it. DIAMOND on the reads with its frameshift option (`-F 15`) would find those, with more false matches and a longer search, and stays as an alternative for a question about rare genes.
- HUMAnN, the usual program for functional profiles, was not used because it has no documented support for long reads.
- All contigs enter the reference, and not only those in MAGs, since the genes of species without a MAG are part of the community too. The column `mag` of `genes.tsv.gz` allows the restriction afterwards.

### genes

File: `src/modules/genes.nf`

- PREDICT_GENES (`cpu_mid`, function image) finds the protein-coding genes of each assembly with pyrodigal 3.7.1, which runs the algorithm of Prodigal, in the mode for mixtures of organisms (`-p meta`).
- CLUSTER_PROTEINS (`cpu_high`) groups nearly identical proteins, so that a gene assembled in ten samples is annotated once. *Technically:* `mmseqs easy-linclust` (MMseqs2 18) at 95% identity, with the shorter protein aligned over at least 80% of the longer one (`--cov-mode 1`).

Gotchas:

- The clusters only save annotation time, since every gene keeps its own position and coverage and receives the KO of the protein that represents its cluster.

### ko_annotation

File: `src/modules/ko_annotation.nf`

ANNOTATE_KO (`cpu_high`, function image) compares each protein with a profile of every KO, that is, a statistical model of which amino acids are expected at each position of that family, and accepts the KO when the score passes the threshold calculated for that family. *Technically:* KofamScan 1.3.0 with the KOfam release named in `kofam_db_name` and its own adaptive thresholds (Aramaki 2020), in blocks of `kofam_proteins_per_task` proteins.

Gotchas:

- The threshold differs between families because families differ in length and in how much they vary, so one e-value for all of them would accept wrong hits in some and lose true ones in others.
- When a protein passes the threshold of more than one KO, the one with the highest score enters the tables and the others stay in `other_kos`, so a gene is never counted twice.
- eggNOG-mapper annotates more genes, but its database is larger and mixes several vocabularies, while gut-brain modules and gut metabolic modules are written in KOs.
- Academic users may use the KEGG website freely, and non-academic use of KEGG requires a commercial license, according to its legal page (https://www.kegg.jp/kegg/legal.html), which does not mention KOfam by name.
- We have not run this module with the real KOfam yet, only with a small set of profiles built for the test (see [`tests/README.md`](../tests/README.md)).

### target_genes

File: `src/modules/target_genes.nf`

SEARCH_TARGETS (`cpu_mid`, function image) compares the predicted proteins with the sequences given in `--target_proteins` (DIAMOND 2.2.8, `blastp --very-sensitive`) and keeps the best match of each protein with at least `target_min_identity` identity, over at least `target_min_coverage` of both sequences. The genes of interest can also be given as KOs in `--target_kos`, which needs no search, since the KOs are already annotated.

Gotchas:

- 50% identity over 80% of the length is a working value and not a rule: it usually keeps proteins of the same family, but the function can change above it and stay the same below it. A target with close relatives that do another job needs a higher value, chosen for that protein. The identity of each match is in `target_genes.tsv`, so a stricter cut can be applied without running the step again.
- When a KO exists for the target, `--target_kos` is the safer route, because its threshold was calculated for that family.

### gene_abundance

File: `src/modules/gene_abundance.nf`

- GENE_REFERENCE (`cpu_low`, assembly image) joins the contigs of every assembly in one file, and MAP_TO_CONTIGS aligns the reads of each sample to it.
- GENE_COVERAGE (`cpu_low`, function image) counts, for each gene, the reads that overlap it and the bases they cover, after dropping the alignments with less than `gene_min_read_identity` identity. *Technically:* `samtools view -e '[de] <= 0.10'`, `bedtools intersect -sorted -wo` and a sum in awk.

Gotchas:

- Bases are used and not only reads, because a long read may cover ten genes entirely or touch one by its tip, and both would count as one read.
- The same gene can be present several times in the reference, once for each assembly that recovered it. Each read goes to one copy, and the tables add all the copies with the same KO, so the sum is not affected.
- `samtools bedcov` gives the same numbers, but took 38 seconds for 118,000 genes where this route took 2.4.

### function_tables

Files: `src/modules/function_tables.nf`, `src/bin/function_tables.py`

FUNCTION_TABLES (`cpu_mid`, function image) joins the genes, the KOs, the targets and the coverage into the tables described in [`outputs.md`](outputs.md#function-outputs).

Gotchas:

- *Copies per genome:* The depth of each KO is divided by the median depth of 16 ribosomal proteins found once in nearly every bacterium and archaeon, the set that Hug (2016) used to build the tree of life. The median resists one protein that was missed or doubled. In a test with 60,000 and 40,000 reads of a public human stool, the 16 proteins gave between 0.76 and 1.26 copies per genome, where 1 is expected, and other genes that are usually single gave 0.45 to 1.26, so with few reads a difference below about twofold between two samples may be noise.
- The proteins are found by their names in the KO list, not by fixed identifiers, and the step stops when fewer than half of them are in the list.
- The table of KOs per sample is the input that module tools expect, and gut-brain modules (Valles-Colomer 2019) are calculated from it in R, outside the pipeline, since they are a choice of the analysis (see [`downstream_analysis.md`](downstream_analysis.md#function-tables)).

## Step 8: methylation

### METHYLATION

File: `src/sub_workflows/METHYLATION.nf`

Turns the methylation tags that basecalling wrote on each read into tables per genome and per sample. The reads of each sample are aligned to all MAGs, one confidence threshold is chosen for the study, the methylated motifs of each MAG are searched with the reads of all samples together, and each motif is then measured in each sample.

Runs when: `--step methylation`, after `--step mags` with the same `--study_runs` and `--project_name`. It reads `bam_clean/*.clean.bam`, because the FASTQ files have no tags.

Gotchas:

- The motifs are searched with all samples together and measured sample by sample, in the same way as the MAGs, because a list of motifs made for each sample would confuse a motif that is absent with a motif that was not covered.
- A difference in the methylation of one motif between groups usually means that different strains live in them, each with its own enzymes, and not that one bacterium was regulated differently. The table shows the difference, and separating the two explanations needs the genes of the methyltransferases.

### methylation

Files: `src/modules/methylation.nf`, `src/bin/methylation_tables.py`

- ALIGN_MODBAM (`cpu_mid`, methylation image) aligns the reads of one sample to the MAGs carrying the tags `MM`, `ML` and `MN` along, drops the alignments with less than `mag_min_read_identity` identity, and measures the confidence below which the worst `methylation_filter_percentile` percent of the calls fall. *Technically:* `samtools fastq -T`, `minimap2 -y` and `modkit modbam sample-probs` (modkit 0.6.4).
- COMMON_THRESHOLDS (`cpu_low`) takes the median of the samples for each base.
- FIND_MOTIFS (`cpu_mid`) joins the reads of all samples on one MAG, counts the modified and unmodified readings of each position (`modkit pileup`) and searches for the short sequences that explain the methylated ones (`modkit motif search`).
- MOTIF_CALLS (`cpu_mid`) counts the readings of one sample at the positions of the motifs.
- METHYLATION_TABLES (`cpu_low`) writes the tables described in [`outputs.md`](outputs.md#methylation-outputs).

Gotchas:

- The same confidence threshold is applied to all samples on purpose, because by default modkit estimates a threshold for each file, so a sample with worse signal would keep less confident calls than the others, and its methylation would not be comparable. `call_thresholds.tsv` keeps the value of each sample, where a sample far from the median deserves attention.
- `modkit pileup` refuses `--include-bed` without `--modified-bases`, so the modifications are read from the tags of the first 200 reads instead of being written in the code, and a study basecalled with other models works too.
- The motif search of modkit has two phases, a first one that refines the most evident patterns and a second one that tries every short seed, and the second is off by default here (`--skip-search`, turned on by `motif_exhaustive_search`). On a public genome of 2.8 Mb with 8x of coverage, the first phase found four motifs in about 1.5 minutes with 2 threads, while with the second phase the search had not ended after 20 minutes with 3 threads. The price, stated by modkit itself, is less sensitivity, so a rare motif may be missed. A time limit (`--search-timeout`) was not used because the result would then depend on the speed of the machine.
- COMMON_THRESHOLDS and METHYLATION_TABLES have no stub, so the stub test runs their real code.
- The coverage threshold counts the readings of all samples together, so a species at 1% of the DNA needs several samples to reach 5 readings per position, and the motifs, like the MAGs, describe the dominant species.

## Open points found while writing these notes

Reading the code against its intended behaviour turned up four loose ends that the code does not handle yet, each described in the section of the file where it arises and gathered here so that none is lost.

- Chunk IDs that collide across separate basecalling launches are not detected, and the later batch would overwrite the earlier one's BAMs; within one launch the code stops ([basecall](#basecall)).
- Database files that finished downloading in a launch where another download failed are skipped by the next launch and end up in no manifest ([databases](#databases-1)).
- The warning for a samplesheet barcode without BAMs says the sample is left out even when the sample is still merged from its other barcodes ([PREPROCESSING](#preprocessing)).
- The study step does not check that all runs were profiled against the same Kraken2 database ([main](#main), [STUDY](#study)).
