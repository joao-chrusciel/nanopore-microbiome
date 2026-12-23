# Changelog

All notable changes to this pipeline are recorded here. The format follows [Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/) and versions follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- `mags` step (`--step mags`), which rebuilds draft genomes (MAGs, metagenome-assembled genomes) from the clean reads of the runs in `--study_runs`: assembly of each sample and of all samples together (metaMDBG), multi-sample binning (SemiBin2), completeness and contamination (CheckM2) with the quality classes of the MIMAG standard, one genome per species (galah), GTDB r232 taxonomy (GTDB-Tk) and tables of read counts, relative abundance, mean coverage and covered fraction of each genome in each sample (CoverM). Parameter files for human and mouse stool, four images (`assembly`, `binning`, `mag_quality`, `gtdbtk`) and the database groups `checkm2` and `gtdbtk`, which are downloaded only when named in `--databases`, come with it.
- `function` step (`--step function`), which predicts the genes of the contigs assembled by the mags step (pyrodigal), names them with KEGG orthologs (KofamScan with KOfam) and measures them in each sample, in read counts and in copies per genome, with separate tables for the genes of interest given with `--target_proteins` or `--target_kos`. New image `function` and database group `kofam`.
- `methylation` step (`--step methylation`), which finds the methylated DNA motifs of each MAG with modkit and measures each motif in each sample, from the tags written by basecalling. New image `methylation`.
- Optional `group` column in the samplesheet, and a `design/` folder in the study output with the sample table (`samples.tsv`), the number of samples of each group in each run (`design_table.tsv`) and a design check (`design_check.txt`) that warns when the group of the samples could be confounded with the run they were sequenced in, so flow cells with different designs can be merged and the confounding is visible before the statistics.
- `kraken2_memory_mapping` (default `false`) runs Kraken2 with `--memory-mapping`, reading the database from disk instead of loading it into RAM, for machines with less free RAM than the database.
- `slurm` profile for clusters with the Slurm scheduler, which submits each task as a Slurm job, with the partition, the extra `sbatch` options and the GPU request set by `slurm_queue`, `slurm_gpu_queue`, `slurm_options` and `slurm_gpu_options`.
- `restrict_host_reads` (default `true`) applies `umask 077` to the four processes that write files from reads before host depletion in every profile, so those files can be read by their owner only.
- `tests/README.md` records what the stub test covers, the situations tested by hand and the checks made on real data.

### Changed

- Dorado 2.2.0 (was 2.1.2), and HAC v6.1.0 (`dna_r10.4.1_e8.2_400bps_hac@v6.1.0`, was SUP v5.2.0) as the default basecalling model in `src/nextflow.config` and in every `basecalling.yaml` and `databases.yaml`, with the same `4mC_5mC@v1` and `6mA@v1` modification models.
- Nextflow 26.10.7 or later is required (`nextflowVersion = '!>=26.10.7'`, was 24.10.0), since the code was adapted to and tested on Nextflow 26.10 only, and `nextflow lint` runs with the installed Nextflow instead of a pinned `NXF_VER=25.04.6`. A run on a release other than the tested 26.10.7 and 26.10.8 starts with a warning that shows how to run the tested release with `NXF_VER=26.10.7`.
- The labels `dorado`, `preprocessing`, `profiling` and `multiqc` build the image path from `images_dir`, and the label `kraken2` takes its memory from `kraken2_memory`, inside closures that Nextflow runs when each task starts, so both parameters can now be set in a profile too, and not only on the command line or in a `-params-file`.
- The README follows the layout of a general-purpose tool (description, requirements, installation, usage with any study design, profiles, outputs, main parameters, testing, compute resources, reproducibility and data protection), and the documents describe the pipeline for any study, without the flow cells, design, decisions or computing server of the study it was first written for. `docs/downstream_analysis.md` became a generic guide to the tables in R, with the run as a batch term.
- Labels in the documents end with a colon instead of a period, and labels, headings and table headers phrased as questions became plain nouns.
- `references/samplesheet_template.csv` shows two runs with repeated barcode numbers and the optional `group` column, and the error messages give generic run names as examples.

### Removed

- The `atria` profile and `docs/atria.md`, written for one institutional GPU server, replaced by the generic `slurm` profile.

### Fixed

- On/off parameters set to `false` on the command line (`--enable_sylph false`, `--enable_nanoplot false`, `--publish_raw_bam false`, `--restrict_host_reads false`, `--keep_unclassified false`, `--kraken2_memory_mapping false`) were read as true under the strict syntax parser, the default in Nextflow 26.10, which delivers them as text. They are now converted before use. Values set in a parameter file were read correctly.
- The pipeline stopped at parse time under the strict syntax parser, the default in Nextflow 26.10 (`No such variable: name` in `databases.nf`, although `nextflow lint` passed). The four `publishDir` paths built from process inputs (DOWNLOAD_DATABASE_FILE, READ_ACCOUNTING, TAXPASTA_TABLES, SYLPH_MERGE) are now closures, and the stub runs of the five steps publish the same files under the strict and the older parser on Nextflow 26.10.7.
- The build arguments in `containers/versions.txt` are written without quotes, because Apptainer 1.6.0 reads `--build-arg-file` literally and kept the quotes inside each value, so the build of `dorado.sif` stopped at `invalid reference format` on the Debian digest.
- DEMUX dropped the `@RG` line of the second MinKNOW run in a batch that spans two runs, because `samtools cat` keeps only the header of the first file of each barcode, so the reads of that run pointed to a read group that their barcode BAM did not declare. DEMUX now builds each header from the `@RG` lines of all files of the barcode, as MERGE_DEDUP does.
- A `results_root` set in a config file given with `-c` moved the results but left the Nextflow trace, report and timeline in the default folder without any notice, because Nextflow builds those paths while it reads `src/nextflow.config`, before that file. The run now starts with a warning that names both folders, and the README and `docs/parameters.md` say to give `results_root` on the command line or in the `-params-file`.
- The downloads of the databases step gave up after five tries and, as `wget` does by default, never retried a refused connection, so a server that refuses connections now and then, as the EBI server of UHGG v3.0 did, stopped the 22 GB `hash.k2d` partway, and the relaunch started it again from zero. The three download processes now run `wget` with `--tries 0 --retry-connrefused --waitretry=60`, retrying network errors without limit and resuming the partial file, while errors such as 404 still stop the task.

## [0.1.0] - 2026-10-26

### Added

- Five-step Nextflow DSL2 pipeline (`--step databases | basecalling | preprocessing | profiling | study`) for Oxford Nanopore shotgun metagenomics, from POD5 files to species, genus and family count tables.
- Basecalling with Dorado 2.1.2 in batches of POD5 files, with modified base models and per-barcode demultiplexing.
- Preprocessing: reads per barcode report with a carryover check, merging of batches and MinKNOW runs per sample, deduplication by read ID, host depletion with Hostile (optional Deacon second pass) that keeps the methylation tags, length and quality filter, read statistics and a read accounting table.
- Profiling: Kraken2 with the MGnify human gut catalog v3.0 as the source of read counts, taxpasta count and relative abundance tables, sylph with GTDB r232 as an independent check, and a MultiQC report.
- Study step that merges the tables of several flow cells, keeping the run as the batch column.
- Database step with a catalog of download URLs and, where the provider publishes one, an upstream checksum checked after the download; files already in the databases folder are not downloaded again, and a launch that downloads files writes a manifest with the size and SHA-256 of each file it downloaded.
- Four Apptainer definitions (`dorado`, `preprocessing`, `profiling`, `multiqc`) with pinned versions in `containers/versions.txt`.
- Parameter files for human stool, mouse stool and cell culture; profiles for Atria, a local machine and stub tests.
- Documentation following The Turing Way: README, specification, pipeline notes, databases, parameters, outputs, Atria guide, downstream analysis plan, methods glossary and references.
