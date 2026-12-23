# References

This file lists the software, reference databases and published evidence behind nanopore-microbiome v0.1.0, a pipeline that takes Oxford Nanopore Technologies (ONT) sequencing runs of stool or cell-culture samples from raw signal files (POD5, the format the sequencer writes) to species and family count tables. It has two kinds of reader in mind: someone writing the Methods section of a paper, who needs the citation and the exact version, and someone reviewing a design choice, who needs to know which study the choice rests on. The reasoning behind each choice is written in [`specification.md`](specification.md) and [`pipeline_notes.md`](pipeline_notes.md), with database choices and their known issues in [`databases.md`](databases.md) and the R statistics in [`downstream_analysis.md`](downstream_analysis.md); here we keep the source, the version and a short note on what we use it for.

## Layout of this file

Each entry gives the citation (authors, year, title, journal, volume and pages or article number), the DOI (digital object identifier, a permanent link to the publication) or a URL when there is no publication, the version the pipeline uses, and a short note on its role. When a paper has more than ten authors, the list stops after the sixth name, followed by "et al.". Software versions come from [`containers/versions.txt`](../containers/versions.txt), which is passed to `apptainer build`, and parameter defaults from [`src/nextflow.config`](../src/nextflow.config). The packages those tools pull in are resolved only when an image is built and are then listed inside the image (see [Bioconda and the micromamba base image](#bioconda-and-the-micromamba-base-image)), so the exact software of a run is the built `.sif` file, not `versions.txt` alone. Database versions come from [`references/database_catalog.tsv`](../references/database_catalog.tsv), and each launch of the `databases` step records the files it downloaded in a `db_manifest_<timestamp>.tsv` in `databases_root` (size in bytes and sha256 checksum of every file; for dorado models, the folder size and one checksum of the whole folder). A file already in `databases_root` is not downloaded again (the log prints "Already in <databases_root>, not downloaded again:" followed by the file), so each manifest covers only the downloads of its own launch, and the snapshot of a database sits in the manifest of the launch that downloaded it. That presence check does not verify the file; the sha256 in the earlier manifest does. A launch that fails writes no manifest at all, so the files it finished before failing stay in `databases_root` with no record, and we either delete them, so that the next launch downloads and records them, or hash them by hand (this follows from our reading of the code and has not been tested, see [`databases.md`](databases.md#the-manifest)). In other words, the version written here is the one we pinned, and the manifests record the snapshot we downloaded. A later run reads those files unless a path parameter such as `--kraken2_db` or `--host_index` points somewhere else.

We checked every DOI on 2026-10-26 (the HumGut entry, added later, on 2026-12-15 against PubMed), against Crossref for journal articles and bioRxiv preprints and against DataCite for Zenodo and Bioconductor records, comparing authors, title, journal, volume and pages with the citation given here. We also checked that every URL answered on the same day. A preprint is a manuscript that has not been peer reviewed yet, and we flag each one. Anything we could not check is marked "(not verified)" and listed again in [Unverified points](#unverified-points), so the list can be trusted as far as it goes and no further.

## Contents

- [Workflow and containers](#workflow-and-containers)
- [Basecalling](#basecalling)
- [Read processing and host depletion](#read-processing-and-host-depletion)
- [Taxonomic profiling and databases](#taxonomic-profiling-and-databases)
- [Benchmarks and evidence](#benchmarks-and-evidence)
- [Downstream statistics (R, outside the pipeline)](#downstream-statistics-r-outside-the-pipeline)
- [Assembly and MAGs](#assembly-and-mags)
- [Function and methylation](#function-and-methylation)
- [Project practices](#project-practices)
- [Unverified points](#unverified-points)

## Workflow and containers

The pipeline is a set of Nextflow processes, and each process runs inside one of ten Apptainer images (`dorado.sif`, `preprocessing.sif`, `profiling.sif`, `multiqc.sif` and, for the mags step, `assembly.sif`, `binning.sif`, `mag_quality.sif` and `gtdbtk.sif`). We split the images because of the license of dorado, a dependency conflict between MultiQC and NanoPlot and the size of the MAG tools, so each entry below says which image holds the tool. Keeping one tool group per image also means that updating one tool rebuilds only one image, limiting the chance of an unnoticed change elsewhere.

### Nextflow

Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C. 2017. Nextflow enables reproducible computational workflows. *Nature Biotechnology* 35(4):316-319. https://doi.org/10.1038/nbt.3820

- **Version used:** Nextflow 26.10.7 or later. The manifest in `src/nextflow.config` sets `nextflowVersion = '!>=26.10.7'`, and the leading `!` makes Nextflow stop, instead of only warning, when an older version is used. The code is checked with `nextflow lint src/` (see [`CONTRIBUTING.md`](../CONTRIBUTING.md#testing)); v0.1.0 was linted with 25.04.6 and the current code with 26.10.7 and 26.10.8, the releases whose default strict syntax parser the current code was adapted to. A run on a release other than the tested 26.10.7 and 26.10.8 starts with a warning that shows `NXF_VER=26.10.7 nextflow run ...`, which downloads that release once without changing the installed one.
- **Source:** https://github.com/nextflow-io/nextflow
- **Role:** workflow manager. It runs each step (`--step databases`, `basecalling`, `preprocessing`, `profiling`, `study`) as a chain of processes, reuses cached results with `-resume`, and writes the timeline, report and trace files of each launch to `<results_root>/pipeline_info/` (by default `results/pipeline_info/`; the `test` profile writes to `tests/results/pipeline_info/`). `-resume` does not help the `databases` step, because its finished downloads are moved out of Nextflow's `work/` folder (publishDir mode `move`) and the cache has nothing left to reuse; that step skips files already in `databases_root` instead (see [Layout of this file](#layout-of-this-file)).

### Apptainer (Singularity)

Kurtzer GM, Sochat V, Bauer MW. 2017. Singularity: Scientific containers for mobility of compute. *PLOS ONE* 12(5):e0177459. https://doi.org/10.1371/journal.pone.0177459

- **Version used:** Apptainer 1.2.0 or later, because the build reads `containers/versions.txt` through `--build-arg-file`, which arrived in Apptainer 1.2.0 (https://github.com/apptainer/apptainer/blob/main/CHANGELOG.md). The installed version can be checked with `apptainer --version`.
- **Source:** https://apptainer.org
- **Role:** Apptainer descends from Singularity, the container system this paper describes. It runs each tool inside a read-only image without root access, and it gives the basecalling process access to the GPU (graphics processing unit) through `--nv`, in every profile that runs containers. Images are built with `apptainer build --build-arg-file containers/versions.txt --warn-unused-build-args images/<name>.sif containers/<name>.def`. Each image starts from a base image pinned by digest (the sha256 fingerprint of one exact build; a tag such as `12-slim` can later be moved to a newer build, a digest cannot): `dorado.sif` from Debian 12 slim (`debian:12-slim`, digest `sha256:7ff6ba31527b9e336162fa061746c366c4b2032f4d2cff2078bea43f78efe3f8`), and the other three from the micromamba image below. The tags and digests are kept in `versions.txt` and in the labels of each image. At build time, `dorado.sif` writes its Debian package list, with versions, to `/opt/dpkg.lock` (`dpkg-query -W`).

### Bioconda and the micromamba base image

Grüning B, Dale R, Sjödin A, Chapman BA, Rowe J, Tomkins-Tinch CH, Valieris R, Köster J; The Bioconda Team. 2018. Bioconda: sustainable and comprehensive software distribution for the life sciences. *Nature Methods* 15(7):475-476. https://doi.org/10.1038/s41592-018-0046-7

- **Version used:** base image `mambaorg/micromamba:2.9.0-debian12-slim`, pinned by digest `sha256:d7abd4f9d72ac231022d30713651c680d4522da078f92e2c5e4e9d5e609ca304`; packages from the `conda-forge` and `bioconda` channels with strict channel priority.
- **Source:** https://bioconda.github.io/ and https://hub.docker.com/r/mambaorg/micromamba
- **Role:** the `preprocessing`, `profiling` and `multiqc` images install their tools from Bioconda with micromamba. We name the Debian 12 tag explicitly because the `latest` micromamba tag now points to Debian 13. The `profiling` image also pins Python 3.12 and pandas 2.2.3. Besides the tools cited in this file, two support packages are pinned: wget 1.25.0 in `preprocessing.sif`, which downloads the databases, and procps-ng 4.0.6 in all three micromamba images, which provides the `ps` command (`dorado.sif` gets `ps` from the Debian `procps` package, without a pinned version). Nextflow calls `ps` inside every task to record its CPU and memory use for the trace, report and timeline files, and the task fails when the command is missing. micromamba resolves every other dependency when the image is built, and each image writes its full package list, with exact versions, to `/opt/conda/environment.lock` (`micromamba env export --explicit`). Hence a later rebuild can pick up different dependencies, which is why a rebuild is compared against that lock file and the built `.sif` (with its sha256) is the artifact we keep for reproducibility.

### MultiQC

Ewels P, Magnusson M, Lundin S, Käller M. 2016. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 32(19):3047-3048. https://doi.org/10.1093/bioinformatics/btw354

- **Version used:** 1.35 (`multiqc.sif`).
- **Source:** https://github.com/MultiQC/MultiQC (release: https://github.com/MultiQC/MultiQC/releases/tag/v1.35)
- **Role:** gathers the SeqKit, NanoPlot (read by the NanoStat module), Hostile, Kraken2 and sylph-tax outputs, plus our own custom tables, into one HTML report per run. It has its own image because MultiQC 1.35 pins `python-kaleido` 0.2.1 while NanoPlot 1.48.0 needs 1.0.0 or later, so the two cannot share one environment.

### nf-core framework, nf-core/taxprofiler and nf-core/mag (consulted, not run)

Ewels PA, Peltzer A, Fillinger S, Patel H, Alneberg J, Wilm A, Garcia MU, Di Tommaso P, Nahnsen S. 2020. The nf-core framework for community-curated bioinformatics pipelines. *Nature Biotechnology* 38(3):276-278. https://doi.org/10.1038/s41587-020-0439-x

Stamouli S, Beber ME, Normark T, Christensen TA, Andersson-Li L, Borry M, Jamy M; nf-core community; Fellows Yates JA. 2023. nf-core/taxprofiler: highly parallelised and flexible pipeline for metagenomic taxonomic classification and profiling. *bioRxiv* (preprint). https://doi.org/10.1101/2023.10.20.563221

Krakau S, Straub D, Gourlé H, Gabernet G, Nahnsen S. 2022. nf-core/mag: a best-practice pipeline for metagenome hybrid assembly and binning. *NAR Genomics and Bioinformatics* 4(1):lqac007. https://doi.org/10.1093/nargab/lqac007

- **Versions consulted:** nf-core/taxprofiler 2.0.1 (https://github.com/nf-core/taxprofiler/releases/tag/2.0.1) and nf-core/mag 5.5.0 (https://github.com/nf-core/mag/releases/tag/5.5.0).
- **Role:** we did not run either pipeline, since neither accepts POD5 nor removes duplicated read IDs, and taxprofiler starts from FASTQ files (plain-text read sequences with a quality score per base). We did borrow their interfaces and defaults: taxpasta tables for the Kraken2 output, a minimum read length of 1,000 bp, and host removal (nf-core's name for what we call host depletion; the two terms mean the same thing) by minimap2 alignment keeping only the unmapped reads. nf-core/mag 5.5.0 stays an alternative to the mags step, starting from the host-free FASTQ files. The bioRxiv API listed no published version of the taxprofiler preprint on 2026-10-26.

### ONT EPI2ME workflows (consulted, not run)

Oxford Nanopore Technologies. 2026. wf-basecalling v1.5.9 (released 2026-04-10) and wf-metagenomics v2.14.2 (released 2026-01-22) [software]. https://github.com/epi2me-labs/wf-basecalling/releases/tag/v1.5.9 and https://github.com/epi2me-labs/wf-metagenomics/releases/tag/v2.14.2

- **Role:** ONT's own reference designs, read for structure and commands. wf-basecalling 1.5.9 uses dorado 1.4.0 and accepts a single modification model, so it cannot load the two default modification models (`4mC_5mC` and `6mA`) together, and dorado 1.4.0 cannot run the v6 models, the default HAC v6.1.0 among them, which need dorado 2.x. wf-metagenomics shows ONT's host-removal commands (minimap2 followed by `samtools view -f 4`) and runs Bracken on long reads with a short-read length table, which we chose not to do (see [Bracken](#bracken-not-run-in-v010)). Both GitHub release pages give the day and month of each release but not the year, so the year is our inference (for wf-metagenomics, from the release order).

## Basecalling

Basecalling turns the raw electrical signal into DNA letters. It is the only step that needs a GPU, and its model choice reaches every later step, since read accuracy limits how well each read can be assigned to a species.

### Dorado

Oxford Nanopore Technologies. 2026. Dorado, version 2.2.0 (released 2026-11-23) [software]. https://github.com/nanoporetech/dorado/releases/tag/v2.2.0. Dorado has no peer-reviewed paper, so we cite the release.

- **Version used:** 2.2.0 (`dorado.sif`), installed from the ONT tarball https://cdn.oxfordnanoportal.com/software/analysis/dorado-2.2.0-linux-x64.tar.gz.
- **License:** Oxford Nanopore Technologies PLC. Public License 1.0, which allows use for research purposes only and forbids a larger work that combines dorado with GPL-licensed code (https://github.com/nanoporetech/dorado/blob/master/LICENCE.txt). Hence dorado lives in its own image, apart from every GPL tool.
- **Role:** basecalling (`dorado basecaller`, writing BAM to standard output; BAM, for Binary Alignment/Map, is a compressed file that holds each read with its base qualities and tags), per-batch read summaries (`dorado summary`), splitting reads by barcode (`dorado demux --no-classify`) and model download (`dorado download`). We pinned 2.2.0, the newest release, because it is the first with the HAC (high accuracy) v6.1.0 model and its modification models; it keeps the fixes of 2.1.2 to the summary barcode column (`barcode_arrangement` always read "unclassified" before) and to the non-determinism of HAC v6.0.0, and it fixes GPU out-of-memory errors when HAC runs with modification models. Dorado 2.0.0 raised the minimum CUDA version to 12.8 (CUDA is NVIDIA's GPU computing platform), so the NVIDIA driver of the machine has to be checked with `nvidia-smi` before the first run. Dorado 2.2.0 writes read-group IDs as `<MinKNOW run ID>_<model>_<barcode>` (without the barcode for unclassified reads); no step of the pipeline parses this ID.

### Dorado basecalling and modification models

Oxford Nanopore Technologies. Dorado models list. https://software-docs.nanoporetech.com/dorado/latest/models/list/

- **Version used (default):** `dna_r10.4.1_e8.2_400bps_hac@v6.1.0` with the modification models `4mC_5mC@v1` and `6mA@v1` (parameters `basecall_model` and `basecall_mods`).
- **Alternative:** `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` with the same two modification models, at a higher GPU cost.
- **Role:** SUP (super accuracy) and HAC are two model sizes; SUP is slower and more accurate per read, HAC is faster. For R10.4.1 chemistry (the pore version the models are trained for) at 5 kHz there is no SUP v6, so the newest SUP is v5.2.0 and the newest model overall is HAC v6.1.0, which Dorado 2.2.0 added, together with a bacterial polishing model, for "improved basecalling of bacterial isolates with atypical modifications" (release notes, without figures). The modification models add methylation calls, 4mC and 5mC (4-methylcytosine and 5-methylcytosine) in one model and 6mA (N6-methyladenine) in the other, written as MM and ML tags on each read. HAC v6.1.0 is the default because it is the model ONT released for bacterial DNA and because it runs about 6.7 times faster than SUP v5.2.0 on an RTX A6000 according to Dorado 2.2.0's batch-size benchmark table (without modification models). On real data, one batch of 100 POD5 files (5.85 GB) from an R10.4.1 rapid barcoding run was basecalled by HAC v6.1.0 with both modification models at 6.77 × 10^7 signal samples per second on one NVIDIA RTX 5090, about 17 s of GPU per GB of POD5, using 24.6 GB of GPU memory. SUP v5.2.0 remains the option for higher per-read accuracy, which taxonomic assignment depends on; we found no comparison of per-read accuracy between the two models on metagenomic reads, so what HAC costs in taxonomic accuracy has not been measured. The 6mA concern rests on a single user report (dorado issue #1538, https://github.com/nanoporetech/dorado/issues/1538): with the v5.2.0 `6mA@v1` model, 0 of 1,846 EcoRI sites were called methylated, against about 99% with the v6.0.0 models. ONT had not answered that report when we read it, so we take it as consistent with the choice of a v6 model, not as evidence.

### POD5 file format

Oxford Nanopore Technologies. POD5 file format [software and specification]. https://github.com/nanoporetech/pod5-file-format

- **Version used:** none by the pipeline. MinKNOW (the sequencer's control software) wrote the POD5 files, dorado reads them directly, and the pipeline does not run the `pod5` tools.
- **Role:** input format. One detail matters downstream: dorado does not remove duplicated read IDs, and the `pod5_recovered` folders may repeat reads, which is why the `preprocessing` step deduplicates by read ID.

## Read processing and host depletion

After basecalling, the `preprocessing` step merges the batches of each sample, removes duplicated reads, records read statistics, removes human (host) reads and filters reads by length and quality. Host depletion serves two goals that pull in different directions. For the abundance tables a human read is only noise, so specificity matters most: we do not want to throw away bacterial reads. For privacy, every human read is personal genetic data under data protection laws (for example the GDPR in the European Union or the LGPD in Brazil) and under the terms of each study's ethics approval, so sensitivity matters most. The share of reads removed as host, reported per sample as `host_pct`, caps the overall loss of bacterial reads at that share even if every removed read were bacterial, although the removed reads could still be concentrated in a few taxa, and for privacy every remaining human read still counts. With `restrict_host_reads` set to `true` (the default, in every profile), the four processes that write reads before the human ones are taken out (basecalling, demultiplexing, merging and host depletion itself) make their files readable by their owner only (`umask 077`), and with `publish_mode = "link"`, the default of the `slurm` profile, the published hard links keep that mode; who else may read them follows the ethics approval of the study (see [Data protection](../README.md#data-protection)).

### samtools

Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, et al. 2021. Twelve years of SAMtools and BCFtools. *GigaScience* 10(2):giab008. https://doi.org/10.1093/gigascience/giab008

- **Version used:** 1.24 (`preprocessing.sif`); Debian package 1.16.1-1 (`dorado.sif`).
- **Source:** https://github.com/samtools/samtools (release: https://github.com/samtools/samtools/releases/tag/1.24)
- **Role:** works on the BAM files dorado writes, which carry each read with its qualities and its MM/ML methylation tags. We use it to merge the per-batch BAMs of a sample with `samtools cat` under one combined `@RG` header (the read-group lines that record the run and the basecalling models used), to convert BAM to FASTQ for Hostile, SeqKit and the profiling step (the clean `<sample_id>.fastq.gz` that Kraken2 and sylph read), and to write the clean BAM of each sample in one pass. That pass reads the merged, deduplicated BAM and keeps a read only when its ID is on the host-free list from [Hostile](#hostile) and it is at least 1,000 bp long with a dorado mean quality score (the `qs` tag) of at least 10 (`samtools view -N <sample_id>.keep_ids.txt -e 'length(seq) >= 1000 && [qs] >= 10'`, parameters `min_read_length` and `min_read_qscore`). The kept records are copied unchanged, so the MM/ML tags and the `@RG` header survive, and no separate host-free BAM is written in between. Before that, host depletion counts the records that match the list (`samtools view -c -N`) and stops the task if the count differs from the number of IDs on it. When no read of a sample passes, the clean BAM is written empty, no FASTQ is written, and a warning says the sample is skipped in profiling; the sample still appears in the read accounting table, with 0 clean reads. In `dorado.sif`, samtools checks that each basecalled batch BAM is complete (`samtools quickcheck -u`; the `-u` accepts unaligned BAMs, which carry no reference sequence lines in the header, and without it samtools 1.16.1 rejects every unaligned BAM that dorado writes) and joins the per-barcode files written by `dorado demux` (`samtools cat`).

### SeqKit

Shen W, Le S, Li Y, Hu F. 2016. SeqKit: A Cross-Platform and Ultrafast Toolkit for FASTA/Q File Manipulation. *PLOS ONE* 11(10):e0163962. https://doi.org/10.1371/journal.pone.0163962

Shen W, Sipos B, Zhao L. 2024. SeqKit2: A Swiss army knife for sequence and alignment processing. *iMeta* 3(3):e191. https://doi.org/10.1002/imt2.191

- **Version used:** 2.14.0 (`preprocessing.sif`).
- **Source:** https://github.com/shenwei356/seqkit (release: https://github.com/shenwei356/seqkit/releases/tag/v2.14.0)
- **Role:** read statistics before (raw) and after filtering (clean) with `seqkit stats --all --tabular`, and extraction of the read IDs that survive host depletion into the list `<sample_id>.keep_ids.txt` (`seqkit seq --name --only-id`).

### NanoPlot (NanoPack)

De Coster W, D'Hert S, Schultz DT, Cruts M, Van Broeckhoven C. 2018. NanoPack: visualizing and processing long-read sequencing data. *Bioinformatics* 34(15):2666-2669. https://doi.org/10.1093/bioinformatics/bty149

De Coster W, Rademakers R. 2023. NanoPack2: population-scale evaluation of long-read sequencing data. *Bioinformatics* 39(5):btad311. https://doi.org/10.1093/bioinformatics/btad311

- **Version used:** NanoPlot 1.48.0 (`preprocessing.sif`), switched on by `enable_nanoplot` (default `true`).
- **Source:** https://github.com/wdecoster/NanoPlot (release: https://github.com/wdecoster/NanoPlot/releases/tag/v1.48.0)
- **Role:** an interactive HTML report of read length and quality for the clean BAM of each sample that kept at least one read (`<sample_id>_NanoPlot-report.html`; static images are switched off with `--no_static`), plus the `<sample_id>_NanoStats.txt` summary that MultiQC reads. A sample left with no clean read gets no NanoPlot output.

### minimap2

Li H. 2018. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34(18):3094-3100. https://doi.org/10.1093/bioinformatics/bty191

- **Version used:** 2.31 (`preprocessing.sif`).
- **Source:** https://github.com/lh3/minimap2 (manual: https://lh3.github.io/minimap2/minimap2.html)
- **Role:** the aligner behind Hostile (Hostile requires minimap2 2.28 or later). The `databases` step indexes the host genome once with the `map-ont` preset (`minimap2 -x map-ont -d`), so that the parallel Hostile tasks read one prebuilt index instead of racing to build it.

### Hostile

Constantinides B, Hunt M, Crook DW. 2023. Hostile: accurate decontamination of microbial host sequences. *Bioinformatics* 39(12):btad728. https://doi.org/10.1093/bioinformatics/btad728

- **Version used:** 2.0.2 (`preprocessing.sif`); default index `human-t2t-hla-argos985` (parameter `host_name`), sha256 `398d1088e2d3274f294ac6f0b7cbc1e9d3a4cc64209b5543b630dbfd89eca7a7`.
- **Source:** https://github.com/bede/hostile (release: https://github.com/bede/hostile/releases/tag/2.0.2); index manifest with checksums: https://objectstorage.uk-london-1.oraclecloud.com/n/lrbvkel2wjot/b/human-genome-bucket/o/manifest.json
- **Role:** removes human reads. In plain terms, each read is aligned to the human genome and dropped if it aligns there, even partially. Technically, Hostile runs minimap2 and keeps only unmapped records (`samtools view -f 4`), so any read with a mapped primary alignment counts as host, with no mapping-quality threshold. Hostile writes FASTQ and drops the BAM tags, so we use it only to decide which reads are host: the IDs of the reads it keeps (after the optional Deacon pass) go to a list, `<sample_id>.keep_ids.txt`, and the clean BAM is then cut from the merged BAM by that list (see [samtools](#samtools)), keeping the methylation tags intact. Its JSON report (`<sample_id>.hostile.json`) is published to `preprocessing/host_depletion/`.
- **Evidence:** in the paper, 0.038% of ONT human reads were retained after cleaning (lower is better) and 99.989% of simulated bacterial ONT reads were retained (higher is better). Masking the index against bacterial genomes cut the bacterial reads removed from 891 to 251. That last result is an in-sample estimate, since the masking set and the test set were the same 985 FDA-ARGOS genomes (a quality-controlled set of reference genomes, mostly of clinical pathogens, from the US Food and Drug Administration, cited below). The 0.038% human figure comes from a single real ONT sample of 2023-era data (2,498,111 reads), not from R10.4.1 stool.

### Deacon (preprint)

Constantinides B, Lees J, Crook DW. 2025. Deacon: fast sequence filtering and contaminant depletion. *bioRxiv* (preprint, version 1, 2025-06-12). https://doi.org/10.1101/2025.06.09.658732

- **Version used:** 0.18.0 (`preprocessing.sif`), optional; index `panhuman-1` for human or `panmouse-1` for mouse (parameter `host_deacon_name`, unset by default). Releases 0.19.0 (2026-10-21) and 0.19.1 (2026-10-26) were too recent to pin.
- **Source:** https://github.com/bede/deacon (release: https://github.com/bede/deacon/releases/tag/0.18.0); indexes `panhuman-1` (https://zenodo.org/records/17288185) and `panmouse-1` (https://zenodo.org/records/17699167).
- **Role:** an optional second host-depletion pass after Hostile, for privacy. In plain terms, Deacon breaks each read into short DNA words and removes the read when enough of those words also occur in a human pangenome (a reference built from many people). Technically, it compares k31/w15 minimizers (a sample of the 31-letter words, one chosen in each window of 15 consecutive words) and, at Deacon's defaults, which the pipeline does not override (`-a 2`, `-r 0.01`), removes a read when it shares at least 2 minimizers and at least 1% of its minimizers with the index; both conditions must hold. When the pass runs, its summary (`<sample_id>.deacon.json`) is published next to the Hostile report in `preprocessing/host_depletion/`. Whether to switch it on, and whether host-containing BAMs may be kept at all, is a choice for each study under its ethics approval and the data protection law that applies.
- **Evidence:** in the preprint (simulated ONT reads), Deacon `panhuman-1` and Hostile missed human reads at similar rates (median false-negative rate 4e-5 vs 5e-5, that is 0.004% vs 0.005%), while Deacon removed fewer bacterial reads (false-positive rate 1e-4 vs 2e-3, that is 0.01% vs 0.2%). The bacterial gap is partly built in, because `panhuman-1` had bacterial minimizers subtracted and was then tested on those same genomes, against an unmasked Hostile index. The bioRxiv API listed no published version on 2026-10-26.

### Host reference genomes

The host indexes come from the references below, cited because a reader of the Methods needs to know what "human" and "mouse" meant in the depletion step.

Nurk S, Koren S, Rhie A, Rautiainen M, Bzikadze AV, Mikheenko A, et al. 2022. The complete sequence of a human genome. *Science* 376(6588):44-53. https://doi.org/10.1126/science.abj6987

- **Used as:** T2T-CHM13v2.0 (T2T for telomere-to-telomere, the first gapless human assembly), the human assembly inside the Hostile indexes `human-t2t-hla-argos985` and `human-t2t-hla`, and one of the sources of Deacon `panhuman-1`. Source: https://github.com/marbl/CHM13

Barker DJ, Maccari G, Georgiou X, Cooper MA, Flicek P, Robinson J, Marsh SGE. 2023. The IPD-IMGT/HLA Database. *Nucleic Acids Research* 51(D1):D1053-D1060 (published online 2022-11-09). https://doi.org/10.1093/nar/gkac1011

- **Used as:** HLA (human leukocyte antigen) allele sequences, release 3.51, added to T2T-CHM13v2.0 in the Hostile indexes. IPD-IMGT/HLA is the international reference database of HLA allele sequences. HLA genes vary so much between people that a single reference genome misses many of their reads.

Sichtig H, Minogue T, Yan Y, Stefan C, Hall A, Tallon L, et al. 2019. FDA-ARGOS is a database with public quality-controlled reference genomes for diagnostic use and regulatory science. *Nature Communications* 10:3313. https://doi.org/10.1038/s41467-019-11306-6

- **Used as:** the 985 bacterial genomes used to mask `human-t2t-hla-argos985` (317,973 masked positions, 0.010% of the index), so that stretches of human sequence shared with bacteria do not pull bacterial reads out. FDA-ARGOS is mostly clinical pathogens, so the masking tells us little about gut commensals.

Liao WW, Asri M, Ebler J, Doerr D, Haukness M, Hickey G, et al. 2023. A draft human pangenome reference. *Nature* 617(7960):312-324. https://doi.org/10.1038/s41586-023-05896-x

- **Used as:** the Human Pangenome Reference Consortium (HPRC) year 1 assemblies, which Deacon `panhuman-1` combines with CHM13v2.0 and GRCh38.p14 (the previous standard human reference), minus FDA-ARGOS bacterial and RefSeq viral sequence (RefSeq is the curated reference sequence collection of the US National Center for Biotechnology Information, NCBI). A pangenome adds haplotypes from many people, which may matter for cohorts of admixed or non-European ancestry.

Mouse and cell-culture genomes, cited by accession (no paper):

- **Mouse (`mouse-mm39`):** GRCm39 (the current mouse reference genome), NCBI RefSeq GCF_000001635.27. Hostile's `mouse-mm39.fa.gz` is byte-identical to the NCBI file (sha256 `94d08476468027092ed8b6714fd00e6a0b8ef556a5d899c9a1619eb8d9ec9e8c`). Unlike the human index, it is not masked against bacteria.
- **CHO cells (Chinese hamster ovary, `cho-crigri-picrh-1.0`):** CriGri-PICRH-1.0, GCF_003668045.3. https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/668/045/GCF_003668045.3_CriGri-PICRH-1.0/
- **Vero cells (`vero-who-p1.0`):** Vero_WHO_p1.0, GenBank GCA_015252025.1, because its RefSeq twin GCF_015252025.1 has been suppressed. https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/015/252/025/GCA_015252025.1_Vero_WHO_p1.0/
- **Bovine (`bovine-ars-ucd2.0`):** ARS-UCD2.0, GCF_002263795.3, an optional second "host" for fetal bovine serum DNA in culture media. https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/263/795/GCF_002263795.3_ARS-UCD2.0/

## Taxonomic profiling and databases

Profiling answers the main question of a microbiome study, namely which bacteria are in each sample and how many reads each one has, with two tools that work differently on purpose. Kraken2 gives the counts, and sylph gives an independent estimate from a different algorithm and a different set of reference genomes, under the same taxonomy release. When the two agree on a species, the call is less likely to be an artifact of one method. Both tools read the clean FASTQ of the samples listed in `read_accounting.tsv`, the table that the latest `preprocessing` launch for the same `run_id` wrote, and skip, with a warning, any sample left with 0 clean reads; a sample with clean reads but no clean FASTQ stops the step with an error. Files of samples missing from that table (a sample renamed in the samplesheet, or leftovers of an older run) are ignored, with a warning that names them.

### Kraken2

Wood DE, Lu J, Langmead B. 2019. Improved metagenomic analysis with Kraken 2. *Genome Biology* 20:257. https://doi.org/10.1186/s13059-019-1891-0

- **Version used:** 2.17.2 (`profiling.sif`), GitHub release of 2026-09-23 (https://github.com/DerrickWood/kraken2/releases/tag/2.17.2). We avoid v2.18.0-RC1 (2026-10-20), a release candidate that GitHub nonetheless labels as the latest release.
- **Source:** https://github.com/DerrickWood/kraken2
- **Role:** the primary source of read counts. In plain terms, Kraken2 cuts each read into short DNA words (k-mers; k = 35 with minimizer length 31 in the gut databases described below) and assigns the read to the most specific taxon those words support. Technically, it is an exact-match k-mer classifier, run at its defaults `--confidence 0.0` and `--minimum-hit-groups 2` (parameters `kraken2_confidence` and `kraken2_min_hit_groups`), writing a report per sample plus a per-read table (status, read_id, taxid, length; a taxid is the numeric identifier of a taxon in the database). Species counts are the reads assigned directly at species (species are the tips of the tree in this database), and family counts are the reads assigned at or below each family. We found no published calibration of the confidence value for R10.4.1 reads (the published optima come from short-read simulations), and the published abundance filters were derived at 0.0, so the default stays unless a study sequences a mock community (a mixture of known species) and negative controls and uses them to calibrate it.

### UHGG (Unified Human Gastrointestinal Genome catalog)

Almeida A, Nayfach S, Boland M, Strozzi F, Beracochea M, Shi ZJ, et al. 2021. A unified catalog of 204,938 reference genomes from the human gut microbiome. *Nature Biotechnology* 39(1):105-114 (published online 2020-07-20). https://doi.org/10.1038/s41587-020-0603-3

- **Version used:** MGnify human-gut v3.0 Kraken2 database (`kraken2_db_human-gut_v3.0`, catalog name `human-gut_v3.0`) as the default; v2.0.2 (`kraken2_db_uhgg_v2.0.2`, catalog name `human-gut_v2.0.2`) is kept in the catalog for continuity with analyses that used it. The Kraken2 version that built the v3.0 database is not stated by MGnify (not verified).
- **Source:** v3.0 README https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/README_v3.0.txt; v3.0 known issues https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/known_issues.txt; v2.0.2 README https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/README_v2.0.2.txt
- **Role:** UHGG, distributed by MGnify (the microbiome resource of the European Bioinformatics Institute), is the reference set behind the default Kraken2 counts. Version 3.0 holds 286,621 genomes in 6,461 species clusters and uses names from GTDB (Genome Taxonomy Database) release r232, while v2.0.2 uses GTDB r202. The Almeida 2021 paper describes the first release; v3.0 has no paper of its own, so we cite the paper, the MGnify Genomes resource below and the FTP release. The HumGut paper ([Hiseni et al. 2021](#hiseni-et-al-2021-humgut)) reported that a UHGG-based Kraken2 database classified on average 86% of the reads of gut metagenomes against 44% for the standard Kraken2 database (2021 builds), which is the main reason a gut-specific catalog is the default, although a higher classified fraction is not by itself a higher accuracy. Version 3.0 is a soft release with no published checksums, so the sha256 values in `db_manifest` freeze the downloaded snapshot. MGnify's `known_issues.txt` lists five Blastocystis genomes wrongly placed in Archaea, which reach the Kraken2 taxonomy as 3 lineages. Our own reading of the database taxonomy found two more problems: the index resolves 6,348 species names rather than 6,461 clusters, and the gut *E. coli* cluster is named ECMA0423 sp047199055. All three are described under [Known issues in `databases.md`](databases.md#known-issues).

### MGnify Genomes

Gurbich TA, Almeida A, Beracochea M, Burdett T, Burgin J, Cochrane G, et al. 2023. MGnify Genomes: A Resource for Biome-specific Microbial Genome Catalogues. *Journal of Molecular Biology* 435(14):168016. https://doi.org/10.1016/j.jmb.2023.168016

- **Version used:** genomes-catalogue pipeline v4.0.0, which built UHGG v3.0 (https://github.com/EBI-Metagenomics/genomes-catalogue-pipeline/releases/tag/v4.0.0); mouse-gut v1.0 catalog for mouse stool (https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/mouse-gut/v1.0/README_v1.0.txt).
- **Role:** the resource and pipeline behind the MGnify catalogs. We cite the v4.0.0 release, not the v3.0 README, for the taxonomy, since the release notes record the move from GTDB-Tk 2.4.1 with GTDB r226 to GTDB-Tk 2.7.1 with GTDB r232. The mouse-gut v1.0 catalog (built with pipeline v2.2.1) does not state its GTDB release (not verified) and is older than r232, so its names do not join directly with the sylph r232 output.

### GTDB

Parks DH, Chuvochina M, Rinke C, Mussig AJ, Chaumeil PA, Hugenholtz P. 2022. GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. *Nucleic Acids Research* 50(D1):D785-D794 (published online 2021-09-14). https://doi.org/10.1093/nar/gkab776

- **Version used:** release R232 (released 2026-04-15; 901,341 genomes in 199,923 species clusters), reached through UHGG v3.0 (Kraken2), the sylph database and the sylph-tax metadata.
- **Source:** https://data.gtdb.ecogenomic.org/releases/latest/RELEASE_NOTES.txt
- **Role:** GTDB supplies the names, and for human stool, keeping one release from end to end lets most Kraken2 and sylph names join. A few species need a synonym table, such as the gut *E. coli* cluster, ECMA0423 sp047199055, which v0.1.0 does not ship yet. Mouse stool breaks the rule, because mouse-gut v1.0 predates r232. GTDB and the NCBI taxonomy place some gut genera in different families (for example, *Prevotella* sits in Bacteroidaceae in GTDB and in Prevotellaceae in NCBI), so any comparison with NCBI-based literature needs a crosswalk between the two.

### Kraken2 PlusPF-16 index (cell-culture screening)

Ben Langmead's Kraken 2 index collection. https://benlangmead.github.io/aws-indexes/k2

- **Version used:** PlusPF-16, build 2026-06-26 (`k2_pluspf_16_GB_20260626.tar.gz`, md5 `da469f587c8404e686bf1248e130f8da`), catalog name `pluspf_16_20260626`, used by `parameters/cell_culture/`.
- **Role:** a broad RefSeq database that, besides bacteria, covers human, fungi, protozoa, viruses, plasmids and UniVec (a collection of cloning-vector sequences, a common lab contaminant), capped at 16 GB so it fits in memory. It is meant for cell-culture contamination screening. The cap trades some sensitivity and accuracy for size, and the index holds human but no mouse, CHO or other cell-line genome, so host depletion against the right cell line has to come first.

### taxpasta

Beber ME, Borry M, Stamouli S, Fellows Yates JA. 2023. TAXPASTA: TAXonomic Profile Aggregation and STAndardisation. *Journal of Open Source Software* 8(87):5627. https://doi.org/10.21105/joss.05627

- **Version used:** 0.7.0 (`profiling.sif`), the latest release (2024-06-08).
- **Source:** https://github.com/taxprofiler/taxpasta (release: https://github.com/taxprofiler/taxpasta/releases/tag/0.7.0)
- **Role:** turns the per-sample Kraken2 reports into merged tables: all ranks in long format, and species, genus and family counts in wide format (`--summarise-at`), plus a species BIOM file (a standard format for count tables with their taxonomy) for R. The same process then derives the relative abundance tables (`kraken2_<rank>_relative_pct.tsv`) with a short awk step, dividing by the reads assigned at that rank. With `--summarise-at`, taxpasta silently drops unclassified reads (taxid 0, the taxonomy identifier for no match) and reads assigned above the chosen rank, so the read accounting table is built from the raw Kraken2 reports instead. taxpasta needs at least two reports, so a run with one sample writes no merged table, only a warning in `tables.log`. It does not read sylph output.

### sylph

Shaw J, Yu YW. 2025. Rapid species-level metagenome profiling and containment estimation with sylph. *Nature Biotechnology* 43(8):1348-1359 (published online 2024-10-08). https://doi.org/10.1038/s41587-024-02412-y

- **Version used:** 1.0.0 (`profiling.sif`), switched on by `enable_sylph` (default `true`); database `gtdb-r232-c200-dbv2.syl2db` (20,044,737,329 bytes, about 20.0 GB or 18.7 GiB; md5 `89ad2dbdd532be81c72e78f5d493d78d` from the Google Cloud mirror).
- **Source:** https://github.com/bluenote-1577/sylph (release: https://github.com/bluenote-1577/sylph/releases/tag/v1.0.0); databases: https://sylph-docs.github.io/pre%E2%80%90built-databases/
- **Role:** the orthogonal cross-check of the Kraken2 species picture. In plain terms, sylph asks, for each reference genome, how much of it is matched by the DNA words in the sample, and reports a species only when the match is close enough to be the same species. Technically, it estimates containment ANI (average nucleotide identity) with a coverage correction and reports a genome only at 95% ANI or above. It gives taxonomic abundance (coverage-based) and sequence abundance (share of reads), but no read counts, because its read-count estimate works for short reads only. Hence sylph cannot be the primary source. The `.syl2db` format needs sylph 1.0.0 or later, and the sylph README states that profiling against all of GTDB r232 takes about 5 GB of memory.

### sylph-tax

sylph-tax. 2026. Version 1.9.2 (released 2026-09-18) [software]. https://github.com/bluenote-1577/sylph-tax (release: https://github.com/bluenote-1577/sylph-tax/releases/tag/v1.9.2). No paper; we cite the repository, without authors (not verified).

- **Version used:** 1.9.2 (`profiling.sif`); taxonomy `GTDB_r232` (parameter `sylph_taxonomy`), metadata file `gtdb_r232_metadata.tsv.gz` from Zenodo record 19646381 (md5 `0b0732e06de59abb69a135ba6faa8220`): https://zenodo.org/records/19646381
- **Role:** adds GTDB lineages to each sylph profile (`taxprof`) and merges the profiles across samples (`merge`, once for `relative_abundance` and once for `sequence_abundance`). sylph names each sample after its reads file (for example `S001.fastq.gz`), so the pipeline rewrites the `#SampleID` line of each `.sylphmpa` file to the bare sample ID, and the merged sylph tables use the same sample names as the Kraken2 and taxpasta tables. The `databases` step downloads the metadata file in advance, so a profiling run does not depend on a download.

### Bracken (not run in v0.1.0)

Lu J, Breitwieser FP, Thielen P, Salzberg SL. 2017. Bracken: estimating species abundance in metagenomics data. *PeerJ Computer Science* 3:e104. https://doi.org/10.7717/peerj-cs.104

- **Version used:** none. Source: https://github.com/jenniferlu717/Bracken
- **Role:** cited because the docs explain why we left it out. Bracken moves reads that Kraken2 assigned above species down to species, using a table built for one read length. MGnify ships those tables only for 50 to 250 bp reads, far shorter than nanopore reads; nf-core/taxprofiler 2.0.1 skips Bracken on ONT reads; Van Uffelen 2024 found no gain from it; and the Melon paper found its abundances unreliable when read lengths vary. A custom long-read table remains a possible sensitivity analysis for a later version.

## Benchmarks and evidence

The studies below support specific numbers in the pipeline: a threshold, a default or a choice of tool. For each one we give the number we use and the limit of the evidence, since most benchmarks used older chemistry, mock communities (mixtures of known species) or short reads, not R10.4.1 reads of stool. We found no peer-reviewed benchmark comparing Kraken2 with UHGG, sylph and Melon on R10.4.1 reads of a gut mock community, so these numbers are the best available guide rather than a calibration of any study's own data.

Two terms recur in the findings below: precision is the share of reported species that are truly present, and recall is the share of truly present species that are reported. Both run from 0 to 1, and higher is better.

### Portik et al. 2022

Portik DM, Brown CT, Pierce-Ward NT. 2022. Evaluation of taxonomic classification and profiling methods for long-read shotgun metagenomic sequencing datasets. *BMC Bioinformatics* 23:541. https://doi.org/10.1186/s12859-022-05103-0

- **Supports:** the low-abundance filter applied in R, and filtering out short reads. Portik recommends 2 kb; we keep 1,000 bp, following Van Uffelen 2024 and nf-core, and treat 2 kb as a possible sensitivity analysis.
- **Findings:** on ONT R10.3 reads of the ZymoBIOMICS D6300 mock, at a 0.001% abundance threshold, Kraken2 reached precision 0.06 and recall 1.00. In other words, it found every species in the mock, but only about 6 in 100 reported species were real. A 0.1% filter cut the false positives of short-read methods to about 10 or fewer, a 1% filter dropped recall below 0.6 in staggered communities, and the authors recommend removing reads shorter than 2 kb.
- **Limit:** R10.3 chemistry and a mock community, not R10.4.1 stool.

### Van Uffelen et al. 2024

Van Uffelen A, Posadas A, Roosens NHC, Marchal K, De Keersmaecker SCJ, Vanneste K. 2024. Benchmarking bacterial taxonomic classification using nanopore metagenomics data of several mock communities. *Scientific Data* 11:864. https://doi.org/10.1038/s41597-024-03672-8

- **Supports:** the primary abundance filter (a taxon is set to zero in a sample when it is below 0.05% of that sample's classified reads or below 10 reads; applied in R, while the pipeline keeps the raw tables), the 1,000 bp minimum length, and leaving Bracken out. The 0.05% comes from this paper. The 10-read floor is our choice and mirrors Bracken's default threshold (`-t 10`).
- **Findings:** across nine R9 datasets and one R10 dataset (reads over 1,000 bp and mean quality over 7, default parameters), Kraken2 had a median species-level precision of 0.018. The authors recommend a 0.05% abundance filter for DNA-to-DNA classifiers, and Bracken changed neither precision, recall nor F1 (a combined score of the two).
- **Limit:** the only R10 dataset is the Zymo D6322 mock, not the D6331 gut standard.

### Marić et al. 2024

Marić J, Križanović K, Riondet S, Nagarajan N, Šikić M. 2024. Comparative analysis of metagenomic classifiers for long-read sequencing datasets. *BMC Bioinformatics* 25:15. https://doi.org/10.1186/s12859-024-05634-8

- **Supports:** a moderate length cut instead of keeping only the longest reads, and keeping read length in the per-read Kraken2 table, so that bases per taxon can be computed later.
- **Findings:** every long-read classifier tested except CLARK-S reported organisms that were absent. Keeping only the longest reads lowered accuracy, because read-length distributions differ between organisms, and for ONT data, weighting by read length (bases instead of reads) improved abundance accuracy.
- **Limit:** the length-weighting gain came from an older ONT chemistry.

### Chen et al. 2024 (Melon)

Chen X, Yin X, Shi X, Yan W, Yang Y, Liu L, Zhang T. 2024. Melon: metagenomic long-read-based taxonomic identification and quantification using marker genes. *Genome Biology* 25:226. https://doi.org/10.1186/s13059-024-03363-y

- **Supports:** leaving Bracken out. Melon itself is not run in v0.1.0.
- **Findings:** on nanopore mock communities (D6300 and D6331, with one sample at R10.4.1), Kraken had the highest recall and the lowest precision, and Bracken's relative abundances were unreliable, which the authors attribute to its assumption that all reads have the same length. Melon reports genome copies per species, not read counts, so it could only ever be a third check next to Kraken2 and sylph.

### Hall and Coin 2024

Hall MB, Coin LJM. 2024. Pangenome databases improve host removal and mycobacteria classification from clinical metagenomic data. *GigaScience* 13:giae010. https://doi.org/10.1093/gigascience/giae010

- **Supports:** Hostile (minimap2) for host depletion.
- **Findings:** on ONT data, with test human genomes absent from every database, Hostile and minimap2 were the most accurate host-depletion tools (Youden index 0.984 each), and a Kraken2 database built from the human pangenome reached 0.979 with less memory. The Youden index is sensitivity plus specificity minus 1, so 1 means every human read removed and no other read lost, while 0 means no better than chance.
- **Limit:** the authors' own headline favors the Kraken2 pangenome database for its balance of accuracy and computing cost; our choice weighs accuracy first.

### Forbes et al. 2025

Forbes M, Ng DYK, Boggan RM, Frick-Kretschmer A, Durham J, Lorenz O, et al. 2025. Benchmarking of human read removal strategies for viral and microbial metagenomics. *Cell Reports Methods* 5(11):101218. https://doi.org/10.1016/j.crmeth.2025.101218

- **Supports:** T2T-CHM13 as the human reference rather than GRCh38.
- **Findings:** T2T-CHM13 removed human reads better than GRCh38.
- **Limit:** short reads, Bowtie2 in high-sensitivity mode and viral data, so it supports the reference choice more than the method.

### Hiseni et al. 2021 (HumGut)

Hiseni P, Rudi K, Wilson RC, Hegge FT, Snipen L. 2021. HumGut: a comprehensive human gut prokaryotic genomes collection filtered by metagenome data. *Microbiome* 9:165. https://doi.org/10.1186/s40168-021-01114-w

- **Supports:** a gut-specific genome collection (UHGG) as the default Kraken2 database for human stool, instead of a general database such as Kraken2 Standard or PlusPF.
- **Findings:** with Kraken2, a UHGG-based database classified on average 86% of the reads of a gut metagenome, against 44% for the standard Kraken2 database (2021 builds of both); the paper's own collection, HumGut, classified 94.5%.
- **Limit:** a higher classified fraction is not by itself a higher accuracy, and the comparison used 2021 builds, not UHGG v3.0. HumGut is not in the catalog of this pipeline.

### Wright et al. 2023

Wright RJ, Comeau AM, Langille MGI. 2023. From defaults to databases: parameter and database choice dramatically impact the performance of metagenomic taxonomic classification tools. *Microbial Genomics* 9(3) (article number not returned by Crossref). https://doi.org/10.1099/mgen.0.000949

- **Supports:** keeping Kraken2 `--confidence` at 0.0 until a study can calibrate it on its own data.
- **Findings:** parameter and database choices, including the Kraken2 confidence threshold, changed classification performance markedly.
- **Limit:** RefSeq Complete V205 with mostly short-read data; the Nanopore samples were excluded, so its optimal confidence values do not transfer to nanopore reads.

### McLaren, Willis and Callahan 2019

McLaren MR, Willis AD, Callahan BJ. 2019. Consistent and correctable bias in metagenomic sequencing experiments. *eLife* 8:e46923. https://doi.org/10.7554/eLife.46923

- **Supports:** species as the primary level for differential abundance, with family-level results treated as descriptive or as a sensitivity analysis.
- **Findings:** each taxon is measured with its own multiplicative bias (from DNA extraction, genome size and similar steps), and that bias is consistent across samples. Hence the fold-change in the ratio between two taxa across samples is unaffected by bias, while a sum of taxa, such as a family total, is not. The authors also note that bias may vary with the sample matrix.

## Downstream statistics (R, outside the pipeline)

The pipeline stops at count tables, and the statistics below run in R on those tables; we list them because the outputs were shaped for them: raw integer counts, read counts per sample, and a `run_id` column (one run, a library loading or a flow cell with its reloads merged) that serves as the flow-cell block. The versions are the ones we plan to use with Bioconductor 3.23 (Bioconductor 3.24 is scheduled for 2026-11-25), not versions the pipeline runs. The full plan is in [`downstream_analysis.md`](downstream_analysis.md).

### mia and TreeSummarizedExperiment

Borman T, Ernst FGM, Shetty SA, Lahti L. 2026. mia: Microbiome analysis. R package version 1.20.0 (Bioconductor 3.23). https://doi.org/10.18129/B9.bioc.mia

Huang R, Soneson C, Ernst FGM, Rue-Albrecht KC, Yu G, Hicks SC, Robinson MD. 2021. TreeSummarizedExperiment: a S4 class for data with hierarchical structure. *F1000Research* 9:1246. https://doi.org/10.12688/f1000research.26669.2

- **Version planned:** TreeSummarizedExperiment 2.20.0, the release that Bioconductor 3.23 installs with mia 1.20.0 (checked on the Bioconductor package page on 2026-10-26).
- **Citation note:** the mia author order follows `citation("mia")` on the Bioconductor page; the DataCite record of the DOI, registered in 2021, lists Ernst first.
- **Role:** the data container in R. mia imports the taxpasta BIOM file (`importTaxpasta`) and computes alpha diversity (diversity within one sample) by repeated rarefaction (randomly subsampling every sample to the same number of reads, many times over; `addAlpha` with `sample` and `niter`; see [Schloss 2024](#schloss-2024)). The `importTaxpasta` documentation we read was for the development version, so its presence in 1.20.0 should be checked when the R environment is built.

### vegan

Oksanen J, Simpson GL, Blanchet FG, Kindt R, Legendre P, Minchin PR, et al. 2026. vegan: Community Ecology Package. R package version 2.7-6 (CRAN, 2026-08-31). https://cran.r-project.org/web/packages/vegan/index.html

- **Role:** beta diversity (how different samples are from each other) and PERMANOVA (a permutation test of whether groups differ in overall composition). Robust Aitchison distance (`vegdist(method = "robust.aitchison")`, computed on log-ratios between taxa and tolerant of zeros) is the primary distance, and Bray-Curtis (based on shared counts) on rarefied counts the secondary one; `adonis2` runs with `by = "margin"` and permutations restricted within flow cells (`strata`), alongside `betadisper` to check differences in spread. Two version details change results: the `adonis2` default became an omnibus test (`by = NULL`) in 2.6-8, and robust Aitchison was reimplemented in 2.7-1, so the vegan version must be reported.

### ANCOM-BC2

Lin H, Peddada SD. 2024. Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures. *Nature Methods* 21(1):83-91 (published online 2023-12-29). https://doi.org/10.1038/s41592-023-02092-7

- **Version planned:** ANCOMBC 2.14.0 (Bioconductor 3.23). https://bioconductor.org/packages/release/bioc/html/ANCOMBC.html
- **Role:** one of the differential abundance (DA) methods in our consensus. In plain terms, it compares each species between groups (for example cases and controls) after estimating how much each sample's sequencing over- or under-represents its community. Technically, it fits bias-corrected linear models to raw counts, with a prevalence cut of 0.1 (taxa present in fewer than 10% of samples are not tested) and a random intercept for flow cell, `(1|flow_cell)` (a term that lets each flow cell have its own baseline level). Its manual recommends low taxonomic levels, because estimating the sampling fractions needs many taxa, so family-level results call for caution.

### MaAsLin 3

Nickols WA, Kuntz T, Shen J, Maharjan S, Mallick H, Franzosa EA, Thompson KN, Nearing JT, Huttenhower C. 2026. MaAsLin 3: refining and extending generalized multivariable linear models for meta-omic association discovery. *Nature Methods* 23(3):554-564. https://doi.org/10.1038/s41592-025-02923-9

- **Version planned:** maaslin3 1.4.0 (Bioconductor 3.23). https://bioconductor.org/packages/release/bioc/html/maaslin3.html
- **Role:** the second DA method. It tests prevalence (whether a species is present) and abundance (how much of it there is, when present) as separate questions. Its manual asks for read depth as a covariate, which is one reason the read accounting table carries reads per sample. In the paper, 77% of the previously reported IBD (inflammatory bowel disease) associations it corroborated were tied to prevalence rather than abundance.

### ALDEx2 and LinDA

Fernandes AD, Reid JNS, Macklaim JM, McMurrough TA, Edgell DR, Gloor GB. 2014. Unifying the analysis of high-throughput sequencing datasets: characterizing RNA-seq, 16S rRNA gene sequencing and selective growth experiments by compositional data analysis. *Microbiome* 2:15. https://doi.org/10.1186/2049-2618-2-15

Zhou H, He K, Chen J, Zhang X. 2022. LinDA: linear models for differential abundance analysis of microbiome compositional data. *Genome Biology* 23:95. https://doi.org/10.1186/s13059-022-02655-5

- **Versions planned:** ALDEx2 1.44.0 (Bioconductor 3.23, https://bioconductor.org/packages/release/bioc/html/ALDEx2.html); LinDA through MicrobiomeStat 1.4 (CRAN, 2026-03-03, https://cran.r-project.org/web/packages/MicrobiomeStat/index.html).
- **Role:** the third DA method in the consensus is one of these two, still to be chosen. In plain terms, we trust a species difference when most methods see it. Technically, a species counts as a consistent hit when at least 2 of the 3 methods agree in direction and significance.

### Nearing et al. 2022

Nearing JT, Douglas GM, Hayes MG, MacDonald J, Desai DK, Allward N, et al. 2022. Microbiome differential abundance methods produce different results across 38 datasets. *Nature Communications* 13:342. https://doi.org/10.1038/s41467-022-28034-z

- **Supports:** a consensus across DA methods instead of a single method.
- **Findings:** 14 DA methods gave very different results across 38 datasets; ALDEx2 and ANCOM-II were the most consistent, and the authors recommend a consensus approach.
- **Limit:** all 38 datasets were 16S amplicon data (sequencing of one bacterial marker gene rather than all DNA), and the method found consistent was ANCOM-II, not ANCOM-BC2.

### Pelto et al. 2025

Pelto J, Auranen K, Kujala JV, Lahti L. 2025. Elementary methods provide more replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics* 26(2):bbaf130. https://doi.org/10.1093/bib/bbaf130

- **Supports:** adding a simple test to the consensus as a check.
- **Findings:** across 53 datasets (16S or shotgun), elementary methods (a Wilcoxon test or linear regression on relative abundances, or logistic regression on presence and absence) gave the most replicable results.

### Schloss 2024

Schloss PD. 2024. Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses. *mSphere* 9(2):e00354-23. https://doi.org/10.1128/msphere.00354-23

- **Supports:** alpha diversity by repeated rarefaction.
- **Findings:** in plain terms, rarefaction randomly subsamples every sample down to the same number of reads, many times over, so that a deeper sample does not look more diverse only because it was sequenced more. Schloss found it the only method that controlled uneven sequencing effort for common alpha and beta diversity metrics, especially when depth differs between groups. This matters for nanopore runs, because barcoded samples that share a flow cell can receive very different numbers of reads.
- **Limit:** 12 amplicon datasets; untested on ONT shotgun counts.

### Nygaard, Rødland and Hovig 2016

Nygaard V, Rødland EA, Hovig E. 2016. Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics* 17(1):29-39 (published online 2015-08-13). https://doi.org/10.1093/biostatistics/kxv027

- **Supports:** modeling flow cell as a block instead of batch-correcting the counts.
- **Findings:** batch-removal methods that keep group differences can inflate confidence when groups are unbalanced across batches. When groups are only partly balanced across flow cells, the warning applies to removing the batch before testing, while a flow-cell covariate or random intercept (a per-flow-cell baseline), which the primary analysis in [`downstream_analysis.md`](downstream_analysis.md) uses, keeps the uncertainty honest; the design check of the study step (`design/design_check.txt`) shows how the groups are spread across runs before any test.
- **Limit:** microarray data; the argument transfers, but the paper does not test microbiome counts.

### ConQuR and MMUPHin (sensitivity only)

Ling W, Lu J, Zhao N, Lulla A, Plantinga AM, Fu W, et al. 2022. Batch effects removal for microbiome data via conditional quantile regression. *Nature Communications* 13:5418. https://doi.org/10.1038/s41467-022-33071-9

Ma S, Shungin D, Mallick H, Schirmer M, Nguyen LH, Kolde R, Franzosa E, Vlamakis H, Xavier R, Huttenhower C. 2022. Population structure discovery in meta-analyzed microbial communities and inflammatory bowel disease using MMUPHin. *Genome Biology* 23:208. https://doi.org/10.1186/s13059-022-02753-4

- **Version planned:** not chosen.
- **Role:** batch correction kept as a sensitivity analysis only, for example if failed samples break the balance of groups within a flow cell.

## Assembly and MAGs

The references below support the mags step, which rebuilds genomes from the clean reads (MAGs, metagenome-assembled genomes, that is, contigs of a mixed sample grouped, or binned, by sequence composition and coverage). The tools live in four images of their own (`assembly.sif`, `binning.sif`, `mag_quality.sif` and `gtdbtk.sif`), and the citations added on 2026-12-22 were checked against PubMed.

### nanoMDBG (metaMDBG)

Benoit G, James R, Raguideau S, Alabone G, Goodall T, Chikhi R, Quince C. 2026. High-quality metagenome assembly from nanopore reads with nanoMDBG. *Nature Communications* 17:3556. https://doi.org/10.1038/s41467-026-69760-y

- **Version used:** metaMDBG 1.4 (nanoMDBG mode, `--in-ont`), in `assembly.sif`. Source: https://github.com/GaetanBenoitDev/metaMDBG
- **Role:** the assembler. On 50 Gbp of ONT human gut data it took about 5 h and 17 GB of peak memory, against about 8 h and 115 GB for metaFlye, and recovered about 80 near-complete MAGs against 59.

### Delgado and Andersson 2022

Delgado LF, Andersson AF. 2022. Evaluating metagenomic assembly approaches for biome-specific gene catalogues. *Microbiome* 10(1):72. https://doi.org/10.1186/s40168-022-01259-2

- **Supports:** running both the assembly of each sample and the co-assembly of all samples. The combination gave a larger non-redundant gene set, with more complete genes, than either approach alone.
- **Limit:** short reads from 124 Baltic Sea samples, evaluated by gene content and not by MAGs.

### SemiBin2

Pan S, Zhao XM, Coelho LP. 2023. SemiBin2: self-supervised contrastive learning leads to better MAGs for short- and long-read sequencing. *Bioinformatics* 39(Supplement_1):i21-i29. https://doi.org/10.1093/bioinformatics/btad209

- **Version used:** 2.6.2, in `binning.sif`, with two lines changed to lower the memory of the training, which give the same result ([`pipeline_notes.md`](pipeline_notes.md#binning)). Source: https://github.com/BigDataBiology/SemiBin
- **Role:** multi-sample binning in long-read mode across the samples of the runs in `--study_runs`.

### Han, Wang and Zhu 2025

Han H, Wang Z, Zhu S. 2025. Benchmarking metagenomic binning tools on real datasets across sequencing platforms and binning modes. *Nature Communications* 16:2865. https://doi.org/10.1038/s41467-025-57957-6

- **Supports:** multi-sample binning with SemiBin2.
- **Findings:** multi-sample binning (each sample assembled on its own, contigs binned with coverage from all samples) beat single-sample binning on long reads, and SemiBin2 was among the top three binners for long-read multi-sample data.
- **Limit:** co-assembly binning was benchmarked only for short reads, so the paper supports the assembly of each sample and says nothing about the pooled assembly of long reads, which `enable_coassembly` turns off.

### CheckM2

Chklovski A, Parks DH, Woodcroft BJ, Tyson GW. 2023. CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning. *Nature Methods* 20(8):1203-1212. https://doi.org/10.1038/s41592-023-01940-w

- **Version used:** CheckM2 1.1.0 with its reference database version 3 (https://zenodo.org/records/14897628), in `mag_quality.sif`. Source: https://github.com/chklovski/CheckM2
- **Role:** estimates the completeness and contamination of each genome.

### MIMAG standard

Bowers RM, Kyrpides NC, Stepanauskas R, Harmon-Smith M, Doud D, Reddy TBK, et al. 2017. Minimum information about a single amplified genome (MISAG) and a metagenome-assembled genome (MIMAG) of bacteria and archaea. *Nature Biotechnology* 35(8):725-731. https://doi.org/10.1038/nbt.3893

- **Used for:** the quality classes of the `quality` column in `mags.tsv` and the default limits of `mag_min_completeness` and `mag_max_contamination`.

### galah and skani

Shaw J, Yu YW. 2023. Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nature Methods* 20(11):1661-1665. https://doi.org/10.1038/s41592-023-02018-3

- **Version used:** galah 0.8.0 (https://github.com/wwood/galah), which calls skani for the comparisons (its version is resolved when `mag_quality.sif` is built and listed in the image).
- **Role:** groups genomes of the same species at 95% ANI and keeps the best one.

### Jain et al. 2018

Jain C, Rodriguez-R LM, Phillippy AM, Konstantinidis KT, Aluru S. 2018. High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. *Nature Communications* 9(1):5114. https://doi.org/10.1038/s41467-018-07641-9

- **Supports:** 95% ANI as the species boundary (`mag_ani`). Of about 8 billion genome pairs, 99.8% had more than 95% ANI within a species or less than 83% between species.

### GTDB-Tk

Chaumeil PA, Mussig AJ, Hugenholtz P, Parks DH. 2022. GTDB-Tk v2: memory friendly classification with the genome taxonomy database. *Bioinformatics* 38(23):5315-5316. https://doi.org/10.1093/bioinformatics/btac672

- **Version used:** GTDB-Tk 2.9.0 with the GTDB r232 reference package, in `gtdbtk.sif`. Source: https://github.com/Ecogenomics/GTDBTk
- **Role:** names each MAG in the same taxonomy release as the default Kraken2 and sylph databases, down to the lowest rank its position in the reference tree supports.

### CoverM

Aroney STN, Newell RJP, Nissen JN, Camargo AP, Tyson GW, Woodcroft BJ. 2025. CoverM: read alignment statistics for metagenomics. *Bioinformatics* 41(4):btaf147. https://doi.org/10.1093/bioinformatics/btaf147

- **Version used:** 0.8.0, in `assembly.sif`. Source: https://github.com/wwood/CoverM
- **Role:** counts the reads of each sample aligned to each MAG and computes relative abundance, mean coverage and covered fraction.

### tRNAscan-SE and barrnap

Chan PP, Lin BY, Mak AJ, Lowe TM. 2021. tRNAscan-SE 2.0: improved detection and functional classification of transfer RNA genes. *Nucleic Acids Research* 49(16):9077-9096. https://doi.org/10.1093/nar/gkab688

- **Version used:** tRNAscan-SE 2.0.13 and barrnap 1.10.6 (no paper; https://github.com/tseemann/barrnap), both in `mag_quality.sif`.
- **Role:** find the tRNA and rRNA genes that the high-quality class of MIMAG requires.

### Sereika et al. 2022

Sereika M, Kirkegaard RH, Karst SM, Michaelsen TY, Sørensen EA, Wollenberg RD, Albertsen M. 2022. Oxford Nanopore R10.4 long-read sequencing enables the generation of near-finished bacterial genomes from pure cultures and metagenomes without short-read or reference polishing. *Nature Methods* 19(7):823-826. https://doi.org/10.1038/s41592-022-01539-7

- **Supports:** no separate polishing step. R10.4 reads alone produced near-finished MAGs.

## Function and methylation

The references below support the function step, which annotates and counts the genes of the assembled sequences, and the methylation step, which finds the methylated motifs of each MAG.

### KofamScan and KOfam

Aramaki T, Blanc-Mathieu R, Endo H, Ohkubo K, Kanehisa M, Goto S, Ogata H. 2020. KofamKOALA: KEGG Ortholog assignment based on profile HMM and adaptive score threshold. *Bioinformatics* 36(7):2251-2252. https://doi.org/10.1093/bioinformatics/btz859

- **Version used:** KofamScan 1.3.0 with the KOfam archive of 2026-10-01.
- **Supports:** assigning KEGG orthologs with one score threshold per family, with accuracy comparable to the best tools in the paper.

### MMseqs2 Linclust

Steinegger M, Söding J. 2018. Clustering huge protein sequence sets in linear time. *Nature Communications* 9(1):2542. https://doi.org/10.1038/s41467-018-04964-5

- **Version used:** MMseqs2 18-8cc5c (`easy-linclust`).
- **Supports:** grouping nearly identical proteins before the annotation, in a time that grows in proportion to their number.

### Single-copy ribosomal proteins

Hug LA, Baker BJ, Anantharaman K, Brown CT, Probst AJ, Castelle CJ, et al. 2016. A new view of the tree of life. *Nature Microbiology* 1:16048. https://doi.org/10.1038/nmicrobiol.2016.48

- **Supports:** the set of 16 ribosomal proteins whose median depth stands for one genome. The paper used them to build a tree, so their use as a ruler of genome copies is our choice, tested on public reads ([`pipeline_notes.md`](pipeline_notes.md#function_tables)).

### modkit

Oxford Nanopore Technologies. modkit. https://github.com/nanoporetech/modkit (documentation: https://software-docs.nanoporetech.com/modkit/)

- **Version used:** 0.6.4.
- **Supports:** the counts of modified bases per position, the confidence threshold (10th percentile by default) and the search for methylated motifs.

### Gut-brain and gut metabolic modules

Valles-Colomer M, Falony G, Darzi Y, Tigchelaar EF, Wang J, Tito RY, et al. 2019. The neuroactive potential of the human gut microbiota in quality of life and depression. *Nature Microbiology* 4(4):623-632. https://doi.org/10.1038/s41564-018-0337-x

Vieira-Silva S, Falony G, Darzi Y, Lima-Mendez G, Garcia Yunta R, Okuda S, et al. 2016. Species-function relationships shape ecological properties of the human gut microbiome. *Nature Microbiology* 1(8):16088. https://doi.org/10.1038/nmicrobiol.2016.88

- **Not in the pipeline:** the modules are calculated in R, from the KO table of the function step. The program is Omixer-RPM (https://github.com/raeslab/omixer-rpm; no version number is shown for the program, not verified) with the gut-brain module definitions from https://github.com/raeslab/GBMs.
- **Role:** turning a table of KEGG orthologs (KOs, gene families with a known function in the Kyoto Encyclopedia of Genes and Genomes) into module abundances: gut-brain modules (GBMs, Valles-Colomer 2019) and gut metabolic modules (GMMs, Vieira-Silva 2016). The KO table comes from the function step, because HUMAnN has no documented support for long reads. This is the layer that could connect the gut microbiome to neuroactive pathways, as Valles-Colomer 2019 did with depression and quality of life.

## Project practices

These references shape how we write, review and release the pipeline rather than what it computes.

### The Turing Way

The Turing Way Community. 2025. The Turing Way: A handbook for reproducible, ethical and collaborative research (version 1.2.3). Zenodo. https://doi.org/10.5281/zenodo.15213042 (all versions: https://doi.org/10.5281/zenodo.3233853)

- **Version used:** v1.2.3 (2025-04-14). The live book (https://book.the-turing-way.org/) is built from the main branch, and some of its pages are older or newer than the tagged release.
- **Role:** guidance for the repository layout (methods and environment in git, data and results outside), the README, commit messages (a summary line of 50 characters or fewer in the imperative, a body wrapped at about 72), code review and `CITATION.cff`. We take git commands from git's own documentation (for example https://git-scm.com/docs/git-merge), because some command examples in the book are wrong.

### Keep a Changelog

Keep a Changelog, version 1.1.0. https://keepachangelog.com/en/1.1.0/ Authors and date (not verified).

- **Role:** the format of `CHANGELOG.md` (an Unreleased section, then Added, Changed, Deprecated, Removed, Fixed and Security), and the source of the `remove:` and `security:` commit prefixes in [`CONTRIBUTING.md`](../CONTRIBUTING.md).

### Semantic Versioning

Semantic Versioning, version 2.0.0. https://semver.org/ Authors and date (not verified).

- **Role:** the version numbers in `CHANGELOG.md`, `CITATION.cff` and the Nextflow manifest (MAJOR.MINOR.PATCH, starting at 0.1.0).

### Conventional Commits

Conventional Commits, version 1.0.0. https://www.conventionalcommits.org/en/v1.0.0/ Authors and date (not verified).

- **Role:** the specification behind the optional `docs:`, `test:` and `build:` commit prefixes in `CONTRIBUTING.md`. It mandates only `feat:` and `fix:`; the other three are types recommended by @commitlint/config-conventional, which the specification cites as an example of further types. The Turing Way itself defines no prefixes.

### Contributor Covenant

Contributor Covenant, version 2.1. https://www.contributor-covenant.org/version/2/1/code_of_conduct/ Authors and date (not verified).

- **Role:** [`CODE_OF_CONDUCT.md`](../CODE_OF_CONDUCT.md) is adapted from it.

### Citation File Format

Citation File Format, schema version 1.2.0. https://github.com/citation-file-format/citation-file-format Authors and date (not verified).

- **Role:** the schema of [`CITATION.cff`](../CITATION.cff) (required keys `authors`, `cff-version`, `message` and `title`). Its message sends readers to this file for the tools the pipeline runs, so a citation of the pipeline should always come with the citations above.

## Unverified points

- **sylph-tax authors:** The repository has no paper and no author list we could confirm, so we cite it without authors.
- **Keep a Changelog, Semantic Versioning, Conventional Commits, Contributor Covenant and the Citation File Format:** We cite them by name, version and URL only; their authors and dates were not checked.
- **Omixer-RPM version:** The repository shows no version number for the program.
- **Wright et al. 2023 article number:** Crossref returned volume and issue but no article number.
- **Kraken2 version behind the UHGG v3.0 database:** MGnify does not state it. The file header uses the standard table layout that Kraken2 2.17.2 loads, but we have not yet run a test classification with it.
- **GTDB release behind mouse-gut v1.0:** Not stated by MGnify; it is older than r232.
- **Resolved dependency versions:** The lock files that list every installed package (`/opt/conda/environment.lock` and `/opt/dpkg.lock`) are written when each image is built, so the versions of the packages below the pinned tools are known only from a built image; before a build, only the versions in `versions.txt` are known.
- **Dorado speed on the RTX A6000:** The "about 6.7 times faster" figure for HAC v6.1.0 over SUP v5.2.0 comes from Dorado 2.2.0's own batch-size table (peaks of 4.74e7 and 7.05e6 signal samples per second), without modification models; the cost with `4mC_5mC` and `6mA` loaded was measured for HAC v6.1.0 on an RTX 5090 (see [Dorado basecalling and modification models](#dorado-basecalling-and-modification-models)), not on an A6000 and not for SUP.
- **6mA report in dorado issue #1538:** One user's observation, unanswered by ONT; not a published result.
- **Claims we did not cite:** sylph's README states it was the most accurate profiler in ONT's independent benchmarks, but the source is a conference poster without published numbers, so we leave it out.
