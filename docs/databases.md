# Databases

This guide covers the reference databases of the pipeline: which one to use for each sample type and why, what each entry of [`references/database_catalog.tsv`](../references/database_catalog.tsv) is, how much disk and memory (RAM) each one takes, how `--step databases` downloads and verifies them, and what we already know is wrong or fragile in them. It complements the [README](../README.md) (installation and usage), [`specification.md`](specification.md) (what each step does and why) and [`pipeline_notes.md`](pipeline_notes.md) (module-level details). Sizes, versions and checksums come from the code, from the catalog and from the providers' own pages, which we checked on 2026-10-26; when we could not verify something, we say so where it appears. Sizes use two units: GB means 10^9 bytes and GiB means 2^30 bytes.

## Contents

- [Database for each sample type](#database-for-each-sample-type)
  - [Human stool](#human-stool)
  - [Mouse stool](#mouse-stool)
  - [Cell culture](#cell-culture)
- [Catalog of databases](#catalog-of-databases)
- [Recommended core set and disk budget](#recommended-core-set-and-disk-budget)
- [The databases step](#the-databases-step)
  - [Running the step](#running-the-step)
  - [Groups and names](#groups-and-names)
  - [Files already in databases_root](#files-already-in-databases_root)
  - [The catalog file](#the-catalog-file)
  - [Checksums](#checksums)
  - [The manifest](#the-manifest)
  - [Publish layout under databases_root](#publish-layout-under-databases_root)
  - [Database paths in the later steps](#database-paths-in-the-later-steps)
  - [Freezing a snapshot](#freezing-a-snapshot)
- [Known issues](#known-issues)
- [Adding a database or a host genome](#adding-a-database-or-a-host-genome)
  - [Add a row to the catalog](#add-a-row-to-the-catalog)
  - [Use a custom host FASTA or .mmi](#use-a-custom-host-fasta-or-mmi)
  - [Cell-line hosts in the catalog](#cell-line-hosts-in-the-catalog)
- [Databases left out](#databases-left-out)
- [Options and trade-offs](#options-and-trade-offs)

## Database for each sample type

A taxonomic profiler can only name what its reference database contains, since a read from an organism that is missing from the database is left unclassified or, worse, assigned to the closest relative that is in the database, so the database decides both how many reads we can name and which names reach the tables. The choice of database therefore follows the sample type, and the parameter files under `parameters/` already encode one choice per sample type.

| Sample type | Parameter files | Kraken2 database (`kraken2_db_name`) | sylph cross-check (`sylph_db_name`, `sylph_taxonomy`) | Host index (`host_name`) | Optional second host pass (`host_deacon_name`) |
|---|---|---|---|---|---|
| Human stool | `parameters/human_stool/` | `human-gut_v3.0` | `gtdb-r232-c200-dbv2`, `GTDB_r232` | `human-t2t-hla-argos985` | off by default; `panhuman-1` |
| Mouse stool | `parameters/mouse_stool/` | `mouse-gut_v1.0` | `gtdb-r232-c200-dbv2`, `GTDB_r232` | `mouse-mm39` | off by default; `panmouse-1` |
| Cell culture | `parameters/cell_culture/` | `pluspf_16_20260626` | off (`enable_sylph: false`) | `human-t2t-hla-argos985` for human lines; change it for other lines | off |

The pipeline profiles each sample with two tools, the first of which, Kraken2 (version 2.17.2), breaks every read into short subsequences (k-mers of 35 bases), looks them up in the database and assigns the read to the lowest taxon consistent with its hits, reporting an integer number of reads per taxon at every rank (species, genus, family and so on). The second tool, sylph (version 1.0.0), works on the whole sample instead: it compares the short sequences of the sample with each reference genome and reports the genomes whose estimated similarity reaches the species threshold. Technically, Kraken2 is a k-mer classifier with lowest-common-ancestor assignment (`kraken2_min_hit_groups` 2 and `kraken2_confidence` 0.0, that is, no confidence filter), while sylph estimates containment ANI (average nucleotide identity) with a coverage correction and a 95% ANI species cutoff, giving relative abundances but no read counts for long reads. In other words, Kraken2 produces the counts for the analysis and sylph is an independent check of which species are present.

### Human stool

For human stool the parameter files use the Kraken2 database of UHGG v3.0 (`human-gut_v3.0`). UHGG (Unified Human Gastrointestinal Genome catalog) is a genome collection kept by MGnify (the microbiome resource of the European Bioinformatics Institute, EBI): genomes recovered from the human gut, grouped into species clusters (286,621 genomes in 6,461 clusters in v3.0) and named with release r232 of the GTDB taxonomy. GTDB (Genome Taxonomy Database) is a taxonomy of bacteria and archaea built from genome sequences, and it renames many genera and families relative to the NCBI (National Center for Biotechnology Information) taxonomy that most of the older literature uses.

UHGG v3.0 is the default for human stool for four reasons, the first being that UHGG is a gut-specific genome collection: the HumGut paper (Hiseni et al., 2021) reported that a UHGG-based Kraken2 database classified on average 86% of the reads of gut metagenomes against 44% for the standard Kraken2 database (2021 builds), although a higher classified fraction is not by itself a higher accuracy. Second, Kraken2 gives integer read counts at every rank, which is what the downstream count models need. Third, its index file (`hash.k2d`, 21,988,185,264 bytes, about 22 GB) fits in the 32 GB that each Kraken2 task requests by default (`kraken2_memory`), and `kraken2_memory_mapping` lets a machine with less free RAM read it from disk instead (see the notes under [Catalog of databases](#catalog-of-databases)). Fourth, sylph uses the same GTDB release, so most species names join directly between the two tools, with exceptions listed under [Known issues](#known-issues). The older v2.0.2 stays in the catalog for continuity with analyses that used it (see [Options and trade-offs](#options-and-trade-offs)).

The sylph cross-check uses `gtdb-r232-c200-dbv2`, a sylph database of the GTDB r232 species representatives (199,923 species), together with the `GTDB_r232` taxonomy file read by sylph-tax 1.9.2. There is no usable UHGG database for sylph (see [Databases left out](#databases-left-out)), which is why the cross-check runs against the whole GTDB release rather than against the gut genome collection.

Host removal uses Hostile (a tool that removes host reads by aligning them to a host genome) with its `human-t2t-hla-argos985` index. It is the T2T-CHM13v2.0 human genome (a complete, telomere-to-telomere assembly) plus HLA (human leukocyte antigen) alleles from IPD-IMGT/HLA 3.51, with the positions it shares with 985 bacterial genomes of the FDA-ARGOS collection (reference-grade microbial genomes curated by the US Food and Drug Administration) masked, so that bacterial reads are less likely to be removed by mistake (0.010% of positions are masked). Hostile distributes it as a gzip-compressed FASTA file (the plain-text format for sequences without quality scores), and the databases step builds from it the index (`.mmi`) of minimap2 (the aligner that places each read on the host genome). The rule is simple: a read is removed when its best alignment lands on the host genome. Technically, Hostile 2.0.2 runs minimap2 on the `.mmi` that the databases step built with the preset for Oxford Nanopore Technologies (ONT) reads (`map-ont`) and treats any mapped primary record as host, with no mapping-quality or aligned-fraction threshold; in the Hostile paper this design let through 0.038% of human reads in ONT data, and the masked index cut false removals of bacterial reads from 891 to 251, a gain measured on the same genomes used for masking.

Hostile reads FASTQ files (plain-text reads with per-base quality scores) and drops the methylation tags, so the pipeline uses it only to decide which read IDs to keep and then copies those reads, unchanged, from the original BAM file (Binary Alignment Map, the compressed format that carries the reads, their methylation tags and the header naming the basecalling models), in the same pass that applies the length and quality filter. An optional second pass (`host_deacon_name`) runs Deacon (a filter that removes reads sharing enough short sequences with the host, needing less memory than an alignment) with its `panhuman-1` index, built from a pangenome (genomes from many people, covering more human variation than one reference). This pass adds human haplotype diversity, raising the sensitivity for human reads that differ from the single reference at a small loss of microbial reads, a privacy option that each study weighs against its ethics approval and the data protection law that applies to it (for example the GDPR in the European Union or the LGPD in Brazil; see [Data protection](../README.md#data-protection)).

### Mouse stool

For mouse stool the parameter files use `mouse-gut_v1.0`, the Kraken2 database of MGnify's mouse gut genome collection v1.0 (December 2023; 112,951 genomes in 2,847 species; `hash.k2d` 11,754,184,440 bytes, about 11.8 GB). It is the only mouse version on the MGnify FTP site, so there is no newer alternative to weigh. The host index is Hostile's `mouse-mm39` (the GRCm39 mouse genome), which a sha256 check (SHA-256, a file fingerprint; see [Checksums](#checksums)) showed to be byte-identical to the NCBI assembly GCF_000001635.27. Two caveats follow from these choices. The mouse genome collection was built with an older GTDB release than r232, so its names do not join directly with the sylph output, and mm39 is not masked against bacterial genomes, so somewhat more bacterial reads may be removed as host than with the masked human index (not quantified). Deacon's `panmouse-1` index is available as an optional second pass, as for human.

### Cell culture

In cell culture the question changes, because the aim is to screen for contamination (bacteria such as Mycoplasma, fungi, viruses) in a sample that should contain only host cells, and a gut genome collection would miss most of what such a screen looks for. For this reason the parameter files use `pluspf_16_20260626`, the Kraken2 PlusPF database capped at 16 GB from Ben Langmead's index collection (build 2026-06-26), which holds RefSeq (NCBI's curated collection of reference sequences) bacteria, archaea, viruses, plasmids, human, UniVec vector sequences, protozoa and fungi. Its index (14.9 GB) fits in memory, and `parameters/cell_culture/profiling.yaml` sets `kraken2_memory` to 24 GB. The sylph cross-check is off (`enable_sylph: false` in `profiling.yaml` and `study.yaml`), and `parameters/cell_culture/databases.yaml` leaves `sylph` out of `databases` (`dorado_models,kraken2,host`), so its database is not downloaded; GTDB covers bacteria and archaea only, so sylph would not see fungal or viral contaminants either.

The host index must match the cell line: the parameter files default to `human-t2t-hla-argos985`, which fits human lines (HEK293 and HeLa, for example); the catalog also has CHO (Chinese hamster ovary), Vero and bovine genomes, and murine lines use `mouse-mm39` (see [Cell-line hosts in the catalog](#cell-line-hosts-in-the-catalog)). Four caveats apply. PlusPF contains the human genome but no mouse, hamster or monkey genome, so host reads that escape depletion against the right genome would surface as unclassified reads or spurious hits. The capped build trades some sensitivity and accuracy for size, as its own download page states. We have not checked how sensitive PlusPF-16 is for Mycoplasma. Finally, in contamination screening the reporting is inverted: the quantity of interest is the number of non-host reads and what they classify as.

For the same reason, a clean culture may leave no read at all after host depletion and the length and quality filter, and the pipeline treats that as a result rather than as an error. The sample stays in `read_accounting.tsv` with `clean_reads` 0, the filter task writes a warning to its log and no FASTQ for it, and profiling leaves it out with a warning that names it. In other words, a culture with nothing left appears in the read accounting table and is absent from the Kraken2 tables, so its zero has to be read from the former.

## Catalog of databases

The catalog (`references/database_catalog.tsv`) lists every reference the databases step can download, one row per file. The three MGnify Kraken2 databases have six rows each (`hash.k2d`, `opts.k2d`, `taxo.k2d`, `seqid2taxid.map`, `taxonomy/names.dmp` and `taxonomy/nodes.dmp`), and every other entry has a single row. Dorado models are not in the catalog, because `dorado download` fetches them by name. Dorado is ONT's basecaller, the program that turns the raw electrical signal recorded by a flow cell (ONT's single-use sequencing chip) and stored in POD5 files (ONT's raw signal format) into DNA sequence on a GPU (graphics processing unit). The table has one row per database name plus the three default Dorado models. Its upstream checksum column says whether the provider publishes an md5 or a sha256 value (MD5 is another standard file fingerprint, like SHA-256; see [Checksums](#checksums)) that the databases step can check after the download.

| Kind | Name | Description | Version / release | Size on disk | RAM needed | Upstream checksum | Source |
|---|---|---|---|---|---|---|---|
| dorado_model | `dna_r10.4.1_e8.2_400bps_hac@v6.1.0` | HAC (high accuracy) basecalling model for R10.4.1 flow cells (the ONT pore chemistry), 400 bases per second, 5 kHz | HAC v6.1.0, added in Dorado 2.2.0 for bacterial DNA with atypical modifications | 26,088,162 B as a zip (unpacked size not measured) | GPU: about 16.7 GB on an RTX A6000 at the fastest batch size of Dorado 2.2.0's batch table (without modification models); 24.6 GB measured with both modification models on one RTX 5090; host RAM not documented | none used; we record a tree sha256 | ONT, through `dorado download` (Dorado 2.2.0) |
| dorado_model | `dna_r10.4.1_e8.2_400bps_hac@v6.1.0_4mC_5mC@v1` | modified-base model for 4mC and 5mC (N4-methylcytosine and 5-methylcytosine), run with the HAC model | v1 | 11,844,689 B as a zip | adds to the basecaller (not documented) | none used; tree sha256 | ONT, through `dorado download` |
| dorado_model | `dna_r10.4.1_e8.2_400bps_hac@v6.1.0_6mA@v1` | modified-base model for 6mA (N6-methyladenine), run with the HAC model | v1 | 11,840,330 B as a zip | adds to the basecaller (not documented) | none used; tree sha256 | ONT, through `dorado download` |
| kraken2 | `human-gut_v3.0` | Kraken2 database of UHGG v3.0, human gut (6 files) | v3.0 (files 2026-09-30, README 2026-10-21); GTDB r232; 286,621 genomes, 6,461 species clusters (6,348 Kraken2 species) | about 22.0 GB (`hash.k2d` 21,988,185,264 B; `seqid2taxid.map` about 33 MB; `taxo.k2d` about 620 KB) | about 22 GB (`kraken2_memory` 32 GB) | No | EBI FTP (MGnify) |
| kraken2 | `human-gut_v2.0.2` | Kraken2 database of UHGG v2.0.2, an earlier release kept for continuity (6 files) | v2.0.2; GTDB r202; 289,232 genomes, 4,744 species clusters | about 16.6 GB (`hash.k2d` 16,646,574,112 B, plus small files) | about 17 GB | No | EBI FTP (MGnify) |
| kraken2 | `mouse-gut_v1.0` | Kraken2 database of the MGnify mouse gut genome collection (6 files) | v1.0 (December 2023); GTDB release not stated; 112,951 genomes, 2,847 species | about 11.8 GB (`hash.k2d` 11,754,184,440 B, plus small files) | about 12 GB | No | EBI FTP (MGnify) |
| kraken2_tar | `pluspf_16_20260626` | Kraken2 PlusPF capped at 16 GB: RefSeq bacteria, archaea, viruses, plasmids, human, UniVec, protozoa and fungi | build 2026-06-26 (RefSeq snapshot not stated) | index 14.9 GB; the 11,961,082,009 B archive is deleted after extraction | about 15 GB (`kraken2_memory` 24 GB in `cell_culture`) | Yes, md5 of the archive | Langmead index collection (AWS S3) |
| sylph | `gtdb-r232-c200-dbv2` | sylph two-stage database of GTDB species representatives | GTDB r232 (released 2026-04-15), 199,923 species; c200 (built with sylph's default c=200), dbv2 format (needs sylph >= 1.0.0) | 20,044,737,329 B (20.0 GB, 18.7 GiB) | about 5 GB | Yes, md5 (server-side hash of the Google Cloud Storage mirror; the sylph docs publish none) | sylph-stuff mirror on Google Cloud Storage |
| sylph_taxonomy | `GTDB_r232` | GTDB r232 lineage metadata used by sylph-tax to name genomes | r232, read by sylph-tax 1.9.2 (`-t GTDB_r232`) | 5,474,219 B | small (not measured) | Yes, md5 (Zenodo record) | Zenodo record 19646381 |
| host | `human-t2t-hla-argos985` | Hostile human index: T2T-CHM13v2.0 plus HLA, masked against 985 FDA-ARGOS genomes | HLA from IPD-IMGT/HLA 3.51; 0.010% of positions masked | `.fa.gz` 985,301,635 B plus the `.mmi` built locally (not measured) | about 7 to 14 GB for Hostile (see notes) | Yes, sha256 (Hostile `manifest.json`) | Hostile object storage (Oracle Cloud) |
| host | `human-t2t-hla` | the same human index without masking (Hostile's default) | HLA from IPD-IMGT/HLA 3.51 | `.fa.gz` 985,508,548 B plus `.mmi` (not measured) | 7.2 to 8.0 GB in the Deacon preprint (Hostile 2.0.0 with this index); 13 to 14 GB in the Hostile paper | Yes, sha256 (Hostile `manifest.json`) | Hostile object storage |
| host | `mouse-mm39` | GRCm39 mouse genome, unmasked | GRCm39 (GCF_000001635.27), index dated 2024-11 | `.fa.gz` 834,262,758 B plus `.mmi` (not measured) | not measured | Yes, sha256 (Hostile `manifest.json`) | Hostile object storage |
| host | `cho-crigri-picrh-1.0` | Chinese hamster genome, for CHO cells | GCF_003668045.3 CriGri-PICRH-1.0; 2,366,634,374 bp | compressed size not recorded, plus `.mmi` | not measured | Yes, md5 | NCBI Genomes FTP |
| host | `vero-who-p1.0` | African green monkey genome of the Vero cell line | GCA_015252025.1 Vero_WHO_p1.0 (GenBank record); 2,937,827,970 bp | compressed size not recorded, plus `.mmi` | not measured | Yes, md5 | NCBI Genomes FTP |
| host | `bovine-ars-ucd2.0` | cattle genome, for DNA carried in by fetal bovine serum | GCF_002263795.3 ARS-UCD2.0; 2,770,669,782 bp | compressed size not recorded, plus `.mmi` | not measured | Yes, md5 | NCBI Genomes FTP |
| deacon | `panhuman-1` | Deacon minimizer index of the human pangenome (Human Pangenome Reference Consortium year 1, CHM13v2.0 and GRCh38.p14, minus FDA-ARGOS bacteria and RefSeq viruses) | index format v3, 2025-10-07 (Zenodo 17288185) | 3,279,263,603 B | about 5 GB | None on the object storage or in the Deacon README (Zenodo record not checked) | Hostile object storage (also on Zenodo) |
| deacon | `panmouse-1` | Deacon minimizer index of GRCm39 plus the PRJEB47108 mouse strains, minus bacteria and viruses | index format v3, 2025-11-24 (Zenodo 17699167) | 4,408,334,931 B | not documented | None on the object storage or in the Deacon README (Zenodo record not checked) | Hostile object storage (also on Zenodo) |
| checkm2 | `checkm2_v3` | CheckM2 reference proteins annotated with KEGG orthologs, as a DIAMOND database | database version 3 (Zenodo 14897628), the one CheckM2 1.1.0 requires | see the manifest | see [`parameters.md`](parameters.md#mags) (`checkm2_low_memory`) | Yes, sha256 of the extracted file (from the CheckM2 code) | Zenodo |
| gtdbtk | `gtdbtk_r232` | GTDB-Tk reference package: marker genes, alignments, placement trees and genome sketches | GTDB r232, the release of the Kraken2 and sylph defaults; needs GTDB-Tk 2.9.0 | 60,806,405,195 B archive, about 100 GB extracted, both present during the extraction | about 15 GB for the comparison with the GTDB genomes (in batches of 50 MAGs), plus the placement of the genomes without a close species, limited by `gtdbtk_memory` | Yes, md5 of the archive | GTDB data server |
| kofam, kofam_list | `kofam_2026-10-01` | KOfam: one protein profile per KEGG ortholog, and the list of KOs with the score threshold of each profile | archive of 2026-10-01, the dated folder of GenomeNet, so the same release can be downloaded again | about 1.5 GB and 896 KB compressed | not measured | None published; the manifest records one combined SHA-256 for the profiles, which are thousands of files, and one for the list | GenomeNet |

Notes on the table:

- Byte counts are the HTTP Content-Length values reported by each provider. The `db_manifest_<timestamp>.tsv` written by the databases step records the real size of every file after download, including the `.mmi` indexes and the unpacked Dorado folders that we could not measure beforehand.
- By default Kraken2 loads the whole `hash.k2d` into memory, so the RAM it needs is about the size of that file. The `kraken2` process label runs one sample at a time (`maxForks = 1`), so only one copy of the index sits in memory. Its memory request comes from `kraken2_memory`, which can be changed on the command line, in a `-params-file` (as `parameters/cell_culture/profiling.yaml` does) or in a profile, because the label reads it when each task starts. Under the `slurm` profile this request becomes the memory of each Kraken2 job, while the `local` profile caps every request at 12 GB, which only changes how Nextflow schedules tasks, so a workstation still needs free RAM close to the size of `hash.k2d`.
- With `kraken2_memory_mapping` set to `true` (default `false`), Kraken2 runs with `--memory-mapping` and reads the database from disk instead of loading it into RAM, for machines with less free RAM than the database. The operating system keeps the parts already read in its page cache, so on a local SSD with free RAM near the database size the later samples run faster than the first; when RAM is short, classification becomes much slower, and a database on network storage should not be memory-mapped.
- For host indexes, the Hostile paper reports a peak of about 13 to 14 GB of RAM for long reads, and a later benchmark (the Deacon preprint, Hostile 2.0.0 with its default unmasked index on an Apple M1 Pro laptop) measured 7.2 to 8.0 GB. The host depletion process requests 32 GB (`cpu_high` label). RAM for the mouse and cell-line indexes has not been measured.
- Deacon (version 0.18.0) filters reads by shared minimizers (short, representative k-mers), which is why its indexes are smaller and need less RAM than a full alignment index.
- From each MGnify Kraken2 folder we download only six files: the three `.k2d` files Kraken2 needs, the two taxonomy files read by taxpasta (the tool that merges per-sample Kraken2 reports into count tables), and `seqid2taxid.map` (the map from each reference sequence to its taxon, which a future Bracken build would also need). Bracken (a tool that re-estimates species abundances from Kraken2 output, using a k-mer distribution built for one read length) is not in the default path (see [`specification.md`](specification.md)). We skip `database.kraken` (3,048,847,240 B for v3.0), the Bracken `kmer_distrib` files (available only for reads of 50 to 250 bases) and `library/library.fna` (15,310,228,224 B for v3.0); if long-read Bracken distributions are ever built, `database.kraken` has to be added to the catalog.
- The Vero RefSeq record (GCF_015252025.1) is suppressed, which is why the catalog points to its GenBank twin GCA_015252025.1. The current RefSeq reference for the species, GCF_047675955.1 (Chlorocebus sabaeus, mChlSab1.0.hap1), is an alternative.
- The SUP (super accuracy) v5.2.0 model, the alternative to the default HAC v6.1.0 at a higher GPU cost, is larger: `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` is 186,952,858 B as a zip, and its `4mC_5mC@v1` and `6mA@v1` models are about 38.2 MB each; it uses about 15 GB of GPU memory at the fastest batch size of Dorado's table on an A6000. The databases step downloads whichever models `basecall_model` and `basecall_mods` name.

## Recommended core set and disk budget

The core set is what a human stool study needs, plus two Kraken2 databases that are useful for comparison, UHGG v2.0.2 and the broad PlusPF-16. The default human stool run of the databases step (`--databases dorado_models,kraken2,sylph,host`) downloads the first four rows of the table below; the other two need extra runs with a different `kraken2_db_name`.

| Item | Group | Disk |
|---|---|---|
| Dorado models: HAC v6.1.0, `4mC_5mC@v1`, `6mA@v1` | `dorado_models` | about 0.05 GB (zip sizes; unpacked size not measured) |
| `human-gut_v3.0` | `kraken2` | about 22.0 GB |
| `gtdb-r232-c200-dbv2` and `GTDB_r232` | `sylph` | about 20.0 GB |
| `human-t2t-hla-argos985` (`.fa.gz` and `.mmi`) | `host` | about 1.0 GB plus the `.mmi` (not measured) |
| **Default human stool set** | | **about 43 GB plus the `.mmi`** |
| `human-gut_v2.0.2`, for comparison with analyses that used it | `kraken2` | about 16.6 GB |
| `pluspf_16_20260626`, for cell culture and a look at non-gut content | `kraken2` | 14.9 GB, plus about 12 GB for the archive while it is extracted |
| **Recommended core set** | | **about 75 GB plus the `.mmi`** |

Optional additions are `panhuman-1` (3.3 GB) for the second human host pass; the mouse set, made of `mouse-gut_v1.0` (about 11.8 GB), `mouse-mm39` (0.83 GB plus its `.mmi`) and optionally `panmouse-1` (4.4 GB); and one FASTA plus one `.mmi` per cell-line genome, whose sizes we have not recorded. Download tasks run in parallel (up to 4 at a time with the `local` profile, `queueSize = 4`, and up to 20 queued jobs with the `slurm` profile), and each file stays in the Nextflow work directory until its own task ends and it is moved to `databases_root`. The work directory therefore needs room for everything fetched at once: for the default human stool run, the 22 GB `hash.k2d` and the 20 GB sylph file together, and for PlusPF-16 the archive and the extracted index at the same time.

On a server or cluster shared by several users, the databases are best kept in one shared, read-only directory rather than in each user's space, passed to every step with `--databases_root`, so a single copy serves every user and every run, while the POD5 files, the `work/` folder and the results compete for the rest of the disk (see [Requirements](../README.md#requirements)). If disk becomes tight, sylph's single-stage `gtdb-r232-c1000-dbv1.syldb` (4.9 GB) is smaller but less sensitive. It is not in the catalog, and the default sylph path expects a file named `<name>.syl2db`, so using it would need a new catalog row plus an explicit `--sylph_db`.

## The databases step

### Running the step

The databases step runs on CPUs only and needs internet access on the machine where its tasks run, which under the `slurm` profile means the compute nodes of the cluster (see [Profiles](../README.md#profiles)). It uses two images (Apptainer container files, each carrying its tools at fixed versions), `images/preprocessing.sif` (wget 1.25.0, checksum tools, minimap2 2.31) and `images/dorado.sif` (`dorado download`). A typical call for human stool is:

```sh
nextflow run src/main.nf -profile local \
    -params-file parameters/human_stool/databases.yaml \
    --databases_root <shared_dir>/databases
```

To add the v2.0.2 database for a comparison afterwards, the step is run again with only the `kraken2` group and the other name:

```sh
nextflow run src/main.nf -profile local --step databases \
    --databases kraken2 --kraken2_db_name human-gut_v2.0.2 \
    --databases_root <shared_dir>/databases
```

The MGnify FTP server was slow during our checks (a 34.5 MB file took several minutes from one client), and the MGnify databases have no tarball, so about 22 GB come down file by file. We suggest testing the transfer speed from the machine that will download the databases before planning a run around it.

### Groups and names

`--databases` says which kinds of reference to fetch, and each kind then looks up one name in the catalog. The default is `dorado_models,kraken2,sylph,host`, and the two groups of the mags step, `checkm2` and `gtdbtk`, are downloaded only when they are named, since the second one alone takes about 100 GB of disk. The group of the function step, `kofam`, is also left out of the default:

```sh
nextflow run src/main.nf -profile local --step databases \
    --databases checkm2,gtdbtk,kofam \
    --databases_root <shared_dir>/databases
```

| Group in `--databases` | Parameter(s) that give the name | Catalog kind(s) searched | Files downloaded |
|---|---|---|---|
| `dorado_models` | `basecall_model`, `basecall_mods` | none (not in the catalog) | the basecalling model itself (`basecall_model`) plus one model per entry of `basecall_mods`, named `<basecall_model>_<mod>` (for example `dna_r10.4.1_e8.2_400bps_hac@v6.1.0_6mA@v1`) |
| `kraken2` | `kraken2_db_name` | `kraken2` or `kraken2_tar` | every row with that name |
| `sylph` | `sylph_db_name` and `sylph_taxonomy` | `sylph` and `sylph_taxonomy` | the sylph database and the sylph-tax metadata file |
| `host` | `host_name`, and `host_deacon_name` when it is set | `host`, and `deacon` | the host FASTA (then indexed) and, optionally, the Deacon index |
| `checkm2` | `checkm2_db_name` | `checkm2` | the CheckM2 archive, extracted (mags step only) |
| `gtdbtk` | `gtdbtk_db_name` | `gtdbtk` | the GTDB-Tk reference package, extracted (mags step only) |
| `kofam` | `kofam_db_name` | `kofam` and `kofam_list` | the KOfam profiles, extracted, and the list of KOs with their thresholds (function step only) |

If a requested name has no row of the expected kind, the run stops before downloading anything, with the message `Database '<name>' (<kinds>) is not in <catalog>; add a row for it (see docs/databases.md)`.

The group names are checked even earlier, before the catalog is read: a misspelled group (for example `kraken` instead of `kraken2`) or an empty `--databases` stops the run with the message `--databases must list one or more of dorado_models, kraken2, sylph, host, checkm2, gtdbtk, kofam, separated by commas; got '<value>'`.

### Files already in databases_root

Before downloading, the step looks under `databases_root` for every file it was asked for and leaves out the ones already there, writing one log line for each (`Already in <databases_root>, not downloaded again: ...`). In other words, running the step twice with the same names downloads each file once, and a launch that stopped halfway can be repeated with the same command to fetch only what is still missing; a file whose download was still running when the launch stopped was never moved to `databases_root`, so it starts again from zero. Technically, the check runs per catalog row and per model, and looks only for the files the later steps use:

| Request | Counts as present when this exists under `databases_root` |
|---|---|
| a `kraken2`, `sylph`, `sylph_taxonomy` or `deacon` row | `<kind>/<name>/<file>` |
| a `host` row | both `host/<name>.fa.gz` and `host/<name>.mmi`; if one of them is missing, the FASTA is downloaded and indexed again and both files are rewritten |
| a `kraken2_tar` row | `hash.k2d`, `opts.k2d` and `taxo.k2d` in `kraken2/<name>/`; if one of them is missing, the archive is downloaded and extracted again |
| a `checkm2` or `gtdbtk` row | `<kind>/<name>/<file>`, where `<file>` is one file that the archive must contain; if it is missing, the archive is downloaded and extracted again |
| a Dorado model | the folder `dorado_models/<model>` |

We rely on this check rather than on Nextflow's `-resume` option (which reuses the tasks that finished in an earlier launch), because `-resume` cannot reuse a finished download: its files were moved out of the work directory when the task ended (see [Publish layout](#publish-layout-under-databases_root)), so Nextflow no longer finds them there. The check only asks whether a file exists, not whether its content is right, so a file copied in by hand or damaged after the download would pass it. What verifies the bytes is the sha256 recorded in the manifest of the launch that downloaded the file (see [The manifest](#the-manifest)). Hence, after each launch we read the `Already in` lines of the log and check that the new `db_manifest_<timestamp>.tsv` lists the files we expected to download.

### The catalog file

`references/database_catalog.tsv` is a tab-separated file with six columns: `kind`, `name`, `file`, `url`, `checksum_type` and `checksum`. The `kind` decides which process handles the row:

- `kraken2`, `sylph`, `sylph_taxonomy` and `deacon` go to `DOWNLOAD_DATABASE_FILE`, one task per row: `wget` fetches the URL (`--tries 0 --retry-connrefused --waitretry=60 --continue`, so a dropped or refused connection is retried without limit, with a pause that grows by one second after each failure up to 60 s, and every retry resumes the partial file, while an error such as 404 stops the task at once; a relaunch, in contrast, downloads an unfinished file again from zero in a new work folder, while skipping the files already in `databases_root`), the checksum is verified and the file is recorded in the manifest. A `file` value with a folder (`taxonomy/names.dmp`) recreates that folder.
- `kraken2_tar` goes to `DOWNLOAD_KRAKEN2_TAR`: the archive is downloaded, its md5 is verified, it is extracted into `kraken2/<name>/` and then deleted, and every extracted file is hashed.
- `host` goes to `DOWNLOAD_HOST_INDEX`: the FASTA is saved as `<name>.fa.gz` (whatever the `file` column says), verified, and indexed with `minimap2 -x map-ont` (the preset for ONT reads) into `<name>.mmi`, using 16 CPUs and 32 GB (`cpu_high` label).
- Dorado models go to `DOWNLOAD_DORADO_MODELS`, which runs `dorado download --model <model> --models-directory .` for each model and fails if the model folder does not appear.

### Checksums

A checksum is a short fingerprint computed from every byte of a file: if a single byte changes, the fingerprint changes. When the provider publishes the fingerprint, we recompute it after the download and compare the two. Technically, the process runs `md5sum --check` or `sha256sum --check` against the `checksum` column, according to `checksum_type`. The decision is binary: an exact match passes, and any mismatch fails the task, after which Nextflow lets running tasks finish and stops the run (`errorStrategy = 'finish'`); what such a launch leaves behind is described under [The manifest](#the-manifest). With `checksum_type` set to `none` the check is skipped, which is the case for the MGnify Kraken2 files (MGnify publishes none) and the Deacon indexes (no checksum on the object storage or in the Deacon README; we have not checked the Zenodo records); an unknown type stops the task with an error. For `kraken2_tar` rows the check is always md5, applied to the archive. For `checkm2` and `gtdbtk` rows, `md5` and `sha256` also refer to the archive, while `sha256_of_file` is checked after the extraction, on the file named in the `file` column, which is how the CheckM2 database is verified: the hash comes from the table of accepted databases that CheckM2 1.1.0 carries in its own code.

### The manifest

Whatever the provider publishes, we also compute our own fingerprint (SHA-256) of every file we keep and write all of them to one table, which becomes the record of exactly which bytes the analysis used. Technically, each download task writes a few manifest lines, and `DATABASE_MANIFEST` sorts and concatenates them into `<databases_root>/db_manifest_<timestamp>.tsv`, where the timestamp (`yyyy-MM-dd_HH-mm-ss`) is the same suffix used by the reports of that launch in `<results_root>/pipeline_info/`. The columns are:

| Column | Content |
|---|---|
| `kind` | catalog kind (`kraken2`, `sylph`, `sylph_taxonomy`, `deacon` or `host`); files extracted from a `kraken2_tar` archive are recorded as `kraken2`, and a Dorado folder as `dorado_model` |
| `name` | database or model name |
| `file` | path of the file inside the database folder (`<model>/` for a Dorado folder) |
| `source` | the URL, or `dorado download` |
| `bytes` | size in bytes (`stat -c %s`; `du -sb` for a Dorado folder) |
| `sha256` | our own SHA-256 of the file (a tree hash for a Dorado folder, see below) |
| `upstream_checksum` | the upstream check that was applied: `md5`, `sha256`, `none`, `md5_of_archive` (file extracted from an md5-verified archive) or `tree_sha256` (Dorado folder; our own hash, no upstream check) |

The `upstream_checksum` column holds the type of check, and the expected value itself stays in the catalog. For a host genome both lines, `<name>.fa.gz` and `<name>.mmi`, carry the check type of the FASTA, although the `.mmi` is built locally and only its sha256 (our own) describes it. A Dorado model is a folder of several files, so we fingerprint the folder as a whole: we compute the SHA-256 of each file, sort that list by file path and take the SHA-256 of the sorted list. Technically, this is `find <model> -type f -exec sha256sum {} + | sort -k 2 | sha256sum`; the same folder content always gives the same value, and any changed, added or removed file changes it. For the sources we download without an upstream checksum (MGnify and Deacon), the manifest sha256 is the only fingerprint we have, so we keep every manifest next to the databases. Each manifest covers only the files downloaded in its own launch, since the files already present are skipped (see [Files already in databases_root](#files-already-in-databases_root)), and a launch that finds every requested file already present writes no manifest at all. The core set takes at least three launches (the default run, `human-gut_v2.0.2` and `pluspf_16_20260626`), so the Methods should cite every manifest that covers a database used in the analysis.

One case falls between manifests, because when a launch fails (a checksum mismatch, for example), the files whose tasks had already finished stay in `databases_root`, but `DATABASE_MANIFEST` never runs, so no manifest records them, and the next launch skips them as present. After a failed launch, we therefore compare the files under `databases_root` with the manifests and either delete the files that no manifest lists, so that the next launch downloads and records them, or record their sha256 by hand (`sha256sum <file>`). This follows from our reading of the code; we have not tested it.

### Publish layout under databases_root

Database files are moved out of the work directory (publish mode `move`, regardless of `publish_mode`), so `work/` can be cleaned without losing them; the manifest is copied. The files keep the default permissions of the account that runs the step: the owner-only rule that `restrict_host_reads` applies to the processes handling human reads (`umask 077`, set in `src/nextflow.config`) does not cover the download processes, and the pipeline does not change permissions afterwards, so making a shared database directory readable by the group, and read-only, is done by hand. With the default `databases_root` (`databases/` at the repository root, ignored by git), the layout is:

```txt
<databases_root>/
    db_manifest_<timestamp>.tsv
    dorado_models/<model>/...
    kraken2/<kraken2_db_name>/hash.k2d
    kraken2/<kraken2_db_name>/opts.k2d
    kraken2/<kraken2_db_name>/taxo.k2d
    kraken2/<kraken2_db_name>/seqid2taxid.map
    kraken2/<kraken2_db_name>/taxonomy/names.dmp
    kraken2/<kraken2_db_name>/taxonomy/nodes.dmp
    sylph/<sylph_db_name>/<sylph_db_name>.syl2db
    sylph_taxonomy/<sylph_taxonomy>/gtdb_r232_metadata.tsv.gz
    host/<host_name>.fa.gz
    host/<host_name>.mmi
    deacon/<host_deacon_name>/<host_deacon_name>.k31w15.idx
```

For a `kraken2_tar` database the folder holds whatever the archive contains.

### Database paths in the later steps

The later steps build each database path from `databases_root` and the names, and every path can be overridden with an explicit parameter. Each of these paths is checked before the step starts (`checkIfExists`), but only the path itself: for basecalling the check covers `models_dir`, not the model folders inside it, and for Kraken2 it covers the database folder, not `hash.k2d`. A missing folder therefore stops the run at once, while a missing file inside a folder that exists still fails later, inside the task.

| Parameter | Default path | Used by |
|---|---|---|
| `models_dir` | `<databases_root>/dorado_models` | basecalling |
| `host_index` | `<databases_root>/host/<host_name>.mmi` | preprocessing |
| `host_deacon_index` | `<databases_root>/deacon/<host_deacon_name>/<host_deacon_name>.k31w15.idx`, only when `host_deacon_name` is set | preprocessing |
| `kraken2_db` | `<databases_root>/kraken2/<kraken2_db_name>` | profiling |
| `kraken2_taxonomy` | `<kraken2_db>/taxonomy` when that folder exists, otherwise `<kraken2_db>` | profiling and study (taxpasta) |
| `sylph_db` | `<databases_root>/sylph/<sylph_db_name>/<sylph_db_name>.syl2db` | profiling |
| `sylph_taxonomy_dir` | `<databases_root>/sylph_taxonomy/<sylph_taxonomy>` | profiling |
| `checkm2_db` | `<databases_root>/checkm2/<checkm2_db_name>` (the folder must hold exactly one `*.dmnd` file) | mags |
| `gtdbtk_db` | `<databases_root>/gtdbtk/<gtdbtk_db_name>` | mags |

### Freezing a snapshot

Running the databases step again on the same `databases_root` leaves the files already there untouched, because the step downloads only what is missing (see [Files already in databases_root](#files-already-in-databases_root)). A rerun therefore cannot replace a frozen file with a newer upstream version, but it cannot detect one either, since it never fetches that file again. Deleting a database folder makes the next launch download it again, and only the older manifest would then remember the old bytes. Hence, to check whether an upstream database changed (UHGG v3.0 is the case that matters, see [Known issues](#uhgg-v30-is-a-soft-release)), we leave the folder used in the analysis as it is: we download into a new `databases_root`, compare the sha256 columns of the two manifests and treat any difference as a new database version. We have not tested this comparison against an upstream file that actually changed.

The tools that downloaded and indexed the files are frozen in a different way. Each image records its full package list when it is built (`/opt/conda/environment.lock` in `preprocessing.sif` and `/opt/dpkg.lock` in `dorado.sif`), but the transitive dependencies (the packages that our pinned tools pull in) are resolved again at every build, so the record we keep is the built `.sif` file itself, together with its sha256, and a rebuild is compared against those lock files.

## Known issues

### UHGG v3.0 is a soft release

UHGG v3.0 appeared on the MGnify FTP site without an announcement: the files are dated 2026-09-30, `known_issues.txt` was edited on 2026-10-12, the README was added on 2026-10-21, the MGnify API still answers 404 for the v3.0 genome collection (while v2.0.2 and mouse v1.0 are listed), and we found no paper. MGnify publishes no checksums for its Kraken2 folders, so the files may change under the same URL without notice. We therefore treat the copy we download as a frozen snapshot, recording the sha256 of every file in `db_manifest_<timestamp>.tsv` and reading any later change in those values as a new database version. In practice, a study watches the FTP folder for v3.0.x patches and keeps the manifest of the snapshot used in its analysis, and a study that needs to compare with results from v2.0.2 runs the same samples against both releases, since about a third of the v2.0.2 species names do not exist in GTDB r232 (see [Name changes between UHGG v2.0.2 and v3.0](#name-changes-between-uhgg-v202-and-v30)). The Kraken2 version that built the v3.0 database is not stated either; the header of its index file uses the standard 32-bit cell layout, so it loads in Kraken2 2.17.2.

### 6,348 species names and MGYG placeholders

The v3.0 README reports 6,461 species clusters, but the Kraken2 database resolves only 6,348 species, because some clusters share a GTDB species name and Kraken2 merges clusters with the same name into one taxon. Technically, `seqid2taxid.map` holds 6,461 representative genomes but 6,348 species taxids (taxonomy identifiers), since 216 clusters share 103 names (Roseburia inulinivorans appears twice and Rothia mucilaginosa three times, for example); species are leaves of the taxonomy tree, so a species table has at most 6,348 rows. Placeholders add a second problem: 303 species, 19 genera and 6 families have no GTDB name and are labeled with an MGYG accession (MGnify's genome identifier, such as MGYG000825234), and 113 of the 280 families carry placeholder or suffixed names such as CAG-272, UBA1381 or Burkholderiaceae_B, which have no NCBI counterpart. The taxids themselves are internal to each database and change between versions. The downstream R code has to recognize MGYG pseudo-taxa and should key tables on names or lineage strings, never on taxids.

### Blastocystis labeled as Archaea

The v3.0 `known_issues.txt` lists five genomes of Blastocystis, a eukaryote common in human stool, wrongly placed in the domain Archaea. The error reaches the Kraken2 taxonomy through three representative lineages: MGYG000825234 has placeholder nodes named after the accession at every rank from phylum to species (taxids 52 to 57), while MGYG000840688 (taxids 65 to 67) and MGYG000903611 (taxids 76 to 78) have placeholders from family to species. Blastocystis reads will appear as archaeal "families" named MGYG..., inflating Archaea in the prokaryotic tables. MGnify plans to remove these genomes in the next version. Pipeline v0.1.0 does not correct the labels, so the R analysis should relabel these taxids as Blastocystis or drop them, stating the choice in the Methods.

### The E. coli naming trap and other renamed species

UHGG v3.0 has no node called "Escherichia coli", because the main gut E. coli cluster (6,008 genomes, representative MGYG000102799, formerly MGYG000002506) is named "ECMA0423 sp047199055", in the placeholder genus ECMA0423. GTDB r232, and so sylph, keeps both species: s__ECMA0423 sp047199055 (13,724 genomes, whose representative GCA_047199055.1 is an NCBI E. coli genome) and s__Escherichia coli (36,408 genomes), so sylph may report either name. A search of the Kraken2 output for E. coli or for the genus Escherichia misses the gut E. coli, and a direct name join with sylph may pair the wrong rows. Other familiar species also changed names in GTDB: Methanobrevibacter smithii is now Methanocatella smithii, and Clostridium perfringens is now Sarcina perfringens. Any join between Kraken2 and sylph, and any comparison with the literature, needs a species synonym table versioned together with the database and built from MGnify's `genomes-all_metadata.tsv`. Pipeline v0.1.0 does not ship this table yet.

### GTDB and NCBI families differ

Several common gut genera sit in different families in GTDB and in NCBI. Prevotella is in Bacteroidaceae in GTDB but in Prevotellaceae in NCBI; Faecalibacterium and Ruminococcus are in Ruminococcaceae in GTDB but in Oscillospiraceae in NCBI; Dialister is in Dialisteraceae in GTDB but in Veillonellaceae in NCBI. Family-level results are not directly comparable with studies that used NCBI-based databases (Kraken2 Standard or PlusPF, for example), and a statement such as "Prevotellaceae increased" has no direct GTDB equivalent. Rolling up to family also merges the genus splits that GTDB uses for polyphyletic groups (genera whose members do not form a single branch of the tree, which GTDB splits into suffixed genera): Blautia and Blautia_A both fall in Lachnospiraceae, for example, which helps family-level summaries.

### Prokaryote-only denominator

The UHGG Kraken2 database contains bacteria and archaea only (plus the mislabeled Blastocystis clusters), with no fungi, viruses, phages or human. A fungal or viral read cannot be named, so it ends up in the unclassified bin, and every relative abundance describes the prokaryotic fraction alone. Technically, the relative tables use the reads assigned at that rank as the denominator, so fungi and viruses are excluded by construction, and the classified percentage (`kraken2_classified_pct`) is bounded by what the database can see. The read accounting table keeps the unclassified and host-removed counts, so this denominator stays visible next to the abundances.

### No human taxon, no residual-human check

Because UHGG has no human taxon, a human read that escapes host depletion is either left unclassified or misassigned, and residual human DNA cannot be measured with this database. Pipeline v0.1.0 does not run a residual-human check. A database that contains human could do it, but PlusPF-16 is capped and its human library is not masked, so its human count is neither a clean upper nor a clean lower bound. Deacon in search mode is another option, as long as Deacon is not already the removal tool, since using the same tool to remove and to count would be circular.

### Family sums are not bias-invariant

Every species is measured with its own efficiency (DNA extraction, genome size, how well the database covers it). McLaren and colleagues (2019) showed that a consistent, taxon-specific bias of this kind cancels out when we compare the ratio between two species across samples, but it does not cancel out for sums of species such as a family total. Hence the primary differential abundance analysis runs at species level, with family level kept as descriptive or as a sensitivity analysis.

### mouse-gut v1.0 and sylph r232 use different GTDB releases

The mouse-gut v1.0 genome collection was built in 2023 with MGnify genomes pipeline v2.2.1, and neither its README, the MGnify API nor the pipeline release notes state which GTDB release it uses (probably r214, an inference we could not confirm). The sylph database uses r232, so names from the two tools will not join directly for mouse stool. The release can be checked offline the same way we checked v3.0, comparing the names in `taxonomy/names.dmp` with the lineage files of candidate GTDB releases. Until that check is done, a mouse comparison between Kraken2 and sylph should go through a crosswalk (a lookup table from each name in one release to the matching name in the other) rather than a direct name join.

### Name changes between UHGG v2.0.2 and v3.0

UHGG v2.0.2 uses GTDB r202 names and v3.0 uses r232 names, and to see how far apart they are, we looked up every species, genus and family name of each version in the GTDB r232 lineage file. Technically, this is a name-overlap test, in which a name passes when it appears in r232: v3.0 passed with all 6,045 non-placeholder species, 1,453 genera and 274 families found (100%), while for v2.0.2 only 2,324 of 3,443 species (67%), 777 of 1,030 genera and 199 of 213 families were found. In other words, about 33% of the v2.0.2 species names, 25% of the genus names and 7% of the family names do not exist in r232, and the taxids are not stable between versions either. Comparing results obtained with v2.0.2 against results obtained with v3.0 therefore needs a crosswalk built from MGnify's `replaced_species_reps.tsv`, `removed_species.tsv` and `genomes-all_metadata.tsv` and keyed on lineage strings, and we expect family-level comparisons to bridge better than species-level ones.

### Species representatives only

MGnify builds its Kraken2 databases from one representative genome per species cluster (stated in the v2.0.2 README; for v3.0, the size of the library is consistent with about 6,461 representatives). Reads from genes that vary between strains of a species may be left unclassified or assigned at a higher rank, putting a ceiling on the classification rate that has nothing to do with read quality.

## Adding a database or a host genome

### Add a row to the catalog

Adding a database means adding its rows to `references/database_catalog.tsv` and then naming it in the parameters. The file is tab-separated, with LF line endings (enforced by `.gitattributes`) and an empty `checksum` field when there is none. A host row has this shape:

```tsv
host	<name>	<name>.fa.gz	<https URL of the gzip-compressed FASTA>	md5	<checksum published by the provider>
```

The code sets a few rules per kind, which decide where each file lands and which name it must carry:

- `kraken2`: one row per file, all with the same `name`. Kraken2 needs `hash.k2d`, `opts.k2d` and `taxo.k2d`, and taxpasta needs `taxonomy/names.dmp` and `taxonomy/nodes.dmp`; the folder in the `file` value is recreated under `kraken2/<name>/`.
- `kraken2_tar`: one row per archive, with `checksum_type` set to `md5`, because the process always runs `md5sum` on the archive. The archive is extracted into `kraken2/<name>/`.
- `sylph`: the file must be named `<name>.syl2db` for the default path to work; otherwise pass `--sylph_db`.
- `sylph_taxonomy`: the name is passed to sylph-tax as the taxonomy identifier (`-t`), so it must be one sylph-tax knows (such as `GTDB_r232`), and the file must keep the name sylph-tax expects in its taxonomy folder.
- `host`: one row per genome. The `file` column is informative only, because the download is always saved as `<name>.fa.gz` and indexed as `<name>.mmi`.
- `deacon`: the file must be named `<name>.k31w15.idx` for the default path to work; otherwise pass `--host_deacon_index`.
- `checksum_type`: `md5`, `sha256` or `none`. When the provider publishes a checksum, we use it.

After adding the rows, we set the name in every parameter file of the sample type that carries it: `kraken2_db_name` in `databases.yaml`, `profiling.yaml` and `study.yaml`; `sylph_db_name` and `sylph_taxonomy` in `databases.yaml` and `profiling.yaml`; `host_name`, and `host_deacon_name` if used, in `databases.yaml` and `preprocessing.yaml`. Then we run the databases step with the matching group, and commit the catalog change on its own (prefix `add:`, see [CONTRIBUTING](../CONTRIBUTING.md)), writing the reason for the new database in this file.

### Use a custom host FASTA or .mmi

A host genome can also skip the catalog: `--host_index` in the preprocessing step takes any path and overrides `<databases_root>/host/<host_name>.mmi`. We recommend a prebuilt minimap2 index, made with the same minimap2 (2.31) the pipeline uses:

```sh
apptainer exec images/preprocessing.sif minimap2 -x map-ont -d <host>.mmi <host>.fa.gz
```

The `-x map-ont` preset is not optional: Hostile passes no preset to minimap2 when it receives an `.mmi`, so the preset stored in the index is the one host depletion uses.

An index passed this way does not enter any `db_manifest`, so we record its sha256 by hand (`sha256sum <host>.mmi`) together with the source and accession of the FASTA. Hostile also accepts a FASTA through `--index`, but given a FASTA without an `.mmi`, Hostile 2.0.2 builds `<fasta stem>.mmi` inline in the FASTA's folder, not in its cache. Inside a task, Nextflow places the FASTA in the task folder as a link to the original file, and we have not tested which folder Hostile then writes to: if it is the task folder, the index would be rebuilt for every sample; if it is the original folder, the parallel host depletion tasks would race to build it at first use, or fail when that folder is read-only, as a shared database folder would be. The catalog route or a prebuilt `.mmi` avoids both problems.

Two practical limits apply to a custom host, the first being that pipeline v0.1.0 takes one host index per run, so cells grown in fetal bovine serum would need the cell-line genome and the bovine genome in one index; concatenating the two FASTA files before indexing is one way to do it, which we have not tested. The mouse and cell-line genomes in the catalog are also unmasked, and Hostile's `hostile mask` command can build masked versions against FDA-ARGOS, a step that sits outside the pipeline for now.

### Cell-line hosts in the catalog

| Name | Organism and use | Accession | Genome length |
|---|---|---|---|
| `cho-crigri-picrh-1.0` | Chinese hamster, for CHO cells | GCF_003668045.3 CriGri-PICRH-1.0 | 2,366,634,374 bp |
| `vero-who-p1.0` | African green monkey, for Vero cells | GCA_015252025.1 Vero_WHO_p1.0 (GenBank; the RefSeq twin is suppressed) | 2,937,827,970 bp |
| `bovine-ars-ucd2.0` | cattle, for DNA carried in by fetal bovine serum | GCF_002263795.3 ARS-UCD2.0 | 2,770,669,782 bp |

Human lines (HEK293, HeLa) use `human-t2t-hla-argos985`, and murine lines use `mouse-mm39`. To use one of these hosts, we set `host_name` to the catalog name in both `parameters/cell_culture/databases.yaml` and `parameters/cell_culture/preprocessing.yaml`, so that the step that downloads the genome and the step that uses it point to the same index.

## Databases left out

| Database | Size | Reason left out |
|---|---|---|
| Kraken2 Standard, full build 2026-06-26 | index 103.1 GB (archive 85,465,587,439 B) | needs more than 100 GB of RAM to load |
| Kraken2 PlusPF, full build 2026-06-26 | index 109.9 GB (archive 91,014,091,453 B) | needs more than 100 GB of RAM to load |
| Kraken2 GTDB r226 genome representatives (Langmead) | `hash.k2d` 691,496,649,904 B (archive 537,801,719,465 B) | far above RAM and disk |
| Struo2 GTDB Kraken2 builds (Struo2 is a set of prebuilt GTDB databases) | `hash.k2d` about 287 GB for r207, the last release built | above RAM, and stuck at r207 |
| HRGM2 Kraken2 (Human Reference Gut Microbiome v2, Zenodo 19492246) | 14,243,865,060 B | fits, but uses a custom taxonomy whose GTDB release we could not establish |
| Metabuli `hrgm2` (Metabuli is another per-read classifier) | 85 GB | feasible, but slower, and needs `--max-ram` set below the RAM of the machine (default 128 GiB) |
| Metabuli `gtdb232` and `gtdb226` | 744 GB and 378 GB | above the disk budget |
| Centrifuger GTDB r232 index (Centrifuger is another per-read classifier) | about 230 GB | above RAM and disk |
| UHGG v2.0.1 sylph database | not checked | not dereplicated, and flagged "do not use for profiling" by sylph's authors |

The full Kraken2 Standard and PlusPF builds are the obvious first candidates, and they fail on memory, since each needs more than 100 GB of RAM. Kraken2 loads the index into process memory by default; `--memory-mapping` (the `kraken2_memory_mapping` parameter) avoids a private copy per process, but the Kraken2 manual says efficient running still needs enough free memory to hold the hash table, so an index larger than the machine's RAM would probably spend most of its time reading from disk (our inference). The same limit rules out every current GTDB build of Kraken2: we found no maintained GTDB r226 or r232 Kraken2 database small enough to load on a workstation (the Langmead GTDB r226 index alone is about 691 GB), and UHGG v3.0 gives GTDB r232 names for the gut at 22 GB.

HRGM2 is the closest competitor to UHGG, with a Kraken2 database that fits easily (4,824 species, one representative sequence per species, md5 published), but the Zenodo record describes a "custom taxonomy" and we could not establish which GTDB release it follows, so its names may not line up with sylph r232; it remains a candidate for a later comparison. Metabuli with the `hrgm2` database is the only other read-count classifier with a gut-specific database that would run within the memory of a workstation, at the cost of speed and an explicit `--max-ram` (its default is 128 GiB), while its GTDB databases and Centrifuger's GTDB r232 index are far larger than the disk and memory budget of the core set. For sylph, the only UHGG database (v2.0.1) is not dereplicated and its authors mark it as unsuitable for profiling, which is why the cross-check uses the GTDB r232 database. Finally, the GTDB-Tk package would only matter for classifying MAGs (metagenome-assembled genomes) in the assembly branch planned for a later version, and its memory needs (about 140 GB for bacteria) are far above those of any other step, so the roadmap uses sylph or skani (a fast genome-to-genome ANI tool) for that task.

## Options and trade-offs

The defaults of the parameter files are one reasonable choice per sample type, and each study can change the items below, weighing the trade-off that each one carries for its own samples, design and ethics approval.

- **Basecalling models:** HAC v6.1.0 with `4mC_5mC@v1` and `6mA@v1` is the default, and SUP v5.2.0 with the same modification models is the option for higher per-read accuracy at a higher GPU cost. The choice sets which Dorado models the databases step downloads, so `basecall_model` and `basecall_mods` change in `databases.yaml` and `basecalling.yaml` together.
- **Kraken2 release for human stool:** UHGG v3.0 (the default) gives GTDB r232 names that join with the sylph output, while v2.0.2 gives continuity with analyses that used it, at the cost of GTDB r202 names, about a third of which do not exist in r232 (see [Name changes between UHGG v2.0.2 and v3.0](#name-changes-between-uhgg-v202-and-v30)).
- **Second host pass:** Deacon with `panhuman-1` (or `panmouse-1`) after Hostile raises the sensitivity for host reads that differ from the single reference, at a small loss of microbial reads. Whether a study needs it, whether BAM files that still contain host reads may be kept at all (`publish_raw_bam`), and who may read the files written from human reads (`restrict_host_reads`) follow its ethics approval and the data protection law that applies (see [Data protection](../README.md#data-protection)).
- **Mock community and negative controls:** A study that sequences a mock community (for example ZymoBIOMICS D6331) and negative controls can calibrate the Kraken2 confidence threshold (`kraken2_confidence`), measure barcode bleed-through and measure the false positives specific to each database. Without them, `kraken2_confidence` stays at 0.0 and the low-abundance filter applied in R carries most of the weight against false positives.
- **Where the databases live:** The core set takes about 75 GB, which one shared, read-only folder given to every step with `--databases_root` can serve for every user and every run. A machine with less free RAM than the Kraken2 database can use `kraken2_memory_mapping`, but a memory-mapped database should sit on a local SSD, not on network storage, so such a machine keeps its own copy of the Kraken2 folder and points `--kraken2_db` at it.
