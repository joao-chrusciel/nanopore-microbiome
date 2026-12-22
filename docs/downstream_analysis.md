# Downstream analysis in R

This document is a guide to the statistics that come after the pipeline, written in R and meant for any study design: it shows how to import the tables of the study step, join them with the study design and with your own sample metadata, filter them, and run diversity and differential abundance analyses with the run as a batch term. The pipeline takes the raw Oxford Nanopore Technologies (ONT) signal files (POD5) through basecalling on a graphics card (GPU), merges and cleans the reads (kept as BAM, the binary alignment format that also carries the methylation tags, and as FASTQ, the plain-text format with sequence and base quality), classifies them and stops at integer read counts per species and per family. Every analytic choice after that point (filters, transformations, models) lives in R, outside Nextflow (the workflow manager that runs the pipeline), so the thresholds stay explicit and can change without re-running anything on the workstation or cluster.

The examples use a grouping variable called `group`, with the levels `control` (the reference level) and `case`, and runs named `run01` and `run02`; a design with more than two groups, a continuous exposure or repeated samples of the same subject follows the same steps with a different model term (and, for repeated samples, the subject as a further block). The R snippets below are sketches of each step written against the pinned package versions, and none of them has been run on real data yet; where an argument or an output column name comes from documentation that could not be tested, the text says so, and it should be checked on the first real run.

## Contents

- [Overview in one table](#overview-in-one-table)
- [R environment and versions](#r-environment-and-versions)
- [Inputs from the pipeline](#inputs-from-the-pipeline)
- [Importing the counts](#importing-the-counts)
- [Joining read accounting, design and sample metadata](#joining-read-accounting-design-and-sample-metadata)
- [Taxonomy clean-up before any test](#taxonomy-clean-up-before-any-test)
- [Checks before testing](#checks-before-testing)
- [Filtering](#filtering)
- [Alpha diversity](#alpha-diversity)
- [Beta diversity and PERMANOVA](#beta-diversity-and-permanova)
- [Differential abundance](#differential-abundance)
- [Run as a batch or blocking factor](#run-as-a-batch-or-blocking-factor)
- [sylph concordance check](#sylph-concordance-check)
- [Power](#power)
- [Limits of the data](#limits-of-the-data)
- [MAG tables](#mag-tables)
- [Function tables](#function-tables)
- [Methylation tables](#methylation-tables)
- [Analysis choices to fix in advance](#analysis-choices-to-fix-in-advance)
- [Sources](#sources)

## Overview in one table

The table maps the suggested analysis step by step, from the design check to the species that differ between groups, and each method is explained in plain words in its own section below.

| Topic | Primary analysis | Sensitivity or check |
|---|---|---|
| Design | `design/design_table.tsv` and `design/design_check.txt`, read before any test | the cross-table of runs and groups rebuilt in R after samples drop out |
| Sequencing of the groups | depth and read N50 (a typical read length: half of all bases sit in reads at least this long) compared between groups, before any test | classified %, host %, barcode layout |
| Trusted species calls | low-abundance filter per sample: 0.05% of classified reads and at least 10 reads | 0.1% filter; sylph confirmation flag |
| Within-sample diversity | observed richness and Shannon after repeated rarefaction | full counts with log depth as a covariate |
| Between-sample diversity | robust Aitchison, PERMANOVA with run strata, betadisper | Bray-Curtis on repeatedly rarefied counts |
| Species that differ | ANCOM-BC2, MaAsLin 3 and LinDA (or ALDEx2), for example combined as at least 2 of 3 agreeing | family level (descriptive only), sylph proportions, batch correction |

## R environment and versions

The snippets in this guide were written for Bioconductor (the R package repository for genomics) release 3.23, which carries mia 1.20.0 (the Bioconductor package for microbiome data), ANCOMBC 2.14.0, maaslin3 1.4.0 and ALDEx2 1.44.0, and for vegan 2.7-6 and MicrobiomeStat 1.4 (the package that provides LinDA) from CRAN (the Comprehensive R Archive Network). Bioconductor 3.24 was scheduled for release on 2026-11-25, on R 4.6, with the 3.23 builds ending on 2026-11-09, so a user who installs a later release should re-check every function signature in this document against it and record the versions actually used.

Pinning the versions matters because the same call can give different numbers across versions: in vegan, adonis2 changed its default to `by = NULL` (one omnibus test for the whole model) in 2.6-8, and the robust Aitchison distance was reimplemented with matrix completion in 2.7-1. Record the full set with renv (`renv::snapshot()`) once the installation below passes its checks. Bioconductor releases are also tied to an R version, and `BiocManager::install(version = "3.23")` works only on the matching one; the sources consulted for this guide record only that ANCOMBC 2.14.0 needs R 4.5.0 or later and that 3.24 runs on R 4.6, so check on the Bioconductor install page which R version 3.23 requires before installing, and record `R.version.string` with the renv snapshot. On Windows, `remotes::install_version()` builds from source and needs Rtools.

```r
install.packages(c("BiocManager", "remotes", "renv"))
BiocManager::install(version = "3.23")
BiocManager::install(c("mia", "ANCOMBC", "maaslin3", "ALDEx2"))
remotes::install_version("vegan", version = "2.7-6")
remotes::install_version("MicrobiomeStat", version = "1.4")
stopifnot(
  packageVersion("mia") == "1.20.0",
  packageVersion("ANCOMBC") == "2.14.0",
  packageVersion("maaslin3") == "1.4.0",
  packageVersion("ALDEx2") == "1.44.0",
  packageVersion("vegan") == "2.7-6",
  packageVersion("MicrobiomeStat") == "1.4",
  "importTaxpasta" %in% getNamespaceExports("mia")
)
```

The last check exists because the online mia reference for `importTaxpasta` shows the development version (1.21.x), and it has not been confirmed that the function is exported in 1.20.0.

## Inputs from the pipeline

The study step (`--step study`) merges the per-run outputs of every run listed in `--study_runs` into `<results_root>/study_<project_name>/`, and when it also gets the samplesheet (`--samplesheet`, the same file used for preprocessing, which can list every run of the study) it writes the design files that tell which sample belongs to which run and group. With the human stool parameter files (`project_name: "human_stool"`), the merged tables land in `results/study_human_stool/tables/`, the read accounting in `results/study_human_stool/reports/` and the design files in `results/study_human_stool/design/`, for example after this command on a workstation:

```sh
nextflow run src/main.nf -profile local -params-file parameters/human_stool/study.yaml --study_runs run01,run02 --samplesheet /path/to/samplesheet.csv
```

With the default human stool settings, the counts come from Kraken2 2.17.2 (the classifier that assigns each read to a taxon) run against the human-gut v3.0 database of MGnify (the microbiome resource of the European Bioinformatics Institute), also called UHGG v3.0 (the Unified Human Gastrointestinal Genome catalog), whose names follow GTDB r232 (release 232 of the Genome Taxonomy Database); the mouse stool and cell culture parameter files use other databases (see [`databases.md`](databases.md)).

| File | Contents | Unit | Use here |
|---|---|---|---|
| `tables/kraken2_species_counts.biom` | species x sample matrix with a taxonomy table (BIOM, the Biological Observation Matrix format) | integer reads assigned at species | primary import (option A) |
| `tables/kraken2_species_counts.tsv` | the same counts, wide, with `taxonomy_id`, `name` and `lineage` columns | integer reads | fallback import (option B), name crosswalk, sylph check |
| `tables/kraken2_family_counts.tsv` | family x sample, all reads assigned at or below each family | integer reads | family-level description |
| `tables/kraken2_genus_counts.tsv` | genus x sample, same logic as family | integer reads | description |
| `tables/kraken2_{species,genus,family}_relative_pct.tsv` | percentages, denominator = reads assigned at that rank | % | plots only |
| `tables/kraken2_all_ranks_counts_long.tsv` | every rank, long format | integer reads | audit |
| `tables/sylph_sequence_abundance.tsv` | sylph share of reads per taxon | % | concordance check |
| `tables/sylph_taxonomic_abundance.tsv` | sylph coverage-normalized abundance | % | sensitivity |
| `reports/read_accounting.tsv` | one row per sample in each run's manifest, samples left with zero clean reads included: run, barcodes, reads kept at each step, read N50, host %, Kraken2 classification (`NA` for samples that were not profiled) | counts, %, bp, qscores and labels | depth, batch, checks |
| `design/samples.tsv` | one row per merged sample that is in the samplesheet: `sample_id`, `run_id` and `group` (`NA` when the samplesheet has no `group` column) | labels | group of each sample |
| `design/design_table.tsv` | one row per run and group: `run_id`, `group` and `samples`, zeros included, so a group missing from a run shows as 0 | samples | whether group and run are confounded |
| `design/design_check.txt` | the design warnings, one per line, or a line saying there is none | text | read before any test |

Species counts are the reads Kraken2 assigned directly at species rank; in the UHGG v3.0 taxonomy species are leaf nodes (no strain ranks), so nothing sits below them. Family counts are sums over each family branch made by taxpasta (the tool that merges per-sample Kraken2 reports into tables) with `--summarise-at family`, which matches Kraken2's clade count at family rank. The relative percentage tables divide by the reads assigned at that rank, not by all reads, which makes them fine for a stacked bar plot but wrong as a denominator for anything else. All count tables are unfiltered on purpose; the filters below derive new tables in R and the raw ones stay beside them.

The design files depend on the samplesheet, whose optional `group` column, when present, must be filled in every row, with one group per sample (a value starts with a letter or number and uses only letters, numbers, `_`, `.` or `-`). `samples.tsv` is written whenever the study step gets `--samplesheet`, while `design_table.tsv` and `design_check.txt` are written only when the samplesheet has a `group` column. Any design is accepted, balanced or not, and the check only warns, in the log and in `design_check.txt`, when group and run are fully confounded (every run holds a single group), when a group is present in a single run, and when a run has no sample of some group; with one group, or with all samples in one run, the check is skipped and the file says so. A merged sample that is not in the samplesheet, such as the `<run_id>_unclassified` pseudo-sample written with `--keep_unclassified true`, is left out of the design files with a warning.

Not every sample in the samplesheet reaches every table, and the pipeline decides which ones through a sample manifest. For each run, profiling and the study step read `<results_root>/<run_id>/preprocessing/reports/read_accounting.tsv`, the table written by the latest preprocessing run of that run, as the list of samples that belong to it; files of any other sample still sitting in the published folders (for example a sample renamed in the samplesheet, or leftovers of an older run) are ignored, with a warning that names them. Two kinds of sample therefore drop out before R: a samplesheet barcode with no basecalling BAM is left out of preprocessing altogether (it shows as `missing` in that run's `preprocessing/reports/barcode_counts.tsv`), so it is in neither the read accounting nor the counts, while a sample whose reads were all removed by host depletion and the length and quality filter stays in the read accounting (and in the design files) with `clean_reads` 0, but profiling skips it, so it has no column in the count tables and its Kraken2 columns are `NA`. In other words, `read_accounting.tsv` and `design_table.tsv` can count more samples than the count tables hold, and the checks in [Joining read accounting, design and sample metadata](#joining-read-accounting-design-and-sample-metadata) are written to catch that.

## Importing the counts

**Option A, BIOM through mia:** mia stores everything in a TreeSummarizedExperiment (TreeSE), the Bioconductor container that keeps the count matrix, the taxonomy table and the sample table aligned, so subsetting samples or species can never shift one table against another, and its `importTaxpasta()` reads the taxpasta BIOM directly. The devel reference page (mia 1.21.x) lists a `set.ranks` argument, and the snippet passes `set.ranks = TRUE` so the taxonomy columns are registered as ranks that mia functions can use; whether 1.20.0 has the same argument and default is unverified, which is why the snippet prints `args(importTaxpasta)` first.

```r
library(mia)
args(importTaxpasta)
library(dplyr)
library(tidyr)
library(readr)
study_dir <- "results/study_human_stool"
tables_dir <- file.path(study_dir, "tables")
tse <- importTaxpasta(file.path(tables_dir, "kraken2_species_counts.biom"), set.ranks = TRUE)
assayNames(tse)
taxonomyRanks(tse)
```

The BIOM carries a taxonomy table because the pipeline passes the UHGG `names.dmp`/`nodes.dmp` to taxpasta (`--taxonomy`). That both UHGG files work with taxpasta was inferred from the files and has not been tested, so the first real run should confirm that GTDB-style names and MGYG accessions (MGnify genome identifiers, used as names for species without a GTDB name) come through as full lineages.

**Option B, wide TSV:** If the BIOM import fails or its ranks look wrong, the wide tables (TSV, tab-separated values) are a plain fallback. taxpasta takes each sample name from the Kraken2 report file name without its extension, and the pipeline writes `<sample_id>.kreport`, so the sample columns should be the `sample_id` values. This naming rule has not been confirmed on real output yet (see [Facts to confirm on the first real run](outputs.md#facts-to-confirm-on-the-first-real-run)), and the `setequal(cd$sample_id, meta$sample_id)` check below stops if the names differ.

```r
read_wide <- function(path) {
  x <- read_tsv(path, show_col_types = FALSE)
  annot <- intersect(c("taxonomy_id", "name", "lineage"), names(x))
  counts <- as.matrix(x[, setdiff(names(x), annot)])
  rownames(counts) <- x$taxonomy_id
  TreeSummarizedExperiment(
    assays = list(counts = counts),
    rowData = S4Vectors::DataFrame(x[, annot])
  )
}
tse_family <- read_wide(file.path(tables_dir, "kraken2_family_counts.tsv"))
```

The family table is imported from its own TSV rather than by summing the species table in R. Summing species up to family loses every read that Kraken2 placed at genus or family rank without reaching species (this is common for a k-mer classifier on long reads; a k-mer is a short substring of fixed length), so a family whose reads stop at genus level would look smaller than it is. The family TSV already includes those reads.

## Joining read accounting, design and sample metadata

Each sample enters the analysis with four kinds of information, and they meet only through `sample_id`: the counts from the tables above; the read accounting (`read_accounting.tsv`), which adds `run_id`, `barcodes`, the reads kept at each step (`reads_merged`, `duplicates_removed`, `raw_*`, `host_*`, `clean_*`), the read N50 before and after filtering, and the Kraken2 columns (`kraken2_reads`, `kraken2_classified`, `kraken2_classified_pct`, `kraken2_reads_at_species`, `kraken2_reads_at_family`); the design (`design/samples.tsv`), which adds the `group` given in the samplesheet; and your own sample metadata, which adds any covariate fixed in the analysis plan.

Sample metadata about people, such as clinical data, are personal data under data protection laws (for example the GDPR in the European Union or the LGPD in Brazil), so that file follows the ethics approval of the study: it stays outside the repository and outside `results/`, holds one row per pseudonymized `sample_id`, and carries no names, birth dates or record numbers. The pipeline never sees it, and the samplesheet's `group` column, which the pipeline does see, should hold only the group label. As a safety net, the repository's `.gitignore` ignores every `.csv` file except the samplesheet template and the test samplesheet, so a metadata sheet saved inside the repository by mistake is not picked up by git; this does not replace keeping the file outside it (see [Data protection](../README.md#data-protection)).

A `run_id` is one library loading on one flow cell, or a flow cell with its reloads merged under one `run_id`, as chosen in the samplesheet. When each flow cell appears under one `run_id`, the run is the batch; when a flow cell was loaded more than once under separate `run_id` values, add a `flow_cell` column to your metadata, because loadings of the same flow cell share its pores and belong to the same batch, and the code takes that column as `batch` when present and falls back to `run_id` otherwise. The group comes from `design/samples.tsv`, so leave it out of your metadata, or check that both copies agree before dropping one; when the samplesheet had no `group` column, or the study step ran without `--samplesheet`, take the group from your metadata instead. `group` is coded with `control` as the reference level, and depth is defined as the log of the reads that entered Kraken2 (all reads after host removal and filtering). In the code, `metadata_path` points to your metadata file wherever it is kept.

```r
acc <- read_tsv(file.path(study_dir, "reports", "read_accounting.tsv"), show_col_types = FALSE)
design <- read_tsv(file.path(study_dir, "design", "samples.tsv"), show_col_types = FALSE)
meta <- read_csv(metadata_path, show_col_types = FALSE)
if (!"flow_cell" %in% names(meta)) meta$flow_cell <- NA_character_
tse <- tse[, !grepl("_unclassified$", colnames(tse))]
cd <- tibble(sample_id = colnames(tse)) |>
  left_join(acc, by = "sample_id") |>
  left_join(select(design, sample_id, group), by = "sample_id") |>
  left_join(meta, by = "sample_id") |>
  mutate(
    group = factor(group, levels = c("control", "case")),
    batch = factor(coalesce(as.character(flow_cell), run_id)),
    log_depth = log(kraken2_reads)
  )
setdiff(acc$sample_id, colnames(tse))
stopifnot(
  setequal(cd$sample_id, meta$sample_id),
  !anyNA(cd$group),
  !anyNA(cd$kraken2_classified)
)
table(cd$batch, cd$group)
colData(tse) <- S4Vectors::DataFrame(cd, row.names = cd$sample_id)
```

The sample table is built from the columns of the count table, after removing any `<run_id>_unclassified` pseudo-sample, so a sample that never reached preprocessing, or that lost all its reads there (present in `read_accounting.tsv` with `clean_reads` 0, absent from the counts), is missing from `cd`, and the `setequal()` check against your metadata stops. The `setdiff()` line before it names the samples that are in the read accounting but in no count table; when the loss is accepted, restrict the metadata to the samples in the counts and record which ones were dropped and why. The `table()` line rebuilds the cross-table of batches and groups for the samples that reached the counts, and it should be compared with `design/design_table.tsv`, which counts every sample of the manifest, those left with zero clean reads included: the two differ exactly when samples dropped out, and a dropped sample can turn a run that held every group into one that does not, which changes what the run term can do (see [Run as a batch or blocking factor](#run-as-a-batch-or-blocking-factor)).

## Taxonomy clean-up before any test

Four properties of the UHGG v3.0 database, the default for human stool, change how the tables must be read, and only the first one (Blastocystis) changes the tables themselves; the E. coli item changes how results are labeled. With another Kraken2 database, the equivalent issues of that database are listed in [`databases.md`](databases.md).

**Blastocystis mislabeled as Archaea:** UHGG v3.0's own `known_issues.txt` lists 5 Blastocystis genomes (a eukaryote common in human stool) wrongly placed under Archaea. They fall into 3 species clusters whose representatives are MGYG000825234, MGYG000840688 and MGYG000903611. In the v3.0 build, MGYG000825234 sits as its own phylum directly under Archaea and carries its accession as its name at every rank from phylum to species, so it would inflate Archaea totals at every rank above species; MGYG000840688 and MGYG000903611 carry their accessions from family to species, under Asgardarchaeota. Blastocystis reads therefore appear as Archaea "families" named after these MGYG accessions. The snippet moves these rows out of the prokaryote table so that Blastocystis, if present, can be reported as a separate eukaryote row. The taxonomy IDs must be re-derived from `names.dmp` for each database build.

```r
blasto <- c("MGYG000825234", "MGYG000840688", "MGYG000903611")
row_text <- apply(as.data.frame(rowData(tse)), 1, paste, collapse = ";")
is_blasto <- grepl(paste(blasto, collapse = "|"), paste(rownames(tse), row_text))
tse_eukaryote <- tse[is_blasto, ]
tse <- tse[!is_blasto, ]
```

**Placeholder names:** The Kraken2 taxonomy resolves 6,348 GTDB species names, not the 6,461 UHGG clusters, because 216 clusters share 103 names and are merged into single taxa. Of those species, 303 carry only an MGYG accession (no GTDB species name), as do 19 genera and 6 families, and 113 of the 280 families have placeholder or suffixed names (for example CAG-272, UBA1381, Burkholderiaceae_B). All of these taxa are real gut organisms and stay in every analysis. The MGYG-only taxa have no GTDB name, so they have no literature name and sylph cannot confirm them by name. The placeholder and suffixed GTDB names do exist in GTDB r232, so sylph can match them, but NCBI-based papers will not use them.

**E. coli names:** There is no "Escherichia coli" node in UHGG v3.0, where the gut E. coli cluster is named "ECMA0423 sp047199055" (placeholder genus ECMA0423), so a search for E. coli or for the genus Escherichia in the Kraken2 output misses it. In results tables and figures, label it "ECMA0423 sp047199055 (E. coli)". Two other renamings matter when comparing with older papers: Methanobrevibacter smithii is now Methanocatella smithii, and Clostridium perfringens is now Sarcina perfringens.

**Denominators:** The UHGG database is prokaryote-only and has no human taxon, so every relative abundance excludes fungi and viruses by construction and residual human reads cannot be measured with it, which is why each reported percentage should state its denominator (classified reads, reads at species, or all reads after filtering).

GTDB and the NCBI taxonomy (National Center for Biotechnology Information, the system most clinical papers still use) also place several gut genera in different families: Prevotella sits in GTDB Bacteroidaceae but NCBI Prevotellaceae, Faecalibacterium and Ruminococcus in GTDB Ruminococcaceae but NCBI Oscillospiraceae, and Dialister in GTDB Dialisteraceae but NCBI Veillonellaceae. A family-level comparison with the literature needs that crosswalk in the Discussion, built by majority vote over the `ncbi_taxonomy` column of `bac120_metadata_r232.tsv.gz`.

## Checks before testing

Before any group comparison, check that the groups were sequenced to similar depth and with reads of similar length, since a group with deeper runs would show more rare species simply because more reads find more of them, and a group with shorter reads (for example, from a difference in DNA extraction or fragmentation) would see the number of reads per species shift in a taxon-specific way, so that the read-count bias would stop canceling in log-ratios, which is the property the differential abundance methods rely on (McLaren 2019).

Technically, fit `metric ~ group + batch` for log clean reads, log classified reads, clean read N50 (the read length at which half of all bases sit in reads of that length or longer), Kraken2 classified % and host %. The number that decides is the group coefficient: a two-sided p below 0.05 means the groups differ on that metric. A p above 0.05 does not show equality, because these tests have the same limited power as the main analysis (see [Power](#power)), so report the estimate with its 95% confidence interval and plot both distributions.

```r
qc <- as.data.frame(colData(tse))
checks <- c("log(clean_reads)", "log(kraken2_classified)", "clean_n50", "kraken2_classified_pct", "host_pct")
lapply(checks, function(y) {
  fit <- lm(as.formula(paste(y, "~ group + batch")), data = qc)
  cbind(coef(summary(fit))["groupcase", , drop = FALSE], confint(fit)["groupcase", , drop = FALSE])
})
table(qc$barcodes, qc$group)
```

A difference between groups in depth, in read length or in barcode positions does not stop the analysis, but each one changes a later step:

- **Depth differs by group:** Repeated rarefaction is the safer primary handling for alpha diversity and Bray-Curtis, and the log-depth term stays in MaAsLin 3 and in the PERMANOVA. If depth does not differ, the log-depth covariate model for alpha becomes an equal alternative.
- **Read N50 differs by group:** Species-level log-ratio results get an explicit caveat, and a sensitivity run of preprocessing, profiling and study with `--min_read_length 2000` and a separate `--results_root` (link each run's `basecalling/` folder into it first, since preprocessing reads `<results_root>/<run_id>/basecalling/`) keeps the primary tables from being overwritten (reads under 2 kb lowered precision in Portik 2022).
- **Barcode positions are the same in every run:** If one group always took the same barcodes, barcode-specific effects (how efficiently each rapid barcode is attached by the transposase, and bleed-through between barcodes) line up with group and no model can separate them. The `table()` line above shows the layout; a fixed layout goes into the limitations, since it cannot be repaired after sequencing, and when new runs are still to be planned, rotating the barcodes between groups avoids it.

## Filtering

### Low-abundance filter

Kraken2 assigns some reads to species that are not in the sample, usually at very low counts, because a k-mer classifier (one that matches short fixed-length substrings of each read against the database) finds some spurious matches. Benchmarks on ONT mock communities found very low precision before any filter: species-level precision 0.06 on R10.3 data at a 0.001% threshold in Portik 2022, and a median of 0.018 across mostly R9 datasets in Van Uffelen 2024. In each sample, then, a species is set to zero when it holds less than 0.05% of that sample's classified reads or fewer than 10 reads.

Technically, the low-abundance filter is a per-sample relative threshold: the 0.05% threshold is Van Uffelen 2024's recommendation for DNA-to-DNA classifiers, the 10-read floor mirrors Bracken's default `-t 10`, and the denominator is `kraken2_classified` from the read accounting (all classified reads, not only those reaching species). The sensitivity analysis uses 0.1%, the moderate filter in Portik 2022, which left about 10 or fewer false positives for short-read-style methods. A 1% threshold is not recommended, since it dropped recall below 0.6 in staggered communities in the same benchmark. A relative threshold also puts samples on a common footing despite uneven depth between the samples of a run.

The thresholds have two limits: they were derived with Kraken2 at confidence 0 (the pipeline default is 0.0), so changing `--kraken2_confidence` (passed to Kraken2 as `--confidence`) breaks the correspondence, and they come from other mock communities (Portik 2022 used D6300 and Van Uffelen 2024's only R10 dataset was D6322, not the ZymoBIOMICS D6331 gut standard), so without a mock community and negative controls sequenced in the same runs as the samples they are borrowed rather than calibrated. Including such controls lets you calibrate the thresholds and the Kraken2 confidence on your own data, at the cost of barcodes and reads that would otherwise go to samples.

```r
filter_low <- function(counts, classified, min_frac, min_reads = 10) {
  keep <- sweep(counts, 2, min_frac * classified, ">=") & counts >= min_reads
  counts * keep
}
counts <- assay(tse, "counts")
assay(tse, "filtered") <- filter_low(counts, tse$kraken2_classified, 0.0005)
assay(tse, "filtered_sens") <- filter_low(counts, tse$kraken2_classified, 0.001)
```

The family table gets the same samples and sample table, the same Blastocystis removal and the same low-abundance filter.

```r
tse_family <- tse_family[, colnames(tse)]
colData(tse_family) <- colData(tse)
fam_text <- apply(as.data.frame(rowData(tse_family)), 1, paste, collapse = ";")
tse_family <- tse_family[!grepl(paste(blasto, collapse = "|"), paste(rownames(tse_family), fam_text)), ]
assay(tse_family, "filtered") <- filter_low(assay(tse_family, "counts"), tse_family$kraken2_classified, 0.0005)
```

### Prevalence filter

After the low-abundance filter, a species enters beta diversity and differential abundance only if it is present in at least 10% of the samples. The 10% value is a suggestion, not taken from a benchmark; it matches ANCOM-BC2's default `prv_cut = 0.1`, so the three methods start from the same species list. Prevalence is computed over all samples pooled, never within group, because a group-wise filter selects species on the outcome and biases the later tests.

```r
prev <- rowMeans(assay(tse, "filtered") > 0)
tse_f <- tse[prev >= 0.10, ]
```

Alpha diversity uses the table after the low-abundance filter, before this step, since a prevalence filter removes rare species by design and would make every sample look poorer.

## Alpha diversity

Alpha diversity describes each sample on its own: how many species it holds (richness) and how evenly its reads spread across them (Shannon index). Both numbers grow with depth, so a deeper sample can look richer without being richer, and the snippets handle depth in two ways: the primary analysis subsamples every sample to the same number of reads, repeats the subsampling many times and averages the result (repeated rarefaction), and the sensitivity analysis keeps all reads and adds log depth as a covariate.

Technically, mia's `addAlpha()` computes observed richness and Shannon on the species counts after the low-abundance filter, with `sample` set to the smallest sample depth and `niter` rarefaction rounds. The model is `index ~ group + batch`, and the number that decides is the group coefficient (two-sided p below 0.05). Choose which index is primary before looking at results.

```r
min_depth <- min(colSums(assay(tse, "filtered")))
set.seed(2026)
tse <- addAlpha(
  tse,
  assay.type = "filtered",
  index = c("observed_richness", "shannon_diversity"),
  sample = min_depth,
  niter = 100
)
tse <- addAlpha(
  tse,
  assay.type = "filtered",
  index = c("observed_richness", "shannon_diversity"),
  name = c("observed_full", "shannon_full")
)
alpha_df <- as.data.frame(colData(tse))
summary(lm(shannon_diversity ~ group + batch, data = alpha_df))
summary(lm(shannon_full ~ group + batch + log_depth, data = alpha_df))
```

The value `niter = 100` is a starting point to fix in the analysis plan, and rarefaction is random, so fix and record a seed with `set.seed()` before every call that subsamples or permutes. Rarefaction has a cost: rarefying to the shallowest sample discards a share 1 - (smallest depth / largest depth) of the deepest sample's reads, which is most of them when depth varies several-fold between samples. Schloss 2024 found rarefaction the only method that controlled uneven sequencing effort for common alpha and beta metrics, but on 16S amplicon data (sequencing of one marker gene) only. Whether that carries over to ONT shotgun counts (sequencing of all the DNA in the sample) from Kraken2 is untested, which is why the covariate model runs beside it.

## Beta diversity and PERMANOVA

Beta diversity compares samples with each other: one distance is computed for every pair of samples (how different their species makeup is), and the test then asks whether samples of different groups sit farther apart than chance would produce, shuffling the group labels only inside each run so that run differences cannot pose as group differences.

**Distances:** The primary distance is robust Aitchison (vegan's `robust.aitchison`), a log-ratio distance that suits read counts, which carry only relative information; it is computed from the non-zero values, with zeros handled by matrix completion since vegan 2.7-1, so no pseudocount (a small number added to zeros so their logarithm exists) is needed. The secondary distance is Bray-Curtis on repeatedly rarefied counts, through vegan's `avgdist()` (in vegan 2.7-5, checked locally, the default is 100 rarefaction rounds averaged with the mean).

**Test:** PERMANOVA (permutational multivariate analysis of variance) with `adonis2(distance ~ group + log_depth, by = "margin", strata = batch, permutations = 9999)`. `by = "margin"` must be set explicitly since vegan 2.6-8, otherwise the output is a single omnibus test and not the group effect adjusted for depth. The number that decides is the p of the group term (below 0.05), and its R² gives the share of between-sample variation that group explains. A run that holds a single group contributes no permutations of the group labels, since they are shuffled only within runs.

**Dispersion:** PERMANOVA cannot tell a shift in the center of a group from a difference in its spread: if one group is simply more variable than the other, PERMANOVA can come out significant with no shift at all. `betadisper()` tests the spread directly, and a betadisper p below 0.05 means a significant PERMANOVA must be read as possibly reflecting dispersion.

```r
library(vegan)
x <- t(assay(tse_f, "filtered"))
meta_f <- as.data.frame(colData(tse_f))
d_ait <- vegdist(x, method = "robust.aitchison")
set.seed(2026)
d_bc <- avgdist(x, sample = min(rowSums(x)), dmethod = "bray")
perm_ait <- adonis2(d_ait ~ group + log_depth, data = meta_f, by = "margin", strata = meta_f$batch, permutations = 9999)
perm_bc <- adonis2(d_bc ~ group + log_depth, data = meta_f, by = "margin", strata = meta_f$batch, permutations = 9999)
disp <- betadisper(d_ait, meta_f$group)
permutest(disp, permutations = how(nperm = 9999, blocks = meta_f$batch))
```

This exact `adonis2(..., by = "margin", strata = ...)` and `permutest(..., how(blocks = ...))` pattern was run on toy data with vegan 2.7-5; the 2.7-6 pin still needs the same check.

## Differential abundance

Differential abundance asks, species by species, whether that species makes up a different share of the community in one group than in another. The methods disagree a lot on the same data (Nearing 2022 found 14 methods giving drastically different results across 38 datasets), so the snippets run three methods that handle the compositional nature of read counts in different ways, and [Combining the methods](#combining-the-methods) describes one reasonable way to put their results together.

### Three methods

**ANCOM-BC2 (ANCOMBC 2.14.0):** It estimates each sample's sampling fraction (the unknown ratio between what ended up sequenced and what was in the sample) and removes it before testing log fold changes. The snippet uses a random intercept for the batch, `prv_cut = 0.10`, `lib_cut = 0`, Holm correction (a family-wise error control, stricter than a false discovery rate) and `pseudo_sens = TRUE`, which flags species whose result depends on the pseudocount. Depth is left out of `fix_formula`: ANCOM-BC2 already estimates sample-specific sampling fractions, its manual gives no recommendation for a depth covariate, and a depth term could absorb group signal if depth differs by group. With more than two groups, its `global` and `pairwise` arguments add tests across all levels.

**MaAsLin 3 (maaslin3 1.4.0):** It divides each sample by its total (TSS, total sum scaling), takes logs, and fits two models per species: one for prevalence (present or absent) and one for abundance (how much, when present). Its manual asks for read depth as a covariate when available, which the snippet enters as log depth, and `median_comparison_abundance = TRUE` stays at its default. Prevalence and abundance associations are reported separately; the MaAsLin 3 paper attributed 77% of the previously reported inflammatory bowel disease (IBD) associations it corroborated to prevalence rather than abundance, so the distinction matters for interpretation.

**LinDA (MicrobiomeStat 1.4) or ALDEx2 (1.44.0):** LinDA fits a linear model on log-ratio transformed counts, corrects the compositional bias afterwards, handles zeros adaptively according to depth, and accepts the same `(1 | batch)` random intercept, which keeps the three models aligned. ALDEx2 was among the two most consistent methods in Nearing 2022; as far as we know its `aldex.glm()` takes fixed effects only, so the batch enters as a fixed factor. Either can serve as the third method, and the choice belongs in the analysis plan.

The evidence behind these methods carries two cautions, since Nearing 2022 used 16S datasets only and tested ANCOM-II, not ANCOM-BC2, so it does not directly support ANCOM-BC2 as a primary method, and Pelto 2025, with 16S and shotgun datasets, found simple approaches the most replicable (a nonparametric test or linear regression on relative abundances, and logistic regression on presence/absence), which argues for a simple linear model on relative abundances as a descriptive fourth check.

```r
library(ANCOMBC)
library(maaslin3)
library(MicrobiomeStat)
q_cut <- 0.05
lookup <- tibble(
  feature_id = sprintf("sp%04d", seq_len(nrow(tse_f))),
  taxonomy_id = rownames(tse_f),
  taxon = rowData(tse_f)$name
)
rownames(tse_f) <- lookup$feature_id
meta_f <- as.data.frame(colData(tse_f))

res_ancom <- ancombc2(
  data = tse_f,
  assay_name = "filtered",
  fix_formula = "group",
  rand_formula = "(1 | batch)",
  p_adj_method = "holm",
  prv_cut = 0.10,
  lib_cut = 0,
  pseudo_sens = TRUE,
  alpha = q_cut
)

maaslin3(
  input_data = as.data.frame(t(assay(tse_f, "filtered"))),
  input_metadata = meta_f[, c("group", "log_depth", "batch")],
  output = "da_maaslin3_species",
  formula = "~ group + log_depth + (1 | batch)",
  normalization = "TSS",
  transform = "LOG",
  median_comparison_abundance = TRUE
)
res_maaslin <- read_tsv("da_maaslin3_species/all_results.tsv", show_col_types = FALSE) |>
  filter(metadata == "group", model == "abundance")

res_linda <- linda(
  feature.dat = assay(tse_f, "filtered"),
  meta.dat = meta_f,
  formula = "~ group + (1 | batch)",
  feature.dat.type = "count",
  adaptive = TRUE
)$output$groupcase
```

The row names are replaced with short syntactic IDs (`sp0001`, ...) before the three calls, and a lookup table keeps the link, because row names (taxonomy IDs, or names with spaces such as "ECMA0423 sp047199055") may be rewritten by formula-based tools, and the three outputs must join on the same key. The lookup also carries the species name (`taxon`), which is what the results table reports. Its `taxon` line is written for option B, where the wide TSV supplies a `name` column; with option A, the name comes from the species column of `rowData(tse_f)` that `taxonomyRanks()` listed at import, and whether the option A row names are taxonomy IDs is unverified. The output column names (`taxon`, `lfc_groupcase` and `diff_robust_groupcase` for ANCOM-BC2; `feature`, `metadata`, `coef`, `qval_individual` and `model` for MaAsLin 3; `log2FoldChange` and `padj` for LinDA) come from each package's documentation and should be checked against the installed versions on the first run. The coefficient names follow the factor level, so with other group labels `groupcase` becomes `group` followed by the non-reference level, and a positive effect means higher in that level than in the reference. If ALDEx2 is the third method, its call (`aldex.clr()` then `aldex.glm()` with the batch as a fixed factor) replaces the LinDA block, and its output columns must also be checked on the installed version.

### Combining the methods

One reasonable rule, used in the snippet below, calls a species a robust difference when at least 2 of the 3 methods find it significant at the same pre-set threshold and agree on the direction (higher or lower in the non-reference group); other defensible options are to name one primary method in advance and keep the other two as sensitivity analyses, or to report each method separately with its own list. Under the 2-of-3 rule the threshold is the same, but the error control is not: ANCOM-BC2 uses Holm (family-wise), while MaAsLin 3 and LinDA report false-discovery-type q-values (their default correction should be checked in the installed versions), so whether ANCOM-BC2 keeps Holm or moves to the same correction is part of the choice. For ANCOM-BC2, significant means `diff_robust`, which, as we read the documentation, requires both the adjusted p below `alpha` and a pass in the pseudocount sensitivity check. The threshold `q_cut = 0.05` is a placeholder until the analysis plan fixes it before anyone looks at results, and the plan should also say whether a MaAsLin 3 prevalence-only association counts as a vote.

```r
calls <- bind_rows(
  tibble(feature_id = res_ancom$res$taxon, method = "ANCOM-BC2",
         lfc = res_ancom$res$lfc_groupcase, sig = res_ancom$res$diff_robust_groupcase),
  tibble(feature_id = res_maaslin$feature, method = "MaAsLin 3",
         lfc = res_maaslin$coef, sig = res_maaslin$qval_individual < q_cut),
  tibble(feature_id = rownames(res_linda), method = "LinDA",
         lfc = res_linda$log2FoldChange, sig = res_linda$padj < q_cut)
)
consensus <- calls |>
  filter(sig) |>
  group_by(feature_id) |>
  summarise(n_higher = sum(lfc > 0), n_lower = sum(lfc < 0), methods = paste(method, collapse = ", ")) |>
  mutate(robust = pmax(n_higher, n_lower) >= 2) |>
  left_join(lookup, by = "feature_id")
```

For every called species the results table reports the effect estimate from each method, which methods agreed, the prevalence and the mean relative abundance in each group (with the denominator stated), and the sylph confirmation flag described below. The same set of calls then runs on the `filtered_sens` table (0.1% filter) and, as a sensitivity analysis, on the species table without the species that carry the sylph confirmation flag.

### Species level primary, family descriptive

The primary contrast is at species level, because McLaren 2019 showed that the fold change in the ratio between two taxa across samples is unaffected by the taxon-specific measurement bias (extraction efficiency, genome size, read length), but that this invariance does not hold for aggregates of taxa, so family totals are not bias-invariant. ANCOM-BC2's manual also recommends low taxonomic levels, because the sampling-fraction estimate needs many taxa, and a family table after filtering has far fewer rows than the species table. Hence family-level results (from `tse_family`, filtered with the same rules) appear as descriptive relative abundances and, at most, as a sensitivity run of the same models, labeled as such. Family names add their own noise here: 113 of the 280 families have placeholder or suffixed names, and several families differ from NCBI.

## Run as a batch or blocking factor

Every sample sequenced in the same run shares that run's flow cell, pore count, run length, sequencing date and (when the samples are pooled before loading) library preparation, any of which can shift the counts of all its samples together, so the run is a batch, and whether its effect can be told apart from the effect of group depends only on how the samples were spread across runs. The study step records that spread in `design/design_table.tsv`, one row per run and group with the number of samples, zeros included, and summarizes it in `design/design_check.txt`; for example, a study whose run01 holds 6 cases and 6 controls and whose run02 holds 8 cases and no control gives the table below, and `design_check.txt` then warns that group control is in a single run (run01) and that run run02 has no sample of group control.

```txt
run_id	group	samples
run01	case	6
run01	control	6
run02	case	8
run02	control	0
```

Both files can be read in R next to the cross-table that [Joining read accounting, design and sample metadata](#joining-read-accounting-design-and-sample-metadata) rebuilds for the samples that reached the counts:

```r
design_table <- read_tsv(file.path(study_dir, "design", "design_table.tsv"), show_col_types = FALSE)
xtabs(samples ~ run_id + group, data = design_table)
writeLines(readLines(file.path(study_dir, "design", "design_check.txt")))
```

A run term can remove run variation from the group comparison only within runs that hold more than one group, so what it achieves depends on which of three situations the design table shows:

- **Every run holds every group:** Whatever a run does to its samples, it does to all groups in it, so keeping the run in the model as a block takes its variation out of the group comparison and leaves the uncertainty of the group effect at its true size. Balance helps, but it is not required, since the PERMANOVA permutes within runs and the mixed models accept unequal groups.
- **Some runs lack a group, or a group sits in a single run:** The block still applies, but the group comparison rests mainly on the runs that hold more than one group, and a group present in a single run is compared with the others only through that run, so the result depends on the assumption that this run affected every group alike. Report which runs inform each contrast, and consider a sensitivity analysis restricted to the runs that hold every group.
- **Group and run fully confounded:** When every run holds a single group, no model can separate a difference between groups from a difference between runs, and neither a block nor batch correction repairs it; the comparison can only be reported with that limitation, and if runs are still to be sequenced, spreading every group over every run avoids it.

Technically, the batch (the run, or the `flow_cell` column when reloads were kept as separate runs) enters as `strata` in the PERMANOVA (permutations happen only within batches), as a fixed factor in the alpha models, and as a random intercept `(1 | batch)` in ANCOM-BC2, MaAsLin 3 and LinDA. MaAsLin 3's manual warns that random intercepts may fit poorly with fewer than 5 observations per group, here per run, so check the number of samples per run in the design table and, when runs are that small or there are only a few runs (the variance of a random intercept estimated from very few runs is poorly determined), enter the batch as a fixed factor instead (`fix_formula = "group + batch"` in ANCOM-BC2, `~ group + log_depth + batch` in MaAsLin 3 and `~ group + batch` in LinDA).

Batch correction of the counts is better kept out of the primary analysis, because ConQuR and MMUPHin (batch-correction tools) return corrected counts that later tests treat as if they were observed data, and Nygaard 2016 showed (on microarray data) that batch correction which preserves group differences inflates confidence when groups are unbalanced across batches. Modeling the run as a block is the safer option, and batch correction fits better as a sensitivity analysis, read with that caution whenever the design table shows groups unbalanced across runs.

A run effect cannot be attributed to a single cause, because each run bundles a library preparation, a flow cell, a sequencing date and a run length, and for the same reason every upstream setting that changes the tables must be identical for all runs that are merged: the basecalling model (HAC v6.1.0 by default, or SUP v5.2.0), the Kraken2 database and its version, `--kraken2_confidence` and the length and quality filter. Mixing them across runs would create a batch effect that follows run order.

## sylph concordance check

sylph is a second profiler that works differently from Kraken2: instead of labeling each read, it estimates which reference genomes are present from shared k-mers, corrected for coverage, and it uses a different reference set (GTDB r232 species representatives instead of the UHGG catalog) under the same taxonomy release. When both tools see a species, that call is less likely to be an artifact of one algorithm. sylph cannot replace Kraken2, because it reports no read counts for long reads (its read-count estimate works for short reads only).

### Name crosswalk

The same GTDB release does not mean the names join directly, so the comparison needs a small crosswalk, versioned with the database, for which UHGG v3.0's `genomes-all_metadata.tsv` is the source. Neither `genomes-all_metadata.tsv` (in https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/) nor `bac120_metadata_r232.tsv.gz`, the source of the NCBI family crosswalk (in https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/), is downloaded by `--step databases`, so fetch them once and record their sha256 next to the crosswalk.

| Kraken2 (UHGG v3.0) | sylph (GTDB r232) | Rule |
|---|---|---|
| ECMA0423 sp047199055 | ECMA0423 sp047199055 or Escherichia coli | GTDB r232 keeps both species, so sylph may report either; both sylph names are summed onto the Kraken2 name |
| MGYG accessions (303 species) | no GTDB species name | not comparable; excluded from the sylph confirmation flag |
| MGYG000825234, MGYG000840688, MGYG000903611 (Blastocystis) | absent (eukaryote) | already moved out; excluded |
| Methanocatella smithii, Sarcina perfringens | same names | direct join; older papers use Methanobrevibacter smithii and Clostridium perfringens |
| every other species | same name after removing the `s__` prefix | direct join |

### Concordance and sylph confirmation flag

**Concordance:** For the species that both tools detect in a sample, the check compares the Kraken2 share of reads with sylph's sequence abundance (its share of reads). Technically, it computes the Spearman correlation between the centered log-ratio (CLR) values of the two profiles, plus their Aitchison distance (the Euclidean distance between the two CLR vectors). Within one sample the CLR is a monotone transform, so the Spearman coefficient equals the Spearman coefficient on raw shares; the CLR matters for the Aitchison distance. Restricting to species seen by both tools avoids choosing a pseudocount. There is no published threshold for acceptable concordance, so report the distribution across all samples and inspect samples that fall well below the rest, with the rule for "well below" set in advance.

**sylph confirmation flag:** A species that Kraken2 places at 0.05% or more of a sample's classified reads (that is, one passing the low-abundance filter) but that sylph does not detect at all (sylph reports species at 95% ANI, average nucleotide identity, or above) is flagged as a likely false positive or a taxon missing from GTDB. Flagged species stay in the primary analysis with the flag shown, and one sensitivity run of the differential abundance analysis excludes them. A further sensitivity analysis re-runs the main contrast on sylph proportions.

```r
crosswalk <- tribble(~sylph_name, ~species, "Escherichia coli", "ECMA0423 sp047199055")
not_comparable <- function(x) grepl("^MGYG", x)

k2_long <- read_tsv(file.path(tables_dir, "kraken2_species_counts.tsv"), show_col_types = FALSE) |>
  select(-any_of(c("taxonomy_id", "lineage"))) |>
  rename(species = name) |>
  pivot_longer(-species, names_to = "sample_id", values_to = "reads") |>
  filter(sample_id %in% colnames(tse)) |>
  left_join(select(acc, sample_id, kraken2_classified), by = "sample_id") |>
  mutate(pct = 100 * reads / kraken2_classified)

syl <- read_tsv(file.path(tables_dir, "sylph_sequence_abundance.tsv"), show_col_types = FALSE)
names(syl)[1] <- "clade"
stopifnot(all(names(syl)[-1] %in% acc$sample_id))
syl_long <- syl |>
  filter(grepl("\\|s__[^|]+$", clade)) |>
  mutate(sylph_name = sub(".*\\|s__", "", clade)) |>
  select(-clade) |>
  pivot_longer(-sylph_name, names_to = "sample_id", values_to = "seq_abund") |>
  left_join(crosswalk, by = "sylph_name") |>
  mutate(species = coalesce(species, sylph_name)) |>
  group_by(sample_id, species) |>
  summarise(seq_abund = sum(seq_abund, na.rm = TRUE), .groups = "drop")

concordance <- k2_long |>
  inner_join(syl_long, by = c("sample_id", "species")) |>
  filter(reads > 0, seq_abund > 0, !not_comparable(species)) |>
  group_by(sample_id) |>
  mutate(clr_k2 = log(reads) - mean(log(reads)), clr_syl = log(seq_abund) - mean(log(seq_abund))) |>
  summarise(
    n_shared = n(),
    rho = cor(clr_k2, clr_syl, method = "spearman"),
    aitchison = sqrt(sum((clr_k2 - clr_syl)^2))
  )

flags <- k2_long |>
  filter(pct >= 0.05, reads >= 10, !not_comparable(species)) |>
  anti_join(filter(syl_long, seq_abund > 0), by = c("sample_id", "species")) |>
  count(species, name = "n_samples_flagged")
```

The sample columns should already carry the bare `sample_id`, because sylph itself names each sample after its reads file (for example `S001.fastq.gz`) and the pipeline's SYLPH_TAX step rewrites the `#SampleID` line of every `.sylphmpa` profile to the bare `sample_id` before the merge, which puts the sylph tables on the same sample names as the Kraken2 tables; the `stopifnot()` line stops if a column name is not a `sample_id` of the read accounting. One part of the snippet still rests on an untested assumption about the sylph-tax merged table: that the first column holds MetaPhlAn-style clade strings ending in `s__<species>` (strain-level rows end in `t__` and are dropped by the filter). That assumption and the sample names should both be checked on the first real merged table.

## Power

Power, the chance that a study detects a difference that truly exists, depends on the number of samples in each group, on the size of the effect relative to the variation between samples and on the significance level, and it is best estimated for the main outcome before the samples are sequenced. For a single pre-specified outcome such as Shannon diversity, base R's `power.t.test()`, given the number of samples per group, the significance level and the target power, returns the smallest standardized mean difference the comparison can detect.

For species-level differential abundance the bar is higher, since each species is tested with a multiple-testing correction across all species that pass the filters, the counts are sparse, and a consensus of methods is stricter than any single method. A non-significant species therefore means only that no difference large enough to detect with the available samples was found.

## Limits of the data

**The data can support** statements about between-group differences in the relative abundance of prokaryotic species (as log-ratio changes, within the species present in the UHGG catalog), about community-level differences (beta diversity) and within-sample diversity with depth handled explicitly, and about differences in prevalence (MaAsLin 3's prevalence model), provided the design table shows that group and run are not confounded. Species names follow GTDB r232, with the crosswalk above for E. coli and renamed taxa.

**The data cannot support:**

- **Absolute abundance:** Without a spike-in or a total bacterial load measurement, "higher in one group" means a larger share of the community and says nothing about cells per gram of sample.
- **Calibrated detection limits:** Without a mock community (for example ZymoBIOMICS D6331) and negative controls in the same runs, the Kraken2 confidence, the filter thresholds and the bleed-through between barcodes cannot be calibrated. The share of reads without a recognized barcode (`unclassified` in `barcode_counts.tsv`) shows that demultiplexing is imperfect, but the rate of reads assigned to the wrong barcode is unknown without controls, so a species near the 0.05% threshold cannot be told apart from bleed-through or from a classifier false positive.
- **Fungi, viruses and residual human DNA:** The database is prokaryote-only with no human taxon.
- **Family-level inference with bias invariance:** Family totals are descriptive (McLaren 2019).
- **Strains or function:** A MAG joins the strains of a species into one sequence, so the MAG tables stop at species level. What the community can do is in the tables of the function step (see [Function tables](#function-tables)).
- **Direction or causation:** A cross-sectional comparison of groups cannot say whether a microbiome difference precedes, follows or merely accompanies the condition that defines the groups.
- **Small effects:** Effects smaller than the detectable difference estimated in [Power](#power) are likely to be missed.
- **A group effect separate from the run:** When `design_check.txt` reports group and run fully confounded, no analysis of these tables can separate the two.
- **Direct name comparison with older work:** Results obtained with UHGG v2.0.2 use GTDB r202-era names, and about a third of v2.0.2 species names do not exist in r232; NCBI-based papers need the family crosswalk; MGYG-only species have no literature name at all.

## MAG tables

The mags step writes tables with one row per genome (MAG, metagenome-assembled genome) and one column per sample, in the same shape as the Kraken2 tables, so the functions of this guide that take a count matrix also take `mag_read_counts.tsv` ([`outputs.md`](outputs.md#mag-outputs)). Three differences change how they are read:

- **Partial community:** Only the dominant species become MAGs, so the counts cover part of the reads. The `mapped_pct` column of `reports/mapping_summary.tsv` shows how much of each sample aligned to the MAGs, and the relative abundances in `mag_relative_abundance_pct.tsv` include the row `unmapped`, so they can be compared between samples only when this share is similar.
- **Presence by covered fraction:** A few reads can align to a genome through a region shared with another species. Hence we call a MAG present when a minimum share of its sequence is covered (`mag_covered_fraction.tsv`), instead of when its count is above zero. In a sample of low depth the covered fraction falls for every genome, so the limit should be fixed before testing and reported.
- **Same samples, two uses:** The MAGs come from the same samples in which they are later compared, so a species abundant in one group is more likely to be rebuilt. The group labels never enter the step, but a species with no MAG is not absent, and its place is in the Kraken2 tables.

Alpha diversity on MAG counts describes the recovered genomes and not the community, so richness and Shannon stay on the Kraken2 or sylph tables.

## Function tables

The function step writes tables with one row per KEGG ortholog (KO, a family of genes with the same job) and one column per sample, in the same shape as the species tables, so the functions of this guide read them after changing the file name. Two tables answer two questions:

- **`ko_read_counts.tsv`:** Integer counts for the differential-abundance models, with the same precautions about composition, batch and prevalence. There are thousands of KOs, many more than species, so the correction for multiple tests weighs more, and a list of KOs chosen before the test, from the hypothesis of the study, has more power than the whole table.
- **`ko_copies_per_genome.tsv`:** Copies of the gene in an average genome of the sample, for figures and for models of one gene at a time, where the number has a direct meaning (0.1 is about one genome in ten).

*Gut-brain modules:* Valles-Colomer (2019) grouped KOs into modules that produce or degrade compounds with action on the nervous system (tryptophan, GABA, butyrate and others). The program of the group, Omixer-RPM, reads a table with one row per KO and one column per sample, for which `ko_mean_depth.tsv` or `ko_copies_per_genome.tsv` serve. We have not run it on these tables, and its license and that of the module definitions should be read before use.

*Genes of interest:* In `target_copies_per_genome.tsv`, which has one row per gene of the list given to the step, a zero means that the gene was not assembled, or that no read of the sample reached it, which in a shallow sample is weak evidence of absence, so it is best read next to `genome_depth` in `function_summary.tsv`: with a depth of one genome of 5, a gene carried by one genome in twenty is expected at 0.25x, that is, only a quarter of its length in reads.

*Function and taxonomy:* A difference in a function often repeats a difference in the species that carry it. `mag_ko_gene_counts.tsv` shows which MAGs have the gene, and the two results are then reported as one finding and not as two.

## Methylation tables

`motif_methylation_pct.tsv` has one row per motif of each MAG and one column per sample, with `NA` where the readings were too few. The unit is a percentage with a denominator that changes from sample to sample, so a test should use the counts of `motif_methylation.tsv` (`modified_calls` and `valid_calls`) in a binomial or beta-binomial model with the sample as the unit, and not the reads as if they were independent people. A bacterium with the enzyme usually methylates nearly every place of its motif, but the measured percentage stays below 100, in part because some readings are misclassified. On public stool reads (HAC v5.0.0), four motifs of one genome gave between 59% and 86%, and two halves of the same reads differed by less than 1 percentage point. Hence the values are compared between samples for the same motif, and not between motifs, and a drop in one sample can mean a mixture of strains with and without the enzyme.

## Analysis choices to fix in advance

Several steps of this guide offer more than one defensible option, and each choice is best made once, written in the analysis plan with its date and not revisited after the results are seen, since a choice made while looking at results turns the tests into a search for the option that gives the smallest p-value:

- **Bioconductor release:** 3.23, the release the pins and snippets in this guide were written for, or a later one, after re-checking every function signature used here.
- **Significance threshold and correction:** The value of `q_cut` (0.05 in the snippets), whether ANCOM-BC2 keeps Holm (family-wise) or uses the same false-discovery-type correction as MaAsLin 3 and LinDA, and the primary alpha index (observed richness or Shannon).
- **Third differential abundance method:** LinDA, which keeps the random intercept, or ALDEx2, among the most consistent methods in Nearing 2022, with the batch as a fixed factor.
- **Combining the methods:** A 2-of-3 consensus, one primary method with the others as sensitivity analyses, or each method reported separately, and whether a MaAsLin 3 prevalence-only association counts as a vote.
- **Rarefaction:** The number of rounds (`niter`, 100 in the snippets) and the recorded seed, and whether rarefaction or the log-depth covariate is the primary approach for alpha diversity, informed by the depth check.
- **Prevalence cutoff:** 10% in the snippets, a suggestion that matches ANCOM-BC2's default and not a benchmark result.
- **Batch term:** Random intercept or fixed factor, depending on the number of runs and of samples per run, and how to treat runs that lack a group (see [Run as a batch or blocking factor](#run-as-a-batch-or-blocking-factor)).
- **Barcode layout:** The position of each group's samples on the barcodes of every run, read before any test (see [Checks before testing](#checks-before-testing)).
- **Upstream settings:** Choices that change the tables themselves and must be the same for every run merged (see [`parameters.md`](parameters.md)): the basecalling model (HAC v6.1.0 by default, or SUP v5.2.0 at a higher GPU cost), the Kraken2 database (UHGG v3.0 by default, or v2.0.2 for continuity with earlier work that used it, at the cost of GTDB r202-era names), `--kraken2_confidence` (0.0 by default, the value at which the filter thresholds were derived, best changed only when a mock community and negative controls allow it to be calibrated), and the optional Deacon second pass of host depletion (`--host_deacon_name`), which removes more of the residual human reads that the UHGG database cannot measure.

## Sources

- ANCOMBC 2.14.0 reference manual: https://www.bioconductor.org/packages/release/bioc/manuals/ANCOMBC/man/ANCOMBC.pdf
- Bioconductor release schedule: https://bioconductor.org/developers/release-schedule/
- LinDA (MicrobiomeStat) documentation: https://rdrr.io/cran/MicrobiomeStat/man/linda.html
- MaAsLin 3 manual: https://bioc-release.r-universe.dev/maaslin3/doc/maaslin3_manual.Rmd
- MaAsLin 3 (Nickols et al., Nat Methods 2026): https://doi.org/10.1038/s41592-025-02923-9
- McLaren, Willis and Callahan 2019 (eLife), consistent and correctable bias: https://doi.org/10.7554/eLife.46923
- mia `importTaxpasta` reference: https://microbiome.github.io/mia/reference/importTaxpasta.html
- Nearing et al. 2022 (Nat Commun 13:342): https://doi.org/10.1038/s41467-022-28034-z
- Nygaard et al. 2016 (Biostatistics 17:29-39): https://doi.org/10.1093/biostatistics/kxv027
- Pelto et al. 2025 (Brief Bioinform 26(2)): https://doi.org/10.1093/bib/bbaf130
- Portik et al. 2022, long-read metagenomic profiling benchmark: https://pmc.ncbi.nlm.nih.gov/articles/PMC9749362/
- Schloss 2024 (mSphere 9:e0035423): https://doi.org/10.1128/msphere.00354-23
- UHGG v3.0 known issues: https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/known_issues.txt
- Van Uffelen et al. 2024 (Sci Data 11:864): https://doi.org/10.1038/s41597-024-03672-8
- vegan news (adonis2 default, robust Aitchison): https://cran.r-project.org/web/packages/vegan/news/news.html
