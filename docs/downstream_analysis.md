# Downstream analysis in R

This document is our analysis plan for what comes after the pipeline: the statistics, in R, for the first study (human stool from 40 patients and 40 controls, sequenced on 10 MinION flow cells with 8 barcodes each, 4 patients and 4 controls per flow cell). The pipeline takes the raw Oxford Nanopore Technologies (ONT) signal files (POD5) through basecalling on a graphics card (GPU), merges and cleans the reads (kept as BAM, the binary alignment format that also carries the methylation tags, and as FASTQ, the plain-text format with sequence and base quality), classifies them and stops at integer read counts per species and per family. Every analytic choice after that point (filters, transformations, models) lives in R, outside Nextflow (the workflow manager that runs the pipeline), so the thresholds stay explicit and can change without re-running anything on the cluster.

The R snippets below are sketches of each step written against the pinned package versions. None of them has been run on real study data yet; where an argument or an output column name comes from documentation we could not test, the text says so, and it should be checked on the first real run.

## Contents

- [The plan in one table](#the-plan-in-one-table)
- [R environment and versions](#r-environment-and-versions)
- [Inputs from the pipeline](#inputs-from-the-pipeline)
- [Importing the counts](#importing-the-counts)
- [Joining read accounting and clinical metadata](#joining-read-accounting-and-clinical-metadata)
- [Taxonomy clean-up before any test](#taxonomy-clean-up-before-any-test)
- [Checks before testing](#checks-before-testing)
- [Filtering](#filtering)
- [Alpha diversity](#alpha-diversity)
- [Beta diversity and PERMANOVA](#beta-diversity-and-permanova)
- [Differential abundance](#differential-abundance)
- [Flow cell as a balanced block](#flow-cell-as-a-balanced-block)
- [sylph concordance check](#sylph-concordance-check)
- [Power](#power)
- [What the data can and cannot support](#what-the-data-can-and-cannot-support)
- [Roadmap: assembly and function (not in v0.1.0)](#roadmap-assembly-and-function-not-in-v010)
- [Analysis decisions (R)](#analysis-decisions-r)
- [Sources](#sources)

## The plan in one table

The table is a map of the plan; each method is explained in plain words in its own section below.

| Question | Primary analysis | Sensitivity or check |
|---|---|---|
| Were both groups sequenced alike? | depth and read N50 (a typical read length: half of all bases sit in reads at least this long) compared between groups, before any test | classified %, host %, barcode layout |
| Which species calls do we trust? | low-abundance filter per sample: 0.05% of classified reads and at least 10 reads | 0.1% filter; sylph confirmation flag |
| Within-sample diversity | observed richness and Shannon after repeated rarefaction | full counts with log depth as a covariate |
| Between-sample diversity | robust Aitchison, PERMANOVA with flow cell strata, betadisper | Bray-Curtis on repeatedly rarefied counts |
| Which species differ? | consensus of ANCOM-BC2, MaAsLin 3 and LinDA (or ALDEx2), at least 2 of 3 agreeing | family level (descriptive only), sylph proportions, batch correction |

## R environment and versions

We pin Bioconductor (the R package repository for genomics) at release 3.23, the current one, which carries mia 1.20.0 (the Bioconductor package for microbiome data), ANCOMBC 2.14.0, maaslin3 1.4.0 and ALDEx2 1.44.0. From CRAN (the Comprehensive R Archive Network) we pin vegan 2.7-6 and MicrobiomeStat 1.4 (the package that provides LinDA). Bioconductor 3.24 is scheduled for 2026-11-25, on R 4.6, and Bioconductor 3.23 builds stop on 2026-11-09, so the version choice has a date attached: either we lock 3.23 now and record it, or we wait for 3.24 and re-check every function signature in this document (analysis decision A1).

The pin is not cosmetic. In vegan, adonis2 changed its default to `by = NULL` (one omnibus test for the whole model) in 2.6-8, and the robust Aitchison distance was reimplemented with matrix completion in 2.7-1, so the same call can give different numbers across versions. We record the full set with renv (`renv::snapshot()`) once the installation below passes its checks. Bioconductor releases are also tied to an R version, and `BiocManager::install(version = "3.23")` works only on the matching one. Our research records only that ANCOMBC 2.14.0 needs R 4.5.0 or later and that 3.24 runs on R 4.6, so we check on the Bioconductor install page which R version 3.23 requires before installing, and we record `R.version.string` with the renv snapshot. On Windows, `remotes::install_version()` builds from source and needs Rtools.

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

The last check exists because the online mia reference for `importTaxpasta` shows the development version (1.21.x), and we have not confirmed that the function is exported in 1.20.0.

## Inputs from the pipeline

The study step (`--step study`) merges the per-run outputs of every run listed in `--study_runs` into `<results_root>/study_<project_name>/`. With the human stool parameter files (`project_name: "human_stool"`), the merged tables land in `results/study_human_stool/tables/` and the read accounting in `results/study_human_stool/reports/`. The counts come from Kraken2 2.17.2 (the classifier that assigns each read to a taxon) run against the human-gut v3.0 database of MGnify (the microbiome resource of the European Bioinformatics Institute), also called UHGG v3.0 (the Unified Human Gastrointestinal Genome catalog), whose names follow GTDB r232 (release 232 of the Genome Taxonomy Database).

| File | What it holds | Unit | Use here |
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

Species counts are the reads Kraken2 assigned directly at species rank; in the UHGG v3.0 taxonomy species are leaf nodes (no strain ranks), so nothing sits below them. Family counts are sums over each family branch made by taxpasta (the tool that merges per-sample Kraken2 reports into tables) with `--summarise-at family`, which matches Kraken2's clade count at family rank. The relative percentage tables divide by the reads assigned at that rank, not by all reads, which makes them fine for a stacked bar plot but wrong as a denominator for anything else. All count tables are unfiltered on purpose; the filters below derive new tables in R and the raw ones stay beside them.

Not every sample in the samplesheet reaches every table, and the pipeline decides which ones through a sample manifest. For each run, profiling and the study step read `<results_root>/<run_id>/preprocessing/reports/read_accounting.tsv`, the table written by the latest preprocessing run of that run, as the list of samples that belong to it; files of any other sample still sitting in the published folders (for example a sample renamed in the samplesheet, or leftovers of an older run) are ignored, with a warning that names them. Two kinds of sample therefore drop out before R. A samplesheet barcode with no basecalling BAM is left out of preprocessing altogether (it shows as `missing` in that run's `preprocessing/reports/barcode_counts.tsv`), so it is in neither the read accounting nor the counts. A sample whose reads were all removed by host depletion and the length and quality filter stays in the read accounting with `clean_reads` 0, but profiling skips it, so it has no column in the count tables and its Kraken2 columns are `NA`. In other words, `read_accounting.tsv` can hold more samples than the count tables, and the checks in [Joining read accounting and clinical metadata](#joining-read-accounting-and-clinical-metadata) are written to catch that.

## Importing the counts

**Option A, BIOM through mia.** mia stores everything in a TreeSummarizedExperiment (TreeSE), the Bioconductor container that keeps the count matrix, the taxonomy table and the sample table aligned, so subsetting samples or species can never shift one table against another. `importTaxpasta()` reads the taxpasta BIOM directly. The devel reference page (mia 1.21.x) lists a `set.ranks` argument, and we pass `set.ranks = TRUE` so the taxonomy columns are registered as ranks that mia functions can use; whether 1.20.0 has the same argument and default is unverified, which is why the snippet prints `args(importTaxpasta)` first.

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

**Option B, wide TSV.** If the BIOM import fails or its ranks look wrong, the wide tables (TSV, tab-separated values) are a plain fallback. taxpasta takes each sample name from the Kraken2 report file name without its extension, and the pipeline writes `<sample_id>.kreport`, so the sample columns should be the `sample_id` values. This naming rule is not covered by our research files, and the `setequal(cd$sample_id, clin$sample_id)` check below stops if the names differ.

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

We import the family table from its own TSV rather than summing the species table in R. Summing species up to family loses every read that Kraken2 placed at genus or family rank without reaching species (this is common for a k-mer classifier on long reads; a k-mer is a short substring of fixed length), so a family whose reads stop at genus level would look smaller than it is. The family TSV already includes those reads.

## Joining read accounting and clinical metadata

Each sample enters the analysis with three kinds of information, and they meet only through `sample_id`. The counts come from the tables above. The read accounting (`read_accounting.tsv`) adds `run_id`, `barcodes`, the reads kept at each step (`reads_merged`, `duplicates_removed`, `raw_*`, `host_*`, `clean_*`), the read N50 before and after filtering, and the Kraken2 columns (`kraken2_reads`, `kraken2_classified`, `kraken2_classified_pct`, `kraken2_reads_at_species`, `kraken2_reads_at_family`). The clinical metadata add `group` and any covariate fixed in the analysis plan.

The clinical metadata are restricted. Under the LGPD (Lei Geral de Proteção de Dados, the Brazilian General Data Protection Law) and the CEP approval (Comitê de Ética em Pesquisa, the research ethics committee), that file stays outside the repository and outside `results/`, holds one row per pseudonymized `sample_id`, and carries no names, birth dates or record numbers. The pipeline never sees it. As a safety net, the repository's `.gitignore` ignores every `.csv` file except the samplesheet template and the test samplesheet, so a clinical sheet saved inside the repository by mistake is not picked up by git; this does not replace keeping the file outside it.

A `run_id` is one library loading on one flow cell. If every flow cell in the study was loaded once, `run_id` is the flow cell; if any flow cell was loaded twice, the clinical sheet needs its own `flow_cell` column, because two loadings of the same flow cell are the same batch. The code uses that column when present and falls back to `run_id` otherwise. We code `group` as `control` and `patient`, with `control` as the reference level, and define depth as the log of the reads that entered Kraken2 (all reads after host removal and filtering). In the code, `clinical_path` points to the restricted file wherever it is kept.

```r
acc <- read_tsv(file.path(study_dir, "reports", "read_accounting.tsv"), show_col_types = FALSE)
clin <- read_csv(clinical_path, show_col_types = FALSE)
if (!"flow_cell" %in% names(clin)) clin$flow_cell <- NA_character_
cd <- tibble(sample_id = colnames(tse)) |>
  left_join(acc, by = "sample_id") |>
  left_join(clin, by = "sample_id") |>
  mutate(
    group = factor(group, levels = c("control", "patient")),
    flow_cell = factor(coalesce(as.character(flow_cell), run_id)),
    log_depth = log(kraken2_reads)
  )
setdiff(acc$sample_id, colnames(tse))
stopifnot(
  nrow(cd) == 80,
  setequal(cd$sample_id, clin$sample_id),
  !anyNA(cd$group),
  !anyNA(cd$kraken2_classified),
  all(table(cd$flow_cell, cd$group) == 4)
)
colData(tse) <- S4Vectors::DataFrame(cd, row.names = cd$sample_id)
```

The sample table is built from the columns of the count table, so a sample that never reached preprocessing, or that lost all its reads there (present in `read_accounting.tsv` with `clean_reads` 0, absent from the counts), is missing from `cd`, and both `nrow(cd) == 80` and the `setequal()` check against the clinical sheet stop. The `setdiff()` line before them names the samples that are in the read accounting but in no count table. The last line of `stopifnot()` checks the 4 + 4 balance inside every flow cell. If a sample failed sequencing the check stops, and that is the point: the batch section below depends on the balance, so a broken balance should be noticed before any model runs rather than after.

## Taxonomy clean-up before any test

Four properties of the UHGG v3.0 database change how the tables must be read, and only the first one (Blastocystis) changes the tables themselves; the E. coli item changes how results are labeled.

**Blastocystis mislabeled as Archaea.** UHGG v3.0's own `known_issues.txt` lists 5 Blastocystis genomes (a eukaryote common in human stool) wrongly placed under Archaea. They fall into 3 species clusters whose representatives are MGYG000825234, MGYG000840688 and MGYG000903611. In the v3.0 build, MGYG000825234 sits as its own phylum directly under Archaea and carries its accession as its name at every rank from phylum to species, so it would inflate Archaea totals at every rank above species; MGYG000840688 and MGYG000903611 carry their accessions from family to species, under Asgardarchaeota. Blastocystis reads therefore appear as Archaea "families" named after these MGYG accessions. We move these rows out of the prokaryote table and report Blastocystis, if present, as a separate eukaryote row. The taxonomy IDs must be re-derived from `names.dmp` for each database build.

```r
blasto <- c("MGYG000825234", "MGYG000840688", "MGYG000903611")
row_text <- apply(as.data.frame(rowData(tse)), 1, paste, collapse = ";")
is_blasto <- grepl(paste(blasto, collapse = "|"), paste(rownames(tse), row_text))
tse_eukaryote <- tse[is_blasto, ]
tse <- tse[!is_blasto, ]
```

**Placeholder names.** The Kraken2 taxonomy resolves 6,348 GTDB species names, not the 6,461 UHGG clusters, because 216 clusters share 103 names and are merged into single taxa. Of those species, 303 carry only an MGYG accession (no GTDB species name), as do 19 genera and 6 families, and 113 of the 280 families have placeholder or suffixed names (for example CAG-272, UBA1381, Burkholderiaceae_B). All of these taxa are real gut organisms and stay in every analysis. The MGYG-only taxa have no GTDB name, so they have no literature name and sylph cannot confirm them by name. The placeholder and suffixed GTDB names do exist in GTDB r232, so sylph can match them, but NCBI-based papers will not use them.

**The E. coli trap.** There is no "Escherichia coli" node in UHGG v3.0. The gut E. coli cluster is named "ECMA0423 sp047199055" (placeholder genus ECMA0423), so a search for E. coli or for the genus Escherichia in the Kraken2 output misses it. In results tables and figures we label it "ECMA0423 sp047199055 (E. coli)". Two other renamings matter when comparing with older papers: Methanobrevibacter smithii is now Methanocatella smithii, and Clostridium perfringens is now Sarcina perfringens.

**Denominators.** The UHGG database is prokaryote-only and has no human taxon. Every relative abundance therefore excludes fungi and viruses by construction, and residual human reads cannot be measured with it. Each percentage we report states its denominator (classified reads, reads at species, or all reads after filtering).

GTDB and the NCBI taxonomy (National Center for Biotechnology Information, the system most clinical papers still use) also place several gut genera in different families: Prevotella sits in GTDB Bacteroidaceae but NCBI Prevotellaceae, Faecalibacterium and Ruminococcus in GTDB Ruminococcaceae but NCBI Oscillospiraceae, and Dialister in GTDB Dialisteraceae but NCBI Veillonellaceae. A family-level comparison with the literature needs that crosswalk in the Discussion, built by majority vote over the `ncbi_taxonomy` column of `bac120_metadata_r232.tsv.gz`.

## Checks before testing

Before any group comparison we ask whether patients and controls were sequenced to the same depth and with reads of similar length. If one group had deeper runs, its samples would show more rare species simply because more reads find more of them. If one group had shorter reads (for example, from a difference in DNA extraction or fragmentation), the number of reads per species would shift in a taxon-specific way, and the read-count bias would stop canceling in log-ratios, which is the property the differential abundance methods rely on (McLaren 2019).

Technically, we fit `metric ~ group + flow_cell` for log clean reads, log classified reads, clean read N50 (the read length at which half of all bases sit in reads of that length or longer), Kraken2 classified % and host %. The number that decides is the group coefficient: a two-sided p below 0.05 means the groups differ on that metric. A p above 0.05 does not show equality, because these tests have the same limited power as the main analysis (see [Power](#power)), so we also report the estimate with its 95% confidence interval and plot both distributions.

```r
qc <- as.data.frame(colData(tse))
checks <- c("log(clean_reads)", "log(kraken2_classified)", "clean_n50", "kraken2_classified_pct", "host_pct")
lapply(checks, function(y) {
  fit <- lm(as.formula(paste(y, "~ group + flow_cell")), data = qc)
  cbind(coef(summary(fit))["grouppatient", , drop = FALSE], confint(fit)["grouppatient", , drop = FALSE])
})
table(qc$barcodes, qc$group)
```

What each outcome changes:

- **Depth differs by group.** Repeated rarefaction stays the primary handling for alpha diversity and Bray-Curtis, and the log-depth term stays in MaAsLin 3 and in the PERMANOVA. If depth does not differ, the log-depth covariate model for alpha becomes an equal alternative (analysis decision A7).
- **Read N50 differs by group.** Species-level log-ratio results get an explicit caveat, and we add a sensitivity run of preprocessing, profiling and study with `--min_read_length 2000` and a separate `--results_root` (link each run's `basecalling/` folder into it first, since preprocessing reads `<results_root>/<run_id>/basecalling/`), so the primary tables are not overwritten (reads under 2 kb lowered precision in Portik 2022).
- **Barcode positions are the same in every flow cell.** If patients always took the same barcodes, barcode-specific effects (how efficiently each rapid barcode is attached by the transposase, and bleed-through between barcodes) line up with group and no model can separate them. The `table()` line above shows the layout; if the layout was fixed, the confound goes into the limitations, since it cannot be repaired after sequencing.

## Filtering

### Low-abundance filter

Kraken2 assigns some reads to species that are not in the sample, usually at very low counts, because a k-mer classifier (one that matches short fixed-length substrings of each read against the database) finds some spurious matches. Benchmarks on ONT mock communities found very low precision before any filter: species-level precision 0.06 on R10.3 data at a 0.001% threshold in Portik 2022, and a median of 0.018 across mostly R9 datasets in Van Uffelen 2024. In each sample, then, we set a species to zero when it holds less than 0.05% of that sample's classified reads or fewer than 10 reads.

Technically, the low-abundance filter is a per-sample relative threshold. The 0.05% threshold is Van Uffelen 2024's recommendation for DNA-to-DNA classifiers, the 10-read floor mirrors Bracken's default `-t 10`, and the denominator is `kraken2_classified` from the read accounting (all classified reads, not only those reaching species). The sensitivity analysis uses 0.1%, the moderate filter in Portik 2022, which left about 10 or fewer false positives for short-read-style methods. We never use 1%, which dropped recall below 0.6 in staggered communities in the same benchmark. A relative threshold also puts samples on a common footing despite the depth imbalance (0.95 to 4.45 Gb, gigabases, per sample in the pilot flow cell, a 4.7x range).

Two limits apply. These thresholds were derived with Kraken2 at confidence 0 (our default is 0.0), so changing `--kraken2_confidence` (passed to Kraken2 as `--confidence`) breaks the correspondence. And they come from other mock communities (Portik 2022 used D6300 and Van Uffelen 2024's only R10 dataset was D6322, not the ZymoBIOMICS D6331 gut standard), so without a mock or negative control of our own they are borrowed rather than calibrated.

```r
filter_low <- function(counts, classified, min_frac, min_reads = 10) {
  keep <- sweep(counts, 2, min_frac * classified, ">=") & counts >= min_reads
  counts * keep
}
counts <- assay(tse, "counts")
assay(tse, "filtered") <- filter_low(counts, tse$kraken2_classified, 0.0005)
assay(tse, "filtered_sens") <- filter_low(counts, tse$kraken2_classified, 0.001)
```

The family table gets the same sample table, the same Blastocystis removal and the same low-abundance filter.

```r
colData(tse_family) <- colData(tse)[colnames(tse_family), ]
fam_text <- apply(as.data.frame(rowData(tse_family)), 1, paste, collapse = ";")
tse_family <- tse_family[!grepl(paste(blasto, collapse = "|"), paste(rownames(tse_family), fam_text)), ]
assay(tse_family, "filtered") <- filter_low(assay(tse_family, "counts"), tse_family$kraken2_classified, 0.0005)
```

### Prevalence filter

After the low-abundance filter, a species enters beta diversity and differential abundance only if it is present in at least 10% of the 80 samples (8 samples). The 10% value is our suggestion, not taken from a benchmark; it matches ANCOM-BC2's default `prv_cut = 0.1`, so the three methods start from the same species list. Prevalence is computed over all samples pooled, never within group, because a group-wise filter selects species on the outcome and biases the later tests.

```r
prev <- rowMeans(assay(tse, "filtered") > 0)
tse_f <- tse[prev >= 0.10, ]
```

Alpha diversity uses the table after the low-abundance filter, before this step, since a prevalence filter removes rare species by design and would make every sample look poorer.

## Alpha diversity

Alpha diversity describes each sample on its own: how many species it holds (richness) and how evenly its reads spread across them (Shannon index). Both numbers grow with depth, so a deeper sample can look richer without being richer. We handle depth in two ways. In the primary analysis we subsample every sample to the same number of reads, repeat the subsampling many times and average the result (repeated rarefaction). In the sensitivity analysis we keep all reads and add log depth as a covariate.

Technically, mia's `addAlpha()` computes observed richness and Shannon on the species counts after the low-abundance filter, with `sample` set to the smallest sample depth and `niter` rarefaction rounds. The model is `index ~ group + flow_cell`, and the number that decides is the group coefficient (two-sided p below 0.05). Which index is primary is still open (analysis decision A2).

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
summary(lm(shannon_diversity ~ group + flow_cell, data = alpha_df))
summary(lm(shannon_full ~ group + flow_cell + log_depth, data = alpha_df))
```

The value `niter = 100` is a placeholder (analysis decision A5), and rarefaction is random, so we fix and record a seed with `set.seed()` before every call that subsamples or permutes. Rarefaction has a cost: with the pilot spread, rarefying to the shallowest sample would discard up to about 79% of the deepest sample's reads (1 - 0.95/4.45). Schloss 2024 found rarefaction the only method that controlled uneven sequencing effort for common alpha and beta metrics, but on 16S amplicon data (sequencing of one marker gene) only. Whether that carries over to ONT shotgun counts (sequencing of all the DNA in the sample) from Kraken2 is untested, which is why the covariate model runs beside it.

## Beta diversity and PERMANOVA

Beta diversity compares samples with each other. We compute one distance for every pair of samples (how different their species makeup is) and then ask whether patients sit farther from controls than chance would produce, shuffling the group labels only inside each flow cell so that flow cell differences cannot pose as group differences.

**Distances.** The primary distance is robust Aitchison (vegan's `robust.aitchison`), a log-ratio distance that suits read counts, which carry only relative information; it is computed from the non-zero values, with zeros handled by matrix completion since vegan 2.7-1, so no pseudocount (a small number added to zeros so their logarithm exists) is needed. The secondary distance is Bray-Curtis on repeatedly rarefied counts, through vegan's `avgdist()` (in vegan 2.7-5, which we checked locally, the default is 100 rarefaction rounds averaged with the mean).

**Test.** PERMANOVA (permutational multivariate analysis of variance) with `adonis2(distance ~ group + log_depth, by = "margin", strata = flow_cell, permutations = 9999)`. `by = "margin"` must be set explicitly since vegan 2.6-8, otherwise the output is a single omnibus test and not the group effect adjusted for depth. The number that decides is the p of the group term (below 0.05), and its R² gives the share of between-sample variation that group explains.

**Dispersion.** PERMANOVA cannot tell a shift in the center of a group from a difference in its spread: if patients are simply more variable than controls, PERMANOVA can come out significant with no shift at all. `betadisper()` tests the spread directly, and a betadisper p below 0.05 means a significant PERMANOVA must be read as possibly reflecting dispersion.

```r
library(vegan)
x <- t(assay(tse_f, "filtered"))
meta <- as.data.frame(colData(tse_f))
d_ait <- vegdist(x, method = "robust.aitchison")
set.seed(2026)
d_bc <- avgdist(x, sample = min(rowSums(x)), dmethod = "bray")
perm_ait <- adonis2(d_ait ~ group + log_depth, data = meta, by = "margin", strata = meta$flow_cell, permutations = 9999)
perm_bc <- adonis2(d_bc ~ group + log_depth, data = meta, by = "margin", strata = meta$flow_cell, permutations = 9999)
disp <- betadisper(d_ait, meta$group)
permutest(disp, permutations = how(nperm = 9999, blocks = meta$flow_cell))
```

We ran this exact `adonis2(..., by = "margin", strata = ...)` and `permutest(..., how(blocks = ...))` pattern on toy data with vegan 2.7-5; the 2.7-6 pin still needs the same check.

## Differential abundance

Differential abundance asks, species by species, whether that species makes up a different share of the community in patients than in controls. The methods disagree a lot on the same data (Nearing 2022 found 14 methods giving drastically different results across 38 datasets), so we run three methods that handle the compositional nature of read counts in different ways and call a species only when at least two of them agree.

### Three methods

**ANCOM-BC2 (ANCOMBC 2.14.0).** It estimates each sample's sampling fraction (the unknown ratio between what ended up sequenced and what was in the stool) and removes it before testing log fold changes. We use a random intercept for flow cell, `prv_cut = 0.10`, `lib_cut = 0`, Holm correction (a family-wise error control, stricter than a false discovery rate) and `pseudo_sens = TRUE`, which flags species whose result depends on the pseudocount. We leave depth out of `fix_formula`: ANCOM-BC2 already estimates sample-specific sampling fractions, its manual gives no recommendation for a depth covariate, and a depth term could absorb group signal if depth differs by group.

**MaAsLin 3 (maaslin3 1.4.0).** It divides each sample by its total (TSS, total sum scaling), takes logs, and fits two models per species: one for prevalence (present or absent) and one for abundance (how much, when present). Its manual asks for read depth as a covariate when available, and we enter it as log depth because depth spanned a 4.7x range in the pilot flow cell. `median_comparison_abundance = TRUE` stays at its default. Prevalence and abundance associations are reported separately; the MaAsLin 3 paper attributed 77% of the previously reported inflammatory bowel disease (IBD) associations it corroborated to prevalence rather than abundance, so the distinction matters for interpretation.

**LinDA (MicrobiomeStat 1.4) or ALDEx2 (1.44.0).** LinDA fits a linear model on log-ratio transformed counts, corrects the compositional bias afterwards, handles zeros adaptively according to depth, and accepts the same `(1 | flow_cell)` random intercept, which keeps the three models aligned. ALDEx2 was among the two most consistent methods in Nearing 2022; as far as we know its `aldex.glm()` takes fixed effects only, so flow cell enters as a fixed factor. Which one is the third method is analysis decision A3.

Two cautions on the evidence. Nearing 2022 used 16S datasets only and tested ANCOM-II, not ANCOM-BC2, so it does not directly support ANCOM-BC2 as a primary method. Pelto 2025, with 16S and shotgun datasets, found simple approaches the most replicable (a nonparametric test or linear regression on relative abundances, and logistic regression on presence/absence), which argues for a simple linear model on relative abundances as a descriptive fourth check.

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
meta <- as.data.frame(colData(tse_f))

res_ancom <- ancombc2(
  data = tse_f,
  assay_name = "filtered",
  fix_formula = "group",
  rand_formula = "(1 | flow_cell)",
  p_adj_method = "holm",
  prv_cut = 0.10,
  lib_cut = 0,
  pseudo_sens = TRUE,
  alpha = q_cut
)

maaslin3(
  input_data = as.data.frame(t(assay(tse_f, "filtered"))),
  input_metadata = meta[, c("group", "log_depth", "flow_cell")],
  output = "da_maaslin3_species",
  formula = "~ group + log_depth + (1 | flow_cell)",
  normalization = "TSS",
  transform = "LOG",
  median_comparison_abundance = TRUE
)
res_maaslin <- read_tsv("da_maaslin3_species/all_results.tsv", show_col_types = FALSE) |>
  filter(metadata == "group", model == "abundance")

res_linda <- linda(
  feature.dat = assay(tse_f, "filtered"),
  meta.dat = meta,
  formula = "~ group + (1 | flow_cell)",
  feature.dat.type = "count",
  adaptive = TRUE
)$output$grouppatient
```

We replace the row names with short syntactic IDs (`sp0001`, ...) before the three calls and keep a lookup table, because row names (taxonomy IDs, or names with spaces such as "ECMA0423 sp047199055") may be rewritten by formula-based tools, and the three outputs must join on the same key. The lookup also carries the species name (`taxon`), which is what the results table reports. Its `taxon` line is written for option B, where the wide TSV supplies a `name` column; with option A, the name comes from the species column of `rowData(tse_f)` that `taxonomyRanks()` listed at import, and whether the option A row names are taxonomy IDs is unverified. The output column names (`taxon`, `lfc_grouppatient` and `diff_robust_grouppatient` for ANCOM-BC2; `feature`, `metadata`, `coef`, `qval_individual` and `model` for MaAsLin 3; `log2FoldChange` and `padj` for LinDA) come from each package's documentation and should be checked against the installed versions on the first run. If analysis decision A3 picks ALDEx2, its call (`aldex.clr()` then `aldex.glm()` with flow cell as a fixed factor) replaces the LinDA block, and its output columns must also be checked on the installed version.

### Consensus rule

A species is called a robust difference when at least 2 of the 3 methods find it significant at the same pre-set threshold and agree on the direction (higher or lower in patients). The threshold is the same, but the error control is not: ANCOM-BC2 uses Holm (family-wise), while MaAsLin 3 and LinDA report false-discovery-type q-values (their default correction should be checked in the installed versions). Whether to set ANCOM-BC2 to the same correction is part of analysis decision A2. For ANCOM-BC2, significant means `diff_robust`, which, as we read the documentation, requires both the adjusted p below `alpha` and a pass in the pseudocount sensitivity check. The threshold `q_cut = 0.05` is a placeholder until the analysis plan fixes it before anyone looks at results (analysis decision A2), and whether a MaAsLin 3 prevalence-only association counts as a vote is analysis decision A4.

```r
calls <- bind_rows(
  tibble(feature_id = res_ancom$res$taxon, method = "ANCOM-BC2",
         lfc = res_ancom$res$lfc_grouppatient, sig = res_ancom$res$diff_robust_grouppatient),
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

The primary contrast is at species level. McLaren 2019 showed that the fold change in the ratio between two taxa across samples is unaffected by the taxon-specific measurement bias (extraction efficiency, genome size, read length), but that this invariance does not hold for aggregates of taxa, so family totals are not bias-invariant. ANCOM-BC2's manual also recommends low taxonomic levels, because the sampling-fraction estimate needs many taxa, and a family table after filtering has far fewer rows than the species table. Hence family-level results (from `tse_family`, filtered with the same rules) appear as descriptive relative abundances and, at most, as a sensitivity run of the same models, labeled as such. Family names add their own noise here: 113 of the 280 families have placeholder or suffixed names, and several families differ from NCBI.

## Flow cell as a balanced block

Every flow cell carries 4 patients and 4 controls, so flow cell and group are not tangled: whatever a flow cell does to its 8 samples (loading, pore count, run length, sequencing date), it does to both groups equally. In that case the honest move is to keep flow cell in the model as a block, which takes its variation out of the group comparison and leaves the uncertainty of the group effect at its true size.

Technically, flow cell enters as `strata` in the PERMANOVA (permutations happen only within flow cells), as a fixed factor in the alpha models, and as a random intercept `(1 | flow_cell)` in ANCOM-BC2, MaAsLin 3 and LinDA. MaAsLin 3's manual warns that random intercepts may fit poorly with fewer than 5 observations per group; with 8 samples per flow cell that warning does not apply.

We do not batch-correct the counts in the primary analysis. ConQuR and MMUPHin (batch-correction tools) return corrected counts that later tests treat as if they were observed data, and Nygaard 2016 showed (on microarray data) that batch correction which preserves group differences inflates confidence when groups are unbalanced across batches. With a balanced design, modeling the block is the safe option. Batch correction stays as a sensitivity analysis, or becomes necessary if failed samples break the 4 + 4 balance in some flow cells.

A flow cell effect cannot be attributed to a single cause, because each flow cell bundles a library preparation, a sequencing date and a run. One upstream choice must also be identical for all 80 samples: the basecalling model, where SUP (super accuracy) v5.2.0 is the default and HAC (high accuracy) v6.0.0 is the alternative still to be benchmarked. Mixing models across flow cells would create a batch effect that follows run order.

## sylph concordance check

sylph is a second profiler that works differently from Kraken2. Instead of labeling each read, it estimates which reference genomes are present from shared k-mers, corrected for coverage, and it uses a different reference set (GTDB r232 species representatives instead of the UHGG catalog) under the same taxonomy release. When both tools see a species, that call is less likely to be an artifact of one algorithm. sylph cannot replace Kraken2, because it reports no read counts for long reads (its read-count estimate works for short reads only).

### Name crosswalk

The same GTDB release does not mean the names join directly. The comparison needs a small crosswalk, versioned with the database, and UHGG v3.0's `genomes-all_metadata.tsv` is the source for building and extending it. Neither `genomes-all_metadata.tsv` (in https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/) nor `bac120_metadata_r232.tsv.gz`, the source of the NCBI family crosswalk (in https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/), is downloaded by `--step databases`; we fetch them once and record their sha256 next to the crosswalk.

| Kraken2 (UHGG v3.0) | sylph (GTDB r232) | Rule |
|---|---|---|
| ECMA0423 sp047199055 | ECMA0423 sp047199055 or Escherichia coli | GTDB r232 keeps both species, so sylph may report either; both sylph names are summed onto the Kraken2 name |
| MGYG accessions (303 species) | no GTDB species name | not comparable; excluded from the sylph confirmation flag |
| MGYG000825234, MGYG000840688, MGYG000903611 (Blastocystis) | absent (eukaryote) | already moved out; excluded |
| Methanocatella smithii, Sarcina perfringens | same names | direct join; older papers use Methanobrevibacter smithii and Clostridium perfringens |
| every other species | same name after removing the `s__` prefix | direct join |

### Concordance and sylph confirmation flag

**Concordance.** For the species that both tools detect in a sample, we compare the Kraken2 share of reads with sylph's sequence abundance (its share of reads). Technically, we compute the Spearman correlation between the centered log-ratio (CLR) values of the two profiles, plus their Aitchison distance (the Euclidean distance between the two CLR vectors). Within one sample the CLR is a monotone transform, so the Spearman coefficient equals the Spearman coefficient on raw shares; the CLR matters for the Aitchison distance. Restricting to species seen by both tools avoids choosing a pseudocount. We have no published threshold for acceptable concordance, so we report the distribution across the 80 samples and inspect samples that fall well below the rest (the rule for "well below" is still to be set).

**sylph confirmation flag.** A species that Kraken2 places at 0.05% or more of a sample's classified reads (that is, one passing the low-abundance filter) but that sylph does not detect at all (sylph reports species at 95% ANI, average nucleotide identity, or above) is flagged as a likely false positive or a taxon missing from GTDB. Flagged species stay in the primary analysis with the flag shown, and one sensitivity run of the differential abundance consensus excludes them. A further sensitivity analysis re-runs the main contrast on sylph proportions.

```r
crosswalk <- tribble(~sylph_name, ~species, "Escherichia coli", "ECMA0423 sp047199055")
not_comparable <- function(x) grepl("^MGYG", x)

k2_long <- read_tsv(file.path(tables_dir, "kraken2_species_counts.tsv"), show_col_types = FALSE) |>
  select(-any_of(c("taxonomy_id", "lineage"))) |>
  rename(species = name) |>
  pivot_longer(-species, names_to = "sample_id", values_to = "reads") |>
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

The sample columns should already carry the bare `sample_id`. sylph itself names each sample after its reads file (for example `S001.fastq.gz`), so the pipeline's SYLPH_TAX step rewrites the `#SampleID` line of every `.sylphmpa` profile to the bare `sample_id` before the merge, which puts the sylph tables on the same sample names as the Kraken2 tables; the `stopifnot()` line stops if a column name is not a `sample_id` of the read accounting. One part of the snippet still rests on an assumption about the sylph-tax merged table that we could not test: that the first column holds MetaPhlAn-style clade strings ending in `s__<species>` (strain-level rows end in `t__` and are dropped by the filter). That assumption and the sample names should both be checked on the first real merged table.

## Power

For one pre-specified outcome such as Shannon diversity, the study can detect a difference of a bit more than half a standard deviation between groups and is likely to miss anything smaller. Technically, with 40 patients and 40 controls, a two-sided test at a significance level of 0.05 has 80% power to detect a standardized mean difference of about d = 0.63 (`power.t.test(n = 40, sig.level = 0.05, power = 0.80)` in base R gives 0.634).

For species-level differential abundance the bar is higher, since each species is tested with a multiple-testing correction across all species that pass the filters, the counts are sparse, and the 2-of-3 consensus is stricter than any single method. A non-significant species therefore means only that we found no difference large enough to detect with 40 samples per group.

## What the data can and cannot support

**The data can support** statements about between-group differences in the relative abundance of prokaryotic species (as log-ratio changes, within the species present in the UHGG catalog), about community-level differences (beta diversity) and within-sample diversity with depth handled explicitly, and about differences in prevalence (MaAsLin 3's prevalence model). Species names follow GTDB r232, with the crosswalk above for E. coli and renamed taxa.

**The data cannot support:**

- **Absolute abundance.** Without a spike-in or a total bacterial load measurement, "higher in patients" means a larger share of the community and says nothing about cells per gram of stool.
- **Calibrated detection limits.** The group decided against a mock community (ZymoBIOMICS D6331) and negative controls, so we cannot calibrate the Kraken2 confidence, the filter thresholds or the bleed-through between barcodes (in the pilot about 15% of bases were not assigned to any barcode, which shows demultiplexing is imperfect, but the rate of reads assigned to the wrong barcode is unknown without controls). A species near the 0.05% threshold cannot be told apart from bleed-through or from a classifier false positive.
- **Fungi, viruses and residual human DNA.** The database is prokaryote-only with no human taxon.
- **Family-level inference with bias invariance.** Family totals are descriptive (McLaren 2019).
- **Strains, genomes or function.** Metagenome-assembled genomes (MAGs) and functional profiling are on the roadmap, not in v0.1.0 (see [Roadmap: assembly and function](#roadmap-assembly-and-function-not-in-v010)).
- **Direction or causation.** A patient-versus-control comparison cannot say whether a microbiome difference precedes, follows or merely accompanies the condition.
- **Small effects.** Single outcomes with d below about 0.63 are likely to be missed.
- **Direct name comparison with older work.** The July 2026 pilot probably used UHGG v2.0.2 (GTDB r202-era names), and about a third of v2.0.2 species names do not exist in r232; NCBI-based papers need the family crosswalk; MGYG-only species have no literature name at all.

## Roadmap: assembly and function (not in v0.1.0)

Two layers would go beyond counting reads per species, and neither is in v0.1.0. The first rebuilds genomes from the reads themselves: we would join overlapping reads of each sample into longer stretches of sequence (assembly) and then group those stretches into draft genomes of single organisms (binning), using how their coverage rises and falls together across the 8 samples of the same flow cell. Technically, the plan is metaMDBG 1.4 in nanoMDBG mode (`--in-ont`) per sample, SemiBin2 multi-sample binning in `long_read` mode within each flow cell, CheckM2 1.1.0 to estimate the completeness and contamination of each MAG, and taxonomy from skani or sylph against GTDB instead of GTDB-Tk (the standard GTDB classifier for genomes), which needs about 140 GB of memory for bacteria and fits neither the 56 GB job limit on Atria nor its 128 GB node. The simpler route is nf-core/mag 5.5.0 (a community Nextflow pipeline for assembly and binning) run on the clean FASTQ files (host-free and filtered, in `preprocessing/fastq_clean/` of each run).

The second layer asks what the community can do rather than who is in it (functional profiling). HUMAnN, the usual tool for this, is not validated for long reads, so the routes for ONT data are gene calls on the assemblies annotated with KofamScan or eggNOG-mapper 2.1.15, or DIAMOND searches on the reads with `-F 15` (a frameshift-aware mode that DIAMOND documents for error-prone nanopore reads). Either route gives a table of gene functions per sample, which Omixer-RPM turns into gut-brain modules (GBMs, defined in Valles-Colomer 2019) and gut metabolic modules (GMMs). The resource figures behind each choice are in [specification.md, section 11](specification.md#11-roadmap), and none of these layers changes the count tables this document starts from.

## Analysis decisions (R)

These are open and listed here so that each one is made once, written down and not revisited after the results are seen. They are labeled A1 to A9 to keep them apart from the project-wide list of pending decisions in [README.md](../README.md#current-status-and-pending-decisions), whose numbers refer to other choices.

- **A1.** Bioconductor 3.23 now (builds stop 2026-11-09) or 3.24 after its release on 2026-11-25.
- **A2.** The significance threshold for differential abundance (`q_cut`, placeholder 0.05), including whether ANCOM-BC2 keeps Holm (family-wise) or moves to the same false-discovery-type correction as MaAsLin 3 and LinDA, and the primary alpha index (observed richness or Shannon).
- **A3.** The third differential abundance method: LinDA (keeps the random intercept) or ALDEx2 (among the most consistent in Nearing 2022, flow cell as a fixed factor).
- **A4.** Whether a MaAsLin 3 prevalence-only association counts as a vote in the consensus.
- **A5.** The number of rarefaction rounds (`niter`, placeholder 100) and the recorded seed.
- **A6.** The 10% prevalence cutoff, which is a suggestion and not a benchmark result.
- **A7.** Rarefaction or the log-depth covariate as the primary alpha approach, decided by the depth check.
- **A8.** The barcode layout across flow cells, which must be read before any test (see [Checks before testing](#checks-before-testing)).
- **A9.** Upstream choices that change the tables themselves, tracked in the project list in README.md (Current status and pending decisions): the basecalling model (decision 1) and the UHGG version (decision 2).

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
