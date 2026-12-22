#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

STANDARD_TRNAS = 18
ABUNDANCE_TABLES = {
    "read_count": "mag_read_counts.tsv",
    "relative_abundance_pct": "mag_relative_abundance_pct.tsv",
    "mean_coverage": "mag_mean_coverage.tsv",
    "covered_fraction": "mag_covered_fraction.tsv",
}
BIN_COLUMNS = [
    "bin", "source_set", "quality_class", "near_complete", "completeness_pct", "contamination_pct",
    "genome_size_bp", "contigs", "n50_bp", "gc_content", "coding_sequences",
    "rrna_5s", "rrna_16s", "rrna_23s", "trna_amino_acids", "mag",
]
MAG_COLUMNS = ["mag", "taxonomy", "cluster_size", "cluster_sets"] + [c for c in BIN_COLUMNS if c not in ("bin", "mag")]


def read_table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, columns, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def quality_class(completeness, contamination, rna):
    if completeness > 90 and contamination < 5:
        if rna is None:
            return "medium"
        has_rrna = all(int(rna[gene]) > 0 for gene in ("rrna_5s", "rrna_16s", "rrna_23s"))
        return "high" if has_rrna and int(rna["trna_amino_acids"]) >= STANDARD_TRNAS else "medium"
    if completeness >= 50 and contamination < 10:
        return "medium"
    return "low"


def bin_rows(quality, rna_genes, representative_of):
    rows = []
    for record in quality:
        name = record["Name"]
        completeness = float(record["Completeness"])
        contamination = float(record["Contamination"])
        rna = rna_genes.get(name)
        row = {
            "bin": name,
            "source_set": name.rsplit(".bin", 1)[0],
            "quality_class": quality_class(completeness, contamination, rna),
            "near_complete": "yes" if completeness > 90 and contamination < 5 else "no",
            "completeness_pct": record["Completeness"],
            "contamination_pct": record["Contamination"],
            "genome_size_bp": record["Genome_Size"],
            "contigs": record["Total_Contigs"],
            "n50_bp": record["Contig_N50"],
            "gc_content": record["GC_Content"],
            "coding_sequences": record["Total_Coding_Sequences"],
            "mag": representative_of.get(name, "NA"),
        }
        for column in ("rrna_5s", "rrna_16s", "rrna_23s", "trna_amino_acids"):
            row[column] = rna[column] if rna else "NA"
        rows.append(row)
    return sorted(rows, key=lambda row: row["bin"])


def mag_rows(bins, clusters, taxonomy):
    by_name = {row["bin"]: row for row in bins}
    rows = []
    for mag, members in sorted(clusters.items()):
        sets = sorted({by_name[member]["source_set"] for member in members})
        rows.append({
            **by_name[mag],
            "mag": mag,
            "taxonomy": taxonomy.get(mag, "NA"),
            "cluster_size": len(members),
            "cluster_sets": ",".join(sets),
        })
    return rows


def write_abundance(coverm_files, mags, out_dir):
    values = {}
    samples = []
    for path in sorted(coverm_files):
        for record in read_table(path):
            sample = record["sample_id"]
            if sample not in samples:
                samples.append(sample)
            values[(record["mag"], sample)] = record
    samples.sort()
    for column, file_name in ABUNDANCE_TABLES.items():
        names = mags + (["unmapped"] if column == "relative_abundance_pct" else [])
        rows = [{"mag": mag, **{s: values[(mag, s)][column] for s in samples}} for mag in names]
        write_table(out_dir / file_name, ["mag"] + samples, rows)


def write_contigs(mags, genomes_dir, out_dir):
    rows = []
    for mag in mags:
        with open(genomes_dir / f"{mag}.fa") as handle:
            rows += [{"contig": line[1:].split()[0], "mag": mag} for line in handle if line.startswith(">")]
    write_table(out_dir / "contig_to_mag.tsv", ["contig", "mag"], rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--quality", required=True)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--rna-genes", required=True)
    parser.add_argument("--taxonomy")
    parser.add_argument("--genomes", type=Path)
    parser.add_argument("--coverm", nargs="*", default=[])
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    args = parser.parse_args()

    clusters = {}
    representative_of = {}
    with open(args.clusters) as handle:
        for line in handle:
            mag, member = line.rstrip("\n").split("\t")
            clusters.setdefault(mag, []).append(member)
            representative_of[member] = mag

    rna_genes = {row["bin"]: row for row in read_table(args.rna_genes)}
    taxonomy = {}
    if args.taxonomy:
        taxonomy = {row["user_genome"]: row["classification"] for row in read_table(args.taxonomy)}

    bins = bin_rows(read_table(args.quality), rna_genes, representative_of)
    mags = mag_rows(bins, clusters, taxonomy)
    write_table(args.out_dir / "bins.tsv", BIN_COLUMNS, bins)
    write_table(args.out_dir / "mags.tsv", MAG_COLUMNS, mags)

    names = [row["mag"] for row in mags]
    if names:
        write_contigs(names, args.genomes, args.out_dir)
        write_abundance(args.coverm, names, args.out_dir)


if __name__ == "__main__":
    main()
