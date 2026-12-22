#!/usr/bin/env python3
import argparse
import csv
import gzip
import re
import statistics
from collections import defaultdict
from pathlib import Path

SINGLE_COPY_PROTEINS = [
    "large subunit ribosomal protein L2", "large subunit ribosomal protein L3",
    "large subunit ribosomal protein L4", "large subunit ribosomal protein L5",
    "large subunit ribosomal protein L6", "large subunit ribosomal protein L14",
    "large subunit ribosomal protein L15", "large subunit ribosomal protein L16",
    "large subunit ribosomal protein L18", "large subunit ribosomal protein L22",
    "large subunit ribosomal protein L24", "small subunit ribosomal protein S3",
    "small subunit ribosomal protein S8", "small subunit ribosomal protein S10",
    "small subunit ribosomal protein S17", "small subunit ribosomal protein S19",
]


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def rows_of(path):
    with open_text(path) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def writer_for(handle):
    return csv.writer(handle, delimiter="\t", lineterminator="\n")


def read_ko_definitions(path):
    return {row["knum"]: row["definition"] for row in rows_of(path)}


def single_copy_kos(definitions):
    names = {re.sub(r"\s*\[EC:.*\]$", "", text): ko for ko, text in definitions.items()}
    return [names[protein] for protein in SINGLE_COPY_PROTEINS if protein in names]


def read_ko_hits(paths):
    best = {}
    others = defaultdict(list)
    for path in paths:
        for row in rows_of(path):
            gene, ko, score = row["gene"], row["ko"], float(row["score"])
            if gene not in best:
                best[gene] = (ko, score)
            elif (-score, ko) < (-best[gene][1], best[gene][0]):
                others[gene].append(best[gene][0])
                best[gene] = (ko, score)
            else:
                others[gene].append(ko)
    return best, others


def read_targets(hits_path, kos_path):
    by_gene = {}
    by_ko = defaultdict(set)
    names = []
    if hits_path:
        for row in rows_of(hits_path):
            target = row["target_sequence"].split("|")[0]
            by_gene[row["gene"]] = (target, row["target_sequence"], row["identity_pct"], row["target_coverage_pct"])
            names.append(target)
    if kos_path:
        for row in rows_of(kos_path):
            by_ko[row["ko"]].add(row["target"])
            names.append(row["target"])
    return by_gene, by_ko, sorted(set(names))


def write_matrix(path, key, names, samples, values, form):
    with open(path, "w", newline="") as handle:
        writer = writer_for(handle)
        writer.writerow([key] + samples)
        for name in names:
            writer.writerow([name] + [form(values[sample], name) for sample in samples])


def as_count(values, name):
    return values.get(name, 0)


def as_depth(values, name):
    return f"{values.get(name, 0):.4f}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--genes", required=True)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--ko-hits", nargs="+", required=True)
    parser.add_argument("--ko-list", required=True)
    parser.add_argument("--coverage", nargs="+", required=True)
    parser.add_argument("--mapping", nargs="+", required=True)
    parser.add_argument("--contig-to-mag")
    parser.add_argument("--target-hits")
    parser.add_argument("--target-kos")
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    args = parser.parse_args()

    for folder in ("genes", "tables", "reports"):
        (args.out_dir / folder).mkdir(parents=True, exist_ok=True)

    definitions = read_ko_definitions(args.ko_list)
    markers = single_copy_kos(definitions)
    if len(markers) < len(SINGLE_COPY_PROTEINS) / 2:
        raise SystemExit(f"[FUNCTION_TABLES] ERROR: only {len(markers)} of the {len(SINGLE_COPY_PROTEINS)} single-copy ribosomal proteins are in the KO list")

    best_ko, other_kos = read_ko_hits(args.ko_hits)
    target_by_gene, target_by_ko, target_names = read_targets(args.target_hits, args.target_kos)
    mag_of = {row["contig"]: row["mag"] for row in rows_of(args.contig_to_mag)} if args.contig_to_mag else {}
    representative_of = {}
    with open(args.clusters) as handle:
        for line in handle:
            representative, member = line.rstrip("\n").split("\t")
            representative_of[member] = representative

    ko_of = {}
    length_of = {}
    targets_of = {}
    ko_genes = defaultdict(int)
    mag_ko = defaultdict(int)
    target_rows = []
    with gzip.open(args.out_dir / "genes/genes.tsv.gz", "wt", newline="") as handle:
        writer = writer_for(handle)
        writer.writerow(["gene", "contig", "start", "end", "strand", "partial", "representative", "ko", "ko_score", "other_kos", "mag"])
        for row in rows_of(args.genes):
            gene = row["gene"]
            representative = representative_of[gene]
            ko, score = best_ko.get(representative, ("NA", "NA"))
            mag = mag_of.get(row["contig"], "NA")
            length_of[gene] = int(row["end"]) - int(row["start"]) + 1
            writer.writerow([row[c] for c in ("gene", "contig", "start", "end", "strand", "partial")]
                            + [representative, ko, score, ",".join(other_kos.get(representative, [])) or "NA", mag])
            if ko != "NA":
                ko_of[gene] = ko
                ko_genes[ko] += 1
                if mag != "NA":
                    mag_ko[(ko, mag)] += 1
            hit = target_by_gene.get(representative)
            matched = set(target_by_ko.get(ko, ()))
            for target in sorted(matched | ({hit[0]} if hit else set())):
                by_sequence = hit is not None and hit[0] == target
                evidence = "+".join(["sequence"] * by_sequence + ["ko"] * (target in matched))
                target_rows.append([target, gene, evidence] + (list(hit[1:]) if by_sequence else ["NA"] * 3) + [ko, row["contig"], mag])
                targets_of.setdefault(gene, []).append(target)

    mapping = {row["sample_id"]: row for path in args.mapping for row in rows_of(path)}
    samples = []
    reads, depth, copies = {}, {}, {}
    target_reads, target_copies = {}, {}
    summary = []
    for path in sorted(args.coverage, key=lambda name: Path(name).name):
        sample = Path(path).name[: -len(".gene_coverage.tsv")]
        samples.append(sample)
        reads[sample], depth[sample] = defaultdict(int), defaultdict(float)
        target_reads[sample], target_depth = defaultdict(int), defaultdict(float)
        covered_genes, total_depth = 0, 0.0
        for row in rows_of(path):
            gene = row["gene"]
            alignments = int(row["alignments"])
            gene_depth = int(row["aligned_bases"]) / length_of[gene]
            covered_genes += 1
            total_depth += gene_depth
            ko = ko_of.get(gene)
            if ko:
                reads[sample][ko] += alignments
                depth[sample][ko] += gene_depth
            for target in targets_of.get(gene, ()):
                target_reads[sample][target] += alignments
                target_depth[target] += gene_depth
        marker_depths = [depth[sample].get(ko, 0.0) for ko in markers]
        genome_depth = statistics.median(marker_depths)
        scale = 1 / genome_depth if genome_depth > 0 else None
        copies[sample] = {ko: value * scale for ko, value in depth[sample].items()} if scale else None
        target_copies[sample] = {name: value * scale for name, value in target_depth.items()} if scale else None
        annotated = sum(depth[sample].values())
        record = mapping.get(sample, {})
        summary.append([
            sample, record.get("reads", "NA"), record.get("mapped_reads", "NA"), record.get("mapped_pct", "NA"),
            covered_genes, f"{100 * annotated / total_depth:.2f}" if total_depth else "NA",
            f"{genome_depth:.4f}", sum(value > 0 for value in marker_depths), len(markers),
        ])

    def as_copies(values, name):
        return "NA" if values is None else f"{values.get(name, 0):.6f}"

    tables = args.out_dir / "tables"
    kos = sorted(ko_genes)
    write_matrix(tables / "ko_read_counts.tsv", "ko", kos, samples, reads, as_count)
    write_matrix(tables / "ko_mean_depth.tsv", "ko", kos, samples, depth, as_depth)
    write_matrix(tables / "ko_copies_per_genome.tsv", "ko", kos, samples, copies, as_copies)
    with open(tables / "ko_definitions.tsv", "w", newline="") as handle:
        writer = writer_for(handle)
        writer.writerow(["ko", "definition", "genes", "single_copy_marker"])
        writer.writerows([ko, definitions.get(ko, "NA"), ko_genes[ko], "yes" if ko in markers else "no"] for ko in kos)
    mags = sorted({mag for _, mag in mag_ko})
    if mags:
        with open(tables / "mag_ko_gene_counts.tsv", "w", newline="") as handle:
            writer = writer_for(handle)
            writer.writerow(["ko"] + mags)
            writer.writerows([ko] + [mag_ko.get((ko, mag), 0) for mag in mags] for ko in sorted({ko for ko, _ in mag_ko}))
    if args.target_hits or args.target_kos:
        with open(tables / "target_genes.tsv", "w", newline="") as handle:
            writer = writer_for(handle)
            writer.writerow(["target", "gene", "evidence", "target_sequence", "identity_pct", "target_coverage_pct", "ko", "contig", "mag"])
            writer.writerows(sorted(target_rows))
        write_matrix(tables / "target_read_counts.tsv", "target", target_names, samples, target_reads, as_count)
        write_matrix(tables / "target_copies_per_genome.tsv", "target", target_names, samples, target_copies, as_copies)
    with open(args.out_dir / "reports/function_summary.tsv", "w", newline="") as handle:
        writer = writer_for(handle)
        writer.writerow(["sample_id", "reads", "mapped_reads", "mapped_pct", "genes_covered", "annotated_depth_pct", "genome_depth", "single_copy_kos_found", "single_copy_kos_searched"])
        writer.writerows(summary)


if __name__ == "__main__":
    main()
