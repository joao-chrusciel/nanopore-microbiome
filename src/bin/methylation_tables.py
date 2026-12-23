#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

MOD_NAMES = {"a": "6mA", "m": "5mC", "h": "5hmC", "21839": "4mC"}


def rows_of(path):
    with open(path, newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_table(path, columns, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def percent(modified, valid):
    return f"{100 * modified / valid:.2f}" if valid else "NA"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--motifs", nargs="+", required=True)
    parser.add_argument("--modification", nargs="+", required=True)
    parser.add_argument("--calls", nargs="+", required=True)
    parser.add_argument("--mags", required=True)
    parser.add_argument("--min-calls", type=int, required=True)
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    args = parser.parse_args()

    taxonomy = {row["mag"]: row["taxonomy"] for row in rows_of(args.mags)}

    motif_rows = []
    extra = []
    for path in args.motifs:
        for row in rows_of(path):
            extra = extra or [name for name in row if name not in ("mag", "mod_code", "motif", "offset")]
            motif_rows.append(row)
    motif_rows.sort(key=lambda row: (row["mag"], row["mod_code"], row["motif"], int(row["offset"])))
    motif_id = {"|".join((row["mag"], row["mod_code"], row["motif"], row["offset"])): row for row in motif_rows}
    write_table(
        args.out_dir / "motifs.tsv",
        ["mag", "taxonomy", "modification", "mod_code", "motif", "offset"] + extra,
        [[row["mag"], taxonomy.get(row["mag"], "NA"), MOD_NAMES.get(row["mod_code"], row["mod_code"]), row["mod_code"], row["motif"], row["offset"]]
         + [row[name] for name in extra] for row in motif_rows],
    )

    calls = {}
    samples = []
    for path in sorted(args.calls, key=lambda name: Path(name).name):
        samples.append(Path(path).name[: -len(".motif_calls.tsv")])
        for row in rows_of(path):
            calls[(row["motif_id"], row["sample_id"])] = [int(row[name]) for name in ("sites_covered", "valid_calls", "modified_calls")]

    long_rows, wide_rows = [], []
    for name, row in motif_id.items():
        key = [row["mag"], MOD_NAMES.get(row["mod_code"], row["mod_code"]), row["motif"], row["offset"]]
        wide = list(key)
        for sample in samples:
            covered, valid, modified = calls.get((name, sample), (0, 0, 0))
            long_rows.append([sample] + key + [covered, valid, modified, percent(modified, valid)])
            wide.append(percent(modified, valid) if valid >= args.min_calls else "NA")
        wide_rows.append(wide)
    key_columns = ["mag", "modification", "motif", "offset"]
    write_table(args.out_dir / "motif_methylation.tsv", ["sample_id"] + key_columns + ["sites_covered", "valid_calls", "modified_calls", "methylation_pct"], long_rows)
    write_table(args.out_dir / "motif_methylation_pct.tsv", key_columns + samples, wide_rows)

    modification_rows = sorted((row for path in args.modification for row in rows_of(path)), key=lambda row: (row["mag"], row["mod_code"]))
    write_table(
        args.out_dir / "mag_modification.tsv",
        ["mag", "taxonomy", "modification", "positions_covered", "valid_calls", "modified_calls", "modified_pct"],
        [[row["mag"], taxonomy.get(row["mag"], "NA"), MOD_NAMES.get(row["mod_code"], row["mod_code"]), row["positions"], row["valid_calls"], row["modified_calls"],
          percent(int(row["modified_calls"]), int(row["valid_calls"]))] for row in modification_rows],
    )


if __name__ == "__main__":
    main()
