#!/usr/bin/env python3
"""Aggregate per-library read counts across all ZOTU pipeline stages."""

import argparse
import gzip
import os
import re
from collections import defaultdict
import pandas as pd


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def count_fastq(path: str) -> int:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return 0
    with open_text(path) as fh:
        return sum(1 for _ in fh) // 4


def count_fasta(path: str) -> int:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return 0
    with open_text(path) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def strip_size(header: str) -> str:
    return header.split(";")[0].strip()


def parse_sample_and_size(header: str):
    sample_m = re.search(r"sample=([^;]+)", header)
    size_m = re.search(r"size=(\d+)", header)
    sample = sample_m.group(1) if sample_m else header.split(".")[0]
    size = int(size_m.group(1)) if size_m else 1
    return sample, size


def count_chimeric_reads(chimeras_fa: str, unoise_uc: str, global_uc: str) -> dict:
    """Trace UNOISE3 chimeric centroids back to per-library read counts."""
    chimeric_centroids = set()
    if os.path.exists(chimeras_fa) and os.path.getsize(chimeras_fa) > 0:
        with open(chimeras_fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    chimeric_centroids.add(strip_size(line[1:]))

    if not chimeric_centroids:
        return {}

    # Global unique IDs belonging to a chimeric UNOISE centroid
    chimeric_uniques = set(chimeric_centroids)
    if os.path.exists(unoise_uc) and os.path.getsize(unoise_uc) > 0:
        with open(unoise_uc) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                rec_type, q_id, t_id = parts[0], strip_size(parts[8]), strip_size(parts[9])
                if rec_type == "H" and t_id in chimeric_centroids:
                    chimeric_uniques.add(q_id)

    # Map chimeric global uniques back to per-library dereplicated sequences
    chimeric_by_lib = defaultdict(int)
    if os.path.exists(global_uc) and os.path.getsize(global_uc) > 0:
        with open(global_uc) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                rec_type, q_raw, t_raw = parts[0], parts[8], parts[9]
                if rec_type not in ("S", "H"):
                    continue
                target_id = strip_size(q_raw) if rec_type == "S" else strip_size(t_raw)
                if target_id in chimeric_uniques:
                    lib, size = parse_sample_and_size(q_raw)
                    chimeric_by_lib[lib] += size

    return dict(chimeric_by_lib)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--trimmed-dir", required=True)
    parser.add_argument("--merged-dir", required=True)
    parser.add_argument("--filtered-dir", required=True)
    parser.add_argument("--global-uc", required=True)
    parser.add_argument("--unoise-uc", required=True)
    parser.add_argument("--chimeras", required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    samples_df = pd.read_csv(args.samples, sep="\t", dtype=str)
    chimeric_by_lib = count_chimeric_reads(args.chimeras, args.unoise_uc, args.global_uc)

    tab = pd.read_csv(args.table, sep="\t", index_col=0) if os.path.getsize(args.table) > 0 else pd.DataFrame()

    rows = []
    for _, row in samples_df.iterrows():
        lib = row["library_id"]
        n_raw = count_fastq(row["r1"])
        n_cutadapt = count_fastq(os.path.join(args.trimmed_dir, f"{lib}_R1.fq.gz"))
        n_merged = count_fastq(os.path.join(args.merged_dir, f"{lib}.merged.fq"))
        n_filtered = count_fasta(os.path.join(args.filtered_dir, f"{lib}.filtered.fa"))
        n_mapped = int(tab[lib].sum()) if lib in tab.columns else 0
        n_nonchim = max(n_mapped, n_filtered - chimeric_by_lib.get(lib, 0))

        rows.append(
            {
                "library_id": lib,
                "sample_id": row["sample_id"],
                "category": row["category"],
                "raw": n_raw,
                "cutadapt": n_cutadapt,
                "merged": n_merged,
                "filtered": n_filtered,
                "nonchimeric": n_nonchim,
                "mapped": n_mapped,
            }
        )

    pd.DataFrame(rows).to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
