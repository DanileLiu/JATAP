#!/usr/bin/env python3
"""Rename ZOTU representative sequences and count matrix IDs to sequence MD5 hashes."""

import argparse
import hashlib
import os
import pandas as pd
from Bio import SeqIO


def clean_id(header: str) -> str:
    return header.split(";")[0].strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, help="Raw non-chimeric ZOTU FASTA")
    parser.add_argument("--table", required=True, help="Raw VSEARCH otutabout TSV")
    parser.add_argument("--samples", required=True, help="Sample metadata TSV")
    parser.add_argument("--out-fasta", required=True, help="Output MD5-named FASTA")
    parser.add_argument("--out-table", required=True, help="Output MD5-named ZOTU table TSV")
    parser.add_argument("--out-map", required=True, help="Output md5_id -> original_zotu_id map TSV")
    args = parser.parse_args()

    samples_df = pd.read_csv(args.samples, sep="\t", dtype=str)
    libraries = samples_df["library_id"].tolist()

    id_to_md5 = {}
    records = []
    seen_md5 = set()

    for rec in SeqIO.parse(args.fasta, "fasta"):
        orig_id = clean_id(rec.id)
        seq_str = str(rec.seq).upper()
        md5_id = hashlib.md5(seq_str.encode("utf-8")).hexdigest()
        id_to_md5[orig_id] = md5_id
        if md5_id not in seen_md5:
            seen_md5.add(md5_id)
            records.append((md5_id, orig_id, seq_str))

    # Load raw VSEARCH count table (may be empty if 0 ZOTUs survived)
    if os.path.getsize(args.table) > 0:
        tab = pd.read_csv(args.table, sep="\t")
        first_col = tab.columns[0]
        tab["zotu_id"] = tab[first_col].astype(str).map(lambda x: id_to_md5.get(clean_id(x), clean_id(x)))
        tab = tab.drop(columns=[first_col]).groupby("zotu_id", as_index=True).sum()
    else:
        tab = pd.DataFrame(columns=libraries)
        tab.index.name = "zotu_id"

    # Ensure every library from samples.tsv is present (e.g. empty negative controls)
    for lib in libraries:
        if lib not in tab.columns:
            tab[lib] = 0
    tab = tab[libraries].astype(int)

    # Align rows with FASTA ZOTUs (fill 0 if a ZOTU had no mapped reads)
    md5_order = [r[0] for r in records]
    tab = tab.reindex(md5_order, fill_value=0).astype(int)
    tab.index.name = "zotu_id"

    # Write outputs
    with open(args.out_fasta, "w") as fh:
        for md5_id, _, seq_str in records:
            fh.write(f">{md5_id}\n{seq_str}\n")

    tab.to_csv(args.out_table, sep="\t")

    map_rows = [
        {
            "md5_id": md5_id,
            "original_zotu_id": orig_id,
            "seq_len": len(seq_str),
            "total_reads": int(tab.loc[md5_id].sum()),
        }
        for md5_id, orig_id, seq_str in records
    ]
    pd.DataFrame(
        map_rows, columns=["md5_id", "original_zotu_id", "seq_len", "total_reads"]
    ).to_csv(args.out_map, sep="\t", index=False)


if __name__ == "__main__":
    main()
