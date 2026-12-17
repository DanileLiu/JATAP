#!/usr/bin/env python3
"""Export clean ecological-index bundle (table, FASTA, taxonomy + S/P/N QC flags)."""

import argparse
import os
import pandas as pd
from Bio import SeqIO


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", required=True, help="MD5-named raw ZOTU count table TSV")
    parser.add_argument("--fasta", required=True, help="MD5-named ZOTU FASTA")
    parser.add_argument("--taxonomy", required=True, help="Parsed taxonomy TSV")
    parser.add_argument("--samples", required=True, help="Sample metadata TSV")
    parser.add_argument("--out-table", required=True, help="Output clean_zotu_table.tsv.gz")
    parser.add_argument("--out-fasta", required=True, help="Output clean_zotu_seqs.fa")
    parser.add_argument("--out-tax-qc", required=True, help="Output zotu_taxonomy_and_qc.tsv")
    args = parser.parse_args()

    samples = pd.read_csv(args.samples, sep="\t", dtype=str)
    libraries = samples["library_id"].tolist()
    treat_df = samples[samples["category"] == "treatment"]
    pos_libs = samples.loc[samples["category"] == "positive", "library_id"].tolist()
    neg_libs = samples.loc[samples["category"] == "negative", "library_id"].tolist()
    treat_libs = treat_df["library_id"].tolist()

    # Map sample_id -> list of treatment replicate library_ids
    sample_to_libs = treat_df.groupby("sample_id")["library_id"].apply(list).to_dict()

    tax = pd.read_csv(args.taxonomy, sep="\t", dtype={"zotu_id": str})
    clean_tax = tax[tax["assignment_status"] != "Off_Target_BG"].copy()
    clean_ids = clean_tax["zotu_id"].tolist()

    # Load count table and filter out Off_Target_BG
    if os.path.getsize(args.table) > 0:
        tab = pd.read_csv(args.table, sep="\t", index_col=0)
        tab.index = tab.index.astype(str)
    else:
        tab = pd.DataFrame(columns=libraries)
        tab.index.name = "zotu_id"

    for lib in libraries:
        if lib not in tab.columns:
            tab[lib] = 0
    clean_tab = tab.reindex(clean_ids, fill_value=0)[libraries].astype(int)
    clean_tab.index.name = "zotu_id"

    # Compute cross-replicate & control QC flags (S, P, N)
    qc_rows = []
    for zid in clean_ids:
        counts = clean_tab.loc[zid]
        total_reads = int(counts.sum())
        treat_reads = int(counts[treat_libs].sum()) if treat_libs else 0
        pos_reads = int(counts[pos_libs].sum()) if pos_libs else 0
        neg_reads = int(counts[neg_libs].sum()) if neg_libs else 0

        n_treat_libs = int((counts[treat_libs] > 0).sum()) if treat_libs else 0
        rep_counts = [
            int((counts[libs] > 0).sum())
            for libs in sample_to_libs.values()
        ]
        n_treat_samples = sum(1 for c in rep_counts if c > 0)
        max_rep_det = max(rep_counts) if rep_counts else 0

        flag_s = int(n_treat_libs > 0 and max_rep_det == 1)
        flag_p = int(pos_reads > 0)
        flag_n = int(neg_reads > 0)

        flags = [label for label, active in (("S", flag_s), ("P", flag_p), ("N", flag_n)) if active]
        qc_flags = ",".join(flags) if flags else "PASS"

        qc_rows.append(
            {
                "zotu_id": zid,
                "total_reads": total_reads,
                "treatment_reads": treat_reads,
                "positive_reads": pos_reads,
                "negative_reads": neg_reads,
                "n_treatment_libs": n_treat_libs,
                "n_treatment_samples": n_treat_samples,
                "max_rep_detected": max_rep_det,
                "flag_S": flag_s,
                "flag_P": flag_p,
                "flag_N": flag_n,
                "qc_flags": qc_flags,
            }
        )

    qc_df = pd.DataFrame(qc_rows)
    tax_qc = clean_tax.merge(qc_df, on="zotu_id", how="left")

    # Write clean_zotu_table.tsv.gz
    clean_tab.to_csv(args.out_table, sep="\t", compression="gzip")

    # Write clean_zotu_seqs.fa in identical row order
    seq_map = {rec.id.split()[0]: str(rec.seq).upper() for rec in SeqIO.parse(args.fasta, "fasta")}
    with open(args.out_fasta, "w") as fh:
        for zid in clean_ids:
            if zid in seq_map:
                fh.write(f">{zid}\n{seq_map[zid]}\n")

    # Write zotu_taxonomy_and_qc.tsv
    tax_qc.to_csv(args.out_tax_qc, sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
