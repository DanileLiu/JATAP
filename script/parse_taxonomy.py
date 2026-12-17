#!/usr/bin/env python3
"""Parse competitive BLASTn hits against a decoupled FISH/BG reference contract."""

import argparse
import os
import numpy as np
import pandas as pd
from Bio import SeqIO

BLAST_COLS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qcovs",
]

GEO_WEIGHT = {
    "Native_Coastal": 1.0,
    "Range_Shift_Alert": 0.7,
    "Not_In_Checklist": 0.6,
    "Exogenous_Freshwater": 0.5,
    "Not_Applicable": 0.5,
}


def is_sp_name(name) -> bool:
    if pd.isna(name) or not str(name).strip():
        return True
    tokens = str(name).strip().split()
    return len(tokens) < 2 or tokens[1].lower() in {"sp.", "sp", "spp.", "cf.", "aff.", "unidentified"}


def split_sseqid(sseqid: str):
    if "|" in sseqid:
        source, acc = sseqid.split("|", 1)
        return source.strip().upper(), acc.strip()
    return "FISH", sseqid.strip()


def load_heterospecific(path: str) -> pd.DataFrame:
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype={"accession": str})


def apply_heterospecific(hits: pd.DataFrame, het_df: pd.DataFrame) -> pd.DataFrame:
    """Exclude misannotated hits and flag heterospecific conserved-region hits."""
    hits = hits.copy()
    hits["heterospecific_flag"] = 0
    if het_df.empty or hits.empty:
        return hits

    by_acc = {acc: grp for acc, grp in het_df.groupby("accession")}
    drop_idx = []
    flag_idx = []

    for idx, row in hits.iterrows():
        acc = row["accession"]
        if acc not in by_acc:
            continue
        s_lo, s_hi = min(row["sstart"], row["send"]), max(row["sstart"], row["send"])
        for _, h in by_acc[acc].iterrows():
            start_col = "start" if "start" in h and pd.notna(h["start"]) else ("sstart" if "sstart" in h and pd.notna(h["sstart"]) else None)
            end_col = "end" if "end" in h and pd.notna(h["end"]) else ("send" if "send" in h and pd.notna(h["send"]) else None)
            if start_col and end_col:
                if not (s_lo <= float(h[end_col]) and s_hi >= float(h[start_col])):
                    continue
            action = str(h.get("action", h.get("type", ""))).strip().lower()
            if action in {"exclude", "remove", "misannotated"}:
                drop_idx.append(idx)
                break
            flag_idx.append(idx)

    if flag_idx:
        hits.loc[flag_idx, "heterospecific_flag"] = 1
    if drop_idx:
        hits = hits.drop(index=drop_idx)
    return hits


def classify_checklist_status(chosen: pd.DataFrame) -> str:
    """Assign ecological compatibility status from regional_checklist metadata."""
    in_local = chosen["in_china_coastal"].fillna(-1).astype(int)
    sal_vals = [str(s).lower() for s in chosen["salinity"].dropna().tolist()]

    def strictly_fw(s: str) -> bool:
        return "freshwater" in s and not any(k in s for k in ("marine", "brackish", "euryhaline", "coastal"))

    if (in_local == 1).any():
        if sal_vals and all(strictly_fw(s) for s in sal_vals):
            return "Exogenous_Freshwater"
        return "Native_Coastal"

    # Not in China coastal checklist
    if (in_local == 0).any():
        if sal_vals and all(strictly_fw(s) for s in sal_vals):
            return "Exogenous_Freshwater"
        return "Range_Shift_Alert"

    return "Not_In_Checklist"


def compute_delta_identity(fish_hits: pd.DataFrame) -> float:
    """Difference between top species pident and second-best distinct species pident."""
    valid = fish_hits.dropna(subset=["species_id"])
    if valid.empty:
        return np.nan
    non_sp = valid[~valid["species_name"].map(is_sp_name)]
    pool = non_sp if not non_sp.empty else valid
    sp_best = pool.groupby("species_id")["pident"].max().sort_values(ascending=False)
    if len(sp_best) < 2:
        return np.nan
    return round(float(sp_best.iloc[0] - sp_best.iloc[1]), 3)


def compute_conf_score(
    assignment_status: str,
    top_pident: float,
    k_local: int,
    genus_comp: float,
    checklist_status: str,
    het_flag: int,
) -> float:
    """Continuous 0-1 taxonomic confidence combining pident, 1/k_local, genus_completeness, geo."""
    if assignment_status in {"Off_Target_BG", "Unassigned"}:
        return 0.0

    s_pident = float(np.clip((top_pident - 80.0) / 20.0, 0.0, 1.0))
    s_comp = 0.5 if pd.isna(genus_comp) else float(np.clip(genus_comp, 0.0, 1.0))
    s_geo = GEO_WEIGHT.get(checklist_status, 0.5)

    if assignment_status == "Higher_Taxa":
        raw = 0.60 * (0.40 * s_pident + 0.25 * 0.5 + 0.20 * s_comp + 0.15 * s_geo)
    else:
        s_unique = 1.0 / max(int(k_local), 1)
        raw = 0.40 * s_pident + 0.25 * s_unique + 0.20 * s_comp + 0.15 * s_geo

    if het_flag:
        raw *= 0.85
    return round(float(np.clip(raw, 0.0, 1.0)), 4)


def unique_join(series: pd.Series) -> str:
    vals = sorted({str(v) for v in series.dropna() if str(v).strip()})
    return ";".join(vals) if vals else "NA"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--blast", required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--tax-meta", required=True)
    parser.add_argument("--checklist", required=True)
    parser.add_argument("--heterospecific", default="")
    parser.add_argument("--min-qcovs", type=float, default=80.0)
    parser.add_argument("--species-pident", type=float, default=99.0)
    parser.add_argument("--genus-pident", type=float, default=95.0)
    parser.add_argument("--out-tax", required=True)
    parser.add_argument("--out-bg", required=True)
    args = parser.parse_args()

    zotu_ids = [rec.id.split()[0] for rec in SeqIO.parse(args.fasta, "fasta")]
    tax_meta = pd.read_csv(args.tax_meta, sep="\t", dtype={"accession": str, "species_id": str})
    checklist = pd.read_csv(args.checklist, sep="\t", dtype={"species_id": str})
    het_df = load_heterospecific(args.heterospecific)

    # Read counts per ZOTU for off-target summary
    if os.path.exists(args.table) and os.path.getsize(args.table) > 0:
        counts_df = pd.read_csv(args.table, sep="\t", index_col=0)
        zotu_reads = counts_df.sum(axis=1).to_dict()
        zotu_nlibs = (counts_df > 0).sum(axis=1).to_dict()
    else:
        zotu_reads, zotu_nlibs = {}, {}

    # Load and pre-filter BLAST hits
    if os.path.exists(args.blast) and os.path.getsize(args.blast) > 0:
        blast = pd.read_csv(args.blast, sep="\t", header=None)
        if blast.shape[1] >= 13:
            blast = blast.iloc[:, :13]
            blast.columns = BLAST_COLS
        else:
            blast = blast.iloc[:, :12]
            blast.columns = BLAST_COLS[:12]
            blast["qcovs"] = 100.0
        blast = blast[blast["qcovs"] >= args.min_qcovs].copy()
        parsed = blast["sseqid"].map(split_sseqid)
        blast["source"] = [p[0] for p in parsed]
        blast["accession"] = [p[1] for p in parsed]
        blast = apply_heterospecific(blast, het_df)
    else:
        blast = pd.DataFrame(columns=BLAST_COLS + ["source", "accession", "heterospecific_flag"])

    grouped = {qid: grp for qid, grp in blast.groupby("qseqid")} if not blast.empty else {}

    tax_rows = []
    bg_rows = []

    for zid in zotu_ids:
        grp = grouped.get(zid)
        if grp is None or grp.empty:
            tax_rows.append(
                {
                    "zotu_id": zid,
                    "assignment_status": "Unassigned",
                    "assigned_species": "NA",
                    "species_id": "NA",
                    "genus": "NA",
                    "family": "NA",
                    "species_complex": "NA",
                    "k_local": 0,
                    "top_pident": np.nan,
                    "top_bitscore": np.nan,
                    "top_qcovs": np.nan,
                    "delta_identity": np.nan,
                    "checklist_status": "Not_Applicable",
                    "salinity": "NA",
                    "depth_min": np.nan,
                    "depth_max": np.nan,
                    "genus_completeness": np.nan,
                    "heterospecific_flag": 0,
                    "tax_conf_score": 0.0,
                }
            )
            continue

        grp = grp.sort_values(["bitscore", "pident"], ascending=[False, False])
        max_bs = float(grp["bitscore"].iloc[0])
        tied_top = grp[grp["bitscore"] >= max_bs - 1e-6]

        # 1. Competitive background interception
        if (tied_top["source"] == "BG").any():
            bg_top = tied_top[tied_top["source"] == "BG"].iloc[0]
            bg_rows.append(
                {
                    "zotu_id": zid,
                    "top_bg_accession": bg_top["accession"],
                    "top_pident": round(float(bg_top["pident"]), 3),
                    "top_bitscore": round(float(bg_top["bitscore"]), 2),
                    "top_qcovs": round(float(bg_top["qcovs"]), 2),
                    "has_tied_fish": int((tied_top["source"] == "FISH").any()),
                    "total_reads": int(zotu_reads.get(zid, 0)),
                    "n_libraries": int(zotu_nlibs.get(zid, 0)),
                }
            )
            tax_rows.append(
                {
                    "zotu_id": zid,
                    "assignment_status": "Off_Target_BG",
                    "assigned_species": f"BG:{bg_top['accession']}",
                    "species_id": "NA",
                    "genus": "NA",
                    "family": "NA",
                    "species_complex": "NA",
                    "k_local": 0,
                    "top_pident": round(float(bg_top["pident"]), 3),
                    "top_bitscore": round(max_bs, 2),
                    "top_qcovs": round(float(bg_top["qcovs"]), 2),
                    "delta_identity": np.nan,
                    "checklist_status": "Not_Applicable",
                    "salinity": "NA",
                    "depth_min": np.nan,
                    "depth_max": np.nan,
                    "genus_completeness": np.nan,
                    "heterospecific_flag": int(tied_top["heterospecific_flag"].max()),
                    "tax_conf_score": 0.0,
                }
            )
            continue

        # 2. Fish hits annotated with tax_metadata & regional_checklist
        fish_hits = (
            grp[grp["source"] == "FISH"]
            .merge(tax_meta, on="accession", how="left")
            .merge(checklist, on="species_id", how="left")
        )
        top_fish = fish_hits[fish_hits["bitscore"] >= max_bs - 1e-6].copy()
        top_pident = round(float(top_fish["pident"].max()), 3)
        top_qcovs = round(float(top_fish["qcovs"].max()), 2)
        het_flag = int(top_fish["heterospecific_flag"].max())
        delta_id = compute_delta_identity(fish_hits)

        # 3. Split by define_species_pident
        if top_pident < args.species_pident:
            genera = sorted({str(g) for g in top_fish["genus"].dropna() if str(g).strip()})
            families = sorted({str(f) for f in top_fish["family"].dropna() if str(f).strip()})
            lca_genus = genera[0] if len(genera) == 1 else "NA"
            lca_family = families[0] if len(families) == 1 else "NA"

            if top_pident >= args.genus_pident and lca_genus != "NA":
                assigned_sp = f"{lca_genus} sp."
            elif lca_family != "NA":
                assigned_sp = lca_family
            else:
                assigned_sp = "NA"

            g_comp = float(top_fish["genus_completeness"].mean()) if top_fish["genus_completeness"].notna().any() else np.nan
            conf = compute_conf_score("Higher_Taxa", top_pident, 0, g_comp, "Not_Applicable", het_flag)

            tax_rows.append(
                {
                    "zotu_id": zid,
                    "assignment_status": "Higher_Taxa",
                    "assigned_species": assigned_sp,
                    "species_id": "NA",
                    "genus": lca_genus,
                    "family": lca_family,
                    "species_complex": "NA",
                    "k_local": 0,
                    "top_pident": top_pident,
                    "top_bitscore": round(max_bs, 2),
                    "top_qcovs": top_qcovs,
                    "delta_identity": delta_id,
                    "checklist_status": "Not_Applicable",
                    "salinity": "NA",
                    "depth_min": np.nan,
                    "depth_max": np.nan,
                    "genus_completeness": round(g_comp, 4) if pd.notna(g_comp) else np.nan,
                    "heterospecific_flag": het_flag,
                    "tax_conf_score": conf,
                }
            )
            continue

        # Species-level (>= define_species_pident): deduplicate tied top species
        cands = (
            top_fish.dropna(subset=["species_name"])
            .sort_values(["pident", "species_name"], ascending=[False, True])
            .drop_duplicates(subset=["species_id"])
            .copy()
        )

        # Auto-hide `sp.` entries if standard binomial species are tied at top score
        non_sp_cands = cands[~cands["species_name"].map(is_sp_name)]
        if not non_sp_cands.empty:
            cands = non_sp_cands

        cands = cands.sort_values("species_name")
        species_complex_str = ";".join(cands["species_name"].tolist()) if not cands.empty else "NA"

        local_cands = cands[cands["in_china_coastal"].fillna(0).astype(int) == 1]

        if len(cands) == 1:
            assignment_status = "Exact_Single"
            chosen = cands
            k_local = 1
        elif len(local_cands) == 1:
            assignment_status = "Resolved_by_Checklist"
            chosen = local_cands
            k_local = 1
        elif len(local_cands) > 1:
            assignment_status = "Species_Complex"
            chosen = local_cands
            k_local = len(local_cands)
        else:
            assignment_status = "Species_Complex"
            chosen = cands
            k_local = max(len(cands), 1)

        checklist_status = classify_checklist_status(chosen)
        g_comp = float(chosen["genus_completeness"].mean()) if chosen["genus_completeness"].notna().any() else np.nan
        d_min = float(chosen["depth_min"].min()) if chosen["depth_min"].notna().any() else np.nan
        d_max = float(chosen["depth_max"].max()) if chosen["depth_max"].notna().any() else np.nan
        conf = compute_conf_score(assignment_status, top_pident, k_local, g_comp, checklist_status, het_flag)

        tax_rows.append(
            {
                "zotu_id": zid,
                "assignment_status": assignment_status,
                "assigned_species": ";".join(chosen["species_name"].tolist()) if not chosen.empty else "NA",
                "species_id": ";".join(chosen["species_id"].astype(str).tolist()) if not chosen.empty else "NA",
                "genus": unique_join(chosen["genus"]),
                "family": unique_join(chosen["family"]),
                "species_complex": species_complex_str,
                "k_local": k_local,
                "top_pident": top_pident,
                "top_bitscore": round(max_bs, 2),
                "top_qcovs": top_qcovs,
                "delta_identity": delta_id,
                "checklist_status": checklist_status,
                "salinity": unique_join(chosen["salinity"]),
                "depth_min": d_min,
                "depth_max": d_max,
                "genus_completeness": round(g_comp, 4) if pd.notna(g_comp) else np.nan,
                "heterospecific_flag": het_flag,
                "tax_conf_score": conf,
            }
        )

    pd.DataFrame(tax_rows).to_csv(args.out_tax, sep="\t", index=False, na_rep="NA")

    bg_cols = [
        "zotu_id", "top_bg_accession", "top_pident", "top_bitscore",
        "top_qcovs", "has_tied_fish", "total_reads", "n_libraries",
    ]
    pd.DataFrame(bg_rows, columns=bg_cols).to_csv(args.out_bg, sep="\t", index=False)


if __name__ == "__main__":
    main()
