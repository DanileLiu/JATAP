import os
import pandas as pd

REQUIRED_SAMPLE_COLS = [
    "library_id",
    "sample_id",
    "cruise",
    "category",
    "is_aquaculture",
    "primer",
    "r1",
    "r2",
]
VALID_CATEGORIES = {"treatment", "positive", "negative"}

OUTPUT_DIR = config.get("output_folder", "results").rstrip("/")
SAMPLES_TABLE = config.get("samples_table", "config/samples.tsv")
REFDB_DIR = config["taxonomy"]["refdb_dir"].rstrip("/")

SAMPLES_DF = pd.read_csv(SAMPLES_TABLE, sep="\t", dtype=str)

missing_cols = [c for c in REQUIRED_SAMPLE_COLS if c not in SAMPLES_DF.columns]
if missing_cols:
    raise ValueError(f"Missing required columns in {SAMPLES_TABLE}: {missing_cols}")

if SAMPLES_DF["library_id"].duplicated().any():
    dups = SAMPLES_DF.loc[SAMPLES_DF["library_id"].duplicated(), "library_id"].tolist()
    raise ValueError(f"Duplicate library_id values in {SAMPLES_TABLE}: {dups}")

invalid_cats = set(SAMPLES_DF["category"]) - VALID_CATEGORIES
if invalid_cats:
    raise ValueError(f"Invalid category values in {SAMPLES_TABLE}: {invalid_cats}")

SAMPLES_DF = SAMPLES_DF.set_index("library_id", drop=False)
LIBRARIES = SAMPLES_DF["library_id"].tolist()

wildcard_constraints:
    library_id="|".join(LIBRARIES),


def revcomp(seq):
    comp = str.maketrans("ACGTRYMKWSBDHVNacgtrymkwsbdhvn", "TGCAYRKMWBVHDBNtgcayrkmwbvhdbn")
    return seq.translate(comp)[::-1]


def get_r1(wildcards):
    return SAMPLES_DF.loc[wildcards.library_id, "r1"]


def get_r2(wildcards):
    return SAMPLES_DF.loc[wildcards.library_id, "r2"]


def get_primer_cfg(wildcards):
    primer_name = SAMPLES_DF.loc[wildcards.library_id, "primer"]
    if primer_name not in config["primers"]:
        raise ValueError(
            f"Primer '{primer_name}' for library '{wildcards.library_id}' "
            f"is not defined under `primers` in config.yml"
        )
    return config["primers"][primer_name]


def get_cutadapt_adapters(wildcards):
    p = get_primer_cfg(wildcards)
    fwd = p["forward"]
    rev = p["reverse"]
    return (
        f'-a "{fwd};required...{revcomp(rev)};optional" '
        f'-A "{rev};required...{revcomp(fwd)};optional"'
    )


def get_blast_db_sentinel():
    prefix = os.path.join(REFDB_DIR, "blast_db", "combined_db")
    if os.path.exists(prefix + ".nal"):
        return prefix + ".nal"
    return prefix + ".nhr"


def get_final_outputs():
    targets = [
        f"{OUTPUT_DIR}/qc/read_stat.tsv",
        f"{OUTPUT_DIR}/zotu/zotu_id_map.tsv",
        f"{OUTPUT_DIR}/taxonomy/zotu_taxonomy.tsv",
        f"{OUTPUT_DIR}/taxonomy/off_target_summary.tsv",
        f"{OUTPUT_DIR}/index_bundle/clean_zotu_table.tsv.gz",
        f"{OUTPUT_DIR}/index_bundle/clean_zotu_seqs.fa",
        f"{OUTPUT_DIR}/index_bundle/zotu_taxonomy_and_qc.tsv",
    ]
    if config.get("phylogeny", {}).get("enabled", True):
        targets.append(f"{OUTPUT_DIR}/index_bundle/zotu_phylogeny.nwk")
    return targets
