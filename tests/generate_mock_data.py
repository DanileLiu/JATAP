#!/usr/bin/env python3
"""Generate minimal deterministic mock PE FASTQ reads and a mini refdb contract for JATAP tests."""

import gzip
import os
import random
import shutil
import subprocess

FWD_PRIMER = "GTCGGTAAAACTCGTGCCAGC"
REV_PRIMER = "CATAGTGGGGTATCTAATCCCAGTTTG"

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
READS_DIR = os.path.join(DATA_DIR, "reads")
REFDB_DIR = os.path.join(DATA_DIR, "test_refdb")
BLAST_DIR = os.path.join(REFDB_DIR, "blast_db")


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def random_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choices("ACGT", k=length))


def mutate(rng: random.Random, seq: str, n_subs: int) -> str:
    chars = list(seq)
    for pos in rng.sample(range(len(chars)), n_subs):
        choices = [b for b in "ACGT" if b != chars[pos]]
        chars[pos] = rng.choice(choices)
    return "".join(chars)


def make_pe_reads(amplicon: str, read_len: int = 150, flip: bool = False):
    """Create overlapping PE reads from a full primer+insert+revcomp(rev_primer) amplicon."""
    r1 = amplicon[:read_len]
    r2 = revcomp(amplicon[-read_len:])
    if flip:
        return r2, r1
    return r1, r2


def write_pe_fastq(r1_path: str, r2_path: str, pairs):
    with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
        for i, (s1, s2) in enumerate(pairs, start=1):
            f1.write(f"@read_{i}/1\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@read_{i}/2\n{s2}\n+\n{'I' * len(s2)}\n")


def main():
    rng = random.Random(2026)
    os.makedirs(READS_DIR, exist_ok=True)
    os.makedirs(BLAST_DIR, exist_ok=True)

    # 1. Construct 7 realistic 170 bp inserts covering all taxonomy & QC branches
    seq_exact_native = random_dna(rng, 170)
    seq_sister = mutate(rng, seq_exact_native, 7)            # ~95.9% sister species for delta_identity
    seq_higher_taxa = mutate(rng, seq_exact_native, 8)       # ~95.3% novel fish (< 99% -> Higher_Taxa)
    seq_resolved_chk = random_dna(rng, 170)                  # tied local + foreign + sp.
    seq_complex = random_dna(rng, 170)                       # tied 2 local species
    seq_exog_fw = random_dna(rng, 170)                       # freshwater species (positive control)
    seq_range_shift = random_dna(rng, 170)                   # non-local marine species (negative control)
    seq_bg = random_dna(rng, 170)                            # BG off-target sequence
    seq_singleton = random_dna(rng, 170)                     # abundance 1 (filtered by minsize=4)

    # 2. Write mini reference FASTA & metadata contract
    ref_fasta = os.path.join(BLAST_DIR, "combined_db.fa")
    ref_entries = [
        ("FISH|ACC_LCR", seq_exact_native),
        ("FISH|ACC_LPO", seq_sister),
        ("FISH|ACC_PMA", seq_resolved_chk),
        ("FISH|ACC_PAU", seq_resolved_chk),
        ("FISH|ACC_PSP", seq_resolved_chk),
        ("FISH|ACC_SSC", seq_complex),
        ("FISH|ACC_SKO", seq_complex),
        ("FISH|ACC_CCA", seq_exog_fw),
        ("FISH|ACC_LKA", seq_range_shift),
        ("BG|ACC_HUMAN", seq_bg),
    ]
    with open(ref_fasta, "w") as fh:
        for hdr, seq in ref_entries:
            fh.write(f">{hdr}\n{seq}\n")

    tax_meta_path = os.path.join(REFDB_DIR, "tax_metadata.tsv")
    with open(tax_meta_path, "w") as fh:
        fh.write("accession\tspecies_id\tspecies_name\tgenus\tfamily\n")
        fh.write("ACC_LCR\tSP001\tLarimichthys crocea\tLarimichthys\tSciaenidae\n")
        fh.write("ACC_LPO\tSP002\tLarimichthys polyactis\tLarimichthys\tSciaenidae\n")
        fh.write("ACC_PMA\tSP003\tPagrus major\tPagrus\tSparidae\n")
        fh.write("ACC_PAU\tSP004\tPagrus auratus\tPagrus\tSparidae\n")
        fh.write("ACC_PSP\tSP005\tPagrus sp.\tPagrus\tSparidae\n")
        fh.write("ACC_SSC\tSP006\tSebastes schlegelii\tSebastes\tSebastidae\n")
        fh.write("ACC_SKO\tSP007\tSebastes koreanus\tSebastes\tSebastidae\n")
        fh.write("ACC_CCA\tSP008\tCyprinus carpio\tCyprinus\tCyprinidae\n")
        fh.write("ACC_LKA\tSP009\tLutjanus kasmira\tLutjanus\tLutjanidae\n")

    checklist_path = os.path.join(REFDB_DIR, "regional_checklist.tsv")
    with open(checklist_path, "w") as fh:
        fh.write("species_id\tin_china_coastal\tsalinity\tdepth_min\tdepth_max\tgenus_completeness\n")
        fh.write("SP001\t1\tmarine;brackish\t5\t80\t0.90\n")
        fh.write("SP002\t1\tmarine\t10\t100\t0.90\n")
        fh.write("SP003\t1\tmarine\t10\t200\t0.85\n")
        fh.write("SP004\t0\tmarine\t10\t200\t0.85\n")
        fh.write("SP005\t1\tmarine\t10\t200\t0.85\n")
        fh.write("SP006\t1\tmarine\t5\t100\t0.75\n")
        fh.write("SP007\t1\tmarine\t5\t100\t0.75\n")
        fh.write("SP008\t0\tfreshwater\t0\t20\t0.80\n")
        fh.write("SP009\t0\tmarine\t3\t265\t0.65\n")

    het_path = os.path.join(REFDB_DIR, "heterospecific.tsv")
    with open(het_path, "w") as fh:
        fh.write("accession\tstart\tend\ttype\n")
        fh.write("ACC_SSC\t1\t170\tconserved\n")

    # Build BLAST database if makeblastdb is available
    db_prefix = os.path.join(BLAST_DIR, "combined_db")
    if shutil.which("makeblastdb"):
        subprocess.run(
            ["makeblastdb", "-in", ref_fasta, "-dbtype", "nucl", "-out", db_prefix],
            check=True,
            stdout=subprocess.DEVNULL,
        )
    else:
        print("Warning: makeblastdb not found in PATH; skipped indexing combined_db.")

    # 3. Build mock PE libraries
    def amp(insert: str) -> str:
        return FWD_PRIMER + insert + revcomp(REV_PRIMER)

    lib_specs = {
        "LIB01": [
            (seq_exact_native, 20, False),
            (seq_exact_native, 5, True),    # mixed orientation to test cutadapt --revcomp
            (seq_resolved_chk, 15, False),
            (seq_complex, 12, False),       # only in LIB01 of ST01 -> flag S
            (seq_higher_taxa, 10, False),
            (seq_exog_fw, 8, False),        # also in LIB_POS -> flag P
            (seq_range_shift, 8, False),    # only in LIB01 & LIB_NEG -> flags S,N
            (seq_bg, 15, False),            # off-target BG
            (seq_singleton, 1, False),      # below minsize=4
        ],
        "LIB02": [
            (seq_exact_native, 22, False),
            (seq_resolved_chk, 14, True),
            (seq_higher_taxa, 10, False),
            (seq_exog_fw, 6, False),
            (seq_bg, 10, False),
        ],
        "LIB_POS": [
            (seq_exog_fw, 25, False),
        ],
        "LIB_NEG": [
            (seq_range_shift, 6, False),
            (seq_bg, 8, False),
        ],
    }

    samples_rows = [
        ("LIB01", "ST01", "TEST2026", "treatment", "0", "MiFish-U"),
        ("LIB02", "ST01", "TEST2026", "treatment", "0", "MiFish-U"),
        ("LIB_POS", "POS01", "TEST2026", "positive", "0", "MiFish-U"),
        ("LIB_NEG", "NEG01", "TEST2026", "negative", "0", "MiFish-U"),
    ]

    samples_path = os.path.join(DATA_DIR, "samples.tsv")
    with open(samples_path, "w") as fh:
        fh.write("library_id\tsample_id\tcruise\tcategory\tis_aquaculture\tprimer\tr1\tr2\n")
        for lib_id, sample_id, cruise, cat, aqua, primer in samples_rows:
            pairs = []
            for seq, count, flip in lib_specs[lib_id]:
                r1, r2 = make_pe_reads(amp(seq), read_len=150, flip=flip)
                pairs.extend([(r1, r2)] * count)
            # Add 3 primerless junk reads per library to exercise cutadapt filtering
            for _ in range(3):
                pairs.append((random_dna(rng, 150), random_dna(rng, 150)))

            r1_rel = f"tests/data/reads/{lib_id}_R1.fq.gz"
            r2_rel = f"tests/data/reads/{lib_id}_R2.fq.gz"
            write_pe_fastq(
                os.path.join(READS_DIR, f"{lib_id}_R1.fq.gz"),
                os.path.join(READS_DIR, f"{lib_id}_R2.fq.gz"),
                pairs,
            )
            fh.write(f"{lib_id}\t{sample_id}\t{cruise}\t{cat}\t{aqua}\t{primer}\t{r1_rel}\t{r2_rel}\n")

    print(f"Mock test dataset generated under {DATA_DIR}")


if __name__ == "__main__":
    main()
