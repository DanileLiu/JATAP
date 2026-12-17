<img src="/logo/Logo_Square.png" align="right" alt="JATAP Logo" width="120" />

# JATAP!

**(Just AnoTher eDNA Pipeline — v1.0)**

**English** | [简体中文](README.zh-CN.md)

JATAP is a minimal, transparent Snakemake workflow (Mölder et al., 2021) for paired-end fish environmental DNA (eDNA) metabarcoding data (e.g., MiFish 12S rRNA amplicons; Miya et al., 2015, 2020). Built around a single **VSEARCH UNOISE3 ZOTU** backbone and aligned with the high-resolution taxonomic and quality-control paradigm of **MitoNGS** (Zhu et al., 2026), JATAP bridges raw Illumina FASTQ reads, decoupled external reference databases, and standardized inputs for downstream ecological index modeling.

---

## Bioinformatics Workflow

```mermaid
flowchart TD
    A["Raw Paired-End FASTQ + config/samples.tsv"] --> B["1. Primer Trimming & Orientation\ncutadapt --revcomp -e 0.15 -q 20 -m 50"]
    B --> C["2. Pair Merging & EE Filtering\nvsearch --fastq_mergepairs --fastq_allowmergestagger\nvsearch --fastq_filter --fastq_maxee 1.0"]
    C --> D["3. Dereplication & UNOISE3 Denoising\nvsearch --fastx_uniques\nvsearch --cluster_unoise --minsize 4 --unoise_alpha 2.0\nvsearch --uchime3_denovo"]
    D --> E["4. Abundance Mapping & MD5 Hashing\nvsearch --usearch_global --id 0.97\nhash_zotus.py + read_stat.py"]
    E --> F["5. Competitive Taxonomic Assignment\nblastn (qcovs >= 80%) vs FISH| + BG| refdb\nparse_taxonomy.py"]
    F -->|BG tied top bitscore| G["off_target_summary.tsv\n(Excluded from clean bundle)"]
    F -->|Fish / Unassigned| H["6. Ecological Index Bundle Export\nexport_index_bundle.py\nclean_zotu_table.tsv.gz + clean_zotu_seqs.fa\nzotu_taxonomy_and_qc.tsv (S/P/N flags)"]
    H --> I["7. Phylogeny (optional)\nMAFFT --auto -> FastTree -nt -gtr\nzotu_phylogeny.nwk"]
```

### Stage-by-Stage Processing Details

#### Stage 1 — Metadata-Driven Input (`rules/common.smk`)
- All libraries are declared in `config/samples.tsv` (`library_id`, `sample_id`, `cruise`, `category`, `is_aquaculture`, `primer`, `r1`, `r2`).
- Libraries sharing a `sample_id` represent biological or technical replicates; `category` distinguishes `treatment`, `positive`, and `negative` controls; `primer` dynamically selects forward/reverse primer pairs from `config/config.yml`.

#### Stage 2 — Primer Trimming & Mixed-Orientation Recovery (`rules/zotu.smk`)
- **Tool**: `cutadapt` (≥ 4.6; Martin, 2011) with `--revcomp`, `-e 0.15` (`max_error_rate`), `-q 20`, `-m 50`, and `--discard-untrimmed`.
- **Linked-adapter strategy**: `-a "{FWD};required...{rc(REV)};optional" -A "{REV};required...{rc(FWD)};optional"`. This requires the 5′ target primer (tolerating upstream heterogeneity spacers), strips optional 3′ read-through into the opposite primer, and automatically normalizes reverse-complemented paired-end orientations into canonical 5′→3′ forward strand orientation.

#### Stage 3 — Paired-End Merging, Expected-Error Filtering & UNOISE3 Denoising (`rules/zotu.smk`)
- **Merging**: `vsearch --fastq_mergepairs --fastq_allowmergestagger` (Rognes et al., 2016) merges overlapping pairs, including staggered overlaps where read length exceeds insert length.
- **Quality filtering**: `vsearch --fastq_filter` filters merged reads by maximum expected errors (`--fastq_maxee 1.0`; Edgar & Flyvbjerg, 2015), amplicon insert length (`--fastq_minlen 140 --fastq_maxlen 225` for primer-trimmed MiFish ~163–185 bp amplicons), and ambiguous bases (`--fastq_maxns 0`).
- **Denoising & chimera removal**: Per-library dereplication (`--fastx_uniques --sample {library_id} --sizeout`) → global dereplication → **UNOISE3** zero-radius OTU (ZOTU) error correction (`--cluster_unoise --minsize 4 --unoise_alpha 2.0`; Edgar, 2016a) → *de novo* chimera removal (`--uchime3_denovo`; Edgar et al., 2011; Edgar, 2016b).
- **Abundance mapping**: Per-library dereplicated sequences are mapped back to non-chimeric ZOTUs via `vsearch --usearch_global --id 0.97 --strand plus --sizein`.
- **MD5 sequence hashing & read tracking**:
  - `script/hash_zotus.py` renames every ZOTU to the 32-character MD5 digest of its uppercase representative sequence (`zotus_md5.fa`, `zotu_id_map.tsv`), ensuring deterministic, merge-ready feature IDs across cruises and batches (analogous to sequence-hash feature IDs used in modern amplicon frameworks).
  - `script/read_stat.py` traces per-library read retention across `raw`, `cutadapt`, `merged`, `filtered`, `nonchimeric`, and `mapped` stages (`results/qc/read_stat.tsv`).

#### Stage 4 — Decoupled Competitive Taxonomic Assignment (`rules/taxonomy.smk`, `script/parse_taxonomy.py`)
- JATAP decouples database construction from analysis and consumes a pre-built external reference contract directory (`taxonomy.refdb_dir`).
- **Competitive alignment**: `blastn` (Camacho et al., 2009) queries `zotus_md5.fa` against `blast_db/combined_db` containing both fish (`FISH|<accession>`) and non-fish background (`BG|<accession>`) sequences, retaining alignments with subject-level query coverage `qcovs >= 80%`.
- **Background off-target interception**: Following the competitive background-filtering principle of MitoNGS (Zhu et al., 2026), if any hit tied at the maximum `bitscore` originates from `BG|`, the ZOTU is labeled `Off_Target_BG`, excluded from downstream fish matrices, and logged in `results/taxonomy/off_target_summary.tsv`.
- **Heterospecific interval screening**: If optional `heterospecific.tsv` is supplied, overlapping reference alignments marked `exclude`/`misannotated` are dropped prior to scoring, while conserved heterospecific intervals raise `heterospecific_flag = 1`.
- **Species-complex bundling & regional checklist disambiguation**:
  - Fish hits with `top_pident < 99.0%` (`define_species_pident`) are assigned to `Higher_Taxa` (lowest common ancestor genus when `>= 95.0%`, otherwise family).
  - Fish hits with `top_pident >= 99.0%` collect all distinct species tied at the top `bitscore` into `species_complex` (automatically hiding unresolved `sp.` entries whenever a standard binomial species is tied at the same score).
  - Disambiguation uses `in_china_coastal == 1` in `regional_checklist.tsv`: a single candidate yields `Exact_Single`; multiple candidates narrowing to one local coastal species yield `Resolved_by_Checklist`; remaining multi-species ties yield `Species_Complex`.

#### Stage 5 — Ecological Index Bundle & Phylogeny (`rules/index_bundle.smk`, `script/export_index_bundle.py`)
- Exports four aligned files under `results/index_bundle/`:
  1. `clean_zotu_table.tsv.gz`: MD5-indexed count matrix (`Off_Target_BG` removed; all `samples.tsv` libraries preserved).
  2. `clean_zotu_seqs.fa`: Primer-trimmed clean ZOTU representative sequences matching table row order.
  3. `zotu_taxonomy_and_qc.tsv`: Parsed taxonomy merged with replicate/control counts and `S`/`P`/`N` QC flags.
  4. `zotu_phylogeny.nwk`: Nucleotide phylogenetic tree inferred with `MAFFT --auto` (Katoh & Standley, 2013) and `FastTree -nt -gtr` (Price et al., 2010), toggleable via `phylogeny.enabled`.

---

## Evaluation Metrics, QC Flags & Academic Provenance

To maintain strict methodological transparency, the table below distinguishes **published methods/concepts** from **JATAP-defined operational heuristics**:

| Metric / Flag / Criterion | Definition in JATAP | Provenance & Academic Basis |
| --- | --- | --- |
| **Expected error (`--fastq_maxee`)** | Sum of per-base error probabilities inferred from Phred Q scores (`default: 1.0`). | Published quality-filtering metric (**Edgar & Flyvbjerg, 2015**), implemented in VSEARCH (**Rognes et al., 2016**). |
| **UNOISE3 ZOTU (`--minsize 4`, `--unoise_alpha 2.0`) & UCHIME3** | Abundance-skew denoising (`beta(d) = 0.5^(alpha * d + 1)`) and *de novo* chimera detection. | Published denoising and chimera-detection algorithms (**Edgar, 2016a, 2016b**; **Edgar et al., 2011**; VSEARCH implementation in **Rognes et al., 2016**). |
| **`Off_Target_BG` interception** | ZOTU flagged as off-target if any hit tied at maximum BLAST `bitscore` has a `BG\|` prefix. | Competitive non-fish background filtering strategy introduced in **MitoNGS** (**Zhu et al., 2026**). |
| **`define_species_pident` (`99.0%`) & `Species_Complex`** | `>= 99.0%` identity threshold for species-level resolution; tied top-score species bundled as a species complex. | High-resolution MiFish 12S rRNA assignment criteria and species-complex representation from the **MiFish Pipeline / MitoNGS** framework (**Sato et al., 2018**; **Miya et al., 2020**; **Zhu et al., 2026**). |
| **`heterospecific_flag`** | Flags ZOTUs whose top BLAST alignment overlaps known heterospecific conserved or misannotated reference intervals (`heterospecific.tsv`). | Heterospecific sequence-curation concept aligned with **MitoNGS** reference curation (**Zhu et al., 2026**). |
| **`delta_identity` (Barcode Gap)** | `pident(top_species_1) - pident(top_species_2)` across distinct species in passing BLAST hits (`0.0` for tied complexes; `NA` if only one species matched). | Operationalized from the DNA **barcoding gap** concept separating intraspecific variation from interspecific divergence (**Meyer & Paulay, 2005**). |
| **`S` / `P` / `N` QC Flags** | `S`: detected in at most 1 replicate per `sample_id` (`treatment`); `P`: detected in `positive` control; `N`: detected in `negative` control (`PASS` if none). | Directly adopts the `S`/`P`/`N` diagnostic flagging convention of **MitoNGS** (**Zhu et al., 2026**), grounded in eDNA metabarcoding replication and false-positive control theory (**Ficetola et al., 2015**; **Alberdi et al., 2018**). |
| **`checklist_status`** | Ecological/biogeographic compatibility label (`Native_Coastal`, `Exogenous_Freshwater`, `Range_Shift_Alert`, `Not_In_Checklist`) derived from `regional_checklist.tsv`. | **JATAP operational rule** combining regional occurrence (`in_china_coastal`) and salinity tolerance metadata to aid ecological auditing. |
| **`tax_conf_score` (`0–1`)** | Continuous composite confidence score combining sequence identity, local candidate uniqueness (`1/k_local`), genus reference completeness (`genus_completeness`), and biogeographic compatibility (`geo_weight`). | **JATAP operational composite heuristic** (not a single published formula); designed to summarize multiple established barcoding uncertainty factors (identity, database completeness, taxonomic ambiguity, and biogeographic plausibility) into a transparent `0–1` diagnostic index. |

### Exact Formula for `tax_conf_score`

For species-level assignments (`Exact_Single`, `Resolved_by_Checklist`, `Species_Complex`):

$$\text{tax\_conf\_score} = 0.40 \cdot s_{\text{pident}} + 0.25 \cdot \frac{1}{k_{\text{local}}} + 0.20 \cdot s_{\text{comp}} + 0.15 \cdot s_{\text{geo}}$$

where:
- $s_{\text{pident}} = \operatorname{clip}\!\left(\frac{\text{top\_pident} - 80}{20},\, 0,\, 1\right)$
- $k_{\text{local}} \ge 1$ is the number of local candidate species (or total candidates if none are in the regional checklist)
- $s_{\text{comp}} \in [0, 1]$ is the mean `genus_completeness` from `regional_checklist.tsv` (default `0.5` if missing)
- $s_{\text{geo}}$ is `1.0` (`Native_Coastal`), `0.7` (`Range_Shift_Alert`), `0.6` (`Not_In_Checklist`), or `0.5` (`Exogenous_Freshwater` / `Not_Applicable`)
- `Higher_Taxa` assignments are scaled by `0.60` (with $1/k_{\text{local}}$ set to `0.5`); hits with `heterospecific_flag = 1` are scaled by `0.85`; `Off_Target_BG` and `Unassigned` receive `0.0`.

---

## Installation

```bash
git clone https://github.com/DanileLiu/JATAP.git
cd JATAP
mamba env create -f JATAP.env.yml
mamba activate JATAP
```

> **Apple Silicon (macOS arm64) note**: Because several bioconda binaries (`vsearch`, `blast`, `fasttree`) are distributed as `osx-64`, create the environment with Rosetta emulation:
> ```bash
> CONDA_SUBDIR=osx-64 mamba env create -f JATAP.env.yml
> ```

---

## Input Contract

### 1. Sample Sheet (`config/samples.tsv`)

| Column | Description |
| --- | --- |
| `library_id` | Unique sequencing library identifier |
| `sample_id` | Station / depth sample ID (shared across biological or technical replicates) |
| `cruise` | Cruise or survey identifier |
| `category` | One of `treatment`, `positive`, `negative` |
| `is_aquaculture` | `0` (non-aquaculture) or `1` (aquaculture zone) |
| `primer` | Primer set name matching an entry under `primers` in `config/config.yml` |
| `r1`, `r2` | Paths to paired-end FASTQ files (`.fq.gz` or `.fq`) |

### 2. External Reference Database Directory (`taxonomy.refdb_dir`)

```text
refdb_dir/
├── blast_db/
│   └── combined_db.{nhr,nin,nsq,...}   # Indexed BLAST nucleotide DB (headers: FISH|<accession> or BG|<accession>)
├── tax_metadata.tsv                    # accession, species_id, species_name, genus, family
├── regional_checklist.tsv              # species_id, in_china_coastal, salinity, depth_min, depth_max, genus_completeness
└── heterospecific.tsv                  # (optional) accession, [start, end, type/action]
```

---

## Running JATAP

Edit `config/config.yml` and `config/samples.tsv`, then run:

```bash
# Dry-run DAG check
snakemake -n

# Execute workflow
snakemake --cores 8
```

### Key Outputs

| Path | Description |
| --- | --- |
| `results/qc/read_stat.tsv` | Per-library read counts across `raw`, `cutadapt`, `merged`, `filtered`, `nonchimeric`, and `mapped` stages |
| `results/zotu/zotu_id_map.tsv` | Mapping from sequence `md5_id` to `original_zotu_id`, insert length, and total reads |
| `results/taxonomy/zotu_taxonomy.tsv` | Full competitive taxonomic assignments for all ZOTUs |
| `results/taxonomy/off_target_summary.tsv` | Summary of ZOTUs intercepted by `BG\|` background sequences |
| `results/index_bundle/clean_zotu_table.tsv.gz` | Clean fish ZOTU count matrix (rows: MD5 ID, columns: `library_id`) |
| `results/index_bundle/clean_zotu_seqs.fa` | Representative sequences aligned with `clean_zotu_table.tsv.gz` |
| `results/index_bundle/zotu_phylogeny.nwk` | `MAFFT` + `FastTree` nucleotide phylogeny (`-nt -gtr`) |
| `results/index_bundle/zotu_taxonomy_and_qc.tsv` | Clean taxonomy merged with cross-replicate/control QC flags (`S`, `P`, `N`) |

---

## Mock Test Suite

A self-contained synthetic dataset (paired-end reads + mini `test_refdb/`) is included under `tests/`:

```bash
# Regenerate mock data if needed
python3 tests/generate_mock_data.py

# Dry-run & end-to-end execution
snakemake -n --configfile tests/test_config.yml
snakemake --cores 2 --configfile tests/test_config.yml

# Clean temporary test outputs
rm -rf tests/tmp_results .snakemake
```

---

## References

1. Alberdi, A., Aizpurua, O., Gilbert, M. T. P., & Bohmann, K. (2018). Scrutinizing key steps for reliable metabarcoding of environmental samples. *Methods in Ecology and Evolution*, 9(1), 134–147. https://doi.org/10.1111/2041-210X.12849
2. Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421. https://doi.org/10.1186/1471-2105-10-421
3. Edgar, R. C., Haas, B. J., Clemente, J. C., Quince, C., & Knight, R. (2011). UCHIME improves sensitivity and speed of chimera detection. *Bioinformatics*, 27(16), 2194–2200. https://doi.org/10.1093/bioinformatics/btr381
4. Edgar, R. C., & Flyvbjerg, H. (2015). Error filtering, pair assembly and error correction for next-generation sequencing reads. *Bioinformatics*, 31(21), 3476–3482. https://doi.org/10.1093/bioinformatics/btv401
5. Edgar, R. C. (2016a). UNOISE2: improved error-correction for Illumina 16S and ITS amplicon sequencing. *bioRxiv*, 081257. https://doi.org/10.1101/081257
6. Edgar, R. C. (2016b). UCHIME2: improved chimera prediction for amplicon sequencing. *bioRxiv*, 074252. https://doi.org/10.1101/074252
7. Ficetola, G. F., Pansu, J., Bonin, A., Coissac, E., Giguet-Covex, C., De Barba, M., Gielly, L., Lopes, C. M., Boyer, F., Pompanon, F., Rayé, G., & Taberlet, P. (2015). Replication levels, false presences and the estimation of the presence/absence from eDNA metabarcoding data. *Molecular Ecology Resources*, 15(3), 543–556. https://doi.org/10.1111/1755-0998.12338
8. Katoh, K., & Standley, D. M. (2013). MAFFT Multiple Sequence Alignment Software Version 7: Improvements in Performance and Usability. *Molecular Biology and Evolution*, 30(4), 772–780. https://doi.org/10.1093/molbev/mst010
9. Martin, M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal*, 17(1), 10–12. https://doi.org/10.14806/ej.17.1.200
10. Meyer, C. P., & Paulay, G. (2005). DNA barcoding: error rates based on comprehensive sampling. *PLoS Biology*, 3(12), e422. https://doi.org/10.1371/journal.pbio.0030422
11. Miya, M., Sato, Y., Fukunaga, T., Sado, T., Poulsen, J. Y., Sato, K., Minamoto, T., Yamamoto, S., Yamanaka, H., Araki, H., Kondoh, M., & Iwasaki, W. (2015). MiFish, a set of universal PCR primers for metabarcoding environmental DNA from fishes: detection of more than 230 subtropical marine species. *Royal Society Open Science*, 2(7), 150088. https://doi.org/10.1098/rsos.150088
12. Miya, M., Gotoh, R. O., & Sado, T. (2020). MiFish metabarcoding: a high-throughput approach for simultaneous detection of multiple fish species from environmental DNA and other samples. *Fisheries Science*, 86(6), 939–970. https://doi.org/10.1007/s12562-020-01461-x
13. Mölder, F., Jablonski, K. P., Letcher, B., Hall, M. B., van Dyken, P. C., Tomkins-Tinch, C. H., Sochat, V., Forster, J., Vieira, F. G., Meesters, C., Lee, S., Twardziok, S. O., Kanitz, A., VanCampen, J., Malladi, V., Wilm, A., Holtgrewe, M., Rahmann, S., Nahnsen, S., & Köster, J. (2021). Sustainable data analysis with Snakemake. *F1000Research*, 10, 33. https://doi.org/10.12688/f1000research.29032.3
14. Price, M. N., Dehal, P. S., & Arkin, A. P. (2010). FastTree 2 – Approximately Maximum-Likelihood Trees for Large Alignments. *PLoS ONE*, 5(3), e9490. https://doi.org/10.1371/journal.pone.0009490
15. Rognes, T., Flouri, T., Nichols, B., Quince, C., & Mahé, F. (2016). VSEARCH: a versatile open source tool for metagenomics. *PeerJ*, 4, e2584. https://doi.org/10.7717/peerj.2584
16. Sato, Y., Miya, M., Fukunaga, T., Sado, T., & Iwasaki, W. (2018). MitoFish and MiFish Pipeline: A Mitochondrial Genome Database of Fish with an Analysis Pipeline for Environmental DNA Metabarcoding. *Molecular Biology and Evolution*, 35(6), 1553–1555. https://doi.org/10.1093/molbev/msy074
17. Zhu, T., Sato, Y., Fukunaga, T., Miya, M., Iwasaki, W., & Yoshizawa, S. (2026). MitoNGS: an online platform to analyze fish metabarcoding data in high resolution. *Molecular Biology and Evolution*. https://doi.org/10.1093/molbev/msag046

<img src="/logo/Logo_Long.png" align="center" alt="JATAP Banner" width="800" height="190" />
