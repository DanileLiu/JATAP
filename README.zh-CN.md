<img src="/logo/Logo_Square.png" align="right" alt="JATAP Logo" width="120" />

# JATAP!

**(Just AnoTher eDNA Pipeline — v1.0)**

[English](README.md) | **简体中文**

JATAP 是一套基于 Snakemake（Mölder et al., 2021）构建的极简、透明的鱼类环境 DNA（eDNA）双端宏条形码（如 MiFish 12S rRNA 扩增子；Miya et al., 2015, 2020）生信分析流程。全流程聚焦于 **VSEARCH UNOISE3 ZOTU** 单一主干，并在高分辨率物种注释与质控策略上对齐 **MitoNGS**（Zhu et al., 2026）框架，实现从原始 Illumina 双端测序数据、外部解耦参考数据库到下游生态指数标准件的一体化产出。

---

## 生信分析流程

```mermaid
flowchart TD
    A["原始双端 FASTQ + config/samples.tsv"] --> B["1. 引物切除与方向归一化\ncutadapt --revcomp -e 0.15 -q 20 -m 50"]
    B --> C["2. 双端合并与期望错误率过滤\nvsearch --fastq_mergepairs --fastq_allowmergestagger\nvsearch --fastq_filter --fastq_maxee 1.0"]
    C --> D["3. 去冗余、UNOISE3 去噪与去嵌合\nvsearch --fastx_uniques\nvsearch --cluster_unoise --minsize 4 --unoise_alpha 2.0\nvsearch --uchime3_denovo"]
    D --> E["4. 丰度映射与 MD5 序列哈希化\nvsearch --usearch_global --id 0.97\nhash_zotus.py + read_stat.py"]
    E --> F["5. 解耦竞争性物种注释\nblastn (qcovs >= 80%) 比对 FISH| + BG| 参考库\nparse_taxonomy.py"]
    F -->|BG 并列最高 bitscore| G["off_target_summary.tsv\n（从洁净鱼类标准件中剔除）"]
    F -->|鱼类 / 未注释| H["6. 下游生态指数标准件导出\nexport_index_bundle.py\nclean_zotu_table.tsv.gz + clean_zotu_seqs.fa\nzotu_taxonomy_and_qc.tsv（含 S/P/N 标签）"]
    H --> I["7. 系统发育树构建（可开关）\nMAFFT --auto -> FastTree -nt -gtr\nzotu_phylogeny.nwk"]
```

### 各阶段流程说明

#### 阶段 1 — 样本表驱动输入（`rules/common.smk`）
- 废除硬编码目录扫描，统一由 `config/samples.tsv` 驱动（标准列：`library_id`、`sample_id`、`cruise`、`category`、`is_aquaculture`、`primer`、`r1`、`r2`）。
- 相同 `sample_id` 标识同一站位/水层的生物学或技术重复；`category` 区分 `treatment`、`positive` 与 `negative` 对照；`primer` 列自动关联 `config/config.yml` 中的正反向引物序列。

#### 阶段 2 — 去引物与混合方向校正（`rules/zotu.smk`）
- **工具**：`cutadapt`（≥ 4.6；Martin, 2011），启用 `--revcomp`、`-e 0.15`（最大错配率）、`-q 20`（末端质量修剪）、`-m 50` 及 `--discard-untrimmed`。
- **Linked-adapter 策略**：`-a "{FWD};required...{rc(REV)};optional" -A "{REV};required...{rc(FWD)};optional"`。该策略强制匹配并切除 5′ 端目标引物（兼容前端异质性 spacer），若读长穿透扩增子则同步切除 3′ 端反向互补引物，并借助 `--revcomp` 将正反混合建库的序列统一归一化到 5′→3′ 正向链。

#### 阶段 3 — 双端合并、期望错误率过滤与 UNOISE3 去噪（`rules/zotu.smk`）
- **双端合并**：`vsearch --fastq_mergepairs --fastq_allowmergestagger`（Rognes et al., 2016），兼容短扩增子可能出现的交错重叠（staggered overlap）。
- **质量与长度过滤**：`vsearch --fastq_filter` 按最大期望错误数（`--fastq_maxee 1.0`；Edgar & Flyvbjerg, 2015）、去引物后的扩增子长度窗口（MiFish 默认 `--fastq_minlen 140 --fastq_maxlen 225`）及零模糊碱基（`--fastq_maxns 0`）进行过滤。
- **去冗余、UNOISE3 去噪与去嵌合**：先按文库去冗余并写入 `;sample={library_id}` 标签（`--fastx_uniques --sizeout`）→ 跨文库全局去冗余 → **UNOISE3** 零半径 OTU（ZOTU）去噪（`--cluster_unoise --minsize 4 --unoise_alpha 2.0`；Edgar, 2016a）→ *de novo* 嵌合体检测与剔除（`--uchime3_denovo`；Edgar et al., 2011；Edgar, 2016b）。
- **丰度映射**：使用 `vsearch --usearch_global --id 0.97 --strand plus --sizein` 将各文库去重序列映射回非嵌合 ZOTU，生成原始计数矩阵。
- **MD5 哈希化与全程 reads 追踪**：
  - `script/hash_zotus.py` 将所有 ZOTU ID 重命名为大写代表序列的 32 位 MD5 哈希值（输出 `zotus_md5.fa`、`raw_zotu_table_md5.tsv` 与 `zotu_id_map.tsv`），保证跨航次、跨批次合并时特征 ID 严格一致。
  - `script/read_stat.py` 生成 `results/qc/read_stat.tsv`，逐文库追踪 `raw`、`cutadapt`、`merged`、`filtered`、`nonchimeric`、`mapped` 六个阶段的序列保留数。

#### 阶段 4 — 解耦竞争性物种注释（`rules/taxonomy.smk`、`script/parse_taxonomy.py`）
- JATAP 不内置参考库下载或建库规则，仅通过 `taxonomy.refdb_dir` 读取外部独立建库项目产出的契约目录。
- **竞争性比对**：使用 `blastn`（Camacho et al., 2009）将 `zotus_md5.fa` 比对至包含鱼类（`FISH|<accession>`）与非目标背景序列（`BG|<accession>`）的 `blast_db/combined_db`，过滤覆盖度 `qcovs >= 80%`。
- **背景库竞争拦截**：遵循 MitoNGS（Zhu et al., 2026）的竞争性背景过滤原则，若某条 ZOTU 并列最高 `bitscore` 的命中中包含 `BG|` 前缀序列，则标记为 `Off_Target_BG`，从下游鱼类特征表中剔除，并单独汇总至 `results/taxonomy/off_target_summary.tsv`。
- **异种保守/错注区间筛查**：若提供可选的 `heterospecific.tsv`，标记为 `exclude`/`misannotated` 的参考序列重叠命中会在评分前被剔除，异种保守区间命中则会标记 `heterospecific_flag = 1`。
- **Species Complex 与区域名录消歧**：
  - 最高相似度 `top_pident < 99.0%`（`define_species_pident`）的鱼类命中归为 `Higher_Taxa`（`>= 95.0%` 且属一致时输出属级，否则输出科级 LCA）。
  - `top_pident >= 99.0%` 时，将所有并列最高 `bitscore` 的物种打包为 `species_complex`（若存在标准双名法物种同分，自动隐藏 `sp.` 条目）；随后结合 `regional_checklist.tsv` 的 `in_china_coastal == 1` 进行本地候选种消歧：唯一候选记为 `Exact_Single`，多候选经本地名录唯一消歧记为 `Resolved_by_Checklist`，多候选仍并列记为 `Species_Complex`。

#### 阶段 5 — 下游生态指数标准件与系统发育树（`rules/index_bundle.smk`、`script/export_index_bundle.py`）
- 在 `results/index_bundle/` 下导出 4 个行/列严格对齐的标准文件：
  1. `clean_zotu_table.tsv.gz`：剔除 `Off_Target_BG` 后的 MD5 特征计数矩阵（保留 `samples.tsv` 全部文库列）。
  2. `clean_zotu_seqs.fa`：与计数表行顺序一致的去引物洁净 ZOTU 代表序列。
  3. `zotu_taxonomy_and_qc.tsv`：整合注释表，并基于 `samples.tsv` 自动附加 `S` / `P` / `N` 跨重复与对照质控标签。
  4. `zotu_phylogeny.nwk`：使用 `MAFFT --auto`（Katoh & Standley, 2013）多序列比对 + `FastTree -nt -gtr`（Price et al., 2010）近似最大似然法构建的系统发育树（通过 `phylogeny.enabled` 控制开关）。

---

## 评价指标、质控标签与学术出处

为确保学术引用的严谨性，下表明确区分**已有文献提出的方法/阈值/标签**与 **JATAP 自定义的工程化综合指标**：

| 指标 / 标签 / 阈值 | JATAP 中的定义 | 学术出处与严谨说明 |
| --- | --- | --- |
| **期望错误率（`--fastq_maxee`）** | 基于碱基 Phred Q 值换算的整条序列期望错误碱基总数（默认 `1.0`）。 | 文献方法：期望错误率过滤理论由 **Edgar & Flyvbjerg (2015)** 提出，并由 VSEARCH 实现（**Rognes et al., 2016**）。 |
| **UNOISE3 去噪与 UCHIME3 去嵌合** | 基于丰度偏斜模型（`--minsize 4`, `--unoise_alpha 2.0`）的 ZOTU 纠错与 *de novo* 嵌合体剔除。 | 文献方法：UNOISE2/3 与 UCHIME/UCHIME2 算法由 **Edgar (2016a, 2016b)** 及 **Edgar et al. (2011)** 提出，VSEARCH 开源实现见 **Rognes et al. (2016)**。 |
| **`Off_Target_BG` 竞争拦截** | 并列最高 BLAST `bitscore` 命中包含 `BG\|` 非鱼类序列时直接拦截为非目标扩增。 | 文献策略：对齐 **MitoNGS**（**Zhu et al., 2026**）引入的鱼类库与非鱼类背景库联合竞争比对原则。 |
| **`define_species_pident`（`99.0%`）与 `Species_Complex`** | `>= 99.0%` 划定种级鉴定边界；最高分并列物种打包为物种复合体，避免强行随机指派单一物种。 | 文献标准：沿用 MiFish 12S rRNA 体系（**Miya et al., 2015, 2020**；**Sato et al., 2018**）的高一致性阈值习惯及 **MitoNGS**（**Zhu et al., 2026**）的物种复合体表达框架。 |
| **`heterospecific_flag`** | 标记最高命中落在 `heterospecific.tsv` 异种保守/错注区间的 ZOTU。 | 文献概念：参考 **MitoNGS**（**Zhu et al., 2026**）对参考序列中异种保守区段与错注记录的质控思路。 |
| **`delta_identity`（条形码间隔）** | 同一 ZOTU 过阈鱼类命中中，第一名与第二名不同物种最高 `pident` 的差值（并列复合体为 `0.0`，无第二物种为 `NA`）。 | 文献概念：操作化自 DNA 条形码的 **barcoding gap**（种内变异与种间分化间隔）概念（**Meyer & Paulay, 2005**）。 |
| **`S` / `P` / `N` 质控标签** | `S`：在所有 `treatment` 样本中均仅于单个重复检出；`P`：在 `positive` 对照检出；`N`：在 `negative` 对照检出（无触发记为 `PASS`）。 | 文献规范：直接采用 **MitoNGS**（**Zhu et al., 2026**）的 `S`/`P`/`N` 告警标签约定，其统计学与实验设计基础对应 eDNA 宏条形码重复检测与假阳性控制研究（**Ficetola et al., 2015**；**Alberdi et al., 2018**）。 |
| **`checklist_status`** | 基于 `regional_checklist.tsv` 判定生态与地理兼容性：`Native_Coastal`、`Exogenous_Freshwater`、`Range_Shift_Alert`、`Not_In_Checklist`。 | **JATAP 自定义规则**：结合区域物种名录（`in_china_coastal`）与盐度生态属性（`salinity`）构建的自动化生态合理性分类，用于辅助人工核查。 |
| **`tax_conf_score`（`0–1` 连续置信度）** | 综合序列相似度、本地候选种唯一性（`1/k_local`）、属级本地建库完整度（`genus_completeness`）和地理兼容性（`geo_weight`）的 `0–1` 连续评分。 | **JATAP 自定义综合启发式评分**（非单一已发表公式）：将条形码文献中公认的四类注释不确定性来源整合为透明、可复现的 `0–1` 连续诊断指标，便于下游加权分析或敏感性检验。 |

### `tax_conf_score` 计算公式

对于种级注释（`Exact_Single`、`Resolved_by_Checklist`、`Species_Complex`）：

$$\text{tax\_conf\_score} = 0.40 \cdot s_{\text{pident}} + 0.25 \cdot \frac{1}{k_{\text{local}}} + 0.20 \cdot s_{\text{comp}} + 0.15 \cdot s_{\text{geo}}$$

其中：
- $s_{\text{pident}} = \operatorname{clip}\!\left(\frac{\text{top\_pident} - 80}{20},\, 0,\, 1\right)$
- $k_{\text{local}} \ge 1$ 为本地候选种数量（若均不在本地名录中，则取总并列候选种数）
- $s_{\text{comp}} \in [0, 1]$ 为候选种对应属的 `genus_completeness` 均值（缺失时默认 `0.5`）
- $s_{\text{geo}}$ 权重：`Native_Coastal` 为 `1.0`，`Range_Shift_Alert` 为 `0.7`，`Not_In_Checklist` 为 `0.6`，`Exogenous_Freshwater` / `Not_Applicable` 为 `0.5`
- `Higher_Taxa` 乘以 `0.60` 衰减系数（且 $1/k_{\text{local}}$ 取 `0.5`）；触发 `heterospecific_flag = 1` 时乘以 `0.85` 惩罚系数；`Off_Target_BG` 与 `Unassigned` 固定为 `0.0`。

---

## 环境安装

```bash
git clone https://github.com/DanileLiu/JATAP.git
cd JATAP
mamba env create -f JATAP.env.yml
mamba activate JATAP
```

> **Apple Silicon（macOS arm64）提示**：由于 bioconda 中的 `vsearch`、`blast`、`fasttree` 等二进制包主要提供 `osx-64` 构建，建议通过 Rosetta 子架构创建环境：
> ```bash
> CONDA_SUBDIR=osx-64 mamba env create -f JATAP.env.yml
> ```

---

## 输入契约

### 1. 样本元数据表（`config/samples.tsv`）

| 列名 | 说明 |
| --- | --- |
| `library_id` | 唯一测序文库编号 |
| `sample_id` | 站位 / 水层样本编号（相同 `sample_id` 表示生物学或技术重复） |
| `cruise` | 航次或调查项目编号 |
| `category` | 样本类别：`treatment`、`positive` 或 `negative` |
| `is_aquaculture` | 是否位于养殖区：`0` 或 `1` |
| `primer` | 引物名称，需与 `config/config.yml` 中 `primers` 下的键一致 |
| `r1`, `r2` | 双端 FASTQ 文件路径（支持 `.fq.gz` 或 `.fq`） |

### 2. 外部参考数据库目录（`taxonomy.refdb_dir`）

```text
refdb_dir/
├── blast_db/
│   └── combined_db.{nhr,nin,nsq,...}   # 已索引 BLAST 核酸库（标题格式：FISH|<accession> 或 BG|<accession>）
├── tax_metadata.tsv                    # accession, species_id, species_name, genus, family
├── regional_checklist.tsv              # species_id, in_china_coastal, salinity, depth_min, depth_max, genus_completeness
└── heterospecific.tsv                  # （可选）accession, [start, end, type/action]
```

---

## 运行流程

编辑 `config/config.yml` 和 `config/samples.tsv` 后执行：

```bash
# Dry-run 检查任务依赖图
snakemake -n

# 正式运行
snakemake --cores 8
```

### 核心输出清单

| 文件路径 | 说明 |
| --- | --- |
| `results/qc/read_stat.tsv` | 每个 `library_id` 在 `raw`、`cutadapt`、`merged`、`filtered`、`nonchimeric`、`mapped` 各阶段的 reads 数 |
| `results/zotu/zotu_id_map.tsv` | 序列 `md5_id` 到 `original_zotu_id`、序列长度及总读数的映射表 |
| `results/taxonomy/zotu_taxonomy.tsv` | 全量 ZOTU 的竞争性物种注释与置信度评估结果 |
| `results/taxonomy/off_target_summary.tsv` | 被 `BG\|` 背景库拦截的非鱼类扩增汇总表 |
| `results/index_bundle/clean_zotu_table.tsv.gz` | 洁净鱼类 ZOTU 计数矩阵（行名：MD5 哈希，列名：`library_id`） |
| `results/index_bundle/clean_zotu_seqs.fa` | 与计数矩阵行顺序一一对应的去引物代表序列 |
| `results/index_bundle/zotu_phylogeny.nwk` | `MAFFT` + `FastTree`（`-nt -gtr`）构建的系统发育树 |
| `results/index_bundle/zotu_taxonomy_and_qc.tsv` | 整合注释结果及 `S` / `P` / `N` 跨重复与对照质控标签表 |

---

## 模拟测试与手工验证

仓库 `tests/` 目录下内置了一套极简确定性模拟数据（含双端 `fq.gz`、模拟 `samples.tsv` 及迷你 `test_refdb/`）：

```bash
# 如需重新生成模拟数据与 BLAST 索引
python3 tests/generate_mock_data.py

# Dry-run 与端到端运行
snakemake -n --configfile tests/test_config.yml
snakemake --cores 2 --configfile tests/test_config.yml

# 查看主要结果后清理临时输出
rm -rf tests/tmp_results .snakemake
```

---

## 参考文献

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
