rule export_index_bundle:
    input:
        table=f"{OUTPUT_DIR}/zotu/raw_zotu_table_md5.tsv",
        fasta=f"{OUTPUT_DIR}/zotu/zotus_md5.fa",
        taxonomy=f"{OUTPUT_DIR}/taxonomy/zotu_taxonomy.tsv",
        samples=SAMPLES_TABLE,
    output:
        table=f"{OUTPUT_DIR}/index_bundle/clean_zotu_table.tsv.gz",
        fasta=f"{OUTPUT_DIR}/index_bundle/clean_zotu_seqs.fa",
        tax_qc=f"{OUTPUT_DIR}/index_bundle/zotu_taxonomy_and_qc.tsv",
    log:
        f"{OUTPUT_DIR}/logs/index_bundle/export_index_bundle.log",
    shell:
        """
        python3 script/export_index_bundle.py \
            --table {input.table} \
            --fasta {input.fasta} \
            --taxonomy {input.taxonomy} \
            --samples {input.samples} \
            --out-table {output.table} \
            --out-fasta {output.fasta} \
            --out-tax-qc {output.tax_qc} > {log} 2>&1
        """


rule align_clean_zotus:
    input:
        f"{OUTPUT_DIR}/index_bundle/clean_zotu_seqs.fa",
    output:
        temp(f"{OUTPUT_DIR}/index_bundle/clean_zotu_seqs.aln.fa"),
    log:
        f"{OUTPUT_DIR}/logs/index_bundle/mafft.log",
    threads: config.get("phylogeny", {}).get("threads", 4)
    shell:
        """
        n_seqs=$(grep -c '^>' {input} || true)
        if [ "$n_seqs" -lt 2 ]; then
            cp {input} {output}
            echo "Skipped MAFFT (fewer than 2 sequences)" > {log}
        else
            mafft --auto --thread {threads} {input} > {output} 2> {log}
        fi
        """


rule build_phylogeny:
    input:
        f"{OUTPUT_DIR}/index_bundle/clean_zotu_seqs.aln.fa",
    output:
        f"{OUTPUT_DIR}/index_bundle/zotu_phylogeny.nwk",
    log:
        f"{OUTPUT_DIR}/logs/index_bundle/fasttree.log",
    threads: 1
    shell:
        """
        n_seqs=$(grep -c '^>' {input} || true)
        if [ "$n_seqs" -lt 3 ]; then
            echo "();" > {output}
            echo "Skipped FastTree (fewer than 3 sequences)" > {log}
        else
            FASTTREE_BIN=$(command -v FastTree || command -v fasttree)
            "$FASTTREE_BIN" -nt -gtr {input} > {output} 2> {log}
        fi
        """
