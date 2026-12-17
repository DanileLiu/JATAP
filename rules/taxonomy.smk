rule blastn_zotus:
    input:
        fasta=f"{OUTPUT_DIR}/zotu/zotus_md5.fa",
        db_sentinel=get_blast_db_sentinel(),
    output:
        f"{OUTPUT_DIR}/taxonomy/zotus_blast.tsv",
    log:
        f"{OUTPUT_DIR}/logs/taxonomy/blastn.log",
    params:
        db=os.path.join(REFDB_DIR, "blast_db", "combined_db"),
        evalue=config["taxonomy"]["evalue"],
        max_target_seqs=config["taxonomy"]["max_target_seqs"],
    threads: config["taxonomy"].get("threads", 4)
    shell:
        """
        if [ ! -s {input.fasta} ]; then
            : > {output}
        else
            blastn -query {input.fasta} -db {params.db} -out {output} \
                -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" \
                -evalue {params.evalue} -max_target_seqs {params.max_target_seqs} \
                -num_threads {threads} > {log} 2>&1
        fi
        """


rule parse_taxonomy:
    input:
        fasta=f"{OUTPUT_DIR}/zotu/zotus_md5.fa",
        blast=f"{OUTPUT_DIR}/taxonomy/zotus_blast.tsv",
        table=f"{OUTPUT_DIR}/zotu/raw_zotu_table_md5.tsv",
        tax_meta=os.path.join(REFDB_DIR, "tax_metadata.tsv"),
        checklist=os.path.join(REFDB_DIR, "regional_checklist.tsv"),
    output:
        taxonomy=f"{OUTPUT_DIR}/taxonomy/zotu_taxonomy.tsv",
        off_target=f"{OUTPUT_DIR}/taxonomy/off_target_summary.tsv",
    log:
        f"{OUTPUT_DIR}/logs/taxonomy/parse_taxonomy.log",
    params:
        heterospecific=os.path.join(REFDB_DIR, "heterospecific.tsv"),
        min_qcovs=config["taxonomy"]["min_qcovs"],
        species_pident=config["taxonomy"]["define_species_pident"],
        genus_pident=config["taxonomy"].get("define_genus_pident", 95.0),
    shell:
        """
        python3 script/parse_taxonomy.py \
            --fasta {input.fasta} \
            --blast {input.blast} \
            --table {input.table} \
            --tax-meta {input.tax_meta} \
            --checklist {input.checklist} \
            --heterospecific {params.heterospecific} \
            --min-qcovs {params.min_qcovs} \
            --species-pident {params.species_pident} \
            --genus-pident {params.genus_pident} \
            --out-tax {output.taxonomy} \
            --out-bg {output.off_target} > {log} 2>&1
        """
