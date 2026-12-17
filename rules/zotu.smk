rule cutadapt_trim:
    input:
        r1=get_r1,
        r2=get_r2,
    output:
        r1=f"{OUTPUT_DIR}/01_trimmed/{{library_id}}_R1.fq.gz",
        r2=f"{OUTPUT_DIR}/01_trimmed/{{library_id}}_R2.fq.gz",
    log:
        f"{OUTPUT_DIR}/logs/cutadapt/{{library_id}}.log",
    params:
        adapters=get_cutadapt_adapters,
        err=config["cutadapt"]["max_error_rate"],
        qual=config["cutadapt"]["quality_cutoff"],
        minlen=config["cutadapt"]["min_length"],
        discard="--discard-untrimmed" if config["cutadapt"].get("discard_untrimmed", True) else "",
    threads: config["cutadapt"].get("threads", 4)
    shell:
        """
        cutadapt --revcomp {params.adapters} \
            -e {params.err} -q {params.qual} -m {params.minlen} {params.discard} \
            -j {threads} -o {output.r1} -p {output.r2} {input.r1} {input.r2} \
            > {log} 2>&1
        """


rule vsearch_merge:
    input:
        r1=f"{OUTPUT_DIR}/01_trimmed/{{library_id}}_R1.fq.gz",
        r2=f"{OUTPUT_DIR}/01_trimmed/{{library_id}}_R2.fq.gz",
    output:
        merged=f"{OUTPUT_DIR}/02_merged/{{library_id}}.merged.fq",
    log:
        f"{OUTPUT_DIR}/logs/vsearch/merge_{{library_id}}.log",
    params:
        minovlen=config["zotu"]["fastq_minovlen"],
        maxdiffs=config["zotu"]["fastq_maxdiffs"],
    threads: config["zotu"].get("threads", 4)
    shell:
        """
        vsearch --fastq_mergepairs {input.r1} --reverse {input.r2} \
            --fastq_allowmergestagger \
            --fastq_minovlen {params.minovlen} --fastq_maxdiffs {params.maxdiffs} \
            --fastqout {output.merged} --threads {threads} > {log} 2>&1
        """


rule vsearch_filter:
    input:
        f"{OUTPUT_DIR}/02_merged/{{library_id}}.merged.fq",
    output:
        f"{OUTPUT_DIR}/03_filtered/{{library_id}}.filtered.fa",
    log:
        f"{OUTPUT_DIR}/logs/vsearch/filter_{{library_id}}.log",
    params:
        maxee=config["zotu"]["fastq_maxee"],
        minlen=config["zotu"]["fastq_minlen"],
        maxlen=config["zotu"]["fastq_maxlen"],
        maxns=config["zotu"]["fastq_maxns"],
    threads: 1
    shell:
        """
        vsearch --fastq_filter {input} \
            --fastq_maxee {params.maxee} \
            --fastq_minlen {params.minlen} \
            --fastq_maxlen {params.maxlen} \
            --fastq_maxns {params.maxns} \
            --fastaout {output} --fasta_width 0 > {log} 2>&1
        """


rule vsearch_derep_library:
    input:
        f"{OUTPUT_DIR}/03_filtered/{{library_id}}.filtered.fa",
    output:
        f"{OUTPUT_DIR}/03_derep/{{library_id}}.derep.fa",
    log:
        f"{OUTPUT_DIR}/logs/vsearch/derep_{{library_id}}.log",
    threads: 1
    shell:
        """
        vsearch --fastx_uniques {input} --strand plus \
            --sizeout --sample {wildcards.library_id} --relabel {wildcards.library_id}. \
            --fastaout {output} --fasta_width 0 > {log} 2>&1
        """


rule concat_derep:
    input:
        expand(f"{OUTPUT_DIR}/03_derep/{{library_id}}.derep.fa", library_id=LIBRARIES),
    output:
        f"{OUTPUT_DIR}/03_derep/all_samples.derep.fa",
    shell:
        "cat {input} > {output}"


rule vsearch_global_uniques:
    input:
        f"{OUTPUT_DIR}/03_derep/all_samples.derep.fa",
    output:
        fasta=f"{OUTPUT_DIR}/04_unoise/all_global.uniques.fa",
        uc=f"{OUTPUT_DIR}/04_unoise/all_global.uniques.uc",
    log:
        f"{OUTPUT_DIR}/logs/vsearch/global_uniques.log",
    threads: 1
    shell:
        """
        vsearch --fastx_uniques {input} --strand plus \
            --sizein --sizeout --uc {output.uc} \
            --fastaout {output.fasta} --fasta_width 0 > {log} 2>&1
        """


rule vsearch_cluster_unoise:
    input:
        f"{OUTPUT_DIR}/04_unoise/all_global.uniques.fa",
    output:
        centroids=f"{OUTPUT_DIR}/04_unoise/unoise.centroids.fa",
        uc=f"{OUTPUT_DIR}/04_unoise/unoise.uc",
    log:
        f"{OUTPUT_DIR}/logs/vsearch/cluster_unoise.log",
    params:
        minsize=config["zotu"]["unoise_minsize"],
        alpha=config["zotu"]["unoise_alpha"],
    threads: config["zotu"].get("threads", 4)
    shell:
        """
        vsearch --cluster_unoise {input} \
            --minsize {params.minsize} --unoise_alpha {params.alpha} \
            --sizein --sizeout \
            --centroids {output.centroids} --uc {output.uc} \
            --fasta_width 0 --threads {threads} > {log} 2>&1
        """


rule vsearch_uchime3_denovo:
    input:
        f"{OUTPUT_DIR}/04_unoise/unoise.centroids.fa",
    output:
        nonchimeras=f"{OUTPUT_DIR}/04_unoise/zotus_raw.fa",
        chimeras=f"{OUTPUT_DIR}/04_unoise/zotus_chimeras.fa",
    log:
        f"{OUTPUT_DIR}/logs/vsearch/uchime3_denovo.log",
    threads: 1
    shell:
        """
        vsearch --uchime3_denovo {input} \
            --sizein --sizeout \
            --nonchimeras {output.nonchimeras} \
            --chimeras {output.chimeras} \
            --relabel ZOTU_ --fasta_width 0 > {log} 2>&1
        """


rule vsearch_map_abundance:
    input:
        reads=f"{OUTPUT_DIR}/03_derep/all_samples.derep.fa",
        zotus=f"{OUTPUT_DIR}/04_unoise/zotus_raw.fa",
    output:
        table=f"{OUTPUT_DIR}/04_unoise/raw_zotu_table.tsv",
        uc=f"{OUTPUT_DIR}/04_unoise/mapped.uc",
    log:
        f"{OUTPUT_DIR}/logs/vsearch/map_abundance.log",
    params:
        map_id=config["zotu"]["map_id"],
    threads: config["zotu"].get("threads", 4)
    shell:
        """
        vsearch --usearch_global {input.reads} --db {input.zotus} \
            --id {params.map_id} --strand plus --sizein \
            --otutabout {output.table} --uc {output.uc} \
            --threads {threads} > {log} 2>&1
        """


rule hash_zotus:
    input:
        fasta=f"{OUTPUT_DIR}/04_unoise/zotus_raw.fa",
        table=f"{OUTPUT_DIR}/04_unoise/raw_zotu_table.tsv",
        samples=SAMPLES_TABLE,
    output:
        fasta=f"{OUTPUT_DIR}/zotu/zotus_md5.fa",
        table=f"{OUTPUT_DIR}/zotu/raw_zotu_table_md5.tsv",
        id_map=f"{OUTPUT_DIR}/zotu/zotu_id_map.tsv",
    log:
        f"{OUTPUT_DIR}/logs/zotu/hash_zotus.log",
    shell:
        """
        python3 script/hash_zotus.py \
            --fasta {input.fasta} \
            --table {input.table} \
            --samples {input.samples} \
            --out-fasta {output.fasta} \
            --out-table {output.table} \
            --out-map {output.id_map} > {log} 2>&1
        """


rule collect_read_stats:
    input:
        samples=SAMPLES_TABLE,
        trimmed=expand(f"{OUTPUT_DIR}/01_trimmed/{{library_id}}_R1.fq.gz", library_id=LIBRARIES),
        merged=expand(f"{OUTPUT_DIR}/02_merged/{{library_id}}.merged.fq", library_id=LIBRARIES),
        filtered=expand(f"{OUTPUT_DIR}/03_filtered/{{library_id}}.filtered.fa", library_id=LIBRARIES),
        global_uc=f"{OUTPUT_DIR}/04_unoise/all_global.uniques.uc",
        unoise_uc=f"{OUTPUT_DIR}/04_unoise/unoise.uc",
        chimeras=f"{OUTPUT_DIR}/04_unoise/zotus_chimeras.fa",
        table=f"{OUTPUT_DIR}/zotu/raw_zotu_table_md5.tsv",
    output:
        f"{OUTPUT_DIR}/qc/read_stat.tsv",
    params:
        trimmed_dir=f"{OUTPUT_DIR}/01_trimmed",
        merged_dir=f"{OUTPUT_DIR}/02_merged",
        filtered_dir=f"{OUTPUT_DIR}/03_filtered",
    log:
        f"{OUTPUT_DIR}/logs/qc/read_stat.log",
    shell:
        """
        python3 script/read_stat.py \
            --samples {input.samples} \
            --trimmed-dir {params.trimmed_dir} \
            --merged-dir {params.merged_dir} \
            --filtered-dir {params.filtered_dir} \
            --global-uc {input.global_uc} \
            --unoise-uc {input.unoise_uc} \
            --chimeras {input.chimeras} \
            --table {input.table} \
            --output {output} > {log} 2>&1
        """
