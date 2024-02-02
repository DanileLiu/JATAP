        ###############################################################
        #      _____   ______   ________  ______   _______   __       #
        #     /     | /      \ /        |/      \ /       \ /  |      #
        #     $$$$$ |/$$$$$$  |$$$$$$$$//$$$$$$  |$$$$$$$  |$$ |      #
        #        $$ |$$ |__$$ |   $$ |  $$ |__$$ |$$ |__$$ |$$ |      #
        #    __  $$ |$$    $$ |   $$ |  $$    $$ |$$    $$/  $$|      #
        #   /  | $$ |$$$$$$$$ |   $$ |  $$$$$$$$ |$$$$$$$/   $$/      #
        #  $$ \__$$ |$$ |  $$ |   $$ |  $$ |  $$ |$$ |       __       #
        #  $$    $$/ $$ |  $$ |   $$ |  $$ |  $$ |$$ |      /  |      #
        #   $$$$$$/  $$/   $$/    $$/   $$/   $$/ $$/       $$/       #
        #                                                             #
        #        JATAP! - Just AnoTher ednA Pipeline! (Versin 0.2)    #
        #            Author:        Liu, Yue                          #
        #            E-mail:    liuyue9312@sjtu.edu.cn                #
        #                         22, Jan, 2024                       #
        ###############################################################

###################################################################################
#                                    DADA2 pipeline                               #
#                   https://benjjneb.github.io/dada2/tutorial.html                #
#                                                                                 #
#                           Pre-check of sequences quality!                       #
#                                                                                 #
#               The sankemake wrapper is modified and adjusted from               #
#                                Charlie Pauvert                                  #
# https://snakemake-wrappers.readthedocs.io/en/stable/meta-wrappers/dada2_pe.html #
###################################################################################

rule dada2_filter_trim_pe:
    input:
        # Paired-end files without primer sequences
        fwd=output_dir+"01-trimmed/{sample}_R1.fq.gz",
        rev=output_dir+"01-trimmed/{sample}_R2.fq.gz"
    output:
        filt=output_dir+"03-filter-trim/{sample}_R1.fq.gz",
        filt_rev=output_dir+"03-filter-trim/{sample}_R2.fq.gz",
        stats=output_dir+"03-filter-trim/reports/{sample}.tsv"
    params:
        # Set the maximum expected errors tolerated in filtered reads
        maxEE=config['DADA']['filter-trim']['maxEE'],
        # Set the number of kept bases in forward and reverse reads
        truncLen=config['DADA']['filter-trim']['truncLen']
    log:
        output_dir+"logs/filter-trim-pe/{sample}.log"
    threads: 20 # set desired number of threads here
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/filter-trim"

rule dada2_learn_errors:
    input:
    # Quality filtered and trimmed forward FASTQ files (potentially compressed)
        expand(output_dir+"03-filter-trim/{sample}_R{{orientation}}.fq.gz", sample=SAMPLES)
    output:
        err=output_dir+"04-errormodel/model_R{orientation}.RDS",# save the error model
        plot=output_dir+"04-errormodel/model_R{orientation}.png",# plot observed and estimated rates
    params:
        randomize=True
    log:
        output_dir+"logs/learn-errors/learn-errors_{orientation}.log"
    threads: 20 # set desired number of threads here
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/learn-errors"

rule dada2_dereplicate_fastq:
    input:
    # Quality filtered FASTQ file
        output_dir+"03-filter-trim/{fastq}.fq.gz"
    output:
    # Dereplicated sequences stored as `derep-class` object in a RDS file
        output_dir+"05-uniques/{fastq}.RDS"
    log:
        output_dir+"logs/dereplicate-fastq/{fastq}.log"
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/dereplicate-fastq"

rule dada2_sample_inference:
    input:
    # Dereplicated (aka unique) sequences of the sample
        derep=output_dir+"05-uniques/{sample}_R{orientation}.RDS",
        err=output_dir+"04-errormodel/model_R{orientation}.RDS" # Error model
    output:
        output_dir+"06-denoised/{sample}_R{orientation}.RDS" # Inferred sample composition
    log:
        output_dir+"logs/sample-inference/{sample}_R{orientation}.log"
    threads: 20 # set desired number of threads here
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/sample-inference"

rule dada2_merge_pairs:
    input:
        dadaF=output_dir+"06-denoised/{sample}_R1.RDS",# Inferred composition
        dadaR=output_dir+"06-denoised/{sample}_R2.RDS",
        derepF=output_dir+"05-uniques/{sample}_R1.RDS",# Dereplicated sequences
        derepR=output_dir+"05-uniques/{sample}_R2.RDS"
    output:
        output_dir+"07-merged/{sample}.RDS"
    log:
        output_dir+"logs/merge-pairs/{sample}.log"
    threads: 20 # set desired number of threads here
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/merge-pairs"

rule dada2_make_table_pe:
    input:
    # Merged composition
        expand(output_dir+"07-merged/{sample}.RDS", sample=SAMPLES)
    output:
        output_dir+"08-RepSeq/R/raw_seqTab.RDS"
    params:
        names=expand("{sample}", sample=SAMPLES), # Sample names instead of paths
        orderBy="nsamples" # Change the ordering of samples
    log:
        output_dir+"logs/make-table/make-table-pe.log"
    threads: 20 # set desired number of threads here
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/make-table"

rule dada2_remove_chimeras:
    input:
        output_dir+"08-RepSeq/R/raw_seqTab.RDS" # Sequence table
    output:
        output_dir+"08-RepSeq/R/seqTab.nochimeras.RDS" # Chimera-free sequence table
    log:
        output_dir+"logs/remove-chimeras/remove-chimeras.log"
    threads: 1 # set desired number of threads here
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/remove-chimeras"

rule dada2_collapse_nomismatch:
    input:
        output_dir+"08-RepSeq/R/seqTab.nochimeras.RDS" # Chimera-free sequence table
    output:
        output_dir+"08-RepSeq/R/seqTab.collapsed.RDS"
    log:
        output_dir+"logs/collapse-nomismatch/collapse-nomismatch.log"
    threads: 1 # set desired number of threads here
    wrapper:
        config["DOMAIN"]+"v3.3.3/bio/dada2/collapse-nomismatch"

rule convert2fasta:
    input:
        output_dir+"08-RepSeq/R/seqTab.collapsed.RDS",
    output:
        output_dir+"08-RepSeq/All.otutab.txt",
        output_dir+"08-RepSeq/All.otus.fasta",
    log:
        output_dir+"logs/collapse-nomismatch/convert.log"
    script:
        "../script/DADA2FASTA.R"
