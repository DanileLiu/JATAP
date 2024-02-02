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

################################################################################
#                    Vsearch pipeline for generating ZOTUs                     #
#                        The pipeline is adjusted from                         #
#                   Rcommanded USEARCH pipeline by Robert Edgar                #
#                  https://drive5.com/usearch/manual/ex_min2.html              #
#                                                                              #
#                            Torbjørn's VSEARCH pipeline                       #
#           (https://github.com/torognes/vsearch/wiki/VSEARCH-pipeline)        #
#                                                                              #
#                                     AND                                      #
#      Tutorial from Otago edna workshop June, 2021's note from github:        #
#       https://otagoedna.github.io/edna_workshop_june2021/notebook_htmls/ \   #
#                       03_denoising_and_clustering.html                       #
#               The sankemake wrapper is modified and adjusted from            #
#                               Filipe G. Vieira                               #
#   https://snakemake-wrappers.readthedocs.io/en/stable/wrappers/vsearch.html  #
################################################################################

# ============================================================================ #
#                               Quality filtering                              #
#                           Torbjørn's VSEARCH pipeline                        #
# ============================================================================ #
rule vsearch_qaulity_filtering:
    input:
        fastq_filter=output_dir+"02-merged/{sample}.merged.fq",
    output:
        fastaout=output_dir+"03-Rep-Seq/00-QualityFiltering/{sample}.filtered.fasta",
    log:
        output_dir+"logs/vsearch/qaulity_filtering/{sample}.log",
        vsearch=output_dir+"03-Rep-Seq/00-QualityFiltering/logs/{sample}.log",
    params:
        extra="--fastq_maxee " + str(config['Vsearch']['quality_filter']['fastq_maxee']) + \
        " --fastq_minlen " + str(config['Vsearch']['quality_filter']['fastq_minlen']) + \
        " --fastq_maxlen " + str(config['Vsearch']['quality_filter']['fastq_maxlen']) + \
        " --fastq_maxns " + str(config['Vsearch']['quality_filter']['fastq_maxns']) + \
        " --fasta_width 0"
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"

# ============================================================================ #
#               Dereplicate at sample level and relabel with sample_n          #
#                           Torbjørn's VSEARCH pipeline                        #
#   Vsearch removed the old 'derep_fulllength' and add a new 'fastx_uniques'   #
#                               for VSEASRCH 2.20.0                            #
#   (https://github.com/dereneaton/ipyrad/issues/469#issuecomment-1012932562)  #
# ============================================================================ #
rule vsearch_fastx_uniques:
    input:
        fastx_uniques=output_dir+"03-Rep-Seq/00-QualityFiltering/{sample}.filtered.fasta",
    output:
        fastaout=output_dir+"03-Rep-Seq/01-DerepSample/{sample}.derep.fasta",
        uc=output_dir+"03-Rep-Seq/01-DerepSample/uc/{sample}.derep.uc",
    log:
        output_dir+"logs/vsearch/derep_sample/{sample}.log",
        vsearch=output_dir+"03-Rep-Seq/01-DerepSample/logs/{sample}.log",
    params:
        extra="--strand " + config['Vsearch']['derep_by_sample']['strand'] + \
        " --minseqlength 5 --sizeout " + \
        " --relabel {sample} --fasta_width 0" 
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"

# ============================================================================ #
#                               Merge all samples                              #
# ============================================================================ #

rule concat_fasta:
    input:
        expand(output_dir+"03-Rep-Seq/01-DerepSample/{sample}.derep.fasta", sample=SAMPLES),
    output:
        output_dir+"03-Rep-Seq/01-DerepSample/All.fasta",
    shell:
        "cat {input} > {output}"

# ============================================================================== #
#                  Dereplicate across samples and remove singletons              #
#                           Torbjørn's VSEARCH pipeline                          #
#   Vsearch removed the old 'derep_fulllength' and add a new 'fastx_uniques'     #
#                               for VSEASRCH 2.20.0                              #
#   (https://github.com/dereneaton/ipyrad/issues/469#issuecomment-1012932562)    #
#       Singleton: (in gene sequencing) a nucleotide sequence that has no        #
#         overlaps with other fragments at a given stringency and is not         #
#            therefore contained in any fragment assembly for a given gene.      #
#(https://www.oxfordreference.com/display/10.1093/oi/authority.20110803100508228)#
# ============================================================================== #

rule vsearch_fastx_uniques_sample:
    input:
        fastx_uniques=output_dir+"03-Rep-Seq/01-DerepSample/All.fasta",
    output:
        fastaout=output_dir+"03-Rep-Seq/02-DerepAll/All.derep.fasta",
        uc=output_dir+"03-Rep-Seq/02-DerepAll/uc/All.derep.uc",
    log:
        output_dir+"logs/vsearch/derep_all/derep_all.log",
        vsearch=output_dir+"03-Rep-Seq/02-DerepAll/logs/derep_all.log",
    params:
        extra="--strand " + config['Vsearch']['derep_all']['strand'] + \
        " --minuniquesize " + str(config['Vsearch']['derep_all']['minuniquesize']) + \
        " --sizeout --sizein --fasta_width 0",
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"

# ============================================================================== #
#                                  Sort sequences                                #
#                                Otago edna worshop                              #
# ============================================================================== #

rule vsearch_sort:
    input:
        sortbysize=output_dir+"03-Rep-Seq/02-DerepAll/All.derep.fasta",
    output:
        output=output_dir+"03-Rep-Seq/02-DerepAll/All.derep.sorted.fasta",
    log:
        output_dir+"logs/vsearch/derep_all/sort_derep.log",
        vsearch=output_dir+"03-Rep-Seq/02-DerepAll/logs/sort-derep.log",
    params:
        extra="",
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"


# ============================================================================== #
#                 Using unoise for precluster before uchime denovo               #
#                                Otago edna worshop                              #
# ============================================================================== #

rule vsearch_cluster_unoise:
    input:
        cluster_unoise=output_dir+"03-Rep-Seq/02-DerepAll/All.derep.sorted.fasta",
    output:
        centroids=output_dir+"03-Rep-Seq/03-PreCluster/All.derep.centroids.fasta",
    log:
        output_dir+"logs/vsearch/pre-cluster/cluster_unoise.log",
        vsearch=output_dir+"03-Rep-Seq/03-PreCluster/logs/cluster_unoise.log",
    params:
        extra="--sizeout --sizein --fasta_width 0",
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"

# ============================================================================== #
#                   De novo chimera detection and generate zOTUs                 #
#                      relabel the name of representative OTUS                   #
#                                 Otago edna worshop                             #
# ============================================================================== #

rule vsearch_uchime_denovo:
    input:
        uchime3_denovo=output_dir+"03-Rep-Seq/03-PreCluster/All.derep.centroids.fasta",
    output:
        nonchimeras=output_dir+"04-ZOTUs/All.zotus.fasta",
    log:
        output_dir+"logs/vsearch/zotus/zotu_fasta_generating.log",
        vsearch=output_dir+"04-ZOTUs/logs/zotu_fasta_generating.log",
    params:
        extra="--sizeout --sizein --fasta_width 0 --relabel OTU.",
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"

# ============================================================================== #
#                               Generating OTU table                             #
#                                Otago edna worshop                              #
# ============================================================================== #

rule vsearch_cluster:
    input:
        usearch_global=output_dir+"03-Rep-Seq/02-DerepAll/All.derep.fasta",
        db=output_dir+"04-ZOTUs/All.zotus.fasta"
    output:
        otutabout=output_dir+"04-ZOTUs/All.otutab.tsv",
    log:
        output_dir+"logs/vsearch/zotus/zotu_table_generating.log",
        vsearch=output_dir+"04-ZOTUs/logs/zotu_table_generating.log",
    params:
        extra="--id 0.9"
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"