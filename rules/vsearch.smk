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
#                       Vsearch pipeline for generating OTUs                   #
#                             The pipeline is adjusted from                    #
#                                                                              #
#                   Persinalbio Ltd.(http://www.personalbio.cn/) &             #
#                            Torbjørn's VSEARCH pipeline                       #
#           (https://github.com/torognes/vsearch/wiki/VSEARCH-pipeline)        #
#                                                                              #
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
#                       Precluster before chimera detection                      #
#                           Torbjørn's VSEARCH pipeline                          #
# ============================================================================== #

rule vsearch_precluster:
    input:
        cluster_size=output_dir+"03-Rep-Seq/02-DerepAll/All.derep.fasta",
    output:
        centroids=output_dir+"03-Rep-Seq/03-PreCluster/All.preclustered.fasta",
        uc=output_dir+"03-Rep-Seq/03-PreCluster/All.preclustered.uc",
    log:
        output_dir+"logs/vsearch/pre-cluster/pre-cluster.log",
        vsearch=output_dir+"03-Rep-Seq/03-PreCluster/logs/pre-cluster-all.log",
    params:
        extra="--id " + str(config['Vsearch']['pre_cluster']['cluster_level']) + \
        " --strand " + str(config['Vsearch']['pre_cluster']['strand']) + \
        " --sizeout --sizein --fasta_width 0",
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"

# ============================================================================== #
#                            De novo chimera detection                           #
#                           Torbjørn's VSEARCH pipeline                          #
# ============================================================================== #

rule vsearch_uchime_denovo:
    input:
        uchime_denovo=output_dir+"03-Rep-Seq/03-PreCluster/All.preclustered.fasta",
    output:
        nonchimeras=output_dir+"03-Rep-Seq/03-PreCluster/All.denovo.nonchimeras.fasta",
    log:
        output_dir+"logs/vsearch/pre-cluster/de-chimeras.log",
        vsearch=output_dir+"03-Rep-Seq/03-PreCluster/logs/de-chimeras.log",
    params:
        extra="--sizeout --sizein --fasta_width 0",
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"

# ============================================================================== #
#       Extract all non-chimeric, non-singleton sequences, dereplicated          #
#                           Torbjørn's VSEARCH pipeline                          #
#           This step uses the notorias perl script to achieve the goal          #
#   https://gist.github.com/GeoMicroSoares/29ca37f321d03b0e2325d4ed80c81fd5      #
# ============================================================================== #

rule perl_map_derep:
    input:
        [output_dir+"03-Rep-Seq/02-DerepAll/All.derep.fasta",
        output_dir+"03-Rep-Seq/03-PreCluster/All.preclustered.uc",
        output_dir+"03-Rep-Seq/03-PreCluster/All.denovo.nonchimeras.fasta"],
    output:
        output_dir+"03-Rep-Seq/03-PreCluster/All.nonchimeras.derep.fasta",
    log:
        output_dir+"logs/vsearch/pre-cluster/map_nonchimeras_derep.log",
    shell:
        "perl script/map.pl {input} > {output}"

# ============================================================================== #
#       Extract all non-chimeric, non-singleton sequences in each sample         #
#                           Torbjørn's VSEARCH pipeline                          #
#           This step uses the notorias perl script to achieve the goal          #
#   https://gist.github.com/GeoMicroSoares/29ca37f321d03b0e2325d4ed80c81fd5      #
# ============================================================================== #

rule perl_map_sample:
    input:
        [output_dir+"03-Rep-Seq/01-DerepSample/All.fasta",
        output_dir+"03-Rep-Seq/02-DerepAll/uc/All.derep.uc",
        output_dir+"03-Rep-Seq/03-PreCluster/All.nonchimeras.derep.fasta"],
    output:
        output_dir+"03-Rep-Seq/03-PreCluster/All.nonchimeras.fasta",
    log:
        output_dir+"logs/vsearch/pre-cluster/map_nonchimeras_sample.log",
    shell:
        "perl script/map.pl {input} > {output}"

# ============================================================================== #
#               Cluster and relabel with OTU_n, generate OTU table               #
#                           Torbjørn's VSEARCH pipeline                          #
# ============================================================================== #

rule vsearch_cluster:
    input:
        cluster_size=output_dir+"03-Rep-Seq/03-PreCluster/All.nonchimeras.fasta",
    output:
        centroids=output_dir+"04-OTUs/All.otus.fasta",
        otutabout=output_dir+"04-OTUs/All.otutab.txt",
        uc=output_dir+"04-OTUs/All.clustered.uc"
    log:
        output_dir+"logs/vsearch/otu-generation/output-otu.log",
        vsearch=output_dir+"04-OTUs/logs/output-otu.log",
    params:
        extra="--id " + str(config['Vsearch']['cluster']['cluster_level']) + \
        " --strand " + str(config['Vsearch']['cluster']['strand']) + \
        " --sizeout --sizein --fasta_width 0 --relabel OTU_",
    threads: 1
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/vsearch"
