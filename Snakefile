#---------------------                   Initilize            ----------------------#
#---------------------                 Version Check          ----------------------#

from snakemake.utils import min_version
min_version("7.32.4")

#---------------------        Welcome to a Easier World       ----------------------#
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
            #        JATAP! - Just AnoTher ednA Pipeline! (Versin 0.0)    #
            #            Author:        Liu, Yue                          #
            #            E-mail:    liuyue9312@sjtu.edu.cn                #
            #                         22, Jan, 2024                       #
            ###############################################################
#---------------------        Welcome to a Easier World       ----------------------#

configfile: "config/config.yml"

(SAMPLES,) = glob_wildcards("reads/{sample}_R1.fq.gz")
output_dir = config['output_folder']
mission_type = config['rep_seq']
include: "rules/common.smk"

if mission_type not in ['otu', 'asv', 'zotu']:
    print('Wrong representative sequence type! Available types are: otu, zotu, asv.\nExit...')
    sys.exit(0)

rule all:
    input:
        get_output(output_dir, mission_type)

include: "rules/trim.smk"
include: "rules/multiqc.smk"

if mission_type == 'otu':
    include: "rules/vsearch.smk"
# include: "rules/concatfq.smk"
# include: "rules/compress_merged.smk"
