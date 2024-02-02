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
asv_precheck = config['asv_pre_check']

include: "rules/common.smk"

if mission_type not in ['otu', 'asv', 'zotu']:
    print('Wrong representative sequence type! Available types are: otu, zotu, asv.\nExit...')
    sys.exit(0)

if (mission_type == 'asv') and (type(asv_precheck) != type(True)):
    print('Wrong switch set to "asv_precheck", should be boolean: True, False.\nExit...')
    sys.exit(0)

rule all:
    input:
        get_output(output_dir, mission_type)

if mission_type == 'otu':
    include: "rules/trim.smk"
    include: "rules/multiqc.smk"
    include: "rules/vsearch.smk"
if mission_type == 'zotu':
    include: "rules/trim.smk"
    include: "rules/multiqc.smk"
    include: "rules/vsearch-zotu.smk"
elif (mission_type == 'asv') and (asv_precheck == True):
    include: "rules/trim.smk"
    include: "rules/multiqc.smk"
    include: "rules/DADA2_precheck.smk"
elif (mission_type == 'asv') and (asv_precheck == False):
    include: "rules/trim.smk"
    include: "rules/multiqc.smk"
    include: "rules/DADA2_precheck.smk"
    include: "rules/DADA2.smk"


# include: "rules/concatfq.smk"
# include: "rules/compress_merged.smk"
