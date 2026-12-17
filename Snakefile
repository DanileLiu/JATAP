from snakemake.utils import min_version

min_version("7.32.4")

configfile: "config/config.yml"

include: "rules/common.smk"
include: "rules/zotu.smk"
include: "rules/taxonomy.smk"
include: "rules/index_bundle.smk"

rule all:
    input:
        get_final_outputs(),
