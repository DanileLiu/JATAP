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

#--------------  Defination for input and output files  ---------------#

#################### Theoretically NO need to modify ###################

import glob
import pandas as pd
import sys

"""
samples = (
    pd.read_csv(config["samples"], sep=",", dtype={"sample_name": str})
    .set_index("sample_name", drop=False)
    .sort_index()
)

wildcard_constraints:
    sample="|".join(samples["sample_name"]),

def get_fastp_input(wildcards):

    if samples["fq1"].endswith("gz"):
        ending = ".gz"
    else:
        ending = ""

    if pd.isna(samples["fq2"]):
        # single end local sample
        print(str(samples["fq2"]) + "is missing! Only support paired ends! Quit pipeline...")
    else:
        # paired end local sample
        return expand(
            "reads/{S}_R{ORIEN}.fq{E}".format(
                S=sample.sample_name, ORIEN = [1, 2], E=ending
            ),
            read=["fq1", "fq2"],
        )
"""

def get_output(output_dir, mission_type):
    if mission_type == 'otu':
        return(expand(
            [   
                output_dir+"00-qc/fastp/{sample}.html",
                output_dir+"00-qc/fastp/{sample}.json",
                output_dir+"01-trimmed/{sample}_R1.fq.gz",
                output_dir+"01-trimmed/{sample}_R2.fq.gz",
                output_dir+"01-trimmed/unpaired/{sample}_U1.fq.gz",
                output_dir+"01-trimmed/unpaired/{sample}_U2.fq.gz",
                output_dir+"02-merged/{sample}.merged.fq",
                output_dir+"02-merged/fialed/{sample}.failed.fq.gz",
                output_dir+"03-Rep-Seq/00-QualityFiltering/{sample}.filtered.fasta",
                output_dir+"03-Rep-Seq/01-DerepSample/{sample}.derep.fasta",
                output_dir+"03-Rep-Seq/01-DerepSample/All.fasta",
                output_dir+"03-Rep-Seq/01-DerepSample/uc/{sample}.derep.uc"
            ],
            sample=SAMPLES,
        ) +
        [output_dir+"00-qc/multiqc.html",
        output_dir+"00-qc/multiqc_data/",
        output_dir+"03-Rep-Seq/01-DerepSample/All.fasta",
        output_dir+"03-Rep-Seq/02-DerepAll/All.derep.fasta",
        output_dir+"03-Rep-Seq/02-DerepAll/uc/All.derep.uc",
        output_dir+"03-Rep-Seq/03-PreCluster/All.preclustered.fasta",
        output_dir+"03-Rep-Seq/03-PreCluster/All.preclustered.uc",
        output_dir+"03-Rep-Seq/03-PreCluster/All.denovo.nonchimeras.fasta",
        output_dir+"03-Rep-Seq/03-PreCluster/All.nonchimeras.derep.fasta",
        output_dir+"03-Rep-Seq/03-PreCluster/All.nonchimeras.fasta",
        output_dir+"04-OTUs/All.otus.fasta",
        output_dir+"04-OTUs/All.otutab.txt",
        output_dir+"04-OTUs/All.clustered.uc"])
    elif mission_type == 'zotu':
        return(expand(
            [   
                output_dir+"00-qc/fastp/{sample}.html",
                output_dir+"00-qc/fastp/{sample}.json",
                output_dir+"01-trimmed/{sample}_R1.fq.gz",
                output_dir+"01-trimmed/{sample}_R2.fq.gz",
                output_dir+"01-trimmed/unpaired/{sample}_U1.fq.gz",
                output_dir+"01-trimmed/unpaired/{sample}_U2.fq.gz",
                output_dir+"02-merged/{sample}.merged.fq",
                output_dir+"02-merged/fialed/{sample}.failed.fq.gz",
                output_dir+"03-Rep-Seq/00-QualityFiltering/{sample}.filtered.fasta",
                output_dir+"03-Rep-Seq/01-DerepSample/{sample}.derep.fasta",
                output_dir+"03-Rep-Seq/01-DerepSample/All.fasta",
                output_dir+"03-Rep-Seq/01-DerepSample/uc/{sample}.derep.uc"
            ],
            sample=SAMPLES,
        ) +
        [output_dir+"00-qc/multiqc.html",
        output_dir+"00-qc/multiqc_data/",
        output_dir+"03-Rep-Seq/01-DerepSample/All.fasta",
        output_dir+"03-Rep-Seq/02-DerepAll/All.derep.fasta",
        output_dir+"03-Rep-Seq/02-DerepAll/uc/All.derep.uc",
        output_dir+"03-Rep-Seq/02-DerepAll/All.derep.sorted.fasta",
        output_dir+"03-Rep-Seq/03-PreCluster/All.derep.centroids.fasta",
        output_dir+"03-Rep-Seq/03-PreCluster/All.derep.centroids.fasta",
        output_dir+"04-ZOTUs/All.zotus.fasta",
        output_dir+"04-ZOTUs/All.otutab.tsv"
        ])
    elif (mission_type == 'asv') and (asv_precheck == True):
        return(expand(
            [   
                output_dir+"00-qc/fastp/{sample}.html",
                output_dir+"00-qc/fastp/{sample}.json",
                output_dir+"01-trimmed/{sample}_R1.fq.gz",
                output_dir+"01-trimmed/{sample}_R2.fq.gz",
                output_dir+"02-quality-profile/{sample}-qaulity-profile.png" 

        ],
        sample=SAMPLES
        ) +
        [output_dir+"00-qc/multiqc.html",
        output_dir+"00-qc/multiqc_data/"])
    elif (mission_type == 'asv') and (asv_precheck == False):
        return(expand(
            [
                output_dir+"00-qc/fastp/{sample}.html",
                output_dir+"00-qc/fastp/{sample}.json",
                output_dir+"02-quality-profile/{sample}-qaulity-profile.png",
                ],
                sample=SAMPLES
                ) +
        expand(
            [
                output_dir+"04-errormodel/model_R{orientation}.RDS",
                output_dir+"04-errormodel/model_R{orientation}.RDS"
                ],
                orientation=[1,2]) +
        expand(
            [
                output_dir+"01-trimmed/{sample}_R{orientation}.fq.gz",
                output_dir+"03-filter-trim/{sample}_R{orientation}.fq.gz",
                output_dir+"05-uniques/{sample}_R{orientation}.RDS",
                output_dir+"06-denoised/{sample}_R{orientation}.RDS"
                ],
                sample=SAMPLES,
                orientation=[1,2]) +
        [output_dir+"00-qc/multiqc.html",
        output_dir+"00-qc/multiqc_data/",
        output_dir+"08-RepSeq/R/raw_seqTab.RDS",
        output_dir+"08-RepSeq/R/seqTab.nochimeras.RDS",
        output_dir+"08-RepSeq/R/seqTab.collapsed.RDS",
        output_dir+"08-RepSeq/All.otutab.txt",
        output_dir+"08-RepSeq/All.otus.fasta"
        ])