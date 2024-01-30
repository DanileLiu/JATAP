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