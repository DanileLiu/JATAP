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

#################################################################################
#                    Trim, Merge and QC fastq reads with fastp                  #
#                               Modified from:                                  #
#               Sebastian Kurscheid (sebastian.kurscheid@unibas.ch)             #
#                              Filipe G. Vieira                                 #
#      https://snakemake-wrappers.readthedocs.io/en/stable/wrappers/fastp.html  #
#################################################################################

if mission_type == 'asv':
    rule fastp_pe:
        input:
            sample=["reads/{sample}_R1.fq.gz", 
            "reads/{sample}_R2.fq.gz"]
        output:
            trimmed=[output_dir+"01-trimmed/{sample}_R1.fq.gz", 
            output_dir+"01-trimmed/{sample}_R2.fq.gz"],
            # Unpaired reads separately
            unpaired1=output_dir+"01-trimmed/unpaired/{sample}_U1.fq.gz",
            unpaired2=output_dir+"01-trimmed/unpaired/{sample}_U2.fq.gz",
            html=output_dir+"00-qc/fastp/{sample}.html",
            json=output_dir+"00-qc/fastp/{sample}.json",
        log:
            output_dir+"logs/fastp/{sample}.log"
        params:
            adapters="--adapter_sequence " + config['F_ADAPTER'] + \
                    " --adapter_sequence_r2 " + config['R_ADAPTER'],
        threads: 2
        wrapper:
            config["DOMAIN"] + "v3.3.3/bio/fastp"
else:
    rule fastp_pe:
        input:
            sample=["reads/{sample}_R1.fq.gz", 
            "reads/{sample}_R2.fq.gz"]
        output:
            trimmed=[output_dir+"01-trimmed/{sample}_R1.fq.gz", 
            output_dir+"01-trimmed/{sample}_R2.fq.gz"],
            # Unpaired reads separately
            unpaired1=output_dir+"01-trimmed/unpaired/{sample}_U1.fq.gz",
            unpaired2=output_dir+"01-trimmed/unpaired/{sample}_U2.fq.gz",
            merged=output_dir+"02-merged/{sample}.merged.fq",
            failed=output_dir+"02-merged/fialed/{sample}.failed.fq.gz",
            html=output_dir+"00-qc/fastp/{sample}.html",
            json=output_dir+"00-qc/fastp/{sample}.json",
        log:
            output_dir+"logs/fastp/{sample}.log"
        params:
            adapters="--adapter_sequence " + config['F_ADAPTER'] + \
                    " --adapter_sequence_r2 " + config['R_ADAPTER'],
            extra="--merge"
        threads: 2
        wrapper:
            config["DOMAIN"] + "v3.3.3/bio/fastp"