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
#                    Generate qc report using multiqc.                         #
#                               Modified from:                                 #
#                               Julian de Ruiter                               #
#   https://snakemake-wrappers.readthedocs.io/en/stable/wrappers/multiqc.html  #
################################################################################


rule multiqc_dir:
    input:
        expand(output_dir+"00-qc/fastp/{sample}.json", sample=SAMPLES),
    output:
        output_dir+"00-qc/multiqc.html",
        directory(output_dir+"00-qc/multiqc_data"),
    params:
        extra="--data-dir",  # Optional: extra parameters for multiqc.
    log:
        output_dir+"logs/multiqc.log",
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/multiqc"