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

rule dada2_quality_profile_pe:
    input:
        # FASTQ file without primer sequences
        expand(output_dir+"01-trimmed/{{sample}}_R{orientation}.fq.gz",orientation=[1,2])
    output:
        output_dir+"02-quality-profile/{sample}-qaulity-profile.png" 
    log:
        output_dir+"logs/quality-profile/{sample}-quality-profile-pe.log"
    wrapper:
        config["DOMAIN"] + "v3.3.3/bio/dada2/quality-profile"