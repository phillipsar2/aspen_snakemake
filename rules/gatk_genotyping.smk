# (1) Haplotype caller
# Need to specify ploidy here, can't be undone in later steps.
# --max-mnp-distance 0 is important for excluding MNPs for GenomicsDBImport
rule haplotype_caller:
    input:
        ref = config["data"]["reference"]["genome"], 
        bam = "data/bams/{geno}.dedup.bam" 
    output:
        "/global/scratch/users/arphillips/data/vcf/gatk/called/{geno}_p{geno_ploidy}.{region}.haplo.g.vcf.gz"
    params:
        region = "{region}",
        ploidy = "{geno_ploidy}"
    shell:
        """
        gatk --java-options "-Xmx32g" HaplotypeCaller \
        --input {input.bam} \
        --output {output} \
        --reference {input.ref} \
        -ERC BP_RESOLUTION \
        -G StandardAnnotation \
        -L {params.region} \
        -ploidy {params.ploidy} \
        --max-mnp-distance 0
        gatk IndexFeatureFile -I {output}
        """

#rule challenge:
#    input:
#        ref = config["data"]["reference"]["genome"],
#        bam = "data/bams/52864.3.474633.GAGGACTT-GAGGACTT.dedup.bam"
#    output:
#        "/global/scratch/users/arphillips/data/vcf/gatk/called/52864.3.474633.GAGGACTT-GAGGACTT_p3.{region}.haplo.g.vcf.gz"   
#    params:
#        region = "{region}",
#        ploidy = "3"
#    shell:
#       """
#        gatk --java-options "-Xmx32g" HaplotypeCaller \
#        --input {input.bam} \
#        --output {output} \
#        --reference {input.ref} \
#        -ERC BP_RESOLUTION \
#        -G StandardAnnotation \
#        -L {params.region} \
#        -ploidy {params.ploidy} \
#        --max-mnp-distance 0
#        gatk IndexFeatureFile -I {output}
#        """

# (2) Merge VCFs
## Merge vcfs for each genotype then do genotyping
## database approach doesn't work for the scale of data
rule merge_gvcfs:
    input: 
        vcf = expand("/global/scratch/users/arphillips/data/vcf/gatk/called/{{geno}}_p{{geno_ploidy}}.{region}.haplo.g.vcf.gz", region = CHR),
    output:
        "/global/scratch/users/arphillips/data/vcf/gatk/merged/{geno}_p{geno_ploidy}.merged.g.vcf.gz"
    params:
        pre = "/global/scratch/users/arphillips/data/vcf/gatk/called/{geno}",
        list = "data/vcf/gatk/called/{geno}.list"
    shell:
        """
        ls {params.pre}*.g.vcf.gz > {params.list}
        gatk MergeVcfs \
        -I {params.list} \
        -O {output}
        rm {params.list}
        gatk IndexFeatureFile -I {output}
        """

# (3) Individually genotype with correct ploidy level specified
rule indv_geno:
    input:
        vcf = "/global/scratch/users/arphillips/data/vcf/gatk/merged/{geno}_p{geno_ploidy}.merged.g.vcf.gz",
        ref = config["data"]["reference"]["genome"]
    output:
       "/global/scratch/users/arphillips/data/vcf/gatk/genotyped/{geno}_p{geno_ploidy}.g.vcf.gz"
    params:
        ploidy = "{geno_ploidy}",
        tmpdir =  "/global/scratch/users/arphillips/tmp/joint_geno/{geno}"
    shell:
        """
        mkdir -p {params.tmpdir}
        gatk GenotypeGVCFs --java-options "-Xmx9g" \
        -R {input.ref} \
        -V {input.vcf} \
        -G StandardAnnotation \
        -G AS_StandardAnnotation \
        --include-non-variant-sites \
        --tmp-dir {params.tmpdir} \
        --sample-ploidy {params.ploidy} \
        -O {output}
        rm -rf {params.tmpdir}
        gatk IndexFeatureFile -I {output}
        """

# (4) Concatenate gvcfs
# java -jar GenomeAnalysisTK.jar -T ineVariants --variant /global/scratch/projects/fc_moilab/aphillips/aspen_snakemake/data/vcf/gatk/genotyped/52830.3.464152.AGCTTGAG-AGCTTGAG_p2.g.vcf.gz --variant /global/scratch/projects/fc_moilab/aphillips/aspen_snakemake/data/vcf/gatk/genotyped/52832.2.464561.GTGTCAAC-GTATCGTG_p3.g.vcf.gz -o test.vcf.gz -R /global/scratch/projects/fc_moilab/projects/aspen/genome/CAM1604/Populus_tremuloides_var_CAM1604-4_HAP1_V2_release/Populus_tremuloides_var_CAM1604-4/sequences/Populus_tremuloides_var_CAM1604-4_HAP1.mainGenome.fast
rule combine_gvcfs:
    input:
        vcfs = expand("/global/scratch/users/arphillips/data/vcf/gatk/genotyped/{geno}_p{geno_ploidy}.g.vcf.gz", zip, geno = GENOTYPE, geno_ploidy = GENOTYPE_PLOIDY),
        ref = config["data"]["reference"]["genome"]
    output:
        "data/vcf/gatk/genotyped/wgs_aspen.all.{chr}.g.vcf.gz"
    params:
        extra = lambda wildcards, input: " -V ".join(input.vcfs),
        chr = "{chr}"
    conda: "gatk3"
    shell:
        """
        mkdir -p data/vcf/gatk/genotyped
        /global/scratch/users/arphillips/toolz/.conda/envs/gatk3/bin/java -Xmx64g \
        -jar /global/home/users/arphillips/software/gatk3/GenomeAnalysisTK-3.8-1-0-gf15c1c3ef/GenomeAnalysisTK.jar \
        -T CombineVariants \
        -V {params.extra} \
        -R {input.ref} \
        -L {params.chr} \
        -o {output} \
        -maxRuntime 3 -maxRuntimeUnits DAYS \
        -nt 18 -no_cmdline_in_header \
        --genotypemergeoption UNIQUIFY
        """
        

