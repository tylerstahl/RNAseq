# config file ---------------------------------------------------------------------------------------------------
configfile: workflow.source_path("RNAseq/config/config.yaml")

################################################################################################
# config args #######################################################################################

# configs from arguements
dir_out=config["dir_out"]

# configs from config file
import pandas as pd
SAMPLESHEET = config["samplesheet"]  

samples_df = pd.read_csv(SAMPLESHEET, sep=None, engine='python')
SAMPLES = samples_df["sample"].tolist()
READ1 = dict(zip(samples_df["sample"], samples_df["read1"]))
READ2 = dict(zip(samples_df["sample"], samples_df["read2"]))

dir_script=config['dir_script']
multiqc_config=config.get('multiqc_config')
ref_fa=config['ref_fa']
gtf=config['gtf']
bed_DUX4=config['bed_DUX4']
ref_star=config['ref_star']
ref_fusioncatcher=config['ref_fusioncatcher']
ref_RNApeg_fa=config['ref_RNApeg_fa']
ref_RNApeg_flat=config['ref_RNApeg_flat']

ref_cicero=config['ref_cicero']
#run_cicero = config.get("run_cicero", False)

# human chromosomes
set_chr=['chr{}'.format(x) for x in list(range(1,23)) + ['X', 'Y']]

################################################################################################
# Pipeline ######################################################################################
rule all:
    input:
        expand(dir_out + "/{sample}/TRANSCRIPTOME/log/Done.txt",sample=SAMPLES)

rule fastqc:
    input:
       fq1=lambda wildcards: READ1[wildcards.sample],
       fq2=lambda wildcards: READ2[wildcards.sample],
    output:
        html1 = dir_out + "/{sample}/TRANSCRIPTOME/fastqc/{sample}_R1_fastqc.html",
        html2 = dir_out + "/{sample}/TRANSCRIPTOME/fastqc/{sample}_R2_fastqc.html",
        zip1 = dir_out + "/{sample}/TRANSCRIPTOME/fastqc/{sample}_R1_fastqc.zip",
        zip2 = dir_out + "/{sample}/TRANSCRIPTOME/fastqc/{sample}_R2_fastqc.zip"
    params:
        dir_out=dir_out + "/{sample}/TRANSCRIPTOME/fastqc/",
    threads: config['cores_fastqc']
    container: "docker://quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
    resources:
        mem_mb=4000,
        runtime=30
    benchmark:      dir_out + "/{sample}/TRANSCRIPTOME/log/fastqc.bmk",
    log:            dir_out + "/{sample}/TRANSCRIPTOME/log/fastqc.log",
    shell:
        """
        fastqc -o {params.dir_out} -f fastq -q -t {threads} {input.fq2} {input.fq1} 
        """

rule fastp: 
    input:
        fq1=lambda wildcards: READ1[wildcards.sample],
        fq2=lambda wildcards: READ2[wildcards.sample],
    output:
        synced_clt_fq1=  dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}_synced_clt_R1.fastq.gz",
        synced_clt_fq2=  dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}_synced_clt_R2.fastq.gz",
        json=            dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}.json",
        html=            dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}.html",
    benchmark:      dir_out + "/{sample}/TRANSCRIPTOME/log/fastp.bmk",
    log:            dir_out + "/{sample}/TRANSCRIPTOME/log/fastp.log",
    threads: config['cores_fastp'] 
    resources:
        mem_mb=16000,
        runtime=60
    container: "docker://quay.io/biocontainers/fastp:0.24.2--heae3180_0"
    shell: 
         '''
        fastp \
            --in1 {input.fq1} \
            --in2 {input.fq2} \
            --out1 {output.synced_clt_fq1} \
            --out2 {output.synced_clt_fq2} \
            --json {output.json} \
            --html {output.html} \
            --thread {threads} \
            --detect_adapter_for_pe \
            --correction 
        '''
rule Star:
    input:
        fq1= dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}_synced_clt_R1.fastq.gz",
        fq2= dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}_synced_clt_R2.fastq.gz"
    output:
        bam=        temp(dir_out + "/{sample}/TRANSCRIPTOME/star/{sample}.unsort.bam"),
        junction=   dir_out + "/{sample}/TRANSCRIPTOME/star/{sample}.star.junction",
        out =       dir_out + "/{sample}/TRANSCRIPTOME/star/Log.final.out"
    benchmark:      dir_out + "/{sample}/TRANSCRIPTOME/log/star.bmk"
    log:            dir_out + "/{sample}/TRANSCRIPTOME/log/star.log"
    params:
        star_ref=       ref_star,
        rg=             "ID:{sample} PL:ILLUMINA PU:ILLUMINA LB:RNAseq SM:{sample}",
        dir_out=        dir_out + "/{sample}/TRANSCRIPTOME/star/",
        bam_tmp=        dir_out + "/{sample}/TRANSCRIPTOME/star/Aligned.out.bam",
        junction_tmp=   dir_out + "/{sample}/TRANSCRIPTOME/star/Chimeric.out.junction"
    threads: config['cores_star']
    resources:
        mem_mb=64000,
        runtime=24*60
    container: "oras://community.wave.seqera.io/library/star:2.7.11b--84fcc19fdfab53a4"
    shell:
        '''
        STAR \
        --twopassMode Basic \
        --runThreadN {threads} \
        --readFilesCommand zcat \
        --limitOutSAMoneReadBytes 90000000 \
        --outSAMtype BAM Unsorted \
        --outSAMstrandField intronMotif \
        --outSAMunmapped Within \
        --outSAMmapqUnique 60 \
        --outSAMmultNmax 1 \
        --outReadsUnmapped None \
        --outMultimapperOrder Random \
        --outSAMattributes NH HI AS nM NM MD \
        --outSAMattrRGline {params.rg} \
        --outFilterType BySJout \
        --outFilterMultimapNmax 100 \
        --outFilterMismatchNmax 999 \
        --outFilterMismatchNoverReadLmax 0.04 \
        --alignIntronMin 20 \
        --alignSJstitchMismatchNmax 5 -1 5 5 \
        --alignIntronMax 1000000 \
        --alignMatesGapMax 1000000 \
        --alignSJoverhangMin 8 \
        --alignSJDBoverhangMin 4 \
        --alignInsertionFlush Right \
        --chimOutType Junctions \
        --chimSegmentMin 12 \
        --chimJunctionOverhangMin 12 \
        --chimSegmentReadGapMax 3 \
        --chimMultimapNmax 100 \
        --chimMultimapScoreRange 10 \
        --chimNonchimScoreDropMin 10 \
        --chimOutJunctionFormat 1 \
        --peOverlapNbasesMin 12 \
        --peOverlapMMp 0.1 \
        --outFileNamePrefix {params.dir_out} \
        --genomeDir {params.star_ref} \
        --genomeLoad NoSharedMemory \
        --readFilesIn {input.fq1} {input.fq2} \
        --sjdbOverhang 100 &> {log}

        mv {params.bam_tmp} {output.bam}
        mv {params.junction_tmp} {output.junction}
        '''

rule samtools_sort:
    input:
        bam=        dir_out + "/{sample}/TRANSCRIPTOME/star/{sample}.unsort.bam",
    output:
        bam=        temp(dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.sorted.bam"),
        bai=        temp(dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.sorted.bam.bai"),
    benchmark:      dir_out + "/{sample}/TRANSCRIPTOME/log/samtools_sort.bmk"
    log:            dir_out + "/{sample}/TRANSCRIPTOME/log/samtools.log"
    params:
        dir=        dir_out + "/{sample}/TRANSCRIPTOME/bam/"
    threads: config['cores_samtoolsSort']
    resources:
        mem_mb=16000,
        runtime=60
    container:
       "oras://community.wave.seqera.io/library/samtools:1.21--84c9d77c3901e90b"
    shell:
        '''
        mkdir -p $(dirname {params.dir})
        samtools sort -m 1G -@ {threads} -O bam -T {params.dir} -o {output.bam} {input.bam} &> {log}
        samtools index {output.bam} {output.bai} 
        '''

rule MarkDup:
    input:
        bam=        dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.sorted.bam",
        bai=        dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.sorted.bam.bai",
    output:
        bam=        dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam",
        bai=        dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam.bai",
        metrics=    dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.MarkDup.metrics.txt",
    log:            dir_out + "/{sample}/TRANSCRIPTOME/log/markDup.log"
    benchmark:      dir_out + "/{sample}/TRANSCRIPTOME/log/markDup.bmk"
    params:
        bam_star=   dir_out + "/{sample}/TRANSCRIPTOME/star/{sample}.bam",
    threads: config['cores_MarkDup']
    resources:
        mem_mb=32000,
        runtime=24*60
    container:
        'oras://community.wave.seqera.io/library/gatk4_samtools:3eeb2d3509b22f94'
    shell:
        '''        
        gatk MarkDuplicates -I {input.bam} -O {output.bam} -M {output.metrics} &> {log}
        samtools index {output.bam} {output.bai}
        '''

rule HTSeq_count:
    input:
        bam=    dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam",
        bai=    dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam.bai",
    output:
        HTSeq_count=    dir_out + "/{sample}/TRANSCRIPTOME/HTSeq/{sample}.HTSeq",
    log:        dir_out + "/{sample}/TRANSCRIPTOME/log/HTSeq_count.log"
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/HTSeq_count.bmk"
    params:
        gtf=    gtf
    threads: config['cores_HTSeq']
    resources:
        mem_mb=16000,
        runtime=8*60
    container:
        'oras://community.wave.seqera.io/library/htseq:2.0.5--be02af3405233d49'
    shell:
        '''
        htseq-count -m intersection-strict -f bam -r pos -s no -a 10 {input.bam} {params.gtf} 1> {output.HTSeq_count} 2> {log}
        '''

rule HTSeqDUX4:
    input:
        bam=    dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam",
        bai=    dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam.bai",
        htseq=  dir_out + "/{sample}/TRANSCRIPTOME/HTSeq/{sample}.HTSeq",
    output:
        HTSeq=  dir_out + "/{sample}/TRANSCRIPTOME/HTSeq/{sample}.DUX4patched.HTSeq",
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/HTSeqDUX4.bmk"
    params:
        bed=    bed_DUX4,
        script= dir_script + "HTSeqDUX4patch.pl"
    threads: config['cores_HTSeq']
    resources:
        mem_mb=16000,
        runtime=8*60
    container:
        'docker://perl'
    shell:
        '''
        {params.script} -f {params.bed} -b {input.bam} -h {input.htseq} -o {output.HTSeq}
        '''

rule FusionCatcher:
    input:
        fq1= dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}_R1.fastq.gz",
        fq2= dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}_R2.fastq.gz"
    output:
        fusions= dir_out + "/{sample}/TRANSCRIPTOME/FusionCatcher/final-list_candidate-fusion-genes.txt"   
    log:        dir_out + "/{sample}/TRANSCRIPTOME/log/FusionCatcher.log"
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/FusionCatcher.bmk"
    params:
        ref=        ref_fusioncatcher,
        dir_out=    dir_out + "/{sample}/TRANSCRIPTOME/FusionCatcher",
    threads: config['cores_fusioncatcher']
    resources:
        mem_mb=64000,
        runtime=24*60
    container:
        'oras://community.wave.seqera.io/library/fusioncatcher:1.33--2f57bf8c4abba908'
    shell:
        '''        
        fusioncatcher.py -p {threads} -d {params.ref} -i {input.fq1},{input.fq2} -o {params.dir_out} &>{log}
        '''

rule RNApeg:
    input:
        bam = dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam",
        bai = dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam.bai",
    output:
        junctions=  dir_out + "/{sample}/TRANSCRIPTOME/RNApeg/{sample}.bam.junctions.tab.shifted.tab"
    log:            dir_out + "/{sample}/TRANSCRIPTOME/log/RNApeg.log"
    benchmark:      dir_out + "/{sample}/TRANSCRIPTOME/log/RNApeg.bmk"
    params:
        ref1=    ref_RNApeg_fa,
        ref2=    ref_RNApeg_flat,
        dir_out= dir_out + "/{sample}/TRANSCRIPTOME/RNApeg",
        dir_bam= dir_out + "/{sample}/TRANSCRIPTOME/bam",
    threads: config['cores_RNApeg']
    container:
        'docker://ghcr.io/stjude/rnapeg:latest'
    resources:
        mem_mb=32000,
        runtime=8*60
    shell:
        '''
        RNApeg.sh -b {input.bam} -f {params.ref1} -r {params.ref2} -O {params.dir_out}  &> {log}
        '''

rule SplitNCigarReads:
    input:
        bam=    dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam",
        bai=    dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam.bai",
    output:
        bam_split=  temp(dir_out + "/{sample}/TRANSCRIPTOME/SplitNCigarReads/{sample}.{chr}.split.bam"),
        bai_split=  temp(dir_out + "/{sample}/TRANSCRIPTOME/SplitNCigarReads/{sample}.{chr}.split.bai")
    log:        dir_out + "/{sample}/TRANSCRIPTOME/log/SplitNCigarReads/{chr}.SplitNCigarReads.log"
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/SplitNCigarReads/{chr}.SplitNCigarReads.bmk"
    params:
        ref=    ref_fa,
        chr=    "{chr}", 
    threads: config['cores_SplitNCigarReads']
    container:'oras://community.wave.seqera.io/library/gatk4_samtools:3eeb2d3509b22f94'
    resources:
        mem_mb=32000,
        runtime=8*60
    shell:
        '''
        gatk SplitNCigarReads -R {params.ref} -I {input.bam} --intervals {params.chr} -O {output.bam_split} &> {log}
        '''

rule HaplotypeCaller:
    input:
        bam=    dir_out + "/{sample}/TRANSCRIPTOME/SplitNCigarReads/{sample}.{chr}.split.bam",
        bai=    dir_out + "/{sample}/TRANSCRIPTOME/SplitNCigarReads/{sample}.{chr}.split.bai",
    output:
        vcf=    dir_out + "/{sample}/TRANSCRIPTOME/HaplotypeCaller/{sample}.{chr}.HaplotypeCaller.vcf"
    log:        dir_out + "/{sample}/TRANSCRIPTOME/log/HaplotypeCaller/{chr}.HaplotypeCaller.log"
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/HaplotypeCaller/{chr}.HaplotypeCaller.bmk"
    params:
        ref=    ref_fa,
        chr=    "{chr}",
    threads: config['cores_HaplotypeCaller']
    container:'oras://community.wave.seqera.io/library/gatk4_samtools:3eeb2d3509b22f94'
    resources:
        mem_mb=32000,
        runtime=24*60
    shell:
        '''
        gatk HaplotypeCaller --native-pair-hmm-threads {threads} \
        --dont-use-soft-clipped-bases \
        -R {params.ref} --intervals {params.chr} -I {input.bam} \
        -O {output.vcf} &> {log}
        '''

rule HaplotypeCaller_merge:
    input:
        vcf=lambda wildcards: expand(
            dir_out + "/{sample}/TRANSCRIPTOME/HaplotypeCaller/{sample}.{chr}.HaplotypeCaller.vcf",
            chr=set_chr,sample=wildcards.sample)
    output:
        vcf=    dir_out + "/{sample}/TRANSCRIPTOME/Mutation/{sample}.HaplotypeCaller.vcf",
    log:        dir_out + "/{sample}/TRANSCRIPTOME/log/HaplotypeCaller_merge.log"
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/HaplotypeCaller_merge.bmk"
    params:
        filename_prefix=    dir_out + "/{sample}/TRANSCRIPTOME/HaplotypeCaller/{sample}.*.HaplotypeCaller.vcf",
        idx_prefix=         dir_out + "/{sample}/TRANSCRIPTOME/HaplotypeCaller/{sample}.*.HaplotypeCaller.vcf.idx",
        filename_list=      dir_out + "/{sample}/TRANSCRIPTOME/HaplotypeCaller/vcf.list",
        dir_HP=             dir_out + "/{sample}/TRANSCRIPTOME/HaplotypeCaller",
    threads: config['cores_HaplotypeCaller_merge']
    container:
        'oras://community.wave.seqera.io/library/gatk4_samtools:3eeb2d3509b22f94'
    resources:
        mem_mb=32000,
        runtime=24*60
    shell:
        '''
        ls {params.filename_prefix} > {params.filename_list}
        gatk MergeVcfs -I {params.filename_list} -O {output.vcf} &> {log}
        rm -rf {params.dir_HP}
        '''

rule RNAseqCNV:
    input:
        vcf=        dir_out + "/{sample}/TRANSCRIPTOME/Mutation/{sample}.HaplotypeCaller.vcf",
        counts=     dir_out + "/{sample}/TRANSCRIPTOME/HTSeq/{sample}.DUX4patched.HTSeq",
    output:
        cnv=    directory(dir_out + "/{sample}/TRANSCRIPTOME/RNAseqCNV/{sample}"),
    log:        dir_out + "/{sample}/TRANSCRIPTOME/log/RNAseqCNV.log"
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/RNAseqCNV.bmk"
    params:
        config_file=    dir_out + "/{sample}/TRANSCRIPTOME/RNAseqCNV/config",
        outdir=         dir_out + "/{sample}/TRANSCRIPTOME/RNAseqCNV",
        count_dir=      dir_out + "/{sample}/TRANSCRIPTOME/HTSeq",
        snv_dir=        dir_out + "/{sample}/TRANSCRIPTOME/Mutation",
        meta_file=      dir_out + "/{sample}/TRANSCRIPTOME/RNAseqCNV/metadata",
        sample=         "{sample}",
        htseq_file=     "{sample}.DUX4patched.HTSeq",
        vcf_file=       "{sample}.HaplotypeCaller.vcf",
        script=         dir_script + "RNAseqCNV.R"
    threads: config['cores_RNAseqCNV']
    resources:
        mem_mb=16000,
        runtime=8*60
    container:
        'docker://honzik1/rnaseqcnv:0.0.4'
    shell:
        '''
        cat <(echo 'out_dir = "{params.outdir}"') <(echo 'count_dir = "{params.count_dir}"') <(echo 'snv_dir = "{params.snv_dir}"')  > {params.config_file}
        cat <(echo '{params.sample} {params.htseq_file} {params.vcf_file}') > {params.meta_file}
        Rscript {params.script} {params.config_file} {params.meta_file} &> {log}
        '''

rule cicero:
    input:
        bam=        dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam",
        bai=        dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.bam.bai",
        junctions=  dir_out + "/{sample}/TRANSCRIPTOME/RNApeg/{sample}.bam.junctions.tab.shifted.tab"
    output:
        fusions = dir_out + "/{sample}/TRANSCRIPTOME/cicero/CICERO_DATADIR/{sample}/{sample}.final_fusions.txt"
    params:
        genome="GRCh38_no_alt",
        ref= ref_cicero,
        out = dir_out + "/{sample}/TRANSCRIPTOME/cicero"
    threads: config[ 'cores_cicero']
    log:        dir_out + "/{sample}/TRANSCRIPTOME/log/cicero.log"
    benchmark:  dir_out + "/{sample}/TRANSCRIPTOME/log/cicero.bmk"
    resources:
        mem_mb=16000,
        runtime=48*60
    container:  
         'docker://ghcr.io/stjude/cicero:latest'
    shell:
        """
        Cicero.sh -n {threads} -b {input.bam} -g {params.genome} -r {params.ref} -j {input.junctions} -s 2 -c 10 -o {params.out}
        """

rule Done:
    input:
        HTSeq_count=    dir_out + "/{sample}/TRANSCRIPTOME/HTSeq/{sample}.DUX4patched.HTSeq",
        vcf=            dir_out + "/{sample}/TRANSCRIPTOME/Mutation/{sample}.HaplotypeCaller.vcf",
        RNApeg=         dir_out + "/{sample}/TRANSCRIPTOME/log/RNApeg.bmk",
        fusioncatcher=  dir_out + "/{sample}/TRANSCRIPTOME/log/FusionCatcher.bmk",
        RNAseqCNV=      dir_out + "/{sample}/TRANSCRIPTOME/log/RNAseqCNV.bmk",
        fastqc= dir_out + "/{sample}/TRANSCRIPTOME/log/fastqc.bmk",
        cicero=         dir_out + "/{sample}/TRANSCRIPTOME/log/cicero.bmk" 
    output:
        dir_out + "/{sample}/TRANSCRIPTOME/log/Done.txt"
    params:
        log_dir=dir_out + "/{sample}/TRANSCRIPTOME/log/"
    shell:
        '''
        touch {output}
        '''

