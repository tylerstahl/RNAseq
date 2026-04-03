rule multiqc:
    input:
        fastp_json= expand(dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}.json", sample=SAMPLES),
        fastp_html= expand(dir_out + "/{sample}/TRANSCRIPTOME/fastp/{sample}.html", sample=SAMPLES),
        star_logs= expand(dir_out + "/{sample}/TRANSCRIPTOME/star/Log.final.out", sample=SAMPLES),
        htseq= expand(dir_out + "/{sample}/TRANSCRIPTOME/HTSeq/{sample}.HTSeq", sample=SAMPLES),
        markdup_metrics= expand(dir_out + "/{sample}/TRANSCRIPTOME/bam/{sample}.MarkDup.metrics.txt", sample=SAMPLES),
        multiqc_config= multiqc_config,
        dir= dir_out 
    output:
        report= dir_out + "/multiqc_report.html"
    threads: 2
    resources:
        mem_mb=4000,
        runtime=30
    container: "quay.io/biocontainers/multiqc:1.29--pyhdfd78af_0"
    shell:
        """
        multiqc -m fastqc -m fastp -m star -m htseq -c {input.multiqc_config} {input.dir_out}
        """
