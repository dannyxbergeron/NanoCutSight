###############################################
# Mapping of the reads to the reference genome
###############################################
rule minimap2:
    input:
        merged_fastq = "data/restrander_merged/{sample}.fastq",
        ref_seq = get_ref_seq,
    output:
        bam = 'data/minimap2/{sample}_sorted.bam',
        bai = 'data/minimap2/{sample}_sorted.bam.csi',
    log:
        "logs/minimap2/{sample}.log",
    threads:
        12
    conda:
        "../envs/minimap2.yaml"
    shell:
        "minimap2 "
        "-a "
        "-x splice "
        "-t {threads} "
        "{input.ref_seq} "
        "{input.merged_fastq} "
        "2> {log} "
        "| samtools sort -o {output.bam} --write-index - "


rule extract_uniquely_mapped_reads:
    input:
        bam = 'data/minimap2/{sample}_sorted.bam',
    output:
        bam = "data/minimap2/{sample}_sorted_uniq.bam",
        bai = "data/minimap2/{sample}_sorted_uniq.bam.bai",
    log:
        "logs/extract_uniquely_mapped_reads/{sample}.log",
    conda:
        "../envs/minimap2.yaml"
    script:
        "../scripts/extract_uniquely_mapped_reads.sh"
