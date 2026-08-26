############################################################
# Stats
############################################################
rule quality_and_length_stats_after_trimming:
    input:
        fq = 'data/trimmed/{sample}.fastq',
        units = config['units']
    output:
        length_graph = 'data/demux_stats/{sample}/trimmed_length.svg',
        quality_graph = 'data/demux_stats/{sample}/trimmed_quality.svg',
    log:
        "logs/quality_and_length_stats_after_trimming/{sample}/stats.log"
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/quality_and_length_stats.py"


############################################################
# Stats for base coverage
############################################################
rule get_coverage:
    input:
        bam = "data/minimap2/{sample}_sorted_uniq.bam",
    output:
        coverage = 'data/minimap2/coverage/{sample}_coverage.txt'
    conda:
        "../envs/minimap2.yaml"
    shell:
        "samtools depth -a {input.bam} > {output.coverage}"

rule plot_coverage:
    input:
        coverage = 'data/minimap2/coverage/{sample}_coverage.txt',
    output:
        plot = 'data/minimap2/coverage/{sample}_coverage.svg',
    params:
        CRISPR_pos = get_CRISPR_pos,
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/plot_coverage.py"
