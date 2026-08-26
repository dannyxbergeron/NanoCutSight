###############################################
# Installation of packages
###############################################
rule install_restrander:
    output:
        "scripts/third_party/restrander/restrander"
    params:
        link = 'https://github.com/jakob-schuster/restrander.git',
        version = 'v1.1.3',  # Pinned release for reproducibility (== upstream HEAD at time of pinning)
        base_dir = 'scripts/third_party',
        restrander_dir = 'restrander'
    shell:
        "mkdir -p {params.base_dir} "
        "&& cd {params.base_dir} "
        "&& git clone --branch {params.version} {params.link} "
        "&& cd {params.restrander_dir} "
        "&& make"


############################################################
# Preprocessing
############################################################
rule merge_fastq_files:
    input:
        fastq_parts = get_fastq_parts,
    output:
        fq = 'data/demux/{barcode}/merged.fastq.gz'
    log:
        "logs/quality_and_length_stats/{barcode}/stats.log"
    shell:
        "cat {input.fastq_parts} > {output.fq}"


rule trim_and_filter:
    input:
        fq = get_fastq,
        units = config['units']
    output:
        trimmed_fq = 'data/trimmed/{sample}.fastq',
    params:
        trim_length = config['trim_length'],
        max_length = lambda wildcards: get_max_length(wildcards.sample),
        min_length = config['min_length'],
        min_quality = config['min_quality'],
    log:
        "logs/trim_and_filter/{sample}.log"
    threads:
        4
    conda:
        "../envs/seqkit.yaml"
    shell:
        "seqkit subseq "
        "-j {threads} "
        "-r {params.trim_length}:-{params.trim_length} {input.fq} "
        "| seqkit subseq "
        "-j {threads} "
        "-r 1:{params.max_length} "
        "| seqkit seq "
        "-j {threads} "
        "-m {params.min_length} "
        "-Q {params.min_quality} "
        "-g "
        "> {output.trimmed_fq}"


rule restrander:
    input:
        fastq = 'data/trimmed/{sample}.fastq',
        restrander="scripts/third_party/restrander/restrander",
    output:
        restranded="data/restrander/{sample}_restranded.fastq",
        unknowns="data/restrander/{sample}_restranded-unknowns.fastq",
    log:
        "logs/restrander/{sample}.log",
    params:
        kit = "PCB111",
        restrander_dir = "scripts/third_party/restrander",
    shell:
        " {input.restrander} "
        " {input.fastq} "
        " {output.restranded} "
        " {params.restrander_dir}/config/{params.kit}.json"
        " 1> /dev/null"
        " 2> {log}"


rule merge_restrander:
    input:
        restranded="data/restrander/{sample}_restranded.fastq",
        unknowns="data/restrander/{sample}_restranded-unknowns.fastq",
    output:
        merged_fastq="data/restrander_merged/{sample}.fastq",
    shell:
        "cat {input.restranded} {input.unknowns} > {output.merged_fastq}"

