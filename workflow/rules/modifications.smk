rule minimap_base_stats:
    input:
        merged_fastq = "data/restrander_merged/{sample}.fastq",
        ref_seq = get_ref_seq,
    output:
        paf = 'data/base_stats/alignement/{sample}/aln.paf'
    threads:
        2
    conda:
        "../envs/minimap2.yaml"
    shell:
        "minimap2 "
        "-x map-ont "
        "--cs=long "
        "-t 2 "
        "{input.ref_seq} "
        "{input.merged_fastq} "
        "> {output.paf}"


rule get_mutations:
    input:
        paf = 'data/base_stats/alignement/{sample}/aln.paf',
    output:
        mutations = 'data/mutations/{sample}_mutations.tsv'
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/get_mutations.py"


rule extract_mutations:
    input:
        mutations = 'data/mutations/{sample}_mutations.tsv',
        ref_seq = get_ref_seq,
    output:
        mutations_narrowed = 'data/mutations/report_narrowed/{sample}_mutations_report.tsv'
    params:
        coverage_threshold = config['coverage_threshold'],
        percent_threshold = config['percent_threshold'],
        base_identity_threshold = config['base_identity_threshold'],
        CRISPR_pos = get_CRISPR_pos,
        CRISPR_pos_offset = config['CRISPR_pos_offset']
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/extract_mutations.py"


##################################################
## Getting the % of wt
##################################################
rule get_wt_percentage:
    input:
        paf = 'data/base_stats/alignement/{comp_sample}/aln.paf',
    params:
        CRISPR_pos = get_comp_sample_CRISPR_pos,
        CRISPR_pos_offset = config['CRISPR_pos_offset']
    output:
        wt_percentage = 'data/wt_percentage/{comp_sample}_wt_percentage.tsv'
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/get_wt_percentage.py"
