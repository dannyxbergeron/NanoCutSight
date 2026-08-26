def get_wt_percentage_input(wildcards):
    if wildcards.sample in comparison_samples:
        return 'data/wt_percentage/{sample}_wt_percentage.tsv'.replace('{sample}', wildcards.sample)
    return []

rule make_final_report:
    input:
        ref_seq = get_ref_seq,
        wt_percentage = get_wt_percentage_input,
        length_graph = 'data/demux_stats/{sample}/trimmed_length.svg',
        quality_graph = 'data/demux_stats/{sample}/trimmed_quality.svg',
        coverage = 'data/minimap2/coverage/{sample}_coverage.svg',
        mutations_narrowed = 'data/mutations/report_narrowed/{sample}_mutations_report.tsv'
    output:
        report = 'results/Reports/{project}/{sample}_report.html'
    params:
        template = 'scripts/template.html',
        CRISPR_pos = get_CRISPR_pos,
    script:
        '../scripts/create_report.py'

