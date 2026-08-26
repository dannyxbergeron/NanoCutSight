from datetime import datetime
import json

import pandas as pd

from cs_utils import read_fasta

template_file = snakemake.params.template
length_file = snakemake.input.length_graph
quality_file = snakemake.input.quality_graph
coverage_file = snakemake.input.coverage
seq_file = snakemake.input.ref_seq
wt_file = snakemake.input.get('wt_percentage', None)
if isinstance(wt_file, list):
    wt_file = wt_file[0] if wt_file else None
mutation_file = snakemake.input.mutations_narrowed

output_file = snakemake.output.report

GRNA_cutpos = snakemake.params.CRISPR_pos
SAMPLE_NAME = snakemake.wildcards.sample

def get_content(file_path):
    with open(file_path, 'r') as file:
        content = file.read()
    return content

def create_wtData(file):
    wt_data = pd.read_csv(file, sep='\t')
    wt_data['Mutant_percentage'] = round(100 - wt_data['WT_percentage'], 2)
    row_dict = wt_data.iloc[0].to_dict()
    wt_data_json = json.dumps(row_dict, indent=2)
    wt_data_string = f"const wtData = {wt_data_json};"
    return wt_data_string

def create_modificationData(file):
    df = pd.read_csv(file, sep='\t')

    min_pos = df['pos'].min()

    max_pos = df['pos'].max()
    for pos, dels in zip(df['pos'], df['Deletions_%_filtered']):
        if pd.isna(dels):
            continue

        for del_ in dels.split(','):
            seq, perc = del_.split(':')
            max_pos = max(max_pos, pos + len(seq))

    # Replace NaN with empty strings for JSON serialization
    df['Insertions_%_filtered'] = df['Insertions_%_filtered'].fillna('')
    df['Deletions_%_filtered'] = df['Deletions_%_filtered'].fillna('')

    modifications_data = df[['pos', 'cov', 'Insertions_%_filtered', 'Deletions_%_filtered']].to_dict(orient='records')
    modifications_data_json = json.dumps(modifications_data, indent=2)
    modifications_data_string = f"const modificationsData = {modifications_data_json};"
    return min_pos, max_pos, modifications_data_string


def main():

    html_content = get_content(template_file)

    length_graph = get_content(length_file)
    quality_graph = get_content(quality_file)
    coverage_graph = get_content(coverage_file)

    seq = read_fasta(seq_file).upper()

    if wt_file:
        wt_data_string = create_wtData(wt_file)
    else:
        wt_data_string = "const wtData = null;"

    min_pos, max_pos, modification_data_string = create_modificationData(mutation_file)

    start_extent = max(5, GRNA_cutpos - min_pos) + 5
    end_extent = max(5, max_pos - GRNA_cutpos) + 5
    seq = seq[GRNA_cutpos - start_extent:GRNA_cutpos + end_extent]
    nt_extend = start_extent
    sequence_data_string = f"""
        const GRNA_CUT_POS = {GRNA_cutpos};
        const REFERENCE_SEQUENCE = '{seq}';
        const NT_EXTEND = {nt_extend};"""

    ### Fill the html file
    html_content = html_content.replace("<!-- Length graph -->", length_graph)
    html_content = html_content.replace("<!-- Quality graph -->", quality_graph)
    html_content = html_content.replace("<!-- Coverage graph -->", coverage_graph)
    html_content = html_content.replace("<!-- Sample_name -->", snakemake.wildcards.sample)
    ## Get the current date in YYYY-MM-DD format
    current_date = datetime.now().strftime("%Y-%m-%d")
    html_content = html_content.replace("<!-- Date -->", current_date)

    html_content = html_content.replace("{{wtData}}", wt_data_string)
    html_content = html_content.replace("{{modificationsData}}", modification_data_string)
    html_content = html_content.replace("{{sequenceData}}", sequence_data_string)

    with open(output_file, 'w') as file:
        file.write(html_content)



if __name__ == "__main__":
    main()
