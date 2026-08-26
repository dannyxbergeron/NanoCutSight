#############################
## Import libraries
#############################
import pandas as pd

## Load the config file
configfile: "../config/config.yaml"

### Load samples file
sample_df = pd.read_csv(config['units'], sep='\t')

### Load the comparison file
comparison_df = pd.read_csv(config['comparisons'], sep='\t')
comparison_samples = comparison_df['sample'].values

samples = sample_df['name'].values
name_barcode_dict = dict(zip(sample_df['name'], sample_df.barcode))

### Get all the barcoes
barcodes = sample_df['barcode'].values

### Get CRISPR_pos dict
CRISPR_pos_dict = dict(zip(sample_df['name'], sample_df.CRISPR_pos))


##### Wildcard constraints #####
wildcard_constraints:
    sample = '|'.join(samples),
    barcode = '|'.join(barcodes),
    comp_sample = '|'.join(comparison_samples),
    project = '|'.join(sample_df['project'].unique())


#############################
## Final output
#############################
def get_final_output():
    """The only deliverables are the per-sample HTML reports. Every upstream
    intermediate (merged/trimmed FASTQ, restrander, alignments, coverage,
    mutation tables, WT percentage) is derived automatically by Snakemake
    from these targets."""
    final_output = []
    for sample, project in sample_df[['name', 'project']].values:
        final_output.append(f'results/Reports/{project}/{sample}_report.html')
    return final_output




#############################
## Input functions
#############################
def get_fastq_parts(wildcards):
    # Get the barcode associated with the sample
    files = os.listdir(f'data/demux/{wildcards.barcode}'.replace(' ', ''))
    files = [f'data/demux/{wildcards.barcode}/{x}'.replace(' ', '') for x in files]
    return files

def get_fastq(wildcards):
    # Get the barcode associated with the sample
    barcode = name_barcode_dict[wildcards.sample]
    file = f'data/demux/{barcode}/merged.fastq.gz'.replace(' ', '')
    return file

def get_max_length(sample):
    tmp = sample_df.loc[sample_df.name == sample].reset_index(drop=True)
    exp_length = tmp.at[0, 'exp_length']
    max_length = int(exp_length * config['max_length_offset'])
    return max_length

def get_ref_seq(wildcards):
    sample_dict = dict(zip(sample_df['name'], zip(sample_df['exp_seq'])))
    ref_fa = f'{sample_dict[wildcards.sample][0]}'.replace(' ', '')
    return ref_fa

def get_CRISPR_pos(wildcards):
    return CRISPR_pos_dict[wildcards.sample]

## Comparisons between samples and controls
def get_comp_sample_CRISPR_pos(wildcards):
          return CRISPR_pos_dict[wildcards.comp_sample]
