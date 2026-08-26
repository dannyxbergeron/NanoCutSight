from collections import defaultdict

import pandas as pd

from cs_utils import read_fasta

ref_seq = snakemake.input.ref_seq
file = snakemake.input.mutations
out_file_narrowed = snakemake.output.mutations_narrowed

THRESHOLD = snakemake.params.percent_threshold
COV_THRESHOLD = snakemake.params.coverage_threshold
IDENTITY_THRESHOLD = snakemake.params.base_identity_threshold

CRISPR_pos = snakemake.params.CRISPR_pos
CRISPR_pos_offset = snakemake.params.CRISPR_pos_offset


def main():

    ref = read_fasta(ref_seq, prepend_dash=True)
    df = pd.read_csv(file, sep='\t')
    df = df[df['cov'] > COV_THRESHOLD]
    cov_df = dict(zip(df['pos'], df['cov']))

    to_keep_base = []
    to_keep_ins = []
    to_keep_del = []
    ins_dict = defaultdict(list)
    del_dict = defaultdict(list)
    for i, row in df.iterrows():
        pos = row['pos']
        ref_base = ref[pos].upper()
        base_percent = row[f'{ref_base}_%']
        if base_percent < IDENTITY_THRESHOLD:
            to_keep_base.append(pos)

        ins_percent = row['Insertions_%']
        if not pd.isna(ins_percent):
            pairs = ins_percent.split(',')
            for pair in pairs:
                seq, percent = pair.split(':')
                percent = float(percent)
                if percent >= THRESHOLD:
                    ins_dict[pos].append((seq, percent))
                    to_keep_ins.append(pos)

        del_percent = row['Deletions_%']
        if not pd.isna(del_percent):
            pairs = del_percent.split(',')
            for pair in pairs:
                seq, percent = pair.split(':')
                percent = float(percent)
                if percent >= THRESHOLD:
                    del_dict[pos].append((seq, percent))
                    to_keep_del.append(pos)

    ## Create a base dataframe
    base_df = df[[
        'pos', 'cov', 'A_%', 'T_%', 'C_%', 'G_%', '-_%']
    ]
    base_df = base_df.loc[df.pos.isin(to_keep_base)]
    base_df['ref'] = base_df.pos.map(lambda x: ref[x].upper())

    ## Create an insertion dataframe
    ins_df = df[[
        'pos'
    ]]
    ins_df = ins_df.loc[df.pos.isin(to_keep_ins)]
    for k, pairs in ins_dict.items():
        tmp_list = []
        for pair in pairs:
            tmp_list.append(f'{pair[0]}:{pair[1]}')
        ins_df.loc[ins_df.pos == k, 'Insertions_%_filtered'] = ','.join(tmp_list)

    ## Create a deletion dataframe
    del_df = df[[
        'pos',
    ]]
    del_df = del_df.loc[df.pos.isin(to_keep_del)]
    for k, pairs in del_dict.items():
        tmp_list = []
        for pair in pairs:
            tmp_list.append(f'{pair[0]}:{pair[1]}')
        del_df.loc[del_df.pos == k, 'Deletions_%_filtered'] = ','.join(tmp_list)

    master_df = pd.merge(base_df, ins_df, on='pos', how='outer')
    master_df = pd.merge(master_df, del_df, on='pos', how='outer')
    master_df['cov'] = master_df.pos.map(cov_df)
    master_df.sort_values('pos', inplace=True)
    master_df = master_df[[
        'pos', 'cov', 'ref', 'A_%', 'T_%', 'C_%', 'G_%', '-_%', 'Insertions_%_filtered', 'Deletions_%_filtered'
    ]]

    ## Create a narrowed down version
    pos_upstream = CRISPR_pos - CRISPR_pos_offset
    pos_downstream = CRISPR_pos + CRISPR_pos_offset
    master_df['keep'] = False
    for i in master_df.index:
        pos = master_df.at[i, 'pos']
        ins = master_df.at[i, 'Insertions_%_filtered']
        dels = master_df.at[i, 'Deletions_%_filtered']

        if pd.isna(ins) and pd.isna(dels):
            continue
        elif pos >= pos_upstream and pos <= pos_downstream:
            master_df.at[i, 'keep'] = True
        elif not pd.isna(dels):
            for pair in dels.split(','):
                seq, percent = pair.split(':')
                len_seq = len(seq)
                if pos <= pos_upstream and pos + len_seq >= pos_upstream:
                    master_df.at[i, 'keep'] = True

    master_df = master_df[master_df.keep]
    master_df.to_csv(out_file_narrowed, sep='\t', index=False)



if __name__ == "__main__":
    main()
