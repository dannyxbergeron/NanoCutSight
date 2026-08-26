from collections import defaultdict

import pandas as pd

from cs_utils import iterate_cs_tags

paf_file = snakemake.input.paf
out_file = snakemake.output.mutations


def create_matrices(seq_size):
    """Per-position base counts plus per-position insertion/deletion counters."""
    matrix = [{'A': 0, 'T': 0, 'C': 0, 'G': 0, '-': 0} for _ in range(seq_size)]
    insertion_mat = [defaultdict(int) for _ in range(seq_size)]
    deletion_mat = [defaultdict(int) for _ in range(seq_size)]
    return matrix, insertion_mat, deletion_mat


def main():

    # Reference length comes from the first PAF record (target length, col 7).
    with open(paf_file, 'r') as f:
        first_line = f.readline()
    seq_size = int(first_line.split('\t')[6])

    matrix, insertion_mat, deletion_mat = create_matrices(seq_size)

    with open(paf_file, 'r') as f:
        for line in f:
            fields = line.split('\t')
            start = int(fields[7])
            cs = fields[-1].strip().replace('cs:Z:', '')

            for flag, pos, val in iterate_cs_tags(start, cs):
                if flag == 'match' or flag == 'sub':
                    matrix[pos][val] += 1
                elif flag == 'del':
                    for p in range(pos, pos + len(val)):
                        matrix[p]['-'] += 1
                    deletion_mat[pos][val] += 1
                elif flag == 'ins':
                    insertion_mat[pos][val] += 1

    master_list = []
    for i in range(len(matrix)):
        a = matrix[i]['A']
        t = matrix[i]['T']
        c = matrix[i]['C']
        g = matrix[i]['G']
        dash = matrix[i]['-']

        insertions = [f'{key}:{value}' for key, value in insertion_mat[i].items()]
        deletions = [f'{key}:{value}' for key, value in deletion_mat[i].items()]

        master_list.append([a, t, c, g, dash, ','.join(insertions), ','.join(deletions)])

    columns = ['A', 'T', 'C', 'G', '-', 'Insertions', 'Deletions']
    master_df = pd.DataFrame(master_list, columns=columns)
    master_df['cov'] = master_df['A'] + master_df['T'] + master_df['C'] + master_df['G'] + master_df['-']

    ## Get the % for everything
    def get_percent(x, cov):
        if cov == 0 or x == 0 or x == '':
            return 0
        return round(int(x) / cov * 100, 2)

    def get_percent_list(string, cov):
        if string == '':
            return ''
        string_list = []
        for pair in string.split(','):
            seq, count = pair.split(':')
            percent = round(int(count) / int(cov) * 100, 2)
            string_list.append(f'{seq}:{percent}')
        return ','.join(string_list)

    percent_list = []
    for a, t, c, g, dash, ins, dele, cov in master_df.values:
        percent_list.append([
            get_percent(a, cov),
            get_percent(t, cov),
            get_percent(c, cov),
            get_percent(g, cov),
            get_percent(dash, cov),
            get_percent_list(ins, cov),
            get_percent_list(dele, cov),
        ])
    percent_df = pd.DataFrame(percent_list, columns=columns)

    for col in columns:
        master_df[f'{col}_%'] = percent_df[col]

    master_df = master_df.reset_index()
    master_df.rename(columns={'index': 'pos'}, inplace=True)
    master_df['pos'] = master_df['pos'] + 1
    master_df.to_csv(out_file, index=False, sep='\t')


if __name__ == '__main__':
    main()
