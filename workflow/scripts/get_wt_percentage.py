import pandas as pd

paf_file = snakemake.input.paf
CRISPR_pos = snakemake.params.CRISPR_pos
CRISPR_pos_offset = snakemake.params.CRISPR_pos_offset

out_file = snakemake.output.wt_percentage

TOTAL_COUNT = 0
WT_COUNT = 0


def parse_cs(start, cs):
    """Tally one read toward the WT/total counts.

    A read counts as wild type if it carries no insertion or deletion
    overlapping the CRISPR window. Substitutions (SNPs) are deliberately
    ignored, matching the published definition of "editing".

    This parser keeps its own historical reference-position accounting (a
    substitution advances the reference position by two). ``cs_utils`` is not
    used here on purpose: switching to its accounting would shift the
    ``ref_pos < region_end`` guard and change the WT percentage.
    """

    ref_pos = start
    read_pos = 0
    cur_flag = '='
    cur_insertion = []
    cur_deletion = []
    flags = ['=', '*', '-', '+']
    flag_seq = ''

    def record(flag, seq, pos):
        if flag == '-':
            cur_deletion.append((pos - len(seq) + 1, seq))
        elif flag == '+':
            cur_insertion.append((pos, seq))

    while read_pos < len(cs):
        char = cs[read_pos]
        if char in flags:
            record(cur_flag, flag_seq, ref_pos)
            cur_flag = char
            flag_seq = ''
        elif cur_flag == '=':
            ref_pos += 1
        elif cur_flag == '*':
            flag_seq += char
            ref_pos += 1
        elif cur_flag == '-':
            flag_seq += char
            ref_pos += 1
        elif cur_flag == '+':
            flag_seq += char
        read_pos += 1
    record(cur_flag, flag_seq, ref_pos)

    region_start = CRISPR_pos - CRISPR_pos_offset
    region_end = CRISPR_pos + CRISPR_pos_offset

    ## Keep only indels that overlap the CRISPR window
    cur_insertion = [(pos, seq) for pos, seq in cur_insertion
                     if pos <= region_end and pos + len(seq) >= region_start]
    cur_deletion = [(pos, seq) for pos, seq in cur_deletion
                    if pos <= region_end and pos + len(seq) >= region_start]

    if start > region_start or ref_pos < region_end:
        return

    global TOTAL_COUNT, WT_COUNT
    if not cur_insertion and not cur_deletion:
        WT_COUNT += 1
    TOTAL_COUNT += 1


def main():

    with open(paf_file, 'r') as f:
        for line in f:
            fields = line.split('\t')
            start = int(fields[7])
            cs = fields[-1].strip().replace('cs:Z:', '')

            parse_cs(start, cs)

    result_df = pd.DataFrame(
        [[snakemake.wildcards['comp_sample'], WT_COUNT, TOTAL_COUNT, round(WT_COUNT / TOTAL_COUNT * 100, 2)]],
        columns=['sample', 'WT_count', 'Total_count', 'WT_percentage']
    )
    result_df.to_csv(out_file, sep='\t', index=False)


if __name__ == '__main__':
    main()
