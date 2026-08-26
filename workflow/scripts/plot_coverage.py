import pandas as pd
import matplotlib.pyplot as plt

plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams.update({'font.size': 12})

CRISPR_pos = snakemake.params.CRISPR_pos

file = snakemake.input.coverage
output = snakemake.output.plot


def histogram(df):
    # Plotting
    plt.figure(figsize=(14, 6))
    plt.bar(df['pos'], df['cov'], color='#bcbddc', width=1)

    # Customize x-axis to show every 50 positions starting from 0
    plt.xticks(ticks=range(0, len(df['pos']), 50), labels=range(0, len(df['pos']), 50))

    plt.xlabel('Position')
    plt.ylabel('Coverage')
    plt.title(f'Coverage Distribution - {snakemake.wildcards.sample}')
    plt.grid(True)
    plt.grid(alpha=0.5)

    plt.axvline(x=CRISPR_pos, color='red', linestyle='-', label='CRISPR Position')
    plt.text(CRISPR_pos + 10, max(df['cov']), f'CRISPR Position: {CRISPR_pos}', color='red')

    plt.savefig(output, format='svg')


def main():
    df = pd.read_csv(file, sep="\t", names=['name', 'pos', 'cov'])
    histogram(df)


if __name__ == "__main__":
    main()
