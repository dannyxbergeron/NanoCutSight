import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from pysam import FastxFile

plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams.update({'font.size': 12})

fq_path = snakemake.input.fq
sample_name = snakemake.wildcards.sample


def plot_quality_and_length(df):

    # Get the mean and median quality
    mean_quality = df['mean_quality'].mean()
    median_quality = df['mean_quality'].median()

    # Plot quality
    fig, ax = plt.subplots(figsize=(6,4))
    ax.set_ylabel('Count')
    ax.set_xlabel('Quality')
    sns.histplot(data=df,
                 x='mean_quality',
                 hue='barcode',
                 ax=ax,
                 color='#bcbddc')
    plt.title(f'Mean: {mean_quality:.1f}, Median: {median_quality:.1f}')
    ax.get_legend().remove()
    plt.grid(True)
    plt.grid(alpha=0.5)
    plt.tight_layout()
    plt.savefig(snakemake.output.quality_graph, format='svg')
    plt.close()

    # Get the mean, median and max length
    mean_length = df['length'].mean()
    median_length = df['length'].median()
    max_length = df['length'].max()

    # Plot length
    fig, ax = plt.subplots(figsize=(6,4))
    sns.histplot(data=df,
                 x='length',
                 hue='barcode',
                 bins=200,
                 color='red',
                 ax=ax)
    ax.set_ylabel('Count')
    ax.set_xlabel('Read length / base')
    plt.title(f'Mean: {int(mean_length)}, Median: {int(median_length)}, Max: {max_length}')
    ax.get_legend().remove()
    plt.grid(True)
    plt.grid(alpha=0.5)
    plt.tight_layout()
    plt.savefig(snakemake.output.length_graph, format='svg')
    plt.close()


def main():
    # open the file and iterate through its records
    master_list = []
    with FastxFile(fq_path) as fq:
        for rec in fq:
            # ONT calculation for "mean Q score"
            quals = np.fromiter(
                (ord(x) - 33 for x in rec.quality),
                dtype=int, count=len(rec.quality))
            mean_p = np.mean(np.power(10, quals/-10))
            master_list.append([-10*np.log10(mean_p), len(quals), sample_name])

    master_df = pd.DataFrame(master_list, columns=['mean_quality', 'length', 'barcode'])
    master_df = master_df.sort_values(by=['length'], ascending=False)

    plot_quality_and_length(master_df)



if __name__ == '__main__':
    main()



