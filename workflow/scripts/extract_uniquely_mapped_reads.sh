#!/bin/env bash

# -----------------------------------------------------------------------------
# Description: Extract uniquely mapped reads from a bam.
# -----------------------------------------------------------------------------

# Redirect stderr
### Does not work for some reasons...
# exec 2>> "${snakemake_log[0]}"

# Inputs
input_bam="${snakemake_input[bam]}"
output_bam="${snakemake_output[bam]}"

# Temporary files to store read ids
uniq_read_ids=$(mktemp)
trap "rm -f $uniq_read_ids" EXIT

# Select mapped reads and get unique read ids
samtools view -F 4 "$input_bam" \
    | cut -f 1 \
    | sort \
    | uniq -c \
    | awk '$1==1 {print $2}' \
    > "$uniq_read_ids"

# Sort and index uniquely mapped reads
samtools view -h -N "$uniq_read_ids" "$input_bam" \
    | samtools sort -o "$output_bam" \
    && samtools index "$output_bam"
