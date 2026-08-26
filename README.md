# NanoCutSight

A Snakemake pipeline for validating CRISPR editing with Oxford Nanopore long reads, developed for the **RNomics platform** at the **Université de Sherbrooke**.

The pipeline takes Oxford Nanopore demultiplexed FASTQ of CRISPR-edited amplicons together with wild-type (WT) controls, aligns each sample against its expected reference sequence, and quantifies editing efficiency and the resulting mutation profile. For every sample it reports the **wild-type percentage** (the fraction of reads carrying no indel near the CRISPR cut site) and a detailed table of **indels and substitutions** around the cut site, summarized in an interactive per-sample HTML report.

---

## Pipeline overview

The workflow is built from six Snakemake rule modules, included by `workflow/Snakefile` in this order:

| # | Module | Role |
|---|--------|------|
| 1 | `common.smk` | Loads the config files, sample/comparison tables, wildcard constraints, helper functions, and defines the final list of outputs |
| 2 | `preprocess.smk` | Merges FASTQ per barcode, trims and length/quality-filters reads with `seqkit`, clones and builds **restrander**, then strand-corrects the cDNA reads |
| 3 | `alignement.smk` | First minimap2 pass: `-x splice` alignment → sorted/indexed BAM → uniquely-mapped reads → per-base coverage |
| 4 | `stats.smk` | Post-trim length and quality plots, coverage plots |
| 5 | `modifications.smk` | Second minimap2 pass: `-x map-ont --cs=long` → PAF with base-level `cs` tags → mutation matrix, mutation filtering by coverage/identity/proximity, WT percentage |
| 6 | `report.smk` | Assembles the per-sample HTML report (Bootstrap + DataTables) with embedded plots, mutations table, and WT-vs-mutant percentage, written to `results/Reports/{project}/` |

A key design choice is the **two separate minimap2 passes**. The splice-aware pass (`-x splice`) produces the BAM used for coverage and unique-read extraction, while a second pass (`-x map-ont --cs=long`) emits a PAF carrying base-level `cs` tags that drive mutation calling and WT percentage. **Restrander** is run first so that cDNA reads are correctly oriented and strand-corrected before either alignment.

```text
FASTQ (per barcode)
   │
   ├── merge                         (concatenate all fastq.gz in the barcode folder)
   ├── trim + length/quality filter  (seqkit)
   ├── restrander                    (orient + strand-correct cDNA reads)
   │
   ├── minimap2 -x splice  ──► sorted BAM ──► unique reads ──► samtools depth ──► coverage plots
   │
   └── minimap2 -x map-ont --cs=long ──► PAF (cs tags)
                                          ├── mutation matrix + filtered mutation report
                                          └── WT percentage (indels near cut site)
   │
   └── per-sample HTML report  ──►  results/Reports/{project}/{sample}_report.html
```

---

## Requirements and installation

**(a) Conda.** Miniconda/conda must be installed (<https://docs.conda.io/en/latest/miniconda.html>). All other dependencies are created automatically as isolated per-rule conda environments.

**(b) Snakemake runner environment.** The pipeline targets **Snakemake 7.x**. Create and activate a Snakemake environment once:

```bash
conda create -c conda-forge -c bioconda -n snakemake snakemake
conda activate snakemake
```

The author runs it with an environment named `snakemake7.24`; any equivalent Snakemake 7.x environment works.

**(c) Host build tools for restrander.** On first run, the pipeline clones and compiles [restrander](https://github.com/jakob-schuster/restrander), which requires on the host:

- `git`
- a C++17 compiler (`g++` / `build-essential` on Debian/Ubuntu)
- zlib development headers (`zlib1g-dev` on Debian/Ubuntu)

**(d) First-run network access.** The first run needs to reach the conda channels (conda-forge / bioconda) to build the environments, and `github.com` to clone restrander.

**(e) Per-rule environments.** Environments are defined in `workflow/envs/` and are created automatically under `~/.snakemake/conda` via **mamba** on first run. There are exactly three:

| Environment | Tools (pinned versions) |
|-------------|-------------------------|
| `python.yaml` | matplotlib 3.6.2, numpy 1.23.4, pandas 1.5.1, seaborn 0.12.1, pysam 0.21.0 |
| `seqkit.yaml` | seqkit 2.4.0 |
| `minimap2.yaml` | minimap2 2.26, mappy 2.26, samtools 1.15 |

---

## Inputs

**Demultiplexed FASTQ** — place reads under one folder per barcode, matching the `barcode` column of `config/units.tsv`. The pipeline concatenates **every** `*.fastq.gz` found in the folder:

```text
workflow/data/demux/{barcode}/*.fastq.gz
```

**Reference sequences** — single-record FASTA files, one per expected sequence, with the header exactly `>reference`:

```text
workflow/data/expected_seq/{name}.fa
```

```text
>reference
ACGTACGT...
```

Both `workflow/data/` and `workflow/results/` are gitignored; nothing there is version-controlled, including the reference `.fa` files in `workflow/data/expected_seq/`. A fresh clone therefore contains no sequencing data and no reference sequences; both must be added manually.

---

## Configuration

### `config/config.yaml` — thresholds

| Parameter | Value | Description |
|-----------|-------|-------------|
| `min_length` | `200` | Minimum read length kept after trimming |
| `max_length_offset` | `1.20` | Multiplier on `exp_length`; reads longer than `exp_length × 1.20` are truncated |
| `trim_length` | `20` | Bases trimmed from each end of every read |
| `min_quality` | `13` | Minimum mean per-read Phred quality to keep a read |
| `coverage_threshold` | `100` | Minimum coverage (×) required to call a mutation |
| `CRISPR_pos_offset` | `10` | Half-window (bp) around the CRISPR cut site used for mutation calling |
| `percent_threshold` | `1` | Minimum fraction of reads (%) supporting a mutation for it to be called |
| `base_identity_threshold` | `95` | Minimum base identity (%); variants below this threshold are treated as true mutations rather than SNP sequencing errors |

### `config/units.tsv` — sample definitions

Columns: `barcode | name | exp_length | CRISPR_pos | exp_seq | project`

| barcode | name | exp_length | CRISPR_pos | exp_seq | project |
|---------|------|-----------|-----------|---------|---------|
| barcode91 | HCT116_WT | 824 | 176 | data/expected_seq/trim28.fa | Boisvert |
| barcode92 | HCT116_KoTRIM28 | 824 | 176 | data/expected_seq/trim28.fa | Boisvert |

- `name` and `barcode` flow through the pipeline as Snakemake wildcards.
- `CRISPR_pos` is the 1-based cut-site coordinate on the reference. For SpCas9, the blunt cut occurs between the 3rd and 4th nucleotide upstream of the NGG PAM.
- `exp_seq` is the path (relative to `workflow/`) to the sample's reference FASTA.
- `project` groups samples into result folders; reports are written under `results/Reports/{project}/`.

### `config/comparisons.tsv` — CRISPR vs WT pairings

Columns: `sample | ctrl`

| sample | ctrl |
|--------|------|
| HCT116_KoTRIM28 | HCT116_WT |
| wt-1 | wt-1 |

Each CRISPR-edited `sample` is paired with its wild-type `ctrl`. A **WT sample is mapped to itself** as its own control (e.g. `wt-1 → wt-1`), so every sample produces a WT-percentage output.

---

## Running

All commands are run from the `workflow/` directory.

```bash
conda activate snakemake7.24   # or whatever you named your Snakemake environment
cd workflow

# Full run
snakemake --profile ../profile_local/

# Dry run (list jobs without executing)
snakemake --profile ../profile_local/ -n
```

The bundled profile (`profile_local/config.yaml`) sets `use-conda: True`, `conda-frontend: mamba`, and **`cores: 1`**. On a workstation, raise the core count by editing `profile_local/config.yaml`. Note that the **first run is slow**: mamba builds all three conda environments and restrander is cloned and compiled from source.

---

## Outputs

The pipeline produces one self-contained HTML report per sample, organized by project:

```text
workflow/results/Reports/{project}/{sample}_report.html
```

**`{sample}_report.html`** — a self-contained per-sample report built with Bootstrap and DataTables. It embeds the trimmed length and quality distributions, the coverage plot, the WT-vs-mutant percentage, and a horizontally scrollable mutations table. It loads jQuery, Bootstrap, DataTables, and D3 from CDNs, so the **first time you open it, an internet connection is required**.

All intermediate files (alignments, coverage, mutation tables, etc.) are written under `workflow/data/`; `workflow/results/` contains only the reports.

---

## License

Copyright © 2025 Danny Bergeron. This project is distributed under the **GNU General Public License v3** (or, at your option, any later version). See [LICENSE.md](LICENSE.md) for the full text.

---

## Citation

If you use this pipeline, please cite it using [CITATION.cff](CITATION.cff). The work relies on the following key tools:

- **Snakemake** — Köster, J., & Rahmann, S. (2012). Snakemake—a scalable bioinformatics workflow engine. *Bioinformatics*, 28(19), 2520–2522. <https://doi.org/10.1093/bioinformatics/bts480>
- **minimap2** — Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18), 3094–3100. <https://doi.org/10.1093/bioinformatics/bty191>
- **SAMtools** — Li, H., Handsaker, B., Wysoker, A., Fennell, T., Ruan, J., Homer, N., Marth, G., Abecasis, G., Durbin, R., & 1000 Genome Project Data Processing Subgroup. (2009). The Sequence Alignment/Map format and SAMtools. *Bioinformatics*, 25(16), 2078–2079. <https://doi.org/10.1093/bioinformatics/btp352>
- **SeqKit** — Shen, W., Le, S., Li, Y., & Hu, F. (2016). SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation. *PLOS ONE*, 11(10), e0163962. <https://doi.org/10.1371/journal.pone.0163962>
- **restrander** — Schuster, J. *Restrander*. <https://github.com/jakob-schuster/restrander>

---

## Contact

**Danny Bergeron** — <danny.bergeron@usherbrooke.ca>
RNomics platform, Université de Sherbrooke
