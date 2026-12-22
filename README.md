# **snoFlake**: snoRNA Functional Interaction Network Model

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="images/snoFlake_logo_white_transparent.png">
    <source media="(prefers-color-scheme: light)" srcset="images/snoFlake_logo_dark_transparent.png">
    <img alt="snoFlake logo" src="images/snoFlake_logo_dark_transparent.png" width="300">
  </picture>
</p>

A Snakemake pipeline that gathers interactions between box C/D snoRNAs and RNA-binding proteins (RBPs) from multiple sources and builds a snoRNA–RBP interaction network for analysis and visualization in Cytoscape.

> **Note:** snoFlake is currently designed for and tested with human data (GRCh38), but it can be extended to other organisms if the required [input data](#input-data) are available.

**Author:** [Kristina Sungeun Song](mailto:kristina.song@usherbrooke.ca)

---

## Table of Contents

- [Overview](#overview)
- [Installation](#installation)
- [Input data](#input-data)
- [Configuration](#configuration)
- [Running the workflow](#running-the-workflow)
- [Outputs](#outputs)
- [Citation](#citation)
- [License](#license)

---

## Overview

snoFlake builds a network with two node types, **box C/D snoRNAs** and **RBPs**, connected by three types of edges:

<p align="center">
  <img src="images/snoFlake_edges.png">
</p>

| Edge | Between | Evidence | Meaning |
|---|---|---|---|
| `RBP_binds_snoRNA` | RBP → snoRNA | ENCODE eCLIP peaks overlapping the snoRNA | eCLIP signal of the RBP on the snoRNA |
| `snoRNA_RBP_target_overlap` | snoRNA – RBP | snoRNA targets (snoGloBe predictions and/or HTRRI chimeric reads) overlapping eCLIP peaks of the RBP in expressed protein-coding genes | The snoRNA and the RBP share target sites more often than expected by chance |
| `RBP_binds_RBP` | RBP – RBP | STRING physical interactions | The two RBPs are physically associated |

The pipeline also lists **double-edged network motifs**: a snoRNA linked to at least two RBPs by both a `RBP_binds_snoRNA` and a `snoRNA_RBP_target_overlap` edge, where those RBPs are also connected to each other by `RBP_binds_RBP` edges, directly or through other RBPs of the motif.

---

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/scottgroup/snoFlake.git
cd snoFlake
```

### 2. Install Snakemake

Install Snakemake with [Conda/Mamba](https://github.com/conda-forge/miniforge) (see the [Snakemake installation instructions](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html)):

```bash
mamba create -c conda-forge -c bioconda -n snakemake snakemake=7.32.4
conda activate snakemake
```

> snoFlake has been tested with Snakemake **v7.32.4**.

### 3. Rule dependencies

Most rules run in a Conda environment (`workflow/envs/`). Snakemake installs these automatically with `--use-conda`, which the provided profile turns on.

### 4. Cytoscape (optional)

To have the pipeline build the Cytoscape session, install [Cytoscape](https://cytoscape.org/) (tested with **v3.10.3**) and keep it **open** while the workflow runs. To skip this step, set `cytoscape: false` in `config/config.yaml`.

---

## Input data

All input files go in `resources/` and their paths are set in `config/config.yaml`.

### Input sheets: the network nodes

**snoRNA sheet** (`snoRNAs`, e.g. `resources/snoRNAs.tsv`): one row per snoRNA.

| Column | Required | Description |
|---|---|---|
| `snoRNA_id` | yes | Ensembl gene id (unique). snoRNAs whose annotations overlap are merged under one id, e.g. `ENSG00000207421-ENSG00000281859` |
| `snoRNA_name` | yes | Gene name shown in the network |
| `chrom`, `start`, `end`, `strand` | yes | Coordinates, **0-based** (BED), chromosomes without the `chr` prefix |
| `snoGloBe` | no | Path to the [snoGloBe](https://github.com/scottgroup/snoGloBe) prediction file of the snoRNA (needed when snoGloBe is a target source) |
| `max_TPM` | no | Maximum TPM across samples; sets node size |

**RBP sheet** (`RBPs`, e.g. `resources/RBPs.tsv`): one row per eCLIP peak file, so an RBP can have several rows (replicates, cell lines).

| Column | Required | Description |
|---|---|---|
| `RBP` | yes | Gene name (must match the STRING preferred name for `RBP_binds_RBP` edges) |
| `cell_line` | yes | Cell line of the eCLIP experiment (e.g. `K562`, `HepG2`) |
| `eCLIP` | yes | Path to the [ENCODE](https://www.encodeproject.org/) eCLIP peak file (BED narrowPeak, gzipped or not). The download links of the files used in the manuscript are in `ENCODE_RBP_bed_link_list_2023.txt` (RBP, cell line, replicate 1, replicate 2) |
| `replicate` | no | Replicate number |
| `max_TPM` | no | Maximum TPM across samples; sets node size |

**Expressed target genes** (`target_genes`): a TSV with columns `Chromosome`, `Start`, `End`, `gene_id`, `Strand` (**0-based** coordinates) and optionally `gene_name` and `gene_biotype`. These genes are the background of the target overlap test and the genes reported in the target tables.

### Reference and interaction data

The sources below are those used in the manuscript.

| Config key | Required | Description | Source |
|---|---|---|---|
| `fasta` | yes | Human genome sequence (GRCh38, primary assembly) | [Ensembl release 110](https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/dna/) |
| `gtf` | yes | Full gene annotation (GTF, gzipped or not), with snoDB snoRNAs and tRNAs added | Ensembl release 110, modified; provided in `resources/` |
| `snoDB` | yes | snoRNA annotations | [snoDB 2.0](https://bioinfo-scottgroup.med.usherbrooke.ca/snoDB2/) |
| `STRING_interactions` | yes | Physical protein–protein interactions | [STRING v12.0](https://version-12-0.string-db.org/cgi/download?species_text=Homo+sapiens), `9606.protein.physical.links.v12.0.txt.gz` |
| `STRING_info` | yes | STRING protein names | [STRING v12.0](https://version-12-0.string-db.org/cgi/download?species_text=Homo+sapiens), `9606.protein.info.v12.0.txt.gz` |
| `HTRRI` | if `snoRNA_target_sources` is `HTRRI` or `both` | High-throughput RNA–RNA interactions (chimeric reads) | Processed with [DuplexDiscoverer](https://github.com/kristinassong/DuplexDiscoverer-Snakemake) |
| `rRNA_targets` | if `canonical_target: true` | rRNA 2'-O-methylation sites guided by snoRNAs | [snoDB 2.0](https://bioinfo-scottgroup.med.usherbrooke.ca/snoDB2/) |
| `snRNA_targets` | if `canonical_target: true` | snRNA targets of box C/D snoRNAs | [snoRNABase](https://www-snorna.biotoul.fr/) |
| `ENCORE` | if `RBP_function: true` | RBP function categories | ENCORE overview table (2024-10-06) |
| `RBP_manual_annotations` | if `RBP_function: true` | Manual RBP function groups | Curated for snoFlake |

---

## Configuration

Edit `config/config.yaml` before running. Besides the input paths above:

| Parameter | Default | Description |
|---|---|---|
| `ENCODE_log2FC` | 3 | Minimum eCLIP log2 fold enrichment over the size-matched input |
| `ENCODE_log10p` | 3 | Minimum eCLIP −log10(p-value) |
| `snoRNA_target_sources` | `both` | snoRNA targets used: `snoGloBe`, `HTRRI` or `both` |
| `snoGloBe_score` | 0.98 | Minimum snoGloBe prediction score |
| `HTRRI_reads` | 5 | Minimum number of chimeric reads supporting an HTRRI interaction |
| `HTRRI_samples` | 2 | Minimum number of samples an HTRRI interaction is detected in |
| `target_biotypes` | `protein_coding` | HTRRI target biotypes (comma-separated). Targets must also lie in `target_genes` to be used |
| `STRING` | 900 | Minimum STRING combined score |
| `snoRNA_RBP_overlap_fdr` | 0.001 | Benjamini–Hochberg FDR for `snoRNA_RBP_target_overlap` edges |
| `snoRNA_RBP_region_fdr` | 0.05 | Benjamini–Hochberg FDR for the exon/intron labels of these edges |

Optional steps (`true`/`false`):

| Parameter | Description |
|---|---|
| `node_TPM` | Size nodes by `max_TPM` (otherwise all nodes have the same size) |
| `snoDB_id`, `rfam_id`, `canonical_target` | snoRNA node annotations (canonical target needs `rRNA_targets` and `snRNA_targets`) |
| `RBP_function` | RBP function groups (needs `ENCORE` and `RBP_manual_annotations`) |
| `network_motifs` | Search for network motifs |
| `cytoscape` | Build the Cytoscape session (Cytoscape must be open) |

Any parameter can also be set on the command line, e.g. `--config cytoscape=false`.

---

## Running the workflow

Run all commands from the root `snoFlake/` directory. First do a dry run to check the configuration and inputs:

```bash
snakemake -n
```

Then run the workflow:

```bash
snakemake --profile profile_local
```

`profile_local` turns on `--use-conda` and uses 12 cores. Change `cores` in `profile_local/config.yaml` to match your machine.

---

## Outputs

All outputs are written to `results/`.

### Network (`results/networks/`)

| File | Description |
|---|---|
| `nodes.tsv` | One row per node: `node_id`, `node_name`, `node_type` (snoRNA/RBP), `max_TPM`, `weight` (node size: 1, 10, 100 or 1000 by TPM), and optional annotations: `snodb_id`, `rfam_id`, `canonical_target` (snoRNAs) and one 0/1 column per RBP function group (RBPs) |
| `edges.tsv` | One row per edge: `source`, `target`, `interaction`, `weight` (1, 10, 100 or 1000: 50th/75th/90th percentile of the edge score within its edge type), then the attributes of each edge type (see below) |
| `network_motifs.tsv` | One row per motif: `motif_id`, `snoRNA_id`, `snoRNA_name`, `n_RBPs`, `RBPs`, `STRING_pairs` |
| `snoFlake.cys` | Cytoscape session: full network, `all_interactions` (nodes with at least one edge) and one subnetwork per motif |

Edge attributes in `edges.tsv`:

- `RBP_binds_snoRNA`:
  - `ENCODE_log2FC` (edge score) and `ENCODE_log_pval` of the strongest overlapping peak.
  - `ENCODE_overlap_nt`: largest peak–snoRNA overlap.
  - `ENCODE_cell_line`: cell lines with a peak.
- `snoRNA_RBP_target_overlap`:
  - `target_overlap_log_pval` (edge score): −log10 p-value of the overlap test.
  - `snoRNA_target_source`: the source(s) with a significant test.
  - `snoGloBe_shared_genes` / `HTRRI_shared_genes`: shared target genes / target genes of the snoRNA.
- `RBP_binds_RBP`: `STRING_score` (edge score).

### Interactions (`results/interactions/`)

| File | Description |
|---|---|
| `RBP_binds_snoRNA/RBP_binds_snoRNA.tsv` | `RBP_binds_snoRNA` edges |
| `RBP_binds_snoRNA/RBP_binds_snoRNA_peaks.tsv` | Every eCLIP peak overlapping a snoRNA, with its sequence |
| `snoRNA_RBP_target_overlap/snoRNA_RBP_target_overlap.tsv` | `snoRNA_RBP_target_overlap` edges |
| `snoRNA_RBP_target_overlap/all_snoRNA_RBP_overlap_tests.tsv` | Every overlap test: contingency table (`n11`–`n22`), p-value, odds ratio, q-value |
| `snoRNA_RBP_target_overlap/snoRNA_RBP_shared_genes.tsv` | Shared target genes of each edge, per snoRNA target source |
| `snoRNA_RBP_target_overlap/snoRNA_RBP_region.tsv` | Whether the shared targets of each edge are enriched in exons, introns, both or neither |
| `RBP_binds_RBP/RBP_binds_RBP.tsv` | `RBP_binds_RBP` edges |
| `RBP_targets/{RBP}.tsv` | Processed eCLIP binding sites of each RBP in the expressed target genes, with target gene names |
| `snoRNA_targets/{snoRNA}.tsv` | Processed targets of each snoRNA (snoGloBe and/or HTRRI) in the expressed target genes, with target gene names |

---

## Citation

If you use snoFlake in your research, please cite:

```
Song, K. S., Cyr, M., Faucher-Giguère, L., Yeo, B., Seow, V. K., Deschamps-Francoeur, G., Abou Elela, S., & Scott, M. S. (2026).
snoFlake: A network model for snoRNA–RBP complexes reveals SNORD22 as a U5 snRNP-associated splicing regulator. bioRxiv.
https://doi.org/10.64898/2026.04.02.716167
```

---

## License

snoFlake is released under the [MIT License](LICENSE).

---

*For questions or issues, please open a GitHub Issue or contact [kristina.song@usherbrooke.ca](mailto:kristina.song@usherbrooke.ca).*
