#!/usr/bin/env python

import gzip
import os
import pandas as pd

"""
Filter the eCLIP peak files of one RBP (replicates and cell lines) by log2 fold enrichment and -log10(p-value).
"""

COLUMNS = ['chrom', 'start', 'end', 'cell_line', 'log_pval', 'strand', 'log2FC']


def read_peaks(path, cell_line):
    """
    BED narrowPeak file, gzipped or not. A truncated or corrupted file raises an error.
    """
    with open(path, 'rb') as f:
        gzipped = f.read(2) == b'\x1f\x8b'
    if os.path.getsize(path) == 0:
        return pd.DataFrame(columns=COLUMNS)
    with (gzip.open if gzipped else open)(path, 'rt') as f:
        df = pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 2, 5, 6, 7], dtype=str)
    df.columns = ['chrom', 'start', 'end', 'strand', 'log2FC', 'log_pval']
    return df.assign(cell_line=cell_line)[COLUMNS]


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)

    peaks = []
    for path, cell_line in zip(snakemake.input, snakemake.params.cell_lines, strict=True):
        df = read_peaks(path, cell_line)
        kept = df[(pd.to_numeric(df['log2FC']) >= float(snakemake.params.log2FC_thres))
                  & (pd.to_numeric(df['log_pval']) >= float(snakemake.params.log10p_thres))]
        log.write(f'{path} ({cell_line}): {len(kept)} of {len(df)} peaks pass the thresholds\n')
        peaks.append(kept)
    df = pd.concat(peaks, ignore_index=True)

    # Ensembl chromosome names, without unplaced and unlocalized scaffolds
    df = df[~df['chrom'].str.contains('random|Un_')].copy()
    df['chrom'] = df['chrom'].replace('chrM', 'chrMT').str.replace('^chr', '', regex=True)
    df = df.astype({'start': int, 'end': int}).sort_values(COLUMNS)
    df.to_csv(snakemake.output[0], sep='\t', header=False, index=False)


if __name__ == '__main__':
    main()
