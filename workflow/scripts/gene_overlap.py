#!/usr/bin/env python

import os
import subprocess
import tempfile
import pandas as pd

"""
Assign target genes to interactions by coordinate overlap with the expressed target genes
shared by the snoRNA and RBP target tables.
"""

GENE_COLUMNS = ['target_gene_id', 'target_gene_name', 'target_gene_biotype']


def exclude_loci(df, loci_path):
    # snoRNA genes
    if len(df) == 0:
        return df
    df = df.copy()
    df['chrom'] = df['chrom'].astype(str)
    df['row'] = range(len(df))
    with tempfile.TemporaryDirectory() as tmp:
        df[['chrom', 'start', 'end', 'row']].assign(score=0, strand=df['strand']).to_csv(f'{tmp}/a.bed', sep='\t', header=False, index=False)
        out = subprocess.run(['bedtools', 'intersect', '-a', f'{tmp}/a.bed', '-b', loci_path, '-s', '-u'],
                             capture_output=True, text=True, check=True).stdout
    hit = {int(line.split('\t')[3]) for line in out.splitlines()}
    return df[~df['row'].isin(hit)].drop(columns='row')


def annotate_genes(df, genes_bed):
    df = df.copy()
    df['chrom'] = df['chrom'].astype(str)
    df['row'] = range(len(df))
    with tempfile.TemporaryDirectory() as tmp:
        df[['chrom', 'start', 'end', 'row']].assign(score=0, strand=df['strand']).to_csv(f'{tmp}/a.bed', sep='\t', header=False, index=False)
        with open(f'{tmp}/overlap.tsv', 'w') as out:
            subprocess.run(['bedtools', 'intersect', '-a', f'{tmp}/a.bed', '-b', genes_bed, '-s', '-wa', '-wb'],
                           stdout=out, check=True)
        ov = pd.read_csv(f'{tmp}/overlap.tsv', sep='\t', header=None, usecols=[3, 7, 9], names=['row', 'gene_start', 'gene'])\
            if os.path.getsize(f'{tmp}/overlap.tsv') > 0 else pd.DataFrame(columns=['row', 'gene_start', 'gene'])
    ov = ov.drop_duplicates(['row', 'gene']).sort_values(['row', 'gene_start'])
    genes = ov.groupby('row')['gene'].agg(list)
    df = df[df['row'].isin(genes.index)].copy()
    for i, col in enumerate(GENE_COLUMNS):
        df[col] = df['row'].map(lambda r: ','.join(g.split('|')[i] for g in genes[r]))
    return df.drop(columns='row')
