#!/usr/bin/env python


import pandas as pd
import numpy as np
from scipy.stats import hypergeom, false_discovery_control

SOURCE_ORDER = ['snoGloBe', 'HTRRI']


def fisher_right_tail(df):
    """
    One-sided Fisher's exact test p-values, P(X >= n11), from the bedtools fisher contingency tables.
    bedtools fisher p-values are not used: for large tables they often omit the probability of the observed table.
    """
    n = df['n11'] + df['n12'] + df['n21'] + df['n22']
    df['p'] = hypergeom.sf(df['n11'] - 1, n, df['n11'] + df['n12'], df['n11'] + df['n21'])
    df['log_pval'] = -hypergeom.logsf(df['n11'] - 1, n, df['n11'] + df['n12'], df['n11'] + df['n21']) / np.log(10)
    df['ratio'] = (df['n11'] * df['n22']) / (df['n12'] * df['n21'])
    return df


def bh(df,fdr):
    """
    Benjamini-Hochberg adjusted p-values (q-values), computed jointly over the tests of all snoRNA target sources.
    """
    df['q'] = false_discovery_control(df['p'], method='bh')
    return df


def merge_sources(sig):
    """
    One edge per significant snoRNA-RBP pair, annotated with the snoRNA target source(s) supporting the overlap.
    The edge keeps the strongest p-value among its significant sources.
    """
    edges = sig.groupby(['snoRNA','RBP'], as_index=False).agg(
        target_overlap_log_pval=('log_pval','max'),
        sources=('snoRNA_target_source', lambda s: sorted(set(s))))
    edges['snoRNA_target_source'] = edges['sources'].apply(lambda s: ','.join(x for x in SOURCE_ORDER if x in s))
    return edges.drop(columns='sources')


def format_df(df):
    """
    Match Cytoscape input style.
    """
    df = df.rename(columns={'snoRNA': 'source', 'RBP': 'target'})
    df['interaction'] = "snoRNA_RBP_target_overlap"
    return df[['source','target','interaction','target_overlap_log_pval','snoRNA_target_source']]


def main():

    fdr = float(snakemake.params.fdr)

    df = pd.concat([pd.read_csv(f, sep='\t') for f in snakemake.input.all], ignore_index=True)
    # a snoRNA without targets in the background for a given source (n11 + n12 = 0) cannot be tested; excluded
    counts = df[['n11','n12','n21','n22']].apply(pd.to_numeric, errors='coerce')
    untestable = counts.isna().any(axis=1) | (counts['n11'] + counts['n12'] == 0)
    n_untestable = df[untestable].groupby('snoRNA_target_source').size()
    df = df[~untestable].astype({'n11': int, 'n12': int, 'n21': int, 'n22': int}).reset_index(drop=True)
    df = bh(fisher_right_tail(df), fdr)
    df.to_csv(snakemake.output.tests, sep='\t', index=None)

    edges = merge_sources(df[df['q'] < fdr])
    with open(snakemake.log[0], 'w') as log:
        for source, n in n_untestable.items():
            log.write('Excluded ' + str(n) + ' ' + source + ' tests: snoRNA without ' + source + ' targets in the background\n')
        log.write('Number of tests: ' + str(len(df)) + ' (' + ', '.join(sorted(df['snoRNA_target_source'].unique())) + ')\n')
        log.write('Significant snoRNA-RBP pairs (BH q < ' + str(fdr) + '): ' + str(len(edges)) + '\n')
        for source, n in edges['snoRNA_target_source'].value_counts().items():
            log.write('  supported by ' + source + ': ' + str(n) + '\n')
        log.write('Largest significant p-value: ' + str(df.loc[df['q'] < fdr, 'p'].max()) + '\n')

    format_df(edges).to_csv(snakemake.output.bh, sep='\t', index=None)


if __name__ == '__main__':
    main()
