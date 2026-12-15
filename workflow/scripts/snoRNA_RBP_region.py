#!/usr/bin/env python

import os
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control

"""
Exon/intron enrichment of the shared targets of each snoRNA_RBP_target_overlap edge (annotation only: edges are unchanged,
and the labels are written to a separate file, not to the network).
Each snoRNA-RBP-source overlap test is repeated in the exons and in the introns of the expressed gene background.
"""

REGIONS = ['exon', 'intron']


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)
    fdr = float(snakemake.params.fdr)
    sources = list(snakemake.params.sources)

    df = pd.concat([pd.read_csv(f, sep='\t') for f in snakemake.input.all], ignore_index=True)
    counts = df[['n11', 'n12', 'n21', 'n22']].apply(pd.to_numeric, errors='coerce')
    df = df[~counts.isna().any(axis=1) & (counts['n11'] + counts['n12'] > 0)]
    df = df.astype({'n11': int, 'n12': int, 'n21': int, 'n22': int}).reset_index(drop=True)
    n = df['n11'] + df['n12'] + df['n21'] + df['n22']
    df['expected'] = (df['n11'] + df['n12']) * (df['n11'] + df['n21']) / n
    df['ratio'] = (df['n11'] * df['n22']) / (df['n12'] * df['n21'])
    df['p'] = hypergeom.sf(df['n11'] - 1, n, df['n11'] + df['n12'], df['n11'] + df['n21'])
    df['q'] = false_discovery_control(df['p'], method='bh')

    edges = pd.read_csv(snakemake.input.edges, sep='\t')
    tests = df.set_index(['snoRNA', 'RBP', 'snoRNA_target_source', 'region'])
    tested = set(zip(df['snoRNA'], df['snoRNA_target_source']))
    rows = []
    for sno, rbp in zip(edges['source'], edges['target']):
        for src in sources:
            row = {'snoRNA': sno, 'RBP': rbp, 'snoRNA_target_source': src}
            sig = []
            for r in REGIONS:
                t = tests.loc[(sno, rbp, src, r)] if (sno, rbp, src, r) in tests.index else None
                row[r + '_n11'] = t['n11'] if t is not None else pd.NA
                row[r + '_expected'] = round(t['expected'], 2) if t is not None else pd.NA
                row[r + '_q'] = t['q'] if t is not None else pd.NA
                if t is not None and t['q'] < fdr:
                    sig.append(r)
            row['region'] = (','.join(sig) or 'none') if (sno, src) in tested else 'NA'
            rows.append(row)
    cols = ['snoRNA', 'RBP', 'snoRNA_target_source', 'region'] + [f'{r}_{c}' for r in REGIONS for c in ['n11', 'expected', 'q']]
    out = pd.DataFrame(rows, columns=cols)
    for r in REGIONS:
        out[r + '_n11'] = out[r + '_n11'].astype('Int64')
    out.to_csv(snakemake.output.labels, sep='\t', index=False, na_rep='NA')

    log.write(f'Region labels (q < {fdr}) of {len(edges)} snoRNA_RBP_target_overlap edges, per snoRNA target source '
              f'(NA: snoRNA without targets of that source):\n')
    for src in sources:
        counts = out.loc[out['snoRNA_target_source'] == src, 'region'].value_counts()
        log.write(f'  {src}: ' + ', '.join(f'{r} {n}' for r, n in counts.items()) + '\n')
    log.flush()


if __name__ == '__main__':
    main()
