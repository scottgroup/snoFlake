#!/usr/bin/env python

import sys
import os
import pandas as pd

sys.path.insert(0, 'workflow/scripts')
from snoRNA_targets_by_source import filter_htrri, filter_snoglobe
from gene_overlap import annotate_genes, exclude_loci


COLUMNS = ['chrom', 'start', 'end', 'strand', 'snoRNA_id', 'snoRNA_name', 'source', 'target_gene_id', 'target_gene_name',
           'target_gene_biotype', 'snoGloBe_score', 'HTRRI_reads', 'HTRRI_samples', 'HTRRI_protocols']


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)
    sno = snakemake.wildcards.sno
    sources = list(snakemake.params.sources)

    log.write(f'{sno} ({snakemake.params.snoRNA_name})\n')
    dfs = []
    if 'snoGloBe' in sources:
        if snakemake.input.snoglobe:
            df = filter_snoglobe(snakemake.input.snoglobe, snakemake.params.snoglobe_thres)
            dfs.append(df.assign(source='snoGloBe', snoGloBe_score=df['score']))
            log.write(f'snoGloBe: {len(df)} predictions with score >= {snakemake.params.snoglobe_thres}\n')
        else:
            log.write('snoGloBe: no prediction file for this snoRNA in the snoRNA sheet\n')
    if 'HTRRI' in sources:
        df = filter_htrri(snakemake.input.htrri, sno, snakemake.params.support_thres, snakemake.params.samples_thres,
                          snakemake.params.biotypes, annotate=True)
        dfs.append(df.assign(source='HTRRI', HTRRI_reads=df['score'], HTRRI_samples=df['n_samples'], HTRRI_protocols=df['protocols']))
        log.write(f'HTRRI: {len(df)} interactions with >= {snakemake.params.support_thres} reads in >= '
                  f'{snakemake.params.samples_thres} samples ({snakemake.params.biotypes} targets)\n')
    df = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame(columns=['chrom', 'start', 'end', 'strand', 'source'])
    # drop interactions on snoRNA genes, keep those in the expressed gene background and assign their target genes (same strand)
    n_all = df['source'].value_counts()
    df = exclude_loci(df, snakemake.input.loci)
    n_loci = df['source'].value_counts()
    df = annotate_genes(df, snakemake.input.genes)
    n_kept = df['source'].value_counts()
    for src in [s for s in ['snoGloBe', 'HTRRI'] if s in n_all.index]:
        genes = df.loc[df['source'] == src, 'target_gene_id'].str.split(',').explode().nunique()
        log.write(f'{src}: {n_all[src] - n_loci.get(src, 0)} on snoRNA genes and {n_loci.get(src, 0) - n_kept.get(src, 0)} '
                  f'outside the expressed target genes removed; {n_kept.get(src, 0)} kept, in {genes} target genes\n')

    df = df.assign(snoRNA_id=sno, snoRNA_name=snakemake.params.snoRNA_name).reindex(columns=COLUMNS)
    for col in ['start', 'end', 'HTRRI_reads', 'HTRRI_samples']:
        df[col] = df[col].astype('Int64')
    df = df.sort_values(['source', 'chrom', 'start', 'end'], key=lambda c: c.map({'snoGloBe': 0, 'HTRRI': 1}) if c.name == 'source' else c)
    df.to_csv(snakemake.output[0], sep='\t', index=False, na_rep='NA')


if __name__ == '__main__':
    main()
