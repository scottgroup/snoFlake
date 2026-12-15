#!/usr/bin/env python

import os
import subprocess
import tempfile
import pandas as pd

"""
Count the target genes shared by each significant snoRNA-RBP pair, per snoRNA target source.
Targets are restricted to the expressed gene background.
"""


def bedtools(args, out):
    with open(out, 'w') as f:
        subprocess.run(['bedtools'] + args, stdout=f, check=True)


def read_overlaps(path, last):
    names = ['chrom', 'start', 'end', 'snoRNA_src', last]
    if os.path.getsize(path) == 0:
        df = pd.DataFrame(columns=names)
    else:
        df = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2, 3, 9], names=names, dtype={'chrom': str})
    split = df['snoRNA_src'].str.split('|')
    return df.assign(snoRNA=split.str[0], snoRNA_target_source=split.str[1])


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)
    edges = pd.read_csv(snakemake.input.edges, sep='\t')
    sources = list(snakemake.params.sources)
    snos = set(edges['source'])
    rbps = set(edges['target'])

    with tempfile.TemporaryDirectory() as tmp:
        targets = []
        for f in snakemake.input.sno:
            sno, src = os.path.basename(f)[:-len('.bed')], os.path.basename(os.path.dirname(f))
            if sno in snos and os.path.getsize(f) > 0:
                df = pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 2, 5], names=['chrom', 'start', 'end', 'strand'],
                                 dtype={'chrom': str})
                targets.append(df.assign(name=sno + '|' + src, score=0)[['chrom', 'start', 'end', 'name', 'score', 'strand']])
        # no targets: empty file, so every edge gets NA
        (pd.concat(targets) if targets else pd.DataFrame()).to_csv(f'{tmp}/targets.bed', sep='\t', header=False, index=False)
        bedtools(['intersect', '-a', f'{tmp}/targets.bed', '-b', snakemake.input.mask, '-s', '-u'], f'{tmp}/targets_bg.bed')

        bedtools(['intersect', '-a', f'{tmp}/targets_bg.bed', '-b', snakemake.input.genes, '-s', '-wa', '-wb'], f'{tmp}/target_genes.tsv')
        tg = read_overlaps(f'{tmp}/target_genes.tsv', 'gene')
        total = tg.groupby(['snoRNA', 'snoRNA_target_source'])['gene'].nunique()

        with open(f'{tmp}/peaks.bed', 'w') as out:
            for f in snakemake.input.rbp:
                rbp = os.path.basename(f)[:-len('.bed')]
                if rbp in rbps:
                    with open(f) as fh:
                        for line in fh:
                            c = line.rstrip('\n').split('\t')
                            out.write('\t'.join([c[0], c[1], c[2], rbp, '0', c[5]]) + '\n')
        bedtools(['intersect', '-a', f'{tmp}/targets_bg.bed', '-b', f'{tmp}/peaks.bed', '-s', '-wa', '-wb'], f'{tmp}/target_peaks.tsv')
        tp = read_overlaps(f'{tmp}/target_peaks.tsv', 'RBP').drop_duplicates()

    tp = tp.merge(edges[['source', 'target']].rename(columns={'source': 'snoRNA', 'target': 'RBP'}), on=['snoRNA', 'RBP'])
    shared = tp.merge(tg[['chrom', 'start', 'end', 'snoRNA_src', 'gene']], on=['chrom', 'start', 'end', 'snoRNA_src'])
    shared = shared.groupby(['snoRNA', 'RBP', 'snoRNA_target_source'])['gene'].agg(lambda g: sorted(set(g)))

    # one row per edge and source (sources without targets for the snoRNA are NA)
    rows = []
    for sno, rbp in zip(edges['source'], edges['target']):
        for src in sources:
            n_total = total.get((sno, src))
            genes = shared.get((sno, rbp, src), []) if n_total is not None else []
            rows.append({'snoRNA': sno, 'RBP': rbp, 'snoRNA_target_source': src,
                         'shared_genes': len(genes) if n_total is not None else pd.NA,
                         'target_genes': n_total if n_total is not None else pd.NA,
                         'shared_gene_names': ','.join(g.split('|')[1] for g in genes)})
    long = pd.DataFrame(rows, columns=['snoRNA', 'RBP', 'snoRNA_target_source', 'shared_genes', 'target_genes', 'shared_gene_names'])
    long.to_csv(snakemake.output.genes, sep='\t', index=False)

    for src in sources:
        x = long[long['snoRNA_target_source'] == src].set_index(['snoRNA', 'RBP'])
        col = (x['shared_genes'].astype('string') + '/' + x['target_genes'].astype('string')).fillna('NA')
        edges[src + '_shared_genes'] = [col.get((s, r), 'NA') for s, r in zip(edges['source'], edges['target'])]
    edges.to_csv(snakemake.output.edges, sep='\t', index=False)

    log.write(f'snoRNA_RBP_target_overlap edges: {len(edges)}; edges with >= 1 shared target gene, per snoRNA target source:\n')
    for src in sources:
        x = long[long['snoRNA_target_source'] == src]
        log.write(f'  {src}: {int((x["shared_genes"].fillna(0) > 0).sum())} '
                  f'(snoRNA without {src} targets: {int(x["target_genes"].isna().sum())})\n')
    log.flush()


if __name__ == '__main__':
    main()
