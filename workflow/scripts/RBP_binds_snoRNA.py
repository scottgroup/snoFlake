#!/usr/bin/env python


import os
import pandas as pd
from pybedtools import BedTool


SNO_COLS = ['snoRNA_Chromosome','snoRNA_Start','snoRNA_End','snoRNA_gene_id','snoRNA_Score','snoRNA_Strand']
PEAK_COLS = ['RBP_Chromosome','RBP_Start','RBP_End','cell_line','log_pval','RBP_Strand','log2FC']


def rbp_name(path):
    return os.path.basename(path)[:-len('.bed')]


def overlapping_peaks(peak_files, snoRNA_bed, fasta):
    """
    ENCODE peaks (unmerged, one per replicate and cell line) overlapping a snoRNA on the same strand (>= 1 nt),
    with the number of overlapping nucleotides and the peak sequence (strand-specific).
    """
    hits = []
    for f in peak_files:
        df = BedTool(f).intersect(snoRNA_bed, s=True, wo=True).to_dataframe(header=None, names=PEAK_COLS + SNO_COLS + ['overlap_nt'])
        if len(df) == 0:
            continue
        df['RBP'] = rbp_name(f)
        seq_bed = BedTool.from_dataframe(df[['RBP_Chromosome','RBP_Start','RBP_End']]
                                         .assign(name=df.index.astype(str), score=0, strand=df['RBP_Strand']))
        seqs = pd.read_csv(seq_bed.sequence(fi=fasta, s=True, tab=True, name=True).seqfn, sep='\t', header=None,
                           names=['name', 'sequence'], dtype=str)
        df['sequence'] = seqs['sequence'].values
        hits.append(df)
    if not hits: # no peak overlaps any snoRNA
        return pd.DataFrame(columns=PEAK_COLS + SNO_COLS + ['overlap_nt', 'RBP', 'sequence'])
    return pd.concat(hits, ignore_index=True)


def binding_edges(peaks, cell_lines):
    """
    One RBP binds snoRNA edge per RBP-snoRNA pair with at least one overlapping peak.
    Edge score: log2 fold enrichment of the strongest overlapping peak (ENCODE_log2FC),
    with the -log10(p-value) of that same peak (ENCODE_log_pval); ties in log2FC are broken by the higher -log10(p-value).
    ENCODE_overlap_nt: largest overlap (nt) between any of the overlapping peaks and the snoRNA.
    ENCODE_cell_line: cell line(s) with an overlapping peak, comma-separated in RBP sheet order (e.g. K562,HepG2).
    """
    if len(peaks) == 0:
        return pd.DataFrame(columns=['source','target','ENCODE_log2FC','ENCODE_log_pval','ENCODE_overlap_nt','ENCODE_cell_line'])
    peaks = peaks.rename(columns={'RBP': 'source', 'snoRNA_gene_id': 'target'})
    best = peaks.sort_values(['log2FC','log_pval'], ascending=False).drop_duplicates(['source','target'])
    cells = peaks.groupby(['source','target'])['cell_line'].agg(lambda s: ','.join(c for c in cell_lines if c in set(s)))
    overlap = peaks.groupby(['source','target'])['overlap_nt'].max().rename('ENCODE_overlap_nt')
    edges = best[['source','target','log2FC','log_pval']].merge(overlap.reset_index(), on=['source','target']) \
                                                         .merge(cells.reset_index(), on=['source','target'])
    return edges.rename(columns={'log2FC': 'ENCODE_log2FC', 'log_pval': 'ENCODE_log_pval', 'cell_line': 'ENCODE_cell_line'}) \
                .sort_values(['source','target']).reset_index(drop=True)


def main():

    sno = pd.read_csv(snakemake.input.snoRNAs, sep='\t', usecols=['chrom','start','end','snoRNA_id','strand'], dtype={'chrom': str})
    sno['score'] = 3
    snoRNA_bed = BedTool.from_dataframe(sno[['chrom','start','end','snoRNA_id','score','strand']])

    peaks = overlapping_peaks(snakemake.input.peaks, snoRNA_bed, snakemake.input.fasta)
    edges = binding_edges(peaks, list(snakemake.params.cell_lines))

    edges['interaction'] = 'RBP_binds_snoRNA'
    edges[['source','target','interaction','ENCODE_log2FC','ENCODE_log_pval','ENCODE_overlap_nt','ENCODE_cell_line']] \
        .to_csv(snakemake.output.edges, sep='\t', index=False)

    out = peaks.rename(columns={'snoRNA_gene_id': 'snoRNA_id', 'RBP_Chromosome': 'chrom', 'RBP_Start': 'start', 'RBP_End': 'end',
                                'RBP_Strand': 'strand', 'log2FC': 'ENCODE_log2FC', 'log_pval': 'ENCODE_log_pval',
                                'overlap_nt': 'ENCODE_overlap_nt', 'cell_line': 'ENCODE_cell_line'})
    out = out[['RBP','snoRNA_id','ENCODE_cell_line','chrom','start','end','strand','ENCODE_log2FC','ENCODE_log_pval',
               'ENCODE_overlap_nt','sequence']].sort_values(['RBP','snoRNA_id','ENCODE_cell_line','start','end'])
    out.to_csv(snakemake.output.peaks, sep='\t', index=False)

    with open(snakemake.log[0], 'w') as log:
        log.write(f'Overlapping peaks: {len(out)} (sequences in {snakemake.output.peaks})\n')
        log.write(f'RBP_binds_snoRNA edges: {len(edges)} ({edges["source"].nunique()} RBPs, {edges["target"].nunique()} snoRNAs)\n')
        for cells, n in edges['ENCODE_cell_line'].value_counts().items():
            log.write(f'  supported by {cells}: {n}\n')


if __name__ == '__main__':
    main()
