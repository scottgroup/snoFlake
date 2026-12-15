#!/usr/bin/env python

import pandas as pd
import numpy as np

"""
Node and edge tables of the snoRNA-RBP interaction network.
"""


def node_weight(df):
    """
    Compute node size/weight based on TPM.
    """
    df['weight'] = 1
    df.loc[(df['max_TPM'] >= 10) & (df['max_TPM'] <100),'weight'] = 10
    df.loc[(df['max_TPM'] >= 100) & (df['max_TPM'] <1000),'weight'] = 100
    df.loc[df['max_TPM'] >= 1000,'weight'] = 1000
    return df


# score that sets the edge weight of each edge type
EDGE_SCORES = {'RBP_binds_snoRNA': 'ENCODE_log2FC',            # ENCODE log2 fold enrichment
               'snoRNA_RBP_target_overlap': 'target_overlap_log_pval', # -log10(p-value) of the target overlap
               'RBP_binds_RBP': 'STRING_score'}                  # STRING combined score
WEIGHTS = [1, 10, 100, 1000] # weakest to strongest bin
PERCENTILES = [50, 75, 90] # cutoffs between bins: ~50% / 25% / 15% / 10% of the edges of a type per weight


def edge_weight(df, log):
    """
    Compute edge thickness/weight from percentiles of the score of each edge type.
    """
    df = df.copy()
    df['weight'] = WEIGHTS[0]
    with open(log, 'w') as out:
        out.write('Edge weights: ' + '/'.join(map(str, PERCENTILES)) + 'th percentiles of the score of each edge type (a score equal to a cutoff goes to the upper bin)\n')
        for interaction, column in EDGE_SCORES.items():
            mask = df['interaction'] == interaction
            score = df.loc[mask, column]
            if score.notna().sum() == 0:
                out.write('\n' + interaction + ': no edges\n')
                continue
            cutoffs = score.quantile([p / 100 for p in PERCENTILES]).to_numpy()
            bins = np.searchsorted(cutoffs, score.to_numpy(), side='right')
            df.loc[mask, 'weight'] = np.array(WEIGHTS)[bins]
            df.loc[mask & df[column].isna(), 'weight'] = WEIGHTS[0]

            counts = df.loc[mask, 'weight'].value_counts()
            out.write('\n' + interaction + ' (' + column + ', ' + str(mask.sum()) + ' edges)\n')
            out.write('  cutoffs (' + ', '.join('P' + str(p) for p in PERCENTILES) + '): ' + ', '.join('{:g}'.format(round(c, 2)) for c in cutoffs) + '\n')
            if len(set(cutoffs)) < 3:
                out.write('  tied cutoffs: bins merged\n')
            if score.isna().any():
                out.write('  missing score (weight 1): ' + str(score.isna().sum()) + '\n')
            bounds = [score.min(), *cutoffs, score.max()]
            for i, w in enumerate(WEIGHTS):
                n = counts.get(w, 0)
                rng = '[{:g}, {:g})'.format(round(bounds[i], 2), round(bounds[i+1], 2)) if i < 3 else \
                      '[{:g}, {:g}]'.format(round(bounds[i], 2), round(bounds[i+1], 2))
                out.write('  weight ' + str(w).ljust(5) + rng.ljust(20) + str(n) + ' edges\n')
    return df


def add_RBP_function(nodes, RBP_function):
    """
    Add the RBP function groups (0/1 column per group) to the nodes.
    """
    groups = [c for c in RBP_function.columns if c not in ('gene_id', 'function_groups', 'function_source')]
    nodes = nodes.merge(RBP_function[['gene_id'] + groups].rename(columns={'gene_id': 'node_id'}), on='node_id', how='left')
    nodes[groups] = nodes[groups].fillna(0).astype(int)
    return nodes


def edge_columns(edges):
    """
    Edge table columns: source, target, interaction, weight, then the attributes of each edge type in turn
    (RBP_binds_snoRNA, snoRNA_RBP_target_overlap, RBP_binds_RBP), each type's score first.
    """
    shared = [c for c in edges.columns if c.endswith('_shared_genes')] # one per snoRNA target source
    by_type = {'RBP_binds_snoRNA': ['ENCODE_log2FC', 'ENCODE_log_pval', 'ENCODE_overlap_nt', 'ENCODE_cell_line'],
               'snoRNA_RBP_target_overlap': ['target_overlap_log_pval', 'snoRNA_target_source', *shared],
               'RBP_binds_RBP': ['STRING_score']}
    return ['source', 'target', 'interaction', 'weight'] + [c for cols in by_type.values() for c in cols]


def network_data(smk):
    """
    Node and edge tables of the network (rule network_data).
    """
    # NODES (from the snoRNA and RBP sheets; max_TPM is optional and only sets node size)
    sno = pd.read_csv(smk.input.snoRNA,sep='\t')
    sno = pd.DataFrame({'node_id': sno['snoRNA_id'], 'node_name': sno['snoRNA_name'], 'node_type': 'snoRNA',
                        'max_TPM': sno['max_TPM'] if 'max_TPM' in sno.columns else np.nan})
    rbp = pd.read_csv(smk.input.RBP,sep='\t').drop_duplicates('RBP')
    rbp = pd.DataFrame({'node_id': rbp['RBP'], 'node_name': rbp['RBP'], 'node_type': 'RBP',
                        'max_TPM': rbp['max_TPM'] if 'max_TPM' in rbp.columns else np.nan})

    nodes = pd.concat([sno,rbp],ignore_index=True)
    nodes['node_name'] = nodes['node_name'].fillna(nodes['node_id'])
    # optional snoRNA annotations: snoDB id, Rfam id, canonical target
    if smk.input.snoRNA_annotation:
        snoRNA_anno = pd.read_csv(smk.input.snoRNA_annotation[0],sep='\t').rename(columns={'snoRNA_id':'node_id'})
        nodes = nodes.merge(snoRNA_anno,on='node_id',how='left')
        if 'canonical_target' in nodes.columns:
            nodes['canonical_target'] = nodes['canonical_target'].astype('Int64')
    # optional RBP function groups
    if smk.input.RBP_function:
        nodes = add_RBP_function(nodes, pd.read_csv(smk.input.RBP_function[0],sep='\t'))
    if not smk.params.node_TPM: # all nodes weight 1, same size
        nodes = nodes.drop(columns='max_TPM')
        nodes['weight'] = 1
    else:
        nodes = node_weight(nodes)
    cols = [c for c in nodes.columns if c != 'weight']
    cols.insert(cols.index('max_TPM' if 'max_TPM' in cols else 'node_type') + 1, 'weight')
    nodes[cols].to_csv(smk.output.nodes,sep='\t',index=None)

    # EDGES
    edges = pd.concat([pd.read_csv(f,sep='\t') for f in (smk.input.RBP_binds_snoRNA, smk.input.snoRNA_RBP_target_overlap, smk.input.RBP_binds_RBP)],
                      axis=0,ignore_index=True)
    edges = edge_weight(edges, smk.log[0])
    edges[edge_columns(edges)].to_csv(smk.output.edges,sep='\t',index=None)


if __name__ == '__main__':
    network_data(snakemake)
