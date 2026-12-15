#!/usr/bin/env python

import pandas as pd

"""
Network motifs of snoFlake: a snoRNA with at least two RBPs that each have a double edge with it (RBP_binds_snoRNA and
snoRNA_RBP_target_overlap) and are connected to each other by RBP_binds_RBP (STRING) edges. One row per STRING-connected group
of double-edge RBPs: a snoRNA whose double-edge RBPs form separate groups (not connected in STRING) has one row per group.
Within a group, every RBP is linked to at least one other RBP of the group, directly or through other RBPs of the group;
the linked pairs are listed in STRING_pairs.
"""

COLUMNS = ['motif_id', 'snoRNA_id', 'snoRNA_name', 'n_RBPs', 'RBPs', 'STRING_pairs']


def double_edges(edges):
    binds = edges[edges['interaction'] == 'RBP_binds_snoRNA'].rename(columns={'source': 'RBP', 'target': 'snoRNA'})
    overlap = edges[edges['interaction'] == 'snoRNA_RBP_target_overlap'].rename(columns={'source': 'snoRNA', 'target': 'RBP'})
    return binds[['snoRNA', 'RBP']].merge(overlap[['snoRNA', 'RBP']], on=['snoRNA', 'RBP']).drop_duplicates()


def connected_groups(rbps, adjacency):
    groups, seen = [], set()
    for start in sorted(rbps):
        if start in seen:
            continue
        group, stack = set(), [start]
        while stack:
            rbp = stack.pop()
            if rbp not in group:
                group.add(rbp)
                stack.extend(adjacency.get(rbp, set()) & rbps)
        seen |= group
        if len(group) > 1:
            groups.append(sorted(group))
    return groups


def main():
    edges = pd.read_csv(snakemake.input.edges, sep='\t', keep_default_na=False, na_values=[''])
    snoRNA_name = pd.read_csv(snakemake.input.snoRNAs, sep='\t', dtype=str).set_index('snoRNA_id')['snoRNA_name'].to_dict()

    string = edges[edges['interaction'] == 'RBP_binds_RBP']
    adjacency, score = {}, {}
    for a, b, s in zip(string['source'], string['target'], string['STRING_score']):
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
        score[frozenset((a, b))] = int(s)

    dbl = double_edges(edges)
    rows = []
    for sno, df in dbl.groupby('snoRNA'):
        for group in connected_groups(set(df['RBP']), adjacency):
            pairs = sorted(tuple(sorted(p)) for p in score if p <= set(group))
            rows.append({'snoRNA_id': sno, 'snoRNA_name': snoRNA_name.get(sno, sno), 'n_RBPs': len(group), 'RBPs': ','.join(group),
                         'STRING_pairs': '; '.join(f'{a}-{b} ({score[frozenset((a, b))]})' for a, b in pairs)})
    motifs = pd.DataFrame(rows, columns=COLUMNS)
    motifs = motifs.sort_values(['snoRNA_name', 'RBPs']).reset_index(drop=True)
    motifs['motif_id'] = [f'motif_{i + 1}' for i in range(len(motifs))]
    motifs.to_csv(snakemake.output.network_motifs, sep='\t', index=False)

    with open(snakemake.log[0], 'w') as log:
        log.write(f'Double edges (RBP_binds_snoRNA and snoRNA_RBP_target_overlap): {len(dbl)} pairs, {dbl["snoRNA"].nunique()} snoRNAs\n')
        log.write(f'Motifs (STRING-connected groups of >= 2 double-edge RBPs): {len(motifs)} in {motifs["snoRNA_id"].nunique()} snoRNAs\n')
        log.write(f'snoRNA-RBP-RBP triangles (double-edge RBP pairs with a STRING edge): '
                  f'{sum(len(p.split(";")) for p in motifs["STRING_pairs"])}\n')


if __name__ == '__main__':
    main()
