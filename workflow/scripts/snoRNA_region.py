#!/usr/bin/env python

import os
import sys
from pybedtools import BedTool

sys.path.insert(0, 'workflow/scripts')
from intervals import BED6

"""
Split the targets of one snoRNA within the expressed gene background into exon and intron targets.
Each target is assigned to the region containing its midpoint, so that it is counted once.
"""


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)

    paths = {r: snakemake.output[r] for r in ['exon', 'intron']}
    targets = BedTool(snakemake.input.sno).intersect(snakemake.input.mask, s=True, u=True) \
        .to_dataframe(names=BED6, dtype={'chrom': str}) if os.path.getsize(snakemake.input.sno) > 0 else []
    if len(targets) == 0: # no target in the background
        for path in paths.values():
            open(path, 'w').close()
        return

    targets = targets.assign(name=snakemake.wildcards.sno, score=0).sort_values(['chrom', 'start', 'end', 'strand'])
    mid = (targets['start'] + targets['end']) // 2
    # the row number links each midpoint to its target
    midpoints = BedTool.from_dataframe(targets.assign(start=mid, end=mid + 1, name=targets.index))
    for region, path in paths.items():
        rows = {int(hit.name) for hit in midpoints.intersect(snakemake.input[region], s=True, u=True)}
        targets[targets.index.isin(rows)].to_csv(path, sep='\t', header=False, index=False)


if __name__ == '__main__':
    main()
