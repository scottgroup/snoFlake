#!/usr/bin/env python

import gzip
import re
import pandas as pd
from pybedtools import BedTool

"""
Interval helpers shared by the rules preparing the snoRNA-RBP target overlap test.
"""

BED6 = ['chrom', 'start', 'end', 'name', 'score', 'strand']


def read_gtf(path, feature):
    gene_id = re.compile(r'gene_id "([^"]+)"')
    biotype = re.compile(r'gene_biotype "([^"]+)"')
    rows = []
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9 or fields[2] != feature:
                continue
            b = biotype.search(fields[8])
            # GTF: 1-based, inclusive end
            rows.append((fields[0], int(fields[3]) - 1, int(fields[4]), fields[6],
                         gene_id.search(fields[8]).group(1), b.group(1) if b else None))
    return pd.DataFrame(rows, columns=['chrom', 'start', 'end', 'strand', 'gene_id', 'gene_biotype'])


def to_bed(df, name):
    return BedTool.from_dataframe(df.assign(name=name, score=0)[BED6])


def merge_strands(bed, name):
    merged = bed.sort().merge(s=True, c=6, o='distinct')
    return to_bed(merged.to_dataframe(names=['chrom', 'start', 'end', 'strand'], dtype={'chrom': str}), name)
