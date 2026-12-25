#!/usr/bin/env python3
"""
Merge per-sample featureCounts tables into a feature x sample matrix.

featureCounts groups repeat loci by gene_id; the locus map rolls gene_id up
to family_id or class_id.
"""

import os
from collections import defaultdict

LOCUS_MAP_COLUMNS = {'gene_id': 1, 'family_id': 2, 'class_id': 3}


def load_gene_id_groups(locus_map_path, granularity):
    """gene_id -> group at the requested granularity."""
    if granularity not in LOCUS_MAP_COLUMNS:
        raise ValueError(
            f'featureCounts tables hold gene_id counts; {granularity} is not available')
    column = LOCUS_MAP_COLUMNS[granularity]
    groups = {}
    with open(locus_map_path) as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if len(fields) > column:
                groups[fields[1]] = fields[column]
    return groups


def read_featurecounts(path):
    """Geneid -> count of the last column."""
    counts = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith('#') or line.startswith('Geneid'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) >= 7:
                counts[fields[0]] = float(fields[-1])
    return counts


def aggregate(count_paths, groups=None):
    """sample -> group -> summed count; groups None keeps the Geneid."""
    sample_counts = {}
    for path in sorted(count_paths):
        sample_id = os.path.basename(os.path.dirname(path))
        summed = defaultdict(float)
        for gene_id, count in read_featurecounts(path).items():
            group = groups.get(gene_id, gene_id) if groups else gene_id
            summed[group] += count
        sample_counts[sample_id] = summed
    return sample_counts


def write_matrix(sample_counts, out_path):
    features = sorted({feature for counts in sample_counts.values() for feature in counts})
    samples = sorted(sample_counts)
    with open(out_path, 'w') as handle:
        handle.write('feature\t' + '\t'.join(samples) + '\n')
        for feature in features:
            row = [feature] + [str(sample_counts[sample].get(feature, 0.0))
                               for sample in samples]
            handle.write('\t'.join(row) + '\n')


if __name__ == '__main__':
    groups = None
    if snakemake.wildcards.feature_set != 'genes':  # noqa: F821
        groups = load_gene_id_groups(snakemake.input.locus_map,  # noqa: F821
                                     snakemake.wildcards.granularity)  # noqa: F821
    write_matrix(aggregate(snakemake.input.counts, groups),  # noqa: F821
                 snakemake.output.tsv)  # noqa: F821
