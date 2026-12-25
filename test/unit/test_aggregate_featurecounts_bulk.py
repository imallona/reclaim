import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'workflow', 'scripts'))

from aggregate_featurecounts_bulk import aggregate, load_gene_id_groups, write_matrix

LOCUS_MAP = (
    'L1HS_dup1\tL1HS\tL1\tLINE\n'
    'L1HS_dup2\tL1HS\tL1\tLINE\n'
    'L1PA2_dup1\tL1PA2\tL1\tLINE\n'
    'AluY_dup1\tAluY\tAlu\tSINE\n'
)
HEADER = '# Program:featureCounts\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tbam\n'


@pytest.fixture
def inputs(tmp_path):
    locus_map = tmp_path / 'repeats_locus_map.tsv'
    locus_map.write_text(LOCUS_MAP)
    paths = []
    for sample, counts in (('s1', (3, 2, 5)), ('s2', (0, 1, 4))):
        folder = tmp_path / sample
        folder.mkdir()
        path = folder / 'repeats_counts.tsv'
        rows = zip(('L1HS', 'L1PA2', 'AluY'), counts, strict=True)
        path.write_text(HEADER + ''.join(
            f'{gene_id}\t1\t1\t9\t+\t9\t{count}\n' for gene_id, count in rows))
        paths.append(str(path))
    return str(locus_map), paths


def test_family_id_sums_gene_ids(inputs):
    locus_map, paths = inputs
    counts = aggregate(paths, load_gene_id_groups(locus_map, 'family_id'))
    assert dict(counts['s1']) == {'L1': 5.0, 'Alu': 5.0}
    assert dict(counts['s2']) == {'L1': 1.0, 'Alu': 4.0}


def test_class_id_and_gene_id(inputs):
    locus_map, paths = inputs
    by_class = aggregate(paths, load_gene_id_groups(locus_map, 'class_id'))
    assert dict(by_class['s1']) == {'LINE': 5.0, 'SINE': 5.0}
    by_gene = aggregate(paths, load_gene_id_groups(locus_map, 'gene_id'))
    assert set(by_gene['s1']) == {'L1HS', 'L1PA2', 'AluY'}


def test_locus_is_refused(inputs):
    locus_map, _ = inputs
    with pytest.raises(ValueError):
        load_gene_id_groups(locus_map, 'locus')


def test_matrix_layout(inputs, tmp_path):
    locus_map, paths = inputs
    out = tmp_path / 'matrix.tsv'
    write_matrix(aggregate(paths, load_gene_id_groups(locus_map, 'family_id')), str(out))
    assert out.read_text().splitlines() == ['feature\ts1\ts2', 'Alu\t5.0\t4.0', 'L1\t5.0\t1.0']
