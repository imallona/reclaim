"""Shared biology annotations for repeat elements"""

import re


_L1_YOUNG = re.compile(r'^L1HS$|^L1PA[2-7](?:\D|$)')
_L1_MEDIUM = re.compile(r'^L1PA(?:[89]|1[0-6])(?:\D|$)')
_L1_OLD = re.compile(r'^L1PA1[7-9]|^L1PA[2-9]\d|^L1PB|^L1M[A-F]')

_ALU_YOUNG = re.compile(r'^AluY')
_ALU_MEDIUM = re.compile(r'^AluS')
_ALU_OLD = re.compile(r'^AluJ|^FLAM|^FRAM')

_SVA_YOUNG = re.compile(r'^SVA_[A-F]$')

_HERV_YOUNG = re.compile(r'^HERVK|^LTR5|^HERVH')


def classify_family_age(rep_name):
    """Return an age bracket for a repeat subfamily name"""
    if not rep_name:
        return "unknown"
    if _L1_YOUNG.match(rep_name):
        return "young"
    if _L1_MEDIUM.match(rep_name):
        return "medium"
    if _L1_OLD.match(rep_name):
        return "old"
    if _ALU_YOUNG.match(rep_name):
        return "young"
    if _ALU_MEDIUM.match(rep_name):
        return "medium"
    if _ALU_OLD.match(rep_name):
        return "old"
    if _SVA_YOUNG.match(rep_name):
        return "young"
    if _HERV_YOUNG.match(rep_name):
        return "young"
    return "unknown"


YOUNG_MILLIDIV_MAX = 50
MEDIUM_MILLIDIV_MAX = 200


def classify_family_age_from_divergence(milli_div):
    """Bucket a RepeatMasker milliDiv value into an age bracket"""
    if milli_div is None:
        return "unknown"
    try:
        d = float(milli_div)
    except (TypeError, ValueError):
        return "unknown"
    if d != d or d < 0:
        return "unknown"
    if d <= YOUNG_MILLIDIV_MAX:
        return "young"
    if d <= MEDIUM_MILLIDIV_MAX:
        return "medium"
    return "old"


def strand_vs_gene(repeat_strand, gene_strands):
    """Classify a repeat locus's strand relationship to overlapping genes"""
    strands = set(gene_strands)
    if not strands:
        return "intergenic"
    opposite = "-" if repeat_strand == "+" else "+"
    has_same = repeat_strand in strands
    has_opposite = opposite in strands
    if has_same and has_opposite:
        return "both"
    if has_same:
        return "sense"
    return "antisense"


_A_RUN = re.compile(r'A+', re.IGNORECASE)


def longest_a_run(sequence):
    """Return the length of the longest contiguous run of As in sequence"""
    if not sequence:
        return 0
    best = 0
    for match in _A_RUN.finditer(sequence):
        run = match.end() - match.start()
        if run > best:
            best = run
    return best
