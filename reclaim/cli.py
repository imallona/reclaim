"""Command line entry point: writes a config for local FASTQ files and runs the workflow."""

import argparse
import csv
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import yaml

from reclaim import __version__

ENSEMBL_BUILDS = {
    'hg38': 'GRCh38', 'hg19': 'GRCh37', 'mm39': 'GRCm39', 'mm10': 'GRCm38',
    'mm9': 'NCBIM37', 'rn7': 'mRatBN7.2', 'rn6': 'Rnor_6.0', 'dm6': 'BDGP6',
    'danRer11': 'GRCz11', 'ce11': 'WBcel235',
}
CHEMISTRIES = {'10xv2': (16, 10), '10xv3': (16, 12)}
DEFAULT_ALIGNER = {'bulk': 'star', 'chromium': 'starsolo'}
ALIGNERS = {'bulk': ('star', 'salmon', 'kallisto'), 'chromium': ('starsolo', 'kallisto')}
FEATURE_SETS = {
    'bulk': ['genes', 'repeats'],
    'chromium': ['genes', 'genic_repeats', 'intergenic_repeats'],
}
## peak memory of the whole-genome human STAR index build
STAR_INDEX_MEM_MB = 56000


def workflow_dir():
    here = Path(__file__).resolve().parent
    candidates = [os.environ.get('RECLAIM_WORKFLOW'), here / 'workflow', here.parent / 'workflow']
    for candidate in candidates:
        if candidate and (Path(candidate) / 'Snakefile').exists():
            return Path(candidate)
    sys.exit('reclaim: workflow folder not found; set RECLAIM_WORKFLOW')


def read_samples(path):
    """Return {sample: [(fastq_1, fastq_2 or None), ...]} from a tab-separated sheet."""
    samples = defaultdict(list)
    sheet_dir = Path(path).resolve().parent
    with open(path, newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        missing = {'sample', 'fastq_1'} - set(reader.fieldnames or [])
        if missing:
            sys.exit(f'reclaim: {path} lacks column(s): {", ".join(sorted(missing))}')
        for row in reader:
            files = []
            for column in ('fastq_1', 'fastq_2'):
                value = (row.get(column) or '').strip()
                fastq = (sheet_dir / value).resolve() if value else None
                if fastq and not fastq.exists():
                    sys.exit(f'reclaim: {fastq} does not exist')
                files.append(str(fastq) if fastq else None)
            samples[row['sample'].strip()].append(tuple(files))
    if not samples:
        sys.exit(f'reclaim: {path} has no samples')
    return dict(samples)


def dataset_samples(samples, technology):
    if technology == 'chromium':
        if any(fastq_2 is None for lanes in samples.values() for _, fastq_2 in lanes):
            sys.exit('reclaim: chromium needs fastq_1 (barcode and UMI) and fastq_2 (cDNA)')
        return {
            sample: {'cb_fastqs': [lane[0] for lane in lanes],
                     'cdna_fastqs': [lane[1] for lane in lanes]}
            for sample, lanes in samples.items()
        }
    if any(len(lanes) > 1 for lanes in samples.values()):
        sys.exit('reclaim: bulk takes one row per sample; concatenate lanes first')
    layouts = {lanes[0][1] is not None for lanes in samples.values()}
    if len(layouts) > 1:
        sys.exit('reclaim: single-end and paired-end samples cannot be mixed')
    return {
        sample: {key: value
                 for key, value in zip(('fastq_1', 'fastq_2'), lanes[0]) if value}
        for sample, lanes in samples.items()
    }


def choose_aligner(args):
    if args.aligner:
        if args.aligner not in ALIGNERS[args.technology]:
            sys.exit(f'reclaim: {args.technology} aligners: '
                     + ', '.join(ALIGNERS[args.technology]))
        return args.aligner
    if args.low_memory:
        if args.technology != 'bulk':
            sys.exit('reclaim: --low-memory is available for bulk only')
        return 'salmon'
    return DEFAULT_ALIGNER[args.technology]


def build_config(args, samples):
    if args.genome not in ENSEMBL_BUILDS:
        sys.exit('reclaim: --genome is one of ' + ', '.join(ENSEMBL_BUILDS))
    outdir = Path(args.outdir).resolve()
    references = Path(args.references).resolve() if args.references else outdir / 'reference'
    refs = references / 'refs'
    build = ENSEMBL_BUILDS[args.genome]
    aligner = choose_aligner(args)
    memory_mb = args.memory_mb or (12000 if aligner == 'salmon' else STAR_INDEX_MEM_MB)
    sample_config = dataset_samples(samples, args.technology)
    config = {
        'base': str(outdir),
        'indices_base': str(references),
        'pipeline_type': 'sc' if args.technology == 'chromium' else 'bulk',
        'reference': {
            'assembly': args.genome,
            'ensembl_release': str(args.ensembl_release),
            'chromosomes': args.chromosomes or [],
            'filter_genic': True,
            'rmsk_source': 'ucsc_flatfile',
            'genome_fasta': str(refs / f'{build}.dna.primary_assembly.fa.gz'),
            'repeats_gtf': str(refs / f'{args.genome}_rmsk_TE.gtf.gz'),
            'genes_gtf': str(refs / f'{build}.{args.ensembl_release}.genes.gtf.gz'),
        },
        'dataset': {'samples': sample_config},
        'feature_sets': FEATURE_SETS[args.technology],
        'aligners': [aligner],
        'granularities': args.granularities,
        'resources': {'max_threads': args.cores, 'max_mem_mb': memory_mb},
    }
    if args.technology == 'chromium':
        cb_length, umi_length = CHEMISTRIES[args.chemistry]
        config['real_data'] = {'technology': 'chromium', 'chemistry': args.chemistry,
                               'cb_length': cb_length, 'umi_length': umi_length}
        config['aligner_params'] = {'starsolo': {'multimapper_modes': ['unique', 'multi']}}
    else:
        first = next(iter(sample_config.values()))
        config['real_data'] = {
            'library_layout': 'paired' if 'fastq_2' in first else 'single'}
    return config


def quant(args, snakemake_args):
    config = build_config(args, read_samples(args.samples))
    outdir = Path(config['base'])
    outdir.mkdir(parents=True, exist_ok=True)
    config_path = outdir / 'reclaim_config.yaml'
    with open(config_path, 'w') as handle:
        yaml.safe_dump(config, handle, sort_keys=False)
    if shutil.which('snakemake') is None:
        sys.exit('reclaim: snakemake is not on PATH')
    command = ['snakemake', '-s', str(workflow_dir() / 'Snakefile'),
               '--configfile', str(config_path), '--directory', str(outdir),
               '--use-conda', '--cores', str(args.cores),
               '--resources', f'mem_mb={config["resources"]["max_mem_mb"]}']
    if args.dry_run:
        command.append('--dry-run')
    command += snakemake_args
    print(' '.join(command), file=sys.stderr)
    status = subprocess.run(command).returncode
    if status == 0 and not args.dry_run:
        where = 'starsolo' if args.technology == 'chromium' and config['aligners'] == ['starsolo'] \
            else 'kallisto' if args.technology == 'chromium' else 'counts'
        print(f'reclaim: counts are in {outdir / where}', file=sys.stderr)
    return status


def build_parser():
    parser = argparse.ArgumentParser(
        prog='reclaim', description='Repeat expression from bulk or 10x Chromium RNA-seq.')
    parser.add_argument('--version', action='version', version=__version__)
    commands = parser.add_subparsers(dest='command', required=True)
    quant_parser = commands.add_parser(
        'quant', help='count repeats and genes from local FASTQ files',
        epilog='Arguments after -- go to snakemake.')
    quant_parser.add_argument('--samples', required=True,
                              help='tab-separated sheet: sample, fastq_1, fastq_2; chromium: '
                                   'fastq_1 holds barcode and UMI, fastq_2 cDNA, one row per lane')
    quant_parser.add_argument('--technology', required=True, choices=sorted(ALIGNERS))
    quant_parser.add_argument('--outdir', required=True)
    quant_parser.add_argument('--genome', default='hg38', help='UCSC assembly (default hg38)')
    quant_parser.add_argument('--ensembl-release', default='112')
    quant_parser.add_argument('--chromosomes', nargs='+',
                              help='restrict the reference, for example chr10')
    quant_parser.add_argument('--references',
                              help='folder for references and indices, reusable across runs '
                                   '(default OUTDIR/reference)')
    quant_parser.add_argument('--aligner', help='default star (bulk), starsolo (chromium)')
    quant_parser.add_argument('--low-memory', action='store_true',
                              help='bulk: salmon, about 12 GB of RAM instead of 56 GB')
    quant_parser.add_argument('--granularities', nargs='+', default=['family_id', 'gene_id'],
                              choices=['locus', 'gene_id', 'family_id', 'class_id'],
                              help='bulk count tables (default family_id gene_id; gene_id is the subfamily)')
    quant_parser.add_argument('--chemistry', default='10xv3', choices=sorted(CHEMISTRIES))
    quant_parser.add_argument('--cores', type=int, default=8)
    quant_parser.add_argument('--memory-mb', type=int,
                              help='memory budget (default 56000, 12000 with --low-memory)')
    quant_parser.add_argument('--dry-run', action='store_true')
    return parser


def parse_args(argv):
    parser = build_parser()
    if '--' in argv:
        split = argv.index('--')
        return parser.parse_args(argv[:split]), argv[split + 1:]
    return parser.parse_args(argv), []


def main(argv=None):
    args, snakemake_args = parse_args(sys.argv[1:] if argv is None else argv)
    sys.exit(quant(args, snakemake_args))


if __name__ == '__main__':
    main()
