"""Command line entry point: writes a config and runs the workflow."""

import argparse
import csv
import os
import re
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
## Smart-seq2 has no barcodes: each cell is counted like a bulk sample
PIPELINE = {'bulk': 'bulk', 'smartseq2': 'bulk', 'chromium': 'sc'}
ALIGNERS = {'bulk': ('star', 'salmon', 'kallisto'), 'sc': ('starsolo', 'kallisto')}
FEATURE_SETS = {
    'bulk': ['genes', 'repeats'],
    'sc': ['genes', 'genic_repeats', 'intergenic_repeats'],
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


MATE = re.compile(r'^(?P<stem>.+?)[._]R?(?P<mate>[12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$')
BARE_MATE = re.compile(r'^R(?P<mate>[12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$')
LANE = re.compile(r'(?:_S\d+)?_L\d{3}$')


def samples_from_fastqs(paths, technology):
    """Group FASTQ files into {sample: [(fastq_1, fastq_2 or None), ...]} by file name.

    Mates are told apart by _R1/_R2 or _1/_2; chromium lanes (_S1_L001) join one sample.
    Files named R1/R2 alone take the folder name as sample.
    """
    units = defaultdict(dict)
    for path in paths:
        fastq = Path(path).resolve()
        if not fastq.exists():
            sys.exit(f'reclaim: {fastq} does not exist')
        match = MATE.match(fastq.name)
        bare = BARE_MATE.match(fastq.name)
        if match:
            stem, mate = match['stem'], match['mate']
        elif bare:
            stem, mate = fastq.parent.name, bare['mate']
        else:
            stem, mate = re.sub(r'\.(fastq|fq)(\.gz)?$', '', fastq.name), '1'
        if mate in units[stem]:
            sys.exit(f'reclaim: two files named like read {mate} of {stem}')
        units[stem][mate] = str(fastq)
    samples = defaultdict(list)
    for stem in sorted(units):
        if '1' not in units[stem]:
            sys.exit(f'reclaim: {stem} has read 2 but no read 1')
        sample = LANE.sub('', stem) if technology == 'chromium' else stem
        samples[sample].append((units[stem]['1'], units[stem].get('2')))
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
        sys.exit(f'reclaim: {technology} takes one row per sample; concatenate lanes first')
    layouts = {lanes[0][1] is not None for lanes in samples.values()}
    if len(layouts) > 1:
        sys.exit('reclaim: single-end and paired-end samples cannot be mixed')
    return {
        sample: {key: value
                 for key, value in zip(('fastq_1', 'fastq_2'), lanes[0]) if value}
        for sample, lanes in samples.items()
    }


def choose_aligner(args):
    pipeline = PIPELINE[args.technology]
    if args.aligner:
        if args.aligner not in ALIGNERS[pipeline]:
            sys.exit(f'reclaim: {args.technology} aligners: ' + ', '.join(ALIGNERS[pipeline]))
        return args.aligner
    if args.low_memory:
        if pipeline != 'bulk':
            sys.exit('reclaim: --low-memory is not available for chromium')
        return 'salmon'
    return ALIGNERS[pipeline][0]


def base_config(args, pipeline_type, memory_mb):
    if args.genome not in ENSEMBL_BUILDS:
        sys.exit('reclaim: --genome is one of ' + ', '.join(ENSEMBL_BUILDS))
    outdir = Path(args.outdir).resolve()
    references = Path(args.references).resolve() if args.references else outdir / 'reference'
    refs = references / 'refs'
    build = ENSEMBL_BUILDS[args.genome]
    return {
        'base': str(outdir),
        'indices_base': str(references),
        'pipeline_type': pipeline_type,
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
        'resources': {'max_threads': args.cores, 'max_mem_mb': memory_mb},
    }


def quant_config(args, samples):
    pipeline = PIPELINE[args.technology]
    aligner = choose_aligner(args)
    memory_mb = args.memory_mb or (12000 if aligner == 'salmon' else STAR_INDEX_MEM_MB)
    sample_config = dataset_samples(samples, args.technology)
    config = base_config(args, pipeline, memory_mb)
    config.update({
        'dataset': {'samples': sample_config},
        'feature_sets': FEATURE_SETS[pipeline],
        'aligners': [aligner],
        'granularities': args.granularities,
    })
    if pipeline == 'sc':
        cb_length, umi_length = CHEMISTRIES[args.chemistry]
        config['real_data'] = {'technology': 'chromium', 'chemistry': args.chemistry,
                               'cb_length': cb_length, 'umi_length': umi_length}
        config['aligner_params'] = {'starsolo': {'multimapper_modes': ['unique', 'multi']}}
    else:
        first = next(iter(sample_config.values()))
        config['real_data'] = {
            'library_layout': 'paired' if 'fastq_2' in first else 'single'}
    return config


def simulation_files(args):
    """Return (targets, sample sheet rows) of a simulation."""
    folder = Path(args.outdir).resolve() / 'simulations' / args.technology
    if args.technology == 'chromium':
        reads = [folder / 'R1.fastq.gz', folder / 'R2.fastq.gz']
        rows = [('simulation', *reads)]
    else:
        cells = [f'cell_{number + 1:03d}' for number in range(args.cells)]
        reads = [folder / f'{cell}.fastq.gz' for cell in cells]
        rows = [(cell, fastq, '') for cell, fastq in zip(cells, reads)]
    return [str(path) for path in [*reads, folder / 'ground_truth.tsv']], rows


def simulate_config(args):
    config = base_config(args, 'simulation', args.memory_mb or 8000)
    cb_length, umi_length = CHEMISTRIES['10xv3']
    config.update({
        'simulation': {
            'technology': args.technology, 'n_cells': args.cells,
            'n_expressed_per_cell': args.expressed_loci, 'read_length': args.read_length,
            'cb_length': cb_length, 'umi_length': umi_length,
            'seed': args.seed, 'mutation_rate': args.mutation_rate,
        },
        'feature_sets': ['repeats'],
        'granularities': ['family_id'],
        ## required by the schema; no aligner runs because only reads are requested
        'aligners': ['starsolo'],
    })
    return config


def run_workflow(args, config, snakemake_args, targets=()):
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
    command += [*snakemake_args, *targets]
    print(' '.join(command), file=sys.stderr)
    return subprocess.run(command, check=False).returncode


def quant(args, snakemake_args):
    samples = (read_samples(args.samples) if args.samples
               else samples_from_fastqs(args.fastq, args.technology))
    config = quant_config(args, samples)
    status = run_workflow(args, config, snakemake_args)
    if status == 0 and not args.dry_run:
        folder = 'counts' if config['pipeline_type'] == 'bulk' else config['aligners'][0]
        print(f'reclaim: counts are in {Path(config["base"]) / folder}', file=sys.stderr)
    return status


def simulate(args, snakemake_args):
    config = simulate_config(args)
    targets, rows = simulation_files(args)
    status = run_workflow(args, config, snakemake_args, targets)
    if status == 0 and not args.dry_run:
        sheet = Path(config['base']) / 'samples.tsv'
        with open(sheet, 'w') as handle:
            handle.write('sample\tfastq_1\tfastq_2\n')
            handle.writelines('\t'.join(str(field) for field in row) + '\n' for row in rows)
        print(f'reclaim: reads and ground_truth.tsv are in {Path(targets[0]).parent}; '
              f'sample sheet {sheet}', file=sys.stderr)
    return status


TECHNOLOGY_HELP = {
    'bulk': 'bulk RNA-seq, one sample per file or pair',
    'smartseq2': 'Smart-seq2, one cell per file or pair',
    'chromium': '10x Chromium; read 1 holds barcode and UMI, read 2 cDNA',
}


def add_technology(parser, technologies):
    group = parser.add_mutually_exclusive_group(required=True)
    for technology in technologies:
        group.add_argument(f'--{technology}', dest='technology', action='store_const',
                           const=technology, help=TECHNOLOGY_HELP[technology])


def build_parser():
    parser = argparse.ArgumentParser(
        prog='reclaim',
        description='Repeat expression from bulk, Smart-seq2 or 10x Chromium RNA-seq.')
    parser.add_argument('--version', action='version', version=__version__)
    commands = parser.add_subparsers(dest='command', required=True)
    quant_parser = commands.add_parser(
        'quant', help='count repeats and genes from FASTQ files',
        epilog='Arguments after -- go to snakemake.')
    reads = quant_parser.add_mutually_exclusive_group(required=True)
    reads.add_argument('--fastq', nargs='+', metavar='FASTQ',
                       help='FASTQ files; mates are paired by _R1/_R2 or _1/_2 in the name, '
                            'chromium lanes of a sample are joined')
    reads.add_argument('--samples', metavar='TSV',
                       help='instead of --fastq, a tab-separated sheet: sample, fastq_1, '
                            'fastq_2 (chromium: one row per lane)')
    add_technology(quant_parser, ('bulk', 'smartseq2', 'chromium'))
    quant_parser.add_argument('--aligner',
                              help='default star (bulk, smartseq2), starsolo (chromium)')
    quant_parser.add_argument('--low-memory', action='store_true',
                              help='bulk, smartseq2: salmon, about 12 GB of RAM instead of 56 GB')
    quant_parser.add_argument('--granularities', nargs='+', default=['family_id', 'gene_id'],
                              choices=['locus', 'gene_id', 'family_id', 'class_id'],
                              help='count tables of bulk and smartseq2 '
                                   '(default family_id gene_id; gene_id is the subfamily)')
    quant_parser.add_argument('--chemistry', default='10xv3', choices=sorted(CHEMISTRIES))
    quant_parser.set_defaults(run=quant)

    simulate_parser = commands.add_parser(
        'simulate', help='simulate reads from repeat loci, with their true counts',
        epilog='Writes FASTQ files, ground_truth.tsv and a sample sheet for reclaim quant.')
    add_technology(simulate_parser, ('smartseq2', 'chromium'))
    simulate_parser.add_argument('--cells', type=int, default=100)
    simulate_parser.add_argument('--expressed-loci', type=int, default=500,
                                 help='expressed repeat loci per cell (default 500)')
    simulate_parser.add_argument('--read-length', type=int, default=90)
    simulate_parser.add_argument('--mutation-rate', type=float, default=0.001,
                                 help='per-base substitution rate (default 0.001)')
    simulate_parser.add_argument('--seed', type=int, default=42)
    simulate_parser.set_defaults(run=simulate)

    for subparser in (quant_parser, simulate_parser):
        subparser.add_argument('--outdir', required=True)
        subparser.add_argument('--genome', default='hg38', help='UCSC assembly (default hg38)')
        subparser.add_argument('--ensembl-release', default='112')
        subparser.add_argument('--chromosomes', nargs='+',
                               help='restrict the reference, for example chr10')
        subparser.add_argument('--references',
                               help='folder for references and indices, reusable across runs '
                                    '(default OUTDIR/reference)')
        subparser.add_argument('--cores', type=int, default=8)
        subparser.add_argument('--memory-mb', type=int,
                               help='memory budget (quant: default 56000, 12000 with salmon)')
        subparser.add_argument('--dry-run', action='store_true')
    return parser


def parse_args(argv):
    parser = build_parser()
    if '--' in argv:
        split = argv.index('--')
        return parser.parse_args(argv[:split]), argv[split + 1:]
    return parser.parse_args(argv), []


def main(argv=None):
    args, snakemake_args = parse_args(sys.argv[1:] if argv is None else argv)
    sys.exit(args.run(args, snakemake_args))


if __name__ == '__main__':
    main()
