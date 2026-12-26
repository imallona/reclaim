"""Config building and dry runs of the reclaim command"""
import gzip
import shutil

import pytest

from reclaim import cli


def write_sheet(tmp_path, rows, header=('sample', 'fastq_1', 'fastq_2')):
    for row in rows:
        for name in row[1:]:
            if name:
                with gzip.open(tmp_path / name, 'wt'):
                    pass
    sheet = tmp_path / 'samples.tsv'
    sheet.write_text('\n'.join('\t'.join(line) for line in [header, *rows]) + '\n')
    return str(sheet)


def config_for(tmp_path, rows, *options):
    sheet = write_sheet(tmp_path, rows)
    args, _ = cli.parse_args(['quant', '--samples', sheet,
                              '--outdir', str(tmp_path / 'out'), *options])
    return cli.build_config(args, cli.read_samples(args.samples))


def test_bulk_paired_defaults_to_star(tmp_path):
    config = config_for(tmp_path, [('a', 'a_1.fq.gz', 'a_2.fq.gz')], '--technology', 'bulk')
    assert config['pipeline_type'] == 'bulk'
    assert config['aligners'] == ['star']
    assert config['real_data']['library_layout'] == 'paired'
    assert config['dataset']['samples']['a']['fastq_2'] == str(tmp_path / 'a_2.fq.gz')


def test_bulk_single_end(tmp_path):
    config = config_for(tmp_path, [('a', 'a_1.fq.gz', '')], '--technology', 'bulk')
    assert config['real_data']['library_layout'] == 'single'
    assert 'fastq_2' not in config['dataset']['samples']['a']


def test_low_memory_uses_salmon(tmp_path):
    config = config_for(tmp_path, [('a', 'a_1.fq.gz', '')],
                        '--technology', 'bulk', '--low-memory')
    assert config['aligners'] == ['salmon']
    assert config['resources']['max_mem_mb'] == 12000


def test_chromium_lanes(tmp_path):
    rows = [('s', 'l1_R1.fq.gz', 'l1_R2.fq.gz'), ('s', 'l2_R1.fq.gz', 'l2_R2.fq.gz')]
    config = config_for(tmp_path, rows, '--technology', 'chromium', '--chemistry', '10xv2')
    sample = config['dataset']['samples']['s']
    assert config['pipeline_type'] == 'sc'
    assert config['aligners'] == ['starsolo']
    assert [len(sample['cb_fastqs']), len(sample['cdna_fastqs'])] == [2, 2]
    assert config['real_data']['umi_length'] == 10


@pytest.mark.parametrize('rows,options', [
    ([('s', 'r1.fq.gz', 'r2.fq.gz')], ['--technology', 'chromium', '--low-memory']),
    ([('s', 'r1.fq.gz', '')], ['--technology', 'chromium']),
    ([('a', 'a.fq.gz', ''), ('a', 'b.fq.gz', '')], ['--technology', 'bulk']),
    ([('a', 'a.fq.gz', ''), ('b', 'b_1.fq.gz', 'b_2.fq.gz')], ['--technology', 'bulk']),
    ([('a', 'a.fq.gz', '')], ['--technology', 'bulk', '--aligner', 'starsolo']),
    ([('a', 'a.fq.gz', '')], ['--technology', 'bulk', '--genome', 'hg1']),
])
def test_rejected_inputs(tmp_path, rows, options):
    with pytest.raises(SystemExit):
        config_for(tmp_path, rows, *options)


def test_missing_fastq(tmp_path):
    sheet = tmp_path / 'samples.tsv'
    sheet.write_text('sample\tfastq_1\na\tabsent.fq.gz\n')
    with pytest.raises(SystemExit):
        cli.read_samples(str(sheet))


@pytest.mark.workflow
@pytest.mark.skipif(shutil.which('snakemake') is None, reason='snakemake not found in PATH')
@pytest.mark.parametrize('technology,rows,options', [
    ('bulk', [('a', 'a_1.fq.gz', 'a_2.fq.gz'), ('b', 'b_1.fq.gz', 'b_2.fq.gz')], []),
    ('bulk', [('a', 'a_1.fq.gz', '')], ['--low-memory', '--chromosomes', 'chr10']),
    ('chromium', [('s', 'r1.fq.gz', 'r2.fq.gz')], []),
])
def test_dry_run(tmp_path, technology, rows, options):
    sheet = write_sheet(tmp_path, rows)
    with pytest.raises(SystemExit) as status:
        cli.main(['quant', '--samples', sheet, '--technology', technology,
                  '--outdir', str(tmp_path / 'out'), '--dry-run', *options, '--', '--quiet'])
    assert status.value.code == 0
