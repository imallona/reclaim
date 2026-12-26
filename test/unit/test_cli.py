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
    return cli.quant_config(args, cli.read_samples(args.samples))


def test_bulk_paired_defaults_to_star(tmp_path):
    config = config_for(tmp_path, [('a', 'a_1.fq.gz', 'a_2.fq.gz')], '--bulk')
    assert config['pipeline_type'] == 'bulk'
    assert config['aligners'] == ['star']
    assert config['real_data']['library_layout'] == 'paired'
    assert config['dataset']['samples']['a']['fastq_2'] == str(tmp_path / 'a_2.fq.gz')


def test_bulk_single_end(tmp_path):
    config = config_for(tmp_path, [('a', 'a_1.fq.gz', '')], '--bulk')
    assert config['real_data']['library_layout'] == 'single'
    assert 'fastq_2' not in config['dataset']['samples']['a']


def test_low_memory_uses_salmon(tmp_path):
    config = config_for(tmp_path, [('a', 'a_1.fq.gz', '')],
                        '--bulk', '--low-memory')
    assert config['aligners'] == ['salmon']
    assert config['resources']['max_mem_mb'] == 12000


def test_chromium_lanes(tmp_path):
    rows = [('s', 'l1_R1.fq.gz', 'l1_R2.fq.gz'), ('s', 'l2_R1.fq.gz', 'l2_R2.fq.gz')]
    config = config_for(tmp_path, rows, '--chromium', '--chemistry', '10xv2')
    sample = config['dataset']['samples']['s']
    assert config['pipeline_type'] == 'sc'
    assert config['aligners'] == ['starsolo']
    assert [len(sample['cb_fastqs']), len(sample['cdna_fastqs'])] == [2, 2]
    assert config['real_data']['umi_length'] == 10


def touch(tmp_path, names):
    for name in names:
        (tmp_path / name).touch()
    return [str(tmp_path / name) for name in names]


def test_fastq_arguments_pair_mates(tmp_path):
    files = touch(tmp_path, ['a_R1.fastq.gz', 'a_R2.fastq.gz', 'b_1.fq.gz', 'b_2.fq.gz',
                             'c.fastq.gz'])
    samples = cli.samples_from_fastqs(files, 'bulk')
    assert sorted(samples) == ['a', 'b', 'c']
    assert samples['a'] == [(str(tmp_path / 'a_R1.fastq.gz'), str(tmp_path / 'a_R2.fastq.gz'))]
    assert samples['c'] == [(str(tmp_path / 'c.fastq.gz'), None)]


def test_fastq_arguments_pair_bare_mates(tmp_path):
    files = touch(tmp_path, ['R1.fastq.gz', 'R2.fastq.gz'])
    samples = cli.samples_from_fastqs(files, 'chromium')
    assert samples == {tmp_path.name: [(str(tmp_path / 'R1.fastq.gz'),
                                        str(tmp_path / 'R2.fastq.gz'))]}


def test_fastq_arguments_join_chromium_lanes(tmp_path):
    files = touch(tmp_path, ['s1_S1_L001_R1_001.fastq.gz', 's1_S1_L001_R2_001.fastq.gz',
                             's1_S1_L002_R1_001.fastq.gz', 's1_S1_L002_R2_001.fastq.gz'])
    samples = cli.samples_from_fastqs(files, 'chromium')
    assert list(samples) == ['s1']
    assert len(samples['s1']) == 2
    assert cli.dataset_samples(samples, 'chromium')['s1']['cdna_fastqs'][1].endswith(
        'L002_R2_001.fastq.gz')


def test_fastq_arguments_reject_orphan_read_2(tmp_path):
    with pytest.raises(SystemExit):
        cli.samples_from_fastqs(touch(tmp_path, ['a_R2.fastq.gz']), 'bulk')


def test_smartseq2_runs_as_bulk(tmp_path):
    rows = [('cell_1', 'c1.fq.gz', ''), ('cell_2', 'c2.fq.gz', '')]
    config = config_for(tmp_path, rows, '--smartseq2')
    assert config['pipeline_type'] == 'bulk'
    assert config['aligners'] == ['star']
    assert sorted(config['dataset']['samples']) == ['cell_1', 'cell_2']


@pytest.mark.parametrize('technology,n_reads', [('smartseq2', 3), ('chromium', 2)])
def test_simulation_targets(tmp_path, technology, n_reads):
    args, _ = cli.parse_args(['simulate', f'--{technology}', '--cells', '3',
                              '--outdir', str(tmp_path)])
    targets, rows = cli.simulation_files(args)
    assert len(targets) == n_reads + 1
    assert targets[-1].endswith('ground_truth.tsv')
    assert cli.simulate_config(args)['simulation']['n_cells'] == 3
    assert len(rows) == (3 if technology == 'smartseq2' else 1)


@pytest.mark.workflow
@pytest.mark.skipif(shutil.which('snakemake') is None, reason='snakemake not found in PATH')
@pytest.mark.parametrize('technology', ['smartseq2', 'chromium'])
def test_simulate_dry_run_only_simulates(tmp_path, technology, capfd):
    with pytest.raises(SystemExit) as status:
        cli.main(['simulate', f'--{technology}', '--cells', '3',
                  '--chromosomes', 'chr10', '--outdir', str(tmp_path), '--dry-run'])
    assert status.value.code == 0
    jobs = capfd.readouterr().out
    assert f'simulate_{technology}' in jobs
    assert 'starsolo' not in jobs and 'evaluate' not in jobs


@pytest.mark.parametrize('rows,options', [
    ([('s', 'r1.fq.gz', 'r2.fq.gz')], ['--chromium', '--low-memory']),
    ([('s', 'r1.fq.gz', '')], ['--chromium']),
    ([('a', 'a.fq.gz', ''), ('a', 'b.fq.gz', '')], ['--bulk']),
    ([('a', 'a.fq.gz', ''), ('b', 'b_1.fq.gz', 'b_2.fq.gz')], ['--bulk']),
    ([('a', 'a.fq.gz', '')], ['--bulk', '--aligner', 'starsolo']),
    ([('a', 'a.fq.gz', '')], ['--bulk', '--genome', 'hg1']),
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
    ('smartseq2', [('c1', 'c1.fq.gz', ''), ('c2', 'c2.fq.gz', '')], []),
    ('chromium', [('s', 'r1.fq.gz', 'r2.fq.gz')], []),
])
def test_dry_run(tmp_path, technology, rows, options):
    sheet = write_sheet(tmp_path, rows)
    with pytest.raises(SystemExit) as status:
        cli.main(['quant', '--samples', sheet, f'--{technology}',
                  '--outdir', str(tmp_path / 'out'), '--dry-run', *options, '--', '--quiet'])
    assert status.value.code == 0
