#!/usr/bin/env python3
"""Run the production deduplication subworkflow with real tools; see README.md."""
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
NEXTFLOW = sys.argv[1:] or ['nextflow']


def samtools(*args):
    return subprocess.check_output(['samtools', *map(str, args)], text=True)


def make_bam(directory, separator):
    sam = directory / 'input.sam'
    # Exact duplicates, a one-base UMI error (directional grouping), a distinct
    # UMI at the same position, another position, and the opposite strand.
    reads = [
        ('a', 'AAAA', 0, 101), ('b', 'AAAA', 0, 101),
        ('c', 'AAAA', 0, 101), ('d', 'AAAT', 0, 101),
        ('e', 'CCCC', 0, 101), ('f', 'AAAA', 0, 201),
        ('g', 'AAAA', 16, 101),
    ]
    records = ['@HD\tVN:1.6\tSO:unsorted', '@SQ\tSN:chr1\tLN:1000']
    for name, umi, flag, pos in reads:
        # Include a second potential separator in the read ID to check that
        # UMICollapse uses the final literal delimiter before the UMI.
        qname = f'read.{name}{separator}{umi}'
        records.append(f'{qname}\t{flag}\tchr1\t{pos}\t60\t20M\t*\t0\t0\t'
                       + 'ACGT' * 5 + '\t' + 'I' * 20)
    sam.write_text('\n'.join(records) + '\n')
    bam = directory / 'input.bam'
    samtools('sort', '-o', bam, sam)
    samtools('index', bam)
    return bam


def run(directory, bam, params, expect_ok=True):
    directory.mkdir()
    params_file = directory / 'params.json'
    params_file.write_text(json.dumps(dict(bam=str(bam), bai=str(bam) + '.bai', **params)))
    result = subprocess.run(
        NEXTFLOW + ['-C', str(HERE / 'nextflow.config'), 'run', str(HERE / 'main.nf'),
                    '-params-file', str(params_file), '-ansi-log', 'false'],
        cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    print(result.stdout)
    assert (result.returncode == 0) == expect_ok, result.returncode
    return result.stdout


def check_outputs(directory, output, tool):
    published = directory / 'results'
    for sample in ['sample1', 'sample2']:
        for mode in ['genome', 'transcriptome']:
            prefix = f'{sample}.{mode}.dedup'
            bam = published / 'deduplicated' / (prefix + '.sorted.bam')
            assert bam.is_file() and Path(str(bam) + '.bai').is_file(), bam
            samtools('quickcheck', bam)
            assert samtools('view', '-c', bam).strip() == '4'
            # An indexed region query also checks that the index is usable.
            assert samtools('view', '-c', bam, 'chr1:101-120').strip() == '3'
            header = samtools('view', '-H', bam)
            assert 'SO:coordinate' in header, header
            with gzip.open(published / 'coverage_tracks' / (prefix + '.bed.gz'), 'rt') as handle:
                bed = [line.split('\t') for line in handle]
            assert len(bed) == 4
            assert [int(row[1]) for row in bed] == [100, 100, 100, 200]
            log = (published / 'deduplicated' / (prefix + '.log')).read_text()
            assert re.search(r'INFO Reads: Input Reads: 7\b', log), log
            assert re.search(r'INFO Number of reads out: 4\b', log), log
            assert f'{mode.upper()}_BAM: {sample} {prefix}.sorted.bam {prefix}.sorted.bam.bai' in output
            assert f'{mode.upper()}_BED: {sample} {prefix}.bed.gz' in output
            if tool == 'umicollapse':
                native = published / 'deduplicated' / (prefix + '_UMICollapse.log')
                assert 'Number of reads after deduplicating\t4' in native.read_text()
                assert 'Number of input reads\t7' in log
        assert f'GENOME_LOG: {sample} {sample}.genome.dedup.log' in output

    submitted = re.findall(r'Submitted process > (\S+)', output)
    if tool == 'umitools':
        assert len(submitted) == 4 and all(':DEDUPLICATE_' in p for p in submitted), submitted
        assert 'UMICOLLAPSE' not in '\n'.join(submitted)
        assert output.count('VERSIONS: ') == 4
    else:
        assert len(submitted) == 8 and all(':UMICOLLAPSE_' in p for p in submitted), submitted
        assert output.count('VERSIONS: ') == 8
        versions = [p.read_text() for p in (directory / 'work').glob('*/*/versions.yml')]
        assert sum('umicollapse: 1.1.0-0' in text for text in versions) == 4, versions


with tempfile.TemporaryDirectory(prefix='umi-dedup-') as temporary:
    root = Path(temporary)
    for separator in ['_', 'rbc:', '.']:
        inputs = root / ('inputs_' + str(len(list(root.iterdir()))))
        inputs.mkdir()
        bam = make_bam(inputs, separator)
        if separator == '_':
            # Omit the selector to exercise the production default.
            directory = root / 'default'
            output = run(directory, bam, {})
            check_outputs(directory, output, 'umitools')
            print('PASS: default UMI-tools outputs and channels')
        directory = root / ('umicollapse_' + str(len(list(root.iterdir()))))
        output = run(directory, bam, dict(umi_dedup_tool='umicollapse', umi_separator=separator))
        check_outputs(directory, output, 'umicollapse')
        print(f'PASS: UMICollapse outputs, logs and versions with separator {separator!r}')

    output = run(root / 'invalid', bam, dict(umi_dedup_tool='invalid'), expect_ok=False)
    assert "--umi_dedup_tool must be 'umitools' or 'umicollapse'" in output
    assert 'Submitted process >' not in output
    print('PASS: invalid tool rejected before launching tasks')

    # A Java error must propagate through the module's `java | tee` pipeline.
    output = run(root / 'bad_separator', bam,
                 dict(umi_dedup_tool='umicollapse', umi_separator='not_present'), expect_ok=False)
    assert re.search(r"Error executing process > 'DEDUPLICATE:UMICOLLAPSE_(GENOME|TRANSCRIPTOME) ", output)
    assert not list((root / 'bad_separator/results').rglob('*.dedup.sorted.bam'))
    print('PASS: UMICollapse errors propagate through tee')
