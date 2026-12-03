#!/usr/bin/env python3
"""Real module/container regression for both implementations; see README.md."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
import tempfile

import pysam

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
PDF_DATES = re.compile(rb'/(CreationDate|ModDate) \(D:[^)]*\)')
BACKEND_METADATA = re.compile(r'<p><strong>Implementation:</strong>[^<]*</p>')


def fixtures(root):
    root.mkdir()
    (root / 'genome.fa').write_text('>chrT\n' + 'ACGT' * 400 + '\n')
    rows = []
    # "filler" is a valid transcript ID and must not collide with QC placeholder rows.
    for tx, strand, start in (('txP', '+', 1), ('filler', '-', 401), ('txUnused', '+', 801)):
        attributes = 'gene_id "g{}"; transcript_id "{}";'.format(tx, tx)
        for feature, lo, hi in (('exon', start, start + 329), ('CDS', start + 60, start + 269)):
            rows.append('\t'.join(map(str, ('chrT', 'test', feature, lo, hi, '.', strand,
                                           '0' if feature == 'CDS' else '.', attributes))))
    (root / 'genes.gtf').write_text('\n'.join(rows) + '\n')
    for scope, transcripts in (('representative', ['txP']), ('all_cds', ['txP', 'filler', 'txUnused'])):
        with (root / (scope + '.tsv')).open('w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['transcript_id', 'cds_start', 'cds_end', 'cds_length', 'tx_length'])
            writer.writerows((tx, 61, 270, 210, 330) for tx in transcripts)
    bams = []
    for sample, prefix in (('sample007', 'inputA'), ('sampleB', 'inputB')):
        sam = root / (prefix + '.sam')
        lines = ['@HD\tVN:1.6\tSO:unsorted', '@SQ\tSN:txP\tLN:330', '@SQ\tSN:filler\tLN:330']
        def read(name, tx, start, length, cigar=None, flag=0):
            lines.append('\t'.join(map(str, (name, flag, tx, start, 255, cigar or str(length) + 'M',
                                             '*', 0, 0, 'A' * length, 'I' * length))))
        for tx in ('txP', 'filler'):
            for length, peaks in ((28, [(48, 80)]), (29, [(48, 40)]), (30, [(43, 20), (48, 10)])):
                for center, count in peaks:
                    for shift, copies in ((-1, 3), (0, count), (1, 3)):
                        for i in range(copies):
                            read('{}-{}-{}-{}-{}'.format(tx, length, center, shift, i), tx, center + shift, length)
                for i in range(30):
                    read('{}-{}-CDS-{}'.format(tx, length, i), tx, 81 + 3 * i, length)
                for i, start in enumerate((225, 240, 255, 270, 285, 300)):
                    read('{}-{}-stop-{}'.format(tx, length, i), tx, start, length)
            # Preserve pre-filter diagnostics, BAM indel rules and numeric QNAMEs.
            for i in range(20):
                read('{}-outside-{}'.format(tx, i), tx, 81 + 3 * i, 22)
            read('0001', tx, 48, 28)
            read(tx + '-keep-indel', tx, 48, 33, '28M5I')
            read(tx + '-drop-indel', tx, 48, 34, '28M6I')
            read(tx + '-reverse', tx, 48, 28, flag=16)
        sam.write_text('\n'.join(lines) + '\n')
        unsorted = root / (prefix + '.unsorted.bam')
        with pysam.AlignmentFile(str(sam), 'r') as source, pysam.AlignmentFile(str(unsorted), 'wb', header=source.header) as output:
            for record in source:
                output.write(record)
        bam = root / (prefix + '.Aligned.toTranscriptome.sorted.out.bam')
        pysam.sort('-o', str(bam), str(unsorted))
        bams.append((sample, bam))
    with (root / 'samples.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['sample', 'bam'])
        writer.writerows(bams)


def artifacts(directory):
    result = {}
    for path in sorted((directory / 'results').rglob('*')):
        if not path.is_file():
            continue
        name = str(path.relative_to(directory / 'results'))
        if path.name.endswith('.tsv.gz'):
            result[name] = gzip.open(path, 'rb').read()
        elif path.suffix == '.pdf':
            result[name] = PDF_DATES.sub(rb'/\1 (D:TIMESTAMP)', path.read_bytes())
        elif path.name.endswith('psite_filter_status.tsv'):
            with path.open() as handle:
                result[name] = list(csv.DictReader(handle, delimiter='\t'))
        elif path.name.endswith('_mqc.json'):
            section = json.loads(path.read_text())
            if 'extra' in section:
                section['extra'] = BACKEND_METADATA.sub('<p><strong>Implementation:</strong>BACKEND</p>', section['extra'])
            result[name] = section
    return result


def run(root, inputs, case, implementation, args, expected_status=None):
    label, per_sample, method, scope, names = case
    work = root / (label + '-' + implementation)
    work.mkdir()
    params = dict(input=str(inputs / 'samples.csv'), gtf=str(inputs / 'genes.gtf'),
                  fasta=str(inputs / 'genome.fa'), transcript_info=str(inputs / (scope + '.tsv')),
                  psite_implementation=implementation, psite_per_sample=per_sample,
                  psite_method=method, psite_transcripts=scope, genomic_psite_coverage=names)
    (work / 'params.json').write_text(json.dumps(params))
    command = [args.nextflow, '-C', str(HERE / 'nextflow.config'), 'run', str(REPO / 'psite_test.nf'),
               '-params-file', str(work / 'params.json'),
               '-ansi-log', 'false', '-with-trace', str(work / 'trace.tsv')]
    if args.profile:
        command += ['-profile', args.profile]
    with (work / 'nextflow.log').open('w') as log:
        result = subprocess.run(command, cwd=work, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise AssertionError((work / 'nextflow.log').read_text()[-9000:])
    assert not list((work / 'results').rglob('psite_qc_inputs')), 'Internal QC handoff was published'
    statuses = {}
    for path in (work / 'results/psites').rglob('*psite_filter_status.tsv'):
        with path.open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                assert row['sample'] not in statuses, 'Duplicate sample filter status'
                statuses[row['sample']] = row
    assert statuses, 'Missing sample filtering outcomes'
    if expected_status is None:
        assert all(row['status'] == 'passed' for row in statuses.values()), statuses
    else:
        assert {s: (r['status'], r['reason']) for s, r in statuses.items()} == expected_status, statuses
    passed = {s for s, r in statuses.items() if r['status'] == 'passed'}
    assert len(list((work / 'results/psites').glob('*.psite.tsv.gz'))) == len(passed)
    if names:
        for path in (work / 'results/psites').glob('*.psite.tsv.gz'):
            with gzip.open(path, 'rt') as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            assert '0001' in {row['read_name'] for row in rows}
            assert not any(row['read_name'].endswith(('drop-indel', 'reverse')) for row in rows)
    if implementation == 'python':
        with (work / 'trace.tsv').open() as handle:
            plot_tasks = [row for row in csv.DictReader(handle, delimiter='\t')
                          if row['process'].endswith(':PLOT_PSITE_QC')]
        assert len(plot_tasks) == (len(statuses) if per_sample else 1), 'Missing Python QC tasks'
        compact_files = {'annotation.tsv.gz', 'settings.tsv', 'samples.tsv', 'lengths.tsv.gz',
                         'start_codon_reads.tsv.gz', 'read_end_window_reads.tsv.gz',
                         'psite_frames.tsv.gz', 'psite_regions.tsv.gz', 'psite_codons.tsv.gz',
                         'psite_metaprofile.tsv.gz', 'psite_offset.tsv.gz'}
        for task in plot_tasks:
            assert task['cpus'] == '1' and task['status'] == 'COMPLETED' and task['exit'] == '0', task
            task_dir = Path(task['workdir'])
            assert not list(task_dir.glob('*.bam')), 'QC task staged a BAM'
            qc_dir = task_dir / 'psite_qc_inputs'
            with (qc_dir / 'samples.tsv').open() as handle:
                has_passed = any(row['passed'] == '1' for row in csv.DictReader(handle, delimiter='\t'))
            expected_files = compact_files if has_passed else compact_files - {
                'psite_frames.tsv.gz', 'psite_regions.tsv.gz', 'psite_codons.tsv.gz',
                'psite_metaprofile.tsv.gz', 'psite_offset.tsv.gz'}
            assert {p.name for p in qc_dir.iterdir()} == expected_files
        for path in (work / 'results/psites').rglob('*psite_runtime.txt'):
            runtime = json.loads(path.read_text())
            assert runtime['implementation'] == 'python' and 1 <= runtime['workers'] <= 2
        text = (work / 'results/pipeline_info/software_versions.yml').read_text()
        assert 'PLOT_PSITE_QC:' in text and 'pandas:' in text and 'pysam:' in text
        assert 'riboWaltz algorithm (Python port):' in text
    section = json.loads((work / 'results/riboseq_qc/multiqc_tables/psite_status_mqc.json').read_text())
    expected_backend = 'Python reimplementation of the riboWaltz 1.2.0 method' if implementation == 'python' else 'R riboWaltz package'
    assert expected_backend in section['extra']
    reports = list((work / 'results/multiqc').glob('*multiqc_report.html'))
    assert len(reports) == 1, 'Expected one published MultiQC report'
    report = reports[0].read_text()
    assert 'P-site QC' in report and expected_backend in report
    assert 'psite_status' in report
    if passed:
        for section_id in ('psite_regions', 'psite_frames', 'psite_start', 'psite_stop'):
            assert section_id in report, 'Missing MultiQC section: ' + section_id
    else:
        assert 'P-site analysis skipped: no samples passed the filters.' in report
        assert len(list((work / 'results/riboseq_qc/multiqc_tables').glob('psite_*_mqc.json'))) == 1
    for sample, row in statuses.items():
        assert sample in section['data']
        if row['status'] == 'skipped':
            assert row['reason'] in report
    assert 'Software Versions' in report and 'IDENTIFY_PSITES' in report
    if implementation == 'python':
        assert 'PLOT_PSITE_QC' in report and 'riboWaltz algorithm (Python port)' in report
    print('PASS:', label, implementation, flush=True)
    return artifacts(work)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('docker', 'singularity'))
    parser.add_argument('--nextflow', default='nextflow')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--quick', action='store_true', help='Only the primary per-sample/all-CDS/read-name case')
    args = parser.parse_args()
    root = args.output.resolve() if args.output else Path(tempfile.mkdtemp(prefix='psite-backend-')).resolve()
    root.mkdir(parents=True, exist_ok=True)
    inputs = root / 'inputs'
    fixtures(inputs)
    cases = [('per-all', True, 'ribowaltz', 'all_cds', True)]
    if not args.quick:
        cases += [('combined-rep', False, 'ribowaltz', 'representative', False),
                  ('per-global-rep', True, 'global_max_5end', 'representative', False),
                  ('combined-global-all', False, 'global_max_5end', 'all_cds', True)]
    for case in cases:
        reference = run(root, inputs, case, 'r', args)
        actual = run(root, inputs, case, 'python', args)
        assert actual.keys() == reference.keys(), (actual.keys() - reference.keys(), reference.keys() - actual.keys())
        changed = [name for name in reference if actual[name] != reference[name]]
        assert not changed, 'Changed outputs: ' + ', '.join(changed)
        print('IDENTICAL tables, PDFs and MultiQC:', case[0], flush=True)
    print('All backend regression cases passed:', root)


if __name__ == '__main__':
    main()
