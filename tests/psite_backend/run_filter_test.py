#!/usr/bin/env python3
"""Check nonfatal filtering outcomes and the rendered MultiQC report for both backends."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import tempfile

import pysam

from run_test import fixtures, run


def filtering_fixtures(root):
    fixtures(root)
    bam = root / 'inputB.Aligned.toTranscriptome.sorted.out.bam'
    with pysam.AlignmentFile(str(bam), 'rb') as handle:
        header = handle.header.to_dict()
    no_start = root / 'inputC.Aligned.toTranscriptome.sorted.out.bam'
    # All 28 nt, equal frame counts: none meets the 50% periodicity threshold.
    # The second BAM is periodic but has no reads overlapping the start codon.
    for path, starts in ((bam, [81, 82, 83]), (no_start, [81, 84, 87])):
        with pysam.AlignmentFile(str(path), 'wb', header=header) as handle:
            for start in starts:
                for i in range(30):
                    read = pysam.AlignedSegment(handle.header)
                    read.query_name = 'filtered-{}-{}'.format(start, i)
                    read.flag = 0
                    read.reference_id = 0
                    read.reference_start = start - 1
                    read.mapping_quality = 255
                    read.cigarstring = '28M'
                    read.query_sequence = 'A' * 28
                    read.query_qualities = pysam.qualitystring_to_array('I' * 28)
                    handle.write(read)
    good = root / 'inputA.Aligned.toTranscriptome.sorted.out.bam'
    for name, bams in (('mixed', [('sample007', good), ('sampleB', bam), ('sampleC', no_start)]),
                       ('skipped', [('sampleB', bam), ('sampleC', no_start)])):
        with (root / (name + '.csv')).open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['sample', 'bam'])
            writer.writerows(bams)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('docker', 'singularity'))
    parser.add_argument('--nextflow', default='nextflow')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    root = args.output.resolve() if args.output else Path(tempfile.mkdtemp(prefix='psite-filter-')).resolve()
    root.mkdir(parents=True, exist_ok=True)
    inputs = root / 'inputs'
    filtering_fixtures(inputs)
    cases = [(outcome, per_sample) for outcome in ('mixed', 'skipped') for per_sample in (True, False)]

    def compare(case):
        outcome, per_sample = case
        label = outcome + ('-per' if per_sample else '-combined')
        case_inputs = root / label
        case_inputs.mkdir()
        for filename in ('genes.gtf', 'genome.fa', 'all_cds.tsv'):
            (case_inputs / filename).symlink_to(inputs / filename)
        (case_inputs / 'samples.csv').symlink_to(inputs / (outcome + '.csv'))
        prefix = 'sample' if per_sample else 'input'
        expected = {
            prefix + 'B': ('skipped', 'No read lengths passed the periodicity and length filters.'),
            prefix + 'C': ('skipped', 'No reads overlapping the start codon after filtering.'),
        }
        if outcome == 'mixed':
            expected['sample007' if per_sample else 'inputA'] = ('passed', '')
        config = (label, per_sample, 'ribowaltz', 'all_cds', True)
        reference = run(root, case_inputs, config, 'r', args, expected)
        actual = run(root, case_inputs, config, 'python', args, expected)
        assert reference.keys() == actual.keys(), (reference.keys(), actual.keys())
        changed = [name for name in reference if reference[name] != actual[name]]
        assert not changed, 'Changed outputs: ' + ', '.join(changed)
        print('IDENTICAL filtering outcomes, tables, PDFs and MultiQC:', label, flush=True)

    with ThreadPoolExecutor(max_workers=2) as executor:
        list(executor.map(compare, cases))
    print('All nonfatal filtering regression cases passed:', root, flush=True)


if __name__ == '__main__':
    main()
