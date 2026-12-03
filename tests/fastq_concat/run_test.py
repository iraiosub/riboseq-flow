#!/usr/bin/env python3
"""Check resequencing merges and single-run passthrough with Nextflow and cat."""
import collections
import gzip
import pathlib
import re
import subprocess
import sys
import tempfile

here = pathlib.Path(__file__).resolve().parent
nextflow = sys.argv[1:] or ['nextflow']

with tempfile.TemporaryDirectory(prefix='fastq-concat-') as temp:
    root = pathlib.Path(temp).resolve()
    inputs = []
    # Interleaved samples, including distinct FASTQ paths with identical basenames.
    samples = ['reseq', 'single', 'other', 'reseq', 'other', 'reseq']
    for index, sample in enumerate(samples):
        fastq = root / str(index) / 'reads.fastq.gz'
        fastq.parent.mkdir()
        content = f'@run{index}\nACGT\n+\nIIII\n'
        with gzip.open(fastq, 'wt') as handle:
            handle.write(content)
        inputs.append((sample, fastq, content))

    for case, rows in [('mixed', inputs), ('single', [inputs[1]])]:
        run_dir = root / case
        run_dir.mkdir()
        sheet = run_dir / 'samplesheet.csv'
        sheet.write_text('sample,fastq\n' + ''.join(f'{sample},{path}\n' for sample, path, _ in rows))
        result = subprocess.run(
            nextflow + ['-C', str(here / 'nextflow.config'), 'run', str(here / 'main.nf'),
                        '--input', str(sheet), '-ansi-log', 'false'],
            cwd=run_dir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
        )
        print(result.stdout)
        assert result.returncode == 0, result.returncode
        outputs = re.findall(r'^FASTQ: ([^\t]+)\t(.+)$', result.stdout, re.MULTILINE)
        counts = collections.Counter(sample for sample, _, _ in rows)
        assert collections.Counter(sample for sample, _ in outputs) == collections.Counter({s: 1 for s in counts})
        for channel in ['LOGS', 'AFTER_DEDUP', 'AFTER_PREMAP']:
            assert collections.Counter(re.findall(rf'^{channel}: (.+)$', result.stdout, re.MULTILINE)) == \
                collections.Counter({s: 1 for s in counts})
        for sample, path in outputs:
            with gzip.open(path, 'rt') as handle:
                assert handle.read() == ''.join(content for name, _, content in rows if name == sample)
            if counts[sample] == 1:
                assert pathlib.Path(path) == next(path for name, path, _ in rows if name == sample)
        expected_merges = sum(count > 1 for count in counts.values())
        assert len(re.findall(r'Submitted process > PREPROCESS_READS:CAT_FASTQ', result.stdout)) == expected_merges
        assert len(re.findall(r'^VERSION: ', result.stdout, re.MULTILINE)) == expected_merges
        print(f'PASS {case}: one FASTQ and log entry per sample; {expected_merges} concatenations')
